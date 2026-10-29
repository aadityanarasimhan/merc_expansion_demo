# Plot ADMIXTURE result for a given K
#   1. stacked barplot (individuals on x-axis)
#   2. Pie chart map (population-averaged ancestry)
#
# Inputs:
#   - Q-matrix from the best replicate at the chosen K
#   - FAM file (sample IDs in same order as Q rows)
#   - sample metadata CSV
#
# Usage:
#   Rscript 04_visualise.R <admixture_outdir> <plink_prefix_basename> <K> <metadata.csv>
# Example:
#   Rscript 04_visualise.R admixture_runs admix_input 3 sample_metadata.csv

suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(rnaturalearth)
  library(sf)
  library(scatterpie)
  library(RColorBrewer)
})

cols <- c(
  "#D05F77",  # 3  mid rose
  "#C8743D",  # 6  burnt orange
  "#2F8C6B",  # 12 pine
  "#3D6BB1",  # 16 royal blue
  "#7C3DB1",  # 20 purple
  "#333333"   # 23 grey final
  
)

args <- commandArgs(trailingOnly = TRUE)
outdir   <- args[1]
prefix   <- args[2]
K        <- as.integer(args[3])
meta_csv <- args[4]

# ---- find the best replicate for this K ----
best_rep <- read.table(file.path(outdir, "best_rep_per_K.tsv"),
                       header = TRUE, sep = "\t")
rep_id <- best_rep$rep[best_rep$K == K]
if (length(rep_id) == 0) stop("no best replicate found for K=", K)

q_file <- file.path(outdir, paste0("K", K), paste0("rep", rep_id),
                    sprintf("%s.%d.Q", prefix, K))
fam_file <- file.path(outdir, paste0("K", K), paste0("rep", rep_id),
                      paste0(prefix, ".fam"))

cat("loading Q from:", q_file, "\n")
Q <- as.matrix(read.table(q_file))
fam <- read.table(fam_file, header = FALSE,
                  col.names = c("fid","iid","pid","mid","sex","pheno"))

if (nrow(Q) != nrow(fam)) stop("Q and FAM row counts disagree")

# Q rows are in FAM order; use IID as the sample identifier
rownames(Q) <- fam$iid
colnames(Q) <- paste0("Layer", 1:K)

# ---- merge with metadata ----
meta <- read.csv(meta_csv, stringsAsFactors = FALSE)
meta$population <- trimws(meta$population)
meta$sample_name <- trimws(meta$sample_name)

q_df <- as.data.frame(Q) %>%
  tibble::rownames_to_column("sample_name") %>%
  left_join(meta, by = "sample_name")

if (any(is.na(q_df$population))) {
  miss <- q_df$sample_name[is.na(q_df$population)]
  warning(length(miss), " samples missing from metadata, e.g. ",
          paste(head(miss, 3), collapse = ", "))
}

# ---- colour palette ----
layer_cols <- if (K <= 8) {
  setNames(brewer.pal(max(3, K), "Set2")[1:K], colnames(Q))
} else {
  setNames(rainbow(K), colnames(Q))
}

# ============================================================
# barplot (individuals on x-axis)
# ============================================================
admix_long <- q_df %>%
  pivot_longer(cols = starts_with("Layer"),
               names_to = "layer", values_to = "proportion")

# order individuals by region, population, sample_name
ind_order <- q_df %>%
  mutate(fs_lv5=as.character(fs_lv5)) %>%
  arrange(fs_lv5, lat, population, sample_name) %>%
  pull(sample_name)

admix_long$sample_name <- factor(admix_long$sample_name, levels = ind_order)
admix_long$layer <- factor(admix_long$layer, levels = colnames(Q))

p_bar <- ggplot(admix_long,
                aes(x = sample_name, y = proportion, fill = layer)) +
  geom_col(width = 1, colour = NA) +
  facet_grid(~ region, scales = "free_x", space = "free_x", switch = "x") +
  scale_fill_manual(values = c(Layer2="#D05F77", Layer3="#C8743D", Layer1="#2F8C6B", Layer4="#3D6BB1", Layer5="#7C3DB1"),
                    name = "Ancestry") +
  scale_y_continuous(expand = c(0, 0)) +
  labs(title = sprintf("ADMIXTURE K = %d", K),
       subtitle = sprintf("best of %d replicates (rep %d)",
                          max(best_rep$rep), rep_id),
       x = NULL, y = "Ancestry proportion") +
  theme_minimal(base_size = 11) +
  theme(
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    panel.grid = element_blank(),
    panel.spacing.x = unit(0.15, "lines"),
    strip.placement = "outside",
    strip.background = element_rect(fill = "grey90", colour = NA),
    strip.text = element_text(face = "bold")
  )

ggsave(file.path(outdir, sprintf("K%d_barplot.pdf", K)), p_bar,
       width = 20, height = 5)

# ============================================================
# visualisation 2: pie chart map (population-averaged)
# ============================================================
pop_q <- q_df %>%
  group_by(population, lat, lon, region) %>%
  summarise(across(starts_with("Layer"), mean), .groups = "drop")

world <- ne_countries(scale = "medium", returnclass = "sf")

xlim <- range(pop_q$lon) + c(-2, 2)
ylim <- range(pop_q$lat) + c(-2, 2)
pie_radius <- 0.8

p_map <- ggplot() +
  geom_sf(data = world, fill = "grey95", colour = "grey70", linewidth = 0.2) +
  geom_scatterpie(
    data = pop_q,
    aes(x = lon, y = lat, r = pie_radius),
    cols = colnames(Q),
    colour = "black", linewidth = 0.2, alpha = 0.95
  ) +
  coord_sf(xlim = xlim, ylim = ylim, expand = FALSE) +
  scale_fill_manual(values = c(Layer2="#D05F77", Layer3="#C8743D", Layer1="#2F8C6B", Layer4="#3D6BB1", Layer5="#7C3DB1"), 
                    name = "Ancestry") +
  labs(title = sprintf("ADMIXTURE K = %d (population means)", K),
       x = NULL, y = NULL) +
  theme_minimal(base_size = 11) +
  theme(
    panel.background = element_rect(fill = "aliceblue", colour = NA),
    panel.grid = element_line(colour = "grey90", linewidth = 0.2),
    legend.position = "right"
  )

ggsave(file.path(outdir, sprintf("K%d_map.pdf", K)), p_map,
       width = 9, height = 7)

# also save the per-individual Q with metadata for downstream use
write.table(q_df,
            file = file.path(outdir, sprintf("K%d_admixture.tsv", K)),
            sep = "\t", quote = FALSE, row.names = FALSE)

cat("done. wrote:\n",
    sprintf("  K%d_barplot.pdf\n", K),
    sprintf("  K%d_map.pdf\n", K),
    sprintf("  K%d_admixture.tsv\n", K), sep = "")
