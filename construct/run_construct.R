# conStruct analysis with two ggplot-based visualisations:
#   1. STRUCTURE-style stacked barplots of admixture proportions
#   2. Admixture pie charts overlaid on a geographic map
#
# Plus MCMC convergence diagnostics:
#   - Trace plots per parameter per chain
#   - Gelman-Rubin R-hat (between-chain convergence)
#   - Effective sample size (ESS) per parameter
#
# Assumes prep step has been run and outputs sit in ./construct_inputs/
#
# Usage: Rscript run_construct.R <K>
#   e.g. Rscript run_construct.R 3

suppressPackageStartupMessages({
  library(conStruct)
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(rnaturalearth)
  library(sf)
  library(scatterpie)
  library(RColorBrewer)
  library(coda)        # MCMC diagnostics: R-hat, ESS, trace plots
})

args <- commandArgs(trailingOnly = TRUE)
K <- if (length(args) >= 1) as.integer(args[1]) else 3
cat("running conStruct with K =", K, "\n")

indir <- "construct_inputs"
prefix <- sprintf("merc_K%d_spatial", K)

# ---- load inputs ----
freqs   <- as.matrix(read.table(file.path(indir, "freqs.tsv"),
                                header = TRUE, sep = "\t",
                                row.names = 1, check.names = FALSE))
geoDist <- as.matrix(read.table(file.path(indir, "geoDist.tsv"),
                                header = TRUE, sep = "\t",
                                row.names = 1, check.names = FALSE))
coords  <- as.matrix(read.table(file.path(indir, "coords.tsv"),
                                header = TRUE, sep = "\t",
                                row.names = 1, check.names = FALSE))
pop_order <- readLines(file.path(indir, "pop_order.txt"))

stopifnot(identical(rownames(freqs),   pop_order))
stopifnot(identical(rownames(geoDist), pop_order))
stopifnot(identical(rownames(coords),  pop_order))
stopifnot(identical(colnames(geoDist), pop_order))

coords <- coords[, c("lon", "lat")]
cat("inputs:", nrow(freqs), "pops,", ncol(freqs), "SNPs\n")

# ---- fit spatial model ----

my.run <- conStruct(
  spatial    = TRUE,
  K          = K,
  freqs      = freqs,
  geoDist    = geoDist,
  coords     = coords,
  prefix     = prefix,
  n.chains   = 4,
  n.iter     = 15000,
  make.figs  = FALSE,
  save.files = TRUE,
  warmup = 5000, 
  control = list(adapt_delta=0.99)
)


load(paste(prefix, "model.fit.Robj", sep="_"))
load(paste(prefix, "conStruct.results.Robj", sep="_"))

my.run <- conStruct.results

chains <- list(my.run$chain_1, my.run$chain_2,
               my.run$chain_3, my.run$chain_4)

# ============================================================
# MCMC DIAGNOSTICS
# ============================================================

png(paste(prefix, "traceplot.png",sep="_"), width=10, height=6, units="in", res=300, type="cairo")
rstan::traceplot(model.fit)
dev.off()

summary(model.fit)

# ============================================================
# extract admixture proportions, averaged across chains
# ============================================================

# match.layers.x.runs(admix.mat1, admix.mat2) takes two matrices and returns
# a permutation of admix.mat2's columns that aligns it to admix.mat1. We use
# chain 1 as the reference and align chains 2..n to it before averaging.

ref_admix <- chains[[1]]$MAP$admix.proportions

# build a list of column permutations for each chain
permutations <- vector("list", length(chains))
permutations[[1]] <- seq_len(K)   # chain 1 is the reference, no reordering

for (i in 2:length(chains)) {
  this_admix <- chains[[i]]$MAP$admix.proportions
  permutations[[i]] <- match.layers.x.runs(ref_admix, this_admix)
}

cat("\nlayer permutations across chains (chain 1 is reference):\n")
for (i in seq_along(permutations)) {
  cat("  chain", i, ":", permutations[[i]], "\n")
}

# average aligned admixture matrices
admix.props <- Reduce("+",
                      lapply(seq_along(chains), function(i) {
                        chains[[i]]$MAP$admix.proportions[, permutations[[i]]]
                      })
) / length(chains)

rownames(admix.props) <- pop_order
colnames(admix.props) <- paste0("Layer", 1:K)

write.table(admix.props,
            file = sprintf("%s_admix_proportions.tsv", prefix),
            sep = "\t", quote = FALSE, col.names = NA)

# ---- colour palette ----
layer_cols <- if (K <= 8) {
  setNames(brewer.pal(max(3, K), "Set2")[1:K], colnames(admix.props))
} else {
  setNames(rainbow(K), colnames(admix.props))
}

meta <- read.csv("metadata_360.csv", stringsAsFactors = FALSE)
meta$population <- trimws(meta$population)
pop_meta <- unique(meta[, c("population", "region", "area", "lat", "lon")])
pop_meta <- pop_meta[match(pop_order, pop_meta$population), ]

# ============================================================
# visualisation 1: STRUCTURE-style stacked barplot (ggplot)
# ============================================================
admix_long <- as.data.frame(admix.props) %>%
  tibble::rownames_to_column("population") %>%
  pivot_longer(-population, names_to = "layer", values_to = "proportion") %>%
  left_join(pop_meta, by = "population")

plot_order <- pop_meta %>%
  arrange(region, lat) %>%
  pull(population)

admix_long$population <- factor(admix_long$population, levels = plot_order)
admix_long$layer <- factor(admix_long$layer, levels = colnames(admix.props))

p_bar <- ggplot(admix_long,
                aes(x = population, y = proportion, fill = layer)) +
  geom_col(width = 1, colour = NA) +
  facet_grid(~ region, scales = "free_x", space = "free_x", switch = "x") +
  scale_fill_manual(values = layer_cols, name = "Ancestry layer") +
  scale_y_continuous(expand = c(0, 0)) +
  labs(title = sprintf("conStruct K = %d (spatial)", K),
       x = NULL, y = "Admixture proportion") +
  theme_minimal(base_size = 11) +
  theme(
    axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, size = 7),
    panel.grid = element_blank(),
    panel.spacing.x = unit(0.15, "lines"),
    strip.placement = "outside",
    strip.background = element_rect(fill = "grey90", colour = NA),
    strip.text = element_text(face = "bold")
  )

ggsave(sprintf("%s_barplot.pdf", prefix), p_bar,
       width = 12, height = 5)

# ============================================================
# visualisation 2: pie charts on map (ggplot + scatterpie)
# ============================================================
world <- ne_countries(scale = "medium", returnclass = "sf")

pie_df <- as.data.frame(admix.props) %>%
  tibble::rownames_to_column("population") %>%
  left_join(pop_meta, by = "population")

xlim <- range(pie_df$lon) + c(-2, 2)
ylim <- range(pie_df$lat) + c(-2, 2)

pie_radius <- 0.8

p_map <- ggplot() +
  geom_sf(data = world, fill = "grey95", colour = "grey70", size = 0.2) +
  geom_scatterpie(
    data = pie_df,
    aes(x = lon, y = lat, r = pie_radius),
    cols = colnames(admix.props),
    colour = "black", size = 0.2, alpha = 0.95
  ) +
  coord_sf(xlim = xlim, ylim = ylim, expand = FALSE) +
  scale_fill_manual(values = layer_cols, name = "Ancestry layer") +
  labs(title = sprintf("conStruct K = %d (spatial)", K),
       x = NULL, y = NULL) +
  theme_minimal(base_size = 11) +
  theme(
    panel.background = element_rect(fill = "aliceblue", colour = NA),
    panel.grid = element_line(colour = "grey90", size = 0.2),
    legend.position = "right"
  )

ggsave(sprintf("%s_map.pdf", prefix), p_map,
       width = 9, height = 7)

cat("done. wrote:\n",
    sprintf("  %s_admix_proportions.tsv\n", prefix),
    sprintf("  %s_mcmc_diagnostics.tsv\n", prefix),
    sprintf("  %s_trace.pdf\n", prefix),
    sprintf("  %s_mcmc_diagnostics.pdf\n", prefix),
    sprintf("  %s_barplot.pdf\n", prefix),
    sprintf("  %s_map.pdf\n", prefix))