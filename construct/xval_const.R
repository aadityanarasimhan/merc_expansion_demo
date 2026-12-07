# Cross-validation for conStruct: select K and spatial vs nonspatial.
#
# Strategy:
#   1. x.validation() splits SNPs into training/test sets, fits each model on
#      training data, evaluates predictive log-likelihood on test data.
#   2. Run jointly across K = 1..K_max for both spatial and nonspatial models.
#   3. Plot predictive performance vs K to identify the elbow.
#   4. Compute layer contributions (variance explained per layer) per K.
#
# Inputs: same as run_construct.R (./construct_inputs/)
#
# Usage: Rscript run_cv.R <K_max> <n_reps>
#   e.g. Rscript run_cv.R 6 8

suppressPackageStartupMessages({
  library(conStruct)
  library(ggplot2)
  library(dplyr)
  library(tidyr)
})

args <- commandArgs(trailingOnly = TRUE)
K_max <- if (length(args) >= 1) as.integer(args[1]) else 6
n_reps <- if (length(args) >= 2) as.integer(args[2]) else 8
cat("running x-validation: K = 1..", K_max, ", n_reps =", n_reps, "\n", sep = "")

indir <- "construct_inputs"
out_prefix <- "merc_xval"

# parallelisation: set these to match cores you've requested
n_nodes <- 8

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
coords <- coords[, c("lon", "lat")]

cat("inputs:", nrow(freqs), "pops,", ncol(freqs), "SNPs\n")

# ---- run x-validation ----
xval <- x.validation(
  train.prop = 0.9,
  n.reps     = n_reps,
  K          = 1:K_max,
  freqs      = freqs,
  geoDist    = geoDist,
  coords     = coords,
  prefix     = out_prefix,
  n.iter     = 1500,
  make.figs  = FALSE,
  save.files = FALSE,
  parallel   = TRUE,
  n.nodes    = n_nodes
)

# ---- read CV results back in ----
sp_cv  <- as.matrix(read.table(sprintf("%s_sp_xval_results.txt",  out_prefix),
                               header = TRUE))
nsp_cv <- as.matrix(read.table(sprintf("%s_nsp_xval_results.txt", out_prefix),
                               header = TRUE))

# x.validation output orientation: rows = K (1..K_max), columns = replicates
stopifnot(nrow(sp_cv)  == K_max)
stopifnot(nrow(nsp_cv) == K_max)

build_long <- function(mat, model_name) {
  df <- as.data.frame(mat)
  colnames(df) <- paste0("rep", seq_len(ncol(df)))
  df$K <- seq_len(nrow(df))         # one K per row
  df$model <- model_name
  pivot_longer(df, cols = starts_with("rep"),
               names_to = "rep", values_to = "loglik") %>%
    mutate(rep = as.integer(gsub("rep", "", rep)))
}

cv_long <- bind_rows(
  build_long(sp_cv,  "spatial"),
  build_long(nsp_cv, "nonspatial")
)

cv_summary <- cv_long %>%
  group_by(model, K) %>%
  summarise(mean_ll = mean(loglik),
            se_ll   = sd(loglik) / sqrt(n()),
            .groups = "drop")

write.table(cv_summary,
            file = sprintf("%s_summary.tsv", out_prefix),
            sep = "\t", quote = FALSE, row.names = FALSE)

# ---- plot CV: predictive log-likelihood vs K ----
p_cv <- ggplot(cv_summary, aes(x = K, y = mean_ll, colour = model)) +
  geom_line(linewidth = 0.8) +
  geom_point(size = 2.5) +
  geom_errorbar(aes(ymin = mean_ll - se_ll, ymax = mean_ll + se_ll),
                width = 0.15) +
  scale_x_continuous(breaks = 1:K_max) +
  scale_colour_manual(values = c(spatial = "#1b7837", nonspatial = "#762a83")) +
  labs(title = "conStruct cross-validation",
       subtitle = sprintf("%d replicates per K", n_reps),
       x = "K (number of layers)",
       y = "Mean predictive log-likelihood",
       colour = "Model") +
  theme_minimal(base_size = 12) +
  theme(panel.grid.minor = element_blank())

ggsave(sprintf("%s_loglik_vs_K.pdf", out_prefix), p_cv,
       width = 7, height = 5)

# ---- layer contributions: how much covariance does each layer explain? ----
# For each K from 2..K_max, fit a quick spatial model (with save.files = TRUE so
# we can reload the data.block that conStruct itself constructs), then call
# calculate.layer.contribution() on a SINGLE chain.
layer_contrib <- list()

for (k in 2:K_max) {
  cat("fitting K =", k, "for layer contribution estimation\n")
  prefix_k <- sprintf("%s_layerfit_K%d", out_prefix, k)

  fit_k <- conStruct(
    spatial    = TRUE,
    K          = k,
    freqs      = freqs,
    geoDist    = geoDist,
    coords     = coords,
    prefix     = prefix_k,
    n.chains   = 1,
    n.iter     = 1500,
    make.figs  = FALSE,
    save.files = TRUE
  )

  # conStruct saves the data.block as <prefix>_data.block.Robj. Load it.
  data.block <- get(load(sprintf("%s_data.block.Robj", prefix_k)))

  # calculate.layer.contribution takes results from a SINGLE chain
  contribs <- calculate.layer.contribution(
    conStruct.results = fit_k$chain_1,
    data.block        = data.block
  )

  layer_contrib[[as.character(k)]] <- data.frame(
    K = k,
    layer = seq_along(contribs),
    contribution = contribs
  )
}

layer_contrib_df <- bind_rows(layer_contrib)

write.table(layer_contrib_df,
            file = sprintf("%s_layer_contributions.tsv", out_prefix),
            sep = "\t", quote = FALSE, row.names = FALSE)

# ---- plot layer contributions per K ----
p_lc <- ggplot(layer_contrib_df,
               aes(x = factor(layer), y = contribution, fill = factor(layer))) +
  geom_col(colour = "black", linewidth = 0.2) +
  geom_hline(yintercept = 0.02, linetype = "dashed", colour = "red") +
  facet_wrap(~ paste0("K = ", K), scales = "free_x") +
  scale_fill_brewer(palette = "Set2", guide = "none") +
  labs(title = "Layer contributions per K (spatial model)",
       subtitle = "red dashed line = 2% threshold",
       x = "Layer", y = "Variance contribution") +
  theme_minimal(base_size = 11) +
  theme(panel.grid.major.x = element_blank())

ggsave(sprintf("%s_layer_contributions.pdf", out_prefix), p_lc,
       width = 8, height = 6)

# ---- print interpretation summary ----
cat("\n========================================\n")
cat("CV results (mean predictive log-likelihood):\n")
cat("========================================\n")
print(cv_summary %>% arrange(model, K))

cat("\n========================================\n")
cat("Layer contributions:\n")
cat("========================================\n")
print(layer_contrib_df)

cat("\nselect K where:\n")
cat("  - predictive log-lik plateaus (loglik_vs_K plot)\n")
cat("  - all layers contribute > 2% (layer_contributions plot)\n")
cat("  - if spatial >> nonspatial, structure includes IBD\n")
cat("  - if spatial == nonspatial, IBD adds nothing\n")