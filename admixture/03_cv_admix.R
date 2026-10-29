# CV and replicate stability in ADMIXTURE
#
# Inputs:
#   - cv_errors.tsv from admixture run
#   - Q-matrices in <outdir>/K<K>/rep<R>/<prefix>.<K>.Q
#
# Outputs:
#   - cv_error_plot.pdf : CV error vs K with replicate boxplots
#   - replicate_stability.tsv : per-K Pearson correlation between replicates
#   - best_K.txt : K with lowest mean CV error
#   - best_rep_per_K.tsv : best replicate (lowest CV) per K, for downstream viz
#
# Usage:
#   Rscript 03_cv_analysis.R <admixture_outdir> <plink_prefix_basename>
# Example:
#   Rscript 03_cv_analysis.R admixture_runs admix_input

suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(tidyr)
})

args <- commandArgs(trailingOnly = TRUE)
outdir <- args[1]
prefix <- args[2]

cv <- read.table(file.path(outdir, "cv_errors.tsv"),
                 header = TRUE, sep = "\t")
cv$cv_error <- as.numeric(cv$cv_error)
cv <- cv[!is.na(cv$cv_error), ]

cat("loaded", nrow(cv), "successful runs across",
    length(unique(cv$K)), "K values\n")

# ---- CV error summary ----
cv_summary <- cv %>%
  group_by(K) %>%
  summarise(
    mean_cv = mean(cv_error),
    sd_cv   = sd(cv_error),
    min_cv  = min(cv_error),
    n_reps  = n(),
    .groups = "drop"
  )

write.table(cv_summary,
            file = file.path(outdir, "cv_summary.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

best_K <- cv_summary$K[which.min(cv_summary$mean_cv)]
cat("best K (lowest mean CV error):", best_K, "\n")
writeLines(as.character(best_K), file.path(outdir, "best_K.txt"))

# ---- CV plot ----
p_cv <- ggplot(cv, aes(x = factor(K), y = cv_error)) +
  geom_boxplot(outlier.shape = NA, fill = "grey90") +
  geom_jitter(width = 0.15, size = 1.5, alpha = 0.7) +
  geom_line(data = cv_summary,
            aes(x = factor(K), y = mean_cv, group = 1),
            colour = "steelblue", linewidth = 1) +
  geom_vline(xintercept = which(sort(unique(cv$K)) == best_K),
             linetype = "dashed", colour = "red") +
  labs(title = "ADMIXTURE cross-validation",
       subtitle = paste("best K =", best_K,
                        "(red dashed line); n_reps =",
                        unique(cv_summary$n_reps)[1]),
       x = "K", y = "CV error") +
  theme_minimal(base_size = 12) +
  theme(panel.grid.minor = element_blank())

ggsave(file.path(outdir, "cv_error_plot.pdf"), p_cv,
       width = 7, height = 5)

# ---- replicate stability: correlate Q-matrices across replicates ----
# For each K, load all replicate Q-matrices and compute mean pairwise
# correlation between them (after greedy column alignment).
read_Q <- function(K, rep) {
  qfile <- file.path(outdir, paste0("K", K), paste0("rep", rep),
                     sprintf("%s.%d.Q", prefix, K))
  if (!file.exists(qfile)) return(NULL)
  as.matrix(read.table(qfile))
}

# greedy column matching: find permutation of cols of Q2 that maximises
# trace of Q1' * Q2[, perm] 
align_Q <- function(Q1, Q2) {
  K <- ncol(Q1)
  if (K == 1) return(1L)
  # cosine similarity between each pair of columns
  s <- crossprod(Q1, Q2)
  perm <- integer(K)
  used <- logical(K)
  # greedy: pick the best remaining (i, j) pair K times
  for (k in 1:K) {
    s_masked <- s
    s_masked[which(!is.na(perm[perm > 0])), ] <- -Inf
    s_masked[, used] <- -Inf
    best <- which(s_masked == max(s_masked), arr.ind = TRUE)[1, ]
    perm[best[1]] <- best[2]
    used[best[2]] <- TRUE
    s[best[1], ] <- -Inf
  }
  perm
}

stability_rows <- list()
for (K in sort(unique(cv$K))) {
  if (K == 1) {
    stability_rows[[as.character(K)]] <- data.frame(
      K = K, mean_cor = 1.0, min_cor = 1.0, n_reps = unique(cv_summary$n_reps)[1]
    )
    next
  }
  n_reps <- cv_summary$n_reps[cv_summary$K == K]
  Qs <- lapply(1:n_reps, function(r) read_Q(K, r))
  Qs <- Qs[!sapply(Qs, is.null)]
  if (length(Qs) < 2) next

  # align all to Q1
  Q_ref <- Qs[[1]]
  cors <- numeric(0)
  for (i in 2:length(Qs)) {
    perm <- align_Q(Q_ref, Qs[[i]])
    Q_aligned <- Qs[[i]][, perm]
    cors <- c(cors, mean(diag(cor(Q_ref, Q_aligned))))
  }
  stability_rows[[as.character(K)]] <- data.frame(
    K = K,
    mean_cor = mean(cors),
    min_cor = min(cors),
    n_reps = length(Qs)
  )
}

stability_df <- bind_rows(stability_rows)
write.table(stability_df,
            file = file.path(outdir, "replicate_stability.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

cat("\nreplicate stability (mean pairwise correlation between Q-matrices):\n")
print(stability_df, row.names = FALSE)

# ---- best replicate per K (for downstream visualisation) ----
best_rep <- cv %>%
  group_by(K) %>%
  slice_min(cv_error, n = 1, with_ties = FALSE) %>%
  ungroup() %>%
  select(K, rep, cv_error)

write.table(best_rep,
            file = file.path(outdir, "best_rep_per_K.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

cat("\nbest replicate per K:\n")
print(best_rep, row.names = FALSE)

cat("\ndone. wrote:\n",
    "  cv_summary.tsv\n",
    "  cv_error_plot.pdf\n",
    "  replicate_stability.tsv\n",
    "  best_rep_per_K.tsv\n",
    "  best_K.txt\n", sep = "")
