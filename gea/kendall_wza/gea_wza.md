# GEA using Kendall-tau WZA

## Main GEA run

The entire GEA pipeline was run in Snakemake, using [this Snakefile](Snakefile). 

The Snakefile uses the following scripts:
1. `splitter.py` to split samples based on populations
2. `config.yaml` and `wza.yaml` same conda env and config file as in [../baypass](../baypass)
3. `general_WZA_script.py` to run WZA, same as in [../baypass](../baypass)
4. `make_kendall_csv.R`, `plot_gea_manh.R` -- used in the pipeline to make plots and datasets for all used variables
5. `make_geno_file.py` convert to the format needed by `kendall_gea.py`
6. `36pops_covariates+PCs+leaky`: same as in [../baypass](../baypass). The last four variables are not analysed in the present paper, so **ignore**. Populations are in the same order as in [pop_names_order](../baypass/pop_names_order)

Part of Figure 4 in the main paper is made using `ms_plot.R`. 

## Linkage disequilibrium in windows 

We computed LD in significant windows, using R.

First, we load the relevant packages, bioclim variables we finally wish to analyze.
Then, we load the VCF, the GDS (format for R), metadata (same as in [../admixture](../admixture))
WZA results and significant kendall wza windows

```
library(SeqArray)
library(data.table)
library(ggplot2)

options(bitmapType = 'cairo')
set.seed(3556)

VARS <- c("2","3","4","7","8","12","13","16","19","20","21","23","24")
# variables to pool; those without a significant-window file are skipped

VCF  <- "results/ecorama360_fmiss0.05_maf0.05.vcf.gz"
GDS  <- "results/ecorama360_fmiss0.05_maf0.05.gds"
META <- "../../general_things/metadata360_fs.csv"     # sample_name, population, ...
ENV  <- "af_clines/rda_env.csv"                        # pop, fs_lv5, ...
WZA_FILES  <- file.path("results/kendall", paste0("ecorama_36pops_kendall_bio", VARS, "_wza.csv"))
SIGW_FILES <- file.path("results/kendall", paste0("bio", VARS, "_signifWindows_kendall_wza.csv"))
OUT  <- "ld_tests"
TAG  <- "allvars"

WIN       <- 25000
MIN_SNPS  <- 10      # windows must have > MIN_SNPS SNPs (significant and null alike)
FLANK_WIN <- 4       # +/- windows next to signif ones excluded from null pool
N_REPS    <- 500     # null sets
THREADS   <- 1
LOCAL_W   <- 8       # local baseline: non-significant windows within +/- 8 windows (200 kb)

CHR_MAP <- c("NC_065570.1" = "X", "NC_065571.1" = "2", "NC_065572.1" = "3", "NC_065573.1" = "4",
             "NC_065574.1" = "5", "NC_065575.1" = "6", "NC_065576.1" = "7", "NC_065577.1" = "8")
```

We compute LD within fineSTRUCTURE clusters, mean r2 computed by weighting across clusters

```
# ---- VCF -> GDS ----
if (!file.exists(GDS)) seqVCF2GDS(VCF, GDS, fmt.import = "GT", parallel = THREADS, verbose = FALSE)
gdsfmt::showfile.gds(closeall = TRUE)   # close handles left open by an earlier run
f <- seqOpen(GDS)

# ---- samples per fs_lv5 clusters ----
env  <- fread(ENV)[, pop := trimws(pop)]
meta <- fread(META)[, .(sample = sample_name, pop = trimws(population))]
meta <- merge(meta, env[, .(pop, fs_lv5)], by = "pop")
keep <- intersect(seqGetData(f, "sample.id"), meta$sample)
stopifnot(length(keep) > 0)
seqSetFilter(f, sample.id = keep, verbose = FALSE)
sids     <- seqGetData(f, "sample.id")
clus     <- meta$fs_lv5[match(sids, meta$sample)]
clus_idx <- split(seq_along(sids), clus)
clus_n   <- lengths(clus_idx)
cat(length(sids), "samples in", length(clus_idx), "clusters:",
    paste(names(clus_n), clus_n, collapse = ", "), "\n")

# ---- mean r2 per window: within clusters, weighted mean across clusters ----
window_r2 <- function(G) {
  m  <- ncol(G)
  ut <- which(upper.tri(diag(m)), arr.ind = TRUE)
  r2m <- matrix(sapply(clus_idx, function(ix) {
    R <- suppressWarnings(cor(G[ix, , drop = FALSE], use = "pairwise.complete.obs"))
    R[ut]^2
  }), ncol = length(clus_idx))
  w  <- matrix(clus_n, nrow(r2m), ncol(r2m), byrow = TRUE)
  r2 <- rowSums(r2m * w, na.rm = TRUE) / rowSums( (!is.na(r2m)) * w)
  mean(r2[is.finite(r2)])
}

win_list <- list()
for (chr in names(CHR_MAP)) {
  seqSetFilterChrom(f, chr, verbose = FALSE)
  posv <- seqGetData(f, "position")
  if (!length(posv)) next
  G <- seqGetData(f, "$dosage")                      # samples x variants
  groups <- split(seq_along(posv), posv %/% WIN)
  cat("chromosome", CHR_MAP[[chr]], ":", length(posv), "SNPs,", length(groups), "windows\n")
  for (k in names(groups)) {
    cols <- groups[[k]]
    if (length(cols) <= MIN_SNPS) next
    win_list[[length(win_list) + 1]] <- data.table(
      window = paste0(CHR_MAP[[chr]], "_window_", k), CHR = CHR_MAP[[chr]], idx = as.integer(k),
      mean_r2 = window_r2(G[, cols, drop = FALSE]))
  }
}
seqClose(f)
wl <- rbindlist(win_list)
rm(win_list, G); gc()
```

Now we get the window IDs and their average MAFs, so that we can identify MAF matched null windows 

```
# ---- window info (SNP count, av.maf is independent of variable) ----
wza  <- fread(WZA_FILES[file.exists(WZA_FILES)][1])[, .(window = index, SNPs, av.maf)]
wl   <- merge(wl, wza, by = "window")[is.finite(mean_r2) & SNPs > MIN_SNPS]

# ---- significant windows pooled across variables ----
sig_all <- rbindlist(lapply(which(file.exists(SIGW_FILES)), function(i)
  data.table(window = fread(SIGW_FILES[i])$window, variable = paste0("bio", VARS[i]))))
sig_vars <- sig_all[, .(n_vars = uniqueN(variable),
                        variables = paste(sort(unique(variable)), collapse = ";")), by = window]
cat(uniqueN(sig_all$variable), "variables with significant windows;",
    nrow(sig_vars), "unique significant windows\n")

wl[, sig := window %in% sig_vars$window]
wl <- merge(wl, sig_vars, by = "window", all.x = TRUE)

# ---- significant set and MAF-matched null pool ----
sig_set <- wl[sig == TRUE]
cat(nrow(sig_vars), "unique significant windows,", nrow(sig_set), "with >", MIN_SNPS, "SNPs used\n")
if (nrow(sig_set) < 2) stop("too few significant windows with enough SNPs")

near_sig <- wl[sig == TRUE, .(CHR, lo = idx - FLANK_WIN, hi = idx + FLANK_WIN)]
wl[, near := FALSE]
wl[near_sig, on = .(CHR, idx >= lo, idx <= hi), near := TRUE]
pool <- wl[sig == FALSE & near == FALSE]

breaks <- seq(0, 0.5, by = 0.025)
sig_set[, bin := cut(av.maf, breaks, include.lowest = TRUE)]
pool[,    bin := cut(av.maf, breaks, include.lowest = TRUE)]
target <- table(sig_set$bin); target <- target[target > 0]
pool_by_bin <- split(pool$window, pool$bin)
stopifnot(all(lengths(pool_by_bin)[names(target)] >= target))
cat(nrow(pool), "windows in null pool\n")

draw_null <- function() unlist(lapply(names(target), function(b) sample(pool_by_bin[[b]], target[b])))

# ---- null sets ----
null_wins <- lapply(seq_len(N_REPS), function(r) draw_null())
null_res  <- data.table(rep = seq_len(N_REPS),
                        mean_r2 = sapply(null_wins, function(w) mean(pool[window %in% w, mean_r2])))
r2_sig <- mean(sig_set$mean_r2)
p_r2   <- (sum(null_res$mean_r2 >= r2_sig) + 1) / (N_REPS + 1)

summ <- data.table(variables = paste(sort(unique(sig_all$variable)), collapse = ";"),
                   n_sig_windows = nrow(sig_set), n_null_pool = nrow(pool), n_reps = N_REPS,
                   mean_r2_sig = r2_sig, mean_r2_null_median = median(null_res$mean_r2),
                   null_q2.5 = quantile(null_res$mean_r2, 0.025),
                   null_q97.5 = quantile(null_res$mean_r2, 0.975), p_higher_r2 = p_r2)
print(t(summ))
fwrite(summ, file.path(OUT, paste0(TAG, "_ld_summary.txt")), sep = "\t")
fwrite(wl[, .(window, CHR, idx, SNPs, av.maf, mean_r2, sig, n_vars, variables)],
       file.path(OUT, paste0(TAG, "_window_ld.txt")), sep = "\t")
```

Various plots: first, a histogram
```
# ---- histogram: null set means vs significant ----
ph <- ggplot(null_res, aes(mean_r2)) +
  geom_histogram(bins = 40, fill = "grey75", colour = "white") +
  geom_vline(xintercept = r2_sig, colour = "firebrick", linewidth = 1) +
  labs(x = expression("Mean window" ~ r^2 ~ "(within fs_lv5 clusters)"), y = "Null sets",
       subtitle = sprintf("All variables | red: %d significant windows | grey: %d MAF-matched null sets | p = %.3f",
                          nrow(sig_set), N_REPS, p_r2)) +
  theme_classic()
ph
ggsave(file.path(OUT, paste0(TAG, "_ld_hist.pdf")), ph, width = 7, height = 4)
```

Which looks like 
<img width="1388" height="787" alt="image" src="https://github.com/user-attachments/assets/dda85cb9-c24b-4546-822b-041f679078d8" />

The same as a boxplot:
```
# ---- boxplot: significant windows vs matched null windows ----
box_df <- rbind(data.table(set = "significant", mean_r2 = sig_set$mean_r2),
                data.table(set = "MAF-matched null",
                           mean_r2 = pool[window %in% unique(unlist(null_wins)), mean_r2]))
box_df[, set := factor(set, levels = c("MAF-matched null", "significant"))]

pb <- ggplot(box_df, aes(set, mean_r2)) +
  geom_boxplot(outlier.shape = NA, fill = "grey90") +
  geom_jitter(data = box_df[set == "significant"], width = 0.1, colour = "firebrick", size = 1.5, alpha = 0.7) +
  labs(x = NULL, y = expression("Mean window" ~ r^2 ~ "(within fs_lv5 clusters)"),
       subtitle = sprintf("All variables | p = %.3f (null-set comparison)", p_r2)) +
  theme_classic()
pb
ggsave(file.path(OUT, paste0(TAG, "_ld_boxplot.pdf")), pb, width = 5, height = 5)
```
which looks like
<img width="796" height="808" alt="image" src="https://github.com/user-attachments/assets/3adabc5c-c841-4405-ac08-3e0422e8b948" />

and finally for nearby windows 
```
# ---- local baseline: significant window vs its flanking windows (+/- 200 kb) ----
sig_q <- sig_set[, .(CHR, swin = window, lo = idx - LOCAL_W, hi = idx + LOCAL_W)]
flank <- wl[sig_q, on = .(CHR, idx >= lo, idx <= hi), nomatch = 0L,
            .(swin = i.swin, window = x.window, mean_r2 = x.mean_r2, sig = x.sig)]
flank <- flank[sig == FALSE]                       # flanks: windows not significant for any variable

local <- flank[, .(baseline = mean(mean_r2), n_flank = .N), by = swin]
local <- merge(local, sig_set[, .(swin = window, sig_r2 = mean_r2, n_vars, variables)], by = "swin")
local[, ratio := sig_r2 / baseline]
cat(nrow(local), "significant windows with flanking windows; median flanks per window:",
    median(local$n_flank), "\n")

wt_local <- wilcox.test(local$sig_r2, local$baseline, paired = TRUE, alternative = "greater")
fwrite(local, file.path(OUT, paste0(TAG, "_ld_local.txt")), sep = "\t")
cat("local comparison: median ratio =", round(median(local$ratio), 3),
    "| paired one-sided Wilcoxon p =", signif(wt_local$p.value, 3), "\n")

loc_df <- rbind(local[, .(swin, set = "flanking (+/- 200 kb)", r2 = baseline)],
                local[, .(swin, set = "significant window",   r2 = sig_r2)])
loc_df[, set := factor(set, levels = c("flanking (+/- 200 kb)", "significant window"))]

pl <- ggplot(loc_df, aes(set, r2)) +
  geom_boxplot(outlier.shape = NA, fill = "grey90") +
  geom_line(aes(group = swin), colour = "grey60", alpha = 0.4) +
  geom_point(aes(colour = set), size = 1.5, alpha = 0.7) +
  scale_colour_manual(values = c("flanking (+/- 200 kb)" = "grey40",
                                 "significant window" = "firebrick"), guide = "none") +
  labs(x = NULL, y = expression("Mean window" ~ r^2 ~ "(within fs_lv5 clusters)"),
       subtitle = sprintf("All variables | %d significant windows | paired one-sided Wilcoxon p = %.3g",
                          nrow(local), wt_local$p.value)) +
  theme_classic()
pl
ggsave(file.path(OUT, paste0(TAG, "_ld_local_boxplot.pdf")), pl, width = 5, height = 5)
```
<img width="676" height="695" alt="image" src="https://github.com/user-attachments/assets/b090bb47-78d1-443f-b410-e42469de8425" />

## Gene hits for PC1

To look at what genes are in the significant windows (or contain significant WZA_tau hits i.e., snps with Kendall p in genome-wide lowest 1% in significant windows). The following script was executed in R.

First, we load the data, which includes 

1. the genotype file used for kendall tau and wza
2. positions of snps
3. covariate file
4. metadata
5. gtf file (genome annotation file)
6. gene ontology file (gaf). both this and the above one can be found on [NCBI]([url](https://www.ncbi.nlm.nih.gov/datasets/genome/GCF_937616625.2/)).

```
setwd("/work/FAC/FBM/DEE/jpannell/mercphyl/aaditya/gea_tests/rankWZA")

library(data.table)

# variable of interest
VAR  <- "23"

HIT_Q <- 0.01            # hit = Kendall p in genome-wide lowest 1%
FLANK <- 3000            # bp added on each side of the gene (e.g. to include promoters)

GEA   <- file.path("results/kendall", paste0("ecorama_36pops_kendall_bio", VAR, "_gea.csv"))
FG    <- file.path("gostuff", paste0("bio", VAR, "_fg_genes.txt"))
GTF   <- "../../load/genomic.gtf"
GAF   <- "../../load/genload/GCF_937616625.2-RS_2023_05_gene_ontology.gaf.gz"
OUT   <- "af_clines"
```
Now, load the genes and coordinates
```
# ---- all foreground genes, with names ----
if (!file.exists(FG)) { cat("no foreground gene file for bio", VAR, "\n"); quit(save = "no") }
fg  <- readLines(FG)
gaf <- as.data.table(read.delim(GAF, header = FALSE, comment.char = "!", quote = "",
                                stringsAsFactors = FALSE))
gnames <- unique(gaf[, .(gene = V3, Gene_Name = V10)], by = "gene")

cand <- merge(data.table(gene = fg), gnames, by = "gene", all.x = TRUE)
cand[is.na(Gene_Name) | Gene_Name == "", Gene_Name := gene]
cand[, label := Gene_Name]
cat("bio", VAR, "|", nrow(cand), "foreground genes\n")

# ---- gene coordinates from the GTF ----
gtf <- fread(cmd = paste("grep -v '^#'", GTF), sep = "\t", header = FALSE, quote = "")
gc  <- gtf[V3 == "gene", .(CHROM = V1, start = V4, end = V5,
                           gene = sub('.*gene_id "([^"]+)".*', "\\1", V9))]
rm(gtf)
cand <- merge(cand, gc, by = "gene")
```
Find SNPs in each gene
```
# ---- SNPs in each gene (+/- FLANK), hits, fallback to lead SNP ----
gea   <- fread(GEA)
p_thr <- quantile(gea$kendall_p, HIT_Q, na.rm = TRUE)
cat("hit threshold: Kendall p <=", signif(p_thr, 3), "\n")

snps <- rbindlist(lapply(seq_len(nrow(cand)), function(i) {
  cg <- cand[i]
  s  <- gea[CHROM == cg$CHROM & POS >= cg$start - FLANK & POS <= cg$end + FLANK]
  if (!nrow(s)) { cat(cg$label, ": no SNPs in gene +/-", FLANK, "bp\n"); return(NULL) }
  h <- s[kendall_p <= p_thr]
  if (nrow(h)) { h[, status := "hit"] }
  else { h <- s[which.min(kendall_p)][, status := "lead SNP (not a hit)"] }
  cat(cg$label, ":", nrow(s), "SNPs in gene +/-", FLANK, "bp,", sum(s$kendall_p <= p_thr), "hits\n")
  h[, `:=`(gene = cg$gene, label = cg$label)]
}))
```
Check diagnostics, to see whether there are SNPs and hits in the gene or nearby
```
# ---- diagnostics: SNPs and hits in / near each gene ----
diag <- rbindlist(lapply(seq_len(nrow(cand)), function(i) {
  cg <- cand[i]
  s  <- gea[CHROM == cg$CHROM]
  d  <- pmax(cg$start - s$POS, s$POS - cg$end, 0)       # distance to gene (0 = inside)
  h  <- s$kendall_p <= p_thr
  data.table(label = cg$label, gene = cg$gene, gene_len = cg$end - cg$start + 1,
             snps_in_gene = sum(d == 0), snps_5kb = sum(d <= 5000), snps_25kb = sum(d <= 25000),
             hits_in_gene = sum(h & d == 0), hits_5kb = sum(h & d <= 5000), hits_25kb = sum(h & d <= 25000),
             nearest_hit_bp = if (any(h)) min(d[h]) else NA)
}))
print(diag)
fwrite(diag, file.path(OUT, paste0("bio", VAR, "_gene_hit_diagnostics.txt")), sep = "\t")

if (is.null(snps) || !nrow(snps)) { cat("no SNPs in any gene\n"); quit(save = "no") }
fwrite(snps[, .(label, gene, CHROM, POS, window, kendall_tau, kendall_p, av.maf, status)],
       file.path(OUT, paste0("bio", VAR, "_gene_snps.txt")), sep = "\t")
```

The relevant outputs from running this are in the supplement in the main paper. 
