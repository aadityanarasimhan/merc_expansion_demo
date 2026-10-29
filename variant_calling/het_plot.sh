#!/bin/bash
#SBATCH --job-name=het_plot
#SBATCH --partition=cpu
#SBATCH --array=1-8
#SBATCH --output=het_logs/het_plot_%a.out
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=02:00:00

ml bcftools

# Map array index to chromosome accession
CHROMS=(
    "NC_065570.1"
    "NC_065571.1"
    "NC_065572.1"
    "NC_065573.1"
    "NC_065574.1"
    "NC_065575.1"
    "NC_065576.1"
    "NC_065577.1"
)

CHROM=${CHROMS[$((SLURM_ARRAY_TASK_ID - 1))]}

VCF="../${CHROM}_bcftools_April2026.vcf.gz"

echo "Processing heterozygosity for chromosome: ${CHROM}"

# Extract per-site heterozygosity:
# For each site: count het genotypes and total non-missing genotypes
# Output: CHROM  POS  het_proportion
#| bcftools filter -S . -e "FORMAT/DP < 6" -Ou \
bcftools view "${VCF}" -s "^huetii_annua" -Ou \
    | bcftools view -m2 -M2 -v snps -Ou \
    | bcftools view -T ^../../../aaditya/variant_calling/repeats.bed -Ou \
    | bcftools query -f '%CHROM\t%POS[\t%GT]\n' \
    | awk '{
        het = 0; total = 0;
        for (i = 3; i <= NF; i++) {
            if ($i == "0/1" || $i == "0|1" || $i == "1|0") het++;
            if ($i != ".") total++;
        }
        if (total > 0) print $1"\t"$2"\t"het/total
    }' \
    | gzip > het_plots/${CHROM}_het_per_site.txt.gz

echo "Per-site heterozygosity done for ${CHROM}, running R plot..."

ml r-light

Rscript - <<EOF
library(ggplot2)
library(dplyr)

chrom <- "${CHROM}"

chrom_map <- c(
    "NC_065570.1" = "Chr1 (sex chromosome)",
    "NC_065571.1" = "Chr2",
    "NC_065572.1" = "Chr3",
    "NC_065573.1" = "Chr4",
    "NC_065574.1" = "Chr5",
    "NC_065575.1" = "Chr6",
    "NC_065576.1" = "Chr7",
    "NC_065577.1" = "Chr8"
)

chrom_label <- chrom_map[chrom]

# Window size in bp
window_size <- 100000  # 100kb

cat("Reading per-site heterozygosity...\n")
het <- read.table(
    gzfile(paste0("het_plots/", chrom, "_het_per_site.txt.gz")),
    header = FALSE,
    col.names = c("CHROM", "POS", "HET")
)

cat("Total sites read:", nrow(het), "\n")

# Assign each site to a 100kb window
het\$BIN <- floor(het\$POS / window_size) * window_size

# Compute mean heterozygosity and site count per window
windowed <- het %>%
    group_by(CHROM, BIN) %>%
    summarise(
        mean_het  = mean(HET, na.rm = TRUE),
        n_sites   = n(),
        .groups = "drop"
    )

# Summary stats for annotation
overall_mean <- round(mean(het\$HET, na.rm = TRUE), 4)
overall_sd   <- round(sd(het\$HET, na.rm = TRUE), 4)

# Outlier threshold: mean + 3SD across windows
outlier_thresh <- mean(windowed\$mean_het) + 3 * sd(windowed\$mean_het)

p <- ggplot(windowed, aes(x = BIN, y = mean_het)) +
    # Shade outlier windows
    geom_rect(
        data = windowed[windowed\$mean_het > outlier_thresh, ],
        aes(xmin = BIN, xmax = BIN + window_size, ymin = -Inf, ymax = Inf),
        fill = "red", alpha = 0.3, inherit.aes = FALSE
    ) +
    geom_line(linewidth = 0.4, color = "grey30") +
    geom_point(
        aes(color = mean_het > outlier_thresh),
        size = 0.8, show.legend = FALSE
    ) +
    scale_color_manual(values = c("FALSE" = "grey30", "TRUE" = "red")) +
    # Outlier threshold line
    geom_hline(
        yintercept = outlier_thresh,
        color = "red", linetype = "dashed", linewidth = 0.6
    ) +
    annotate(
        "text",
        x = max(windowed\$BIN) * 0.02,
        y = outlier_thresh,
        label = paste0("mean + 3SD = ", round(outlier_thresh, 4)),
        hjust = 0, vjust = -0.4, color = "red", size = 3
    ) +
    # Overall stats
    annotate(
        "text",
        x = max(windowed\$BIN) * 0.75,
        y = max(windowed\$mean_het),
        label = paste0(
            "Mean het = ", overall_mean,
            "\nSD = ", overall_sd,
            "\nWindow size = 100kb",
            "\nN windows = ", nrow(windowed)
        ),
        hjust = 0, vjust = 1, size = 3, color = "grey20"
    ) +
    scale_x_continuous(
        labels = function(x) paste0(round(x / 1e6, 0), " Mb")
    ) +
    scale_y_continuous(limits = c(0, NA), expand = expansion(mult = c(0, 0.1))) +
    labs(
        title    = paste0(chrom_label, " (", chrom, ") — heterozygosity across genome"),
        subtitle = "Mean proportion heterozygous per 100kb window; red = outliers (mean + 3SD)",
        x        = "Genomic position",
        y        = "Mean heterozygosity"
    ) +
    theme_bw(base_size = 12) +
    theme(
        plot.title       = element_text(face = "bold"),
        panel.grid.minor = element_blank()
    )

out_file <- paste0("het_plots/", chrom, "_heterozygosity.png")
ggsave(out_file, plot = p, width = 10, height = 4, dpi = 150)
cat("Plot saved to", out_file, "\n")

# Also write a table of outlier windows for inspection
outliers <- windowed[windowed\$mean_het > outlier_thresh, ]
if (nrow(outliers) > 0) {
    out_table <- paste0("het_plots/", chrom, "_outlier_windows.txt")
    write.table(outliers, out_table, quote = FALSE, row.names = FALSE, sep = "\t")
    cat("Outlier windows written to", out_table, "\n")
    cat("N outlier windows:", nrow(outliers), "\n")
} else {
    cat("No outlier windows detected\n")
}
EOF
