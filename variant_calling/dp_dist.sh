#!/bin/bash
#SBATCH --job-name=dp_dist
#SBATCH --partition=cpu
#SBATCH --array=1-8
#SBATCH --output=dp_logs/dp_dist_%a.out
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=2:00:00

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

# SLURM arrays are 1-based, bash arrays are 0-based
CHROM=${CHROMS[$((SLURM_ARRAY_TASK_ID - 1))]}

VCF="../${CHROM}_bcftools_April2026.vcf.gz"

echo "Processing chromosome: ${CHROM}"
echo "VCF file: ${VCF}"

# Extract per-sample DP values and immediately aggregate into counts
# This avoids writing/reading a huge flat file - just produces a small count table
# Format: DP_value<TAB>count
echo "Extracting and counting DP values for ${CHROM}..."

bcftools view "${VCF}" -s "^huetii_annua" -Ou \
    | bcftools view -m2 -M2 -v snps -Ou \
    | bcftools view -T ^../../../aaditya/variant_calling/repeats.bed -Ou \
    | bcftools filter -S . -e "FORMAT/DP < 5 || FORMAT/DP > 50" -Ou \
    | bcftools query -f '[%DP\n]' \
    | awk '!/^\.$/ && NF {counts[$1]++} END {for (d in counts) print d"\t"counts[d]}' \
    | sort -n \
    > dp_plots/${CHROM}_dp_counts.txt

echo "DP counts done for ${CHROM}, running R plot..."

ml r-light

# Run R to generate the plot - reads only the tiny count table
Rscript - <<EOF
library(ggplot2)

chrom <- "${CHROM}"

# Map accession to chromosome number for plot title
chrom_map <- c(
    "NC_065570.1" = "Chr1",
    "NC_065571.1" = "Chr2",
    "NC_065572.1" = "Chr3",
    "NC_065573.1" = "Chr4",
    "NC_065574.1" = "Chr5",
    "NC_065575.1" = "Chr6",
    "NC_065576.1" = "Chr7",
    "NC_065577.1" = "Chr8"
)

chrom_label <- chrom_map[chrom]

counts_file <- paste0("dp_plots/", chrom, "_dp_counts.txt")
dp <- read.table(counts_file, header = FALSE, col.names = c("DP", "N"))

# Summary stats computed from count table (no need to expand)
total_n     <- sum(dp\$N)
n_samples   <- 360
total_sites <- round(total_n / n_samples)
mean_dp     <- round(sum(dp\$DP * dp\$N) / total_n, 1)
# Weighted SD
sd_dp       <- round(sqrt(sum(dp\$N * (dp\$DP - mean_dp)^2) / total_n), 1)
# Weighted median
dp_sorted  <- dp[order(dp\$DP), ]
cumulative <- cumsum(dp_sorted\$N)
med_dp     <- dp_sorted\$DP[which(cumulative >= total_n / 2)[1]]

# Cap x-axis at 120 for readability; very high DP values are outliers
x_max <- 120

# Truncate for plotting (keeps file small, extreme outliers not informative)
dp_plot <- dp[dp\$DP <= x_max, ]

# Y-axis: slightly above the max count in the plotted range
y_max <- max(dp_plot\$N) * 1.08

p <- ggplot(dp_plot, aes(x = DP, y = N)) +
    geom_col(fill = "grey40", color = NA) +
    # Filtering thresholds
    geom_vline(xintercept = 5,  color = "red", linetype = "dashed", linewidth = 0.8) +
    geom_vline(xintercept = 50, color = "red", linetype = "dashed", linewidth = 0.8) +
    # Shade the kept region
    annotate("rect",
             xmin = 5, xmax = 50,
             ymin = -Inf, ymax = Inf,
             fill = "red", alpha = 0.05) +
    annotate("text", x = 5,  y = y_max, label = "DP = 5",
             hjust = -0.1, vjust = 1.5, color = "red", size = 3.5) +
    annotate("text", x = 50, y = y_max, label = "DP = 50",
             hjust = -0.1, vjust = 1.5, color = "red", size = 3.5) +
    annotate("text",
             x = x_max * 0.65, y = y_max,
             label = paste0("Median = ", med_dp, "\nMean = ", mean_dp,
                            "\nSD = ", sd_dp,
                            "\nTotal sites = ", format(total_sites, big.mark = ",")),
             vjust = 1.1, hjust = 0, size = 3.5, color = "grey20") +
    scale_x_continuous(breaks = c(0, 6, 10, 20, 30, 50, 75, 100, 120)) +
    coord_cartesian(xlim = c(0, x_max), ylim = c(0, y_max)) +
    labs(
        title = paste0(chrom_label, " (", chrom, ") — per-sample DP distribution"),
        subtitle = "Red dashed lines = filter thresholds (5 ≤ DP ≤ 50); shaded region = retained",
        x = "Per-sample depth (DP)",
        y = "Count"
    ) +
    theme_bw(base_size = 12) +
    theme(
        plot.title    = element_text(face = "bold"),
        panel.grid.minor = element_blank()
    )
 
out_file <- paste0("dp_plots/", chrom, "_dp_distribution_filt.png")
cat("N values plotted (DP 0-120):", sum(dp_plot\$N), "of", total_n, "\n")
ggsave(out_file, plot = p, width = 8, height = 4, dpi = 150)
cat("Plot saved to", out_file, "\n")
EOF
