library(argparse)
library(ggplot2)
library(dplyr)
library(ggrastr)

parser <- ArgumentParser()
parser$add_argument('-b', '--covariate', metavar='', help='which variable to plot')
parser$add_argument('-w', '--wzafile',   metavar='', help='the output of wza')
parser$add_argument('-o', '--output',    metavar='', help='name of plot output')
args <- parser$parse_args()

# ---- WZA window results ----
wza <- read.csv(args$wzafile)
wza$window <- wza$index
wza <- subset(wza, !is.na(Z_pVal))
wza$CHR <- factor(wza$CHR, levels = c("X", "2", "3", "4", "5", "6", "7", "8"))

# BH across windows (one row per window)
wza$padj <- p.adjust(wza$Z_pVal, method = "BH")

# p = 0 would give -log10 = Inf; floor at the smallest non-zero value for plotting only
p_floor <- min(wza$padj[wza$padj > 0])
wza$plot_y <- -log10(pmax(wza$padj, p_floor))

cat(nrow(wza), "windows;", sum(wza$padj < 0.05), "significant at BH 5%\n")

# ---- theme ----
theme_set(theme_classic(base_size = 18) + 
            theme(panel.background = element_rect(fill = "transparent"), 
                  axis.title.y = element_text(vjust = 3),
                  axis.title.x = element_text(vjust = -1), 
                  panel.grid.major = element_blank(), panel.grid.minor = element_blank(), 
                  legend.background = element_blank(),
                  plot.subtitle = element_text(hjust = 0.5)) +
            theme(strip.text.x = element_text(size = 20, color = "black"), 
                  strip.background = element_blank(), 
                  panel.spacing = unit(1, "mm")) +
            theme(legend.position = "bottom"))

axis_set <- wza %>%
  group_by(CHR) %>%
  summarize(center = mean(POS.cum))

# ---- Manhattan plot of WZA windows ----
p <- ggplot(wza, aes(POS.cum, plot_y, color = CHR, size = plot_y)) +
  geom_hline(yintercept = -log10(0.05), color = "grey40", linetype = "dashed") +
  geom_point_rast(alpha = 0.75, dpi = 300) +
  scale_x_continuous(labels = as.character(axis_set$CHR), breaks = axis_set$center) + 
  scale_size_continuous(range = c(0.5, 3)) +
  scale_color_manual(values = rep(c("#276FBF", "#183059"), length.out = 8)) +
  labs(x = "Chromosome", y = expression(-log[10](WZA~BH-adjusted~p))) +
  theme(legend.position = "none") + 
  ggtitle(paste("Kendall tau-b WZA for variable", args$covariate))

ggsave(args$output, p, height = 6, width = 14)

# ---- significant windows ----
write.csv(subset(wza, padj < 0.05),
          file = paste0("results/kendall/bio", args$covariate, "_signifWindows_kendall_wza.csv"),
          row.names = FALSE)