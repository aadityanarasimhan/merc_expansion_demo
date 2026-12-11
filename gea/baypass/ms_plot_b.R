setwd("/work/FAC/FBM/DEE/jpannell/mercphyl/aaditya/gea_tests/36pops_fmis0.05_maf0.05_gea/")

#read in the new cvs file
new <- read.csv("results/ecorama_36pops_covis_bio20_BF_gea.csv")
wza <- read.csv("results/ecorama_36pops_covis_bio20_wza.csv")

wza$window <- wza$index
wza <- subset(wza, !is.na(Z_pVal))                       # keep p = 0 windows
wza$padj <- p.adjust(wza$Z_pVal, method = "BH")           # BH over windows, not SNP rows
wza$plot_y <- -log10(pmax(wza$padj, min(wza$padj[wza$padj > 0])))   # finite y for p = 0

wza_new <- merge(wza[, c("window", "SNPs", "hits", "Z", "top_candidate_p",
                         "Z_pVal", "padj", "plot_y")],
                 new, by = "window", all = TRUE)
wza_new$CHR <- factor(wza_new$CHR, levels=c("X", "2", "3", "4", "5", "6", "7", "8"))
print(length(new)); print(length(wza)); print(length(wza_new))

library(ggplot2)
library(dplyr)
library(patchwork)
library(ggrastr)

#set theme
theme_set(theme_classic(base_size = 18) + 
            theme(panel.background = element_rect(fill="transparent"), 
                  axis.title.y = element_text(vjust = 3),
                  axis.title.x = element_text(vjust = -1), 
                  element_text(size = 22), 
                  panel.grid.major = element_blank(), panel.grid.minor = element_blank(), 
                  #panel.border = element_rect(fill = "transparent"), 
                  legend.background = element_blank(),
                  plot.subtitle = element_text(hjust = 0.5)) +
            theme(strip.text.x = element_text(size = 20, color = "black"), 
                  strip.background = element_blank(), 
                  panel.spacing = unit(1, "mm")) +
            theme(legend.position = "bottom") ) 

axis_set <- wza_new %>%
  group_by(CHR) %>%
  summarize(center = mean(POS.cum))
axis_set <- na.omit(axis_set)
print(axis_set)

HIGHLIGHT <- c("7_window_180")

tmp <- subset(wza_new, window %in% HIGHLIGHT)

library(scales)

p <- ggplot(subset(wza_new, CHR == 7), aes(POS, BF.dB., color=CHR, size=BF.dB.)) +
  geom_hline(yintercept = 10, color = "grey40", linetype = "dashed") +
  geom_point_rast(alpha=0.75, dpi = 300) +
  geom_point(data = subset(wza_new, window %in% HIGHLIGHT),
             aes(POS, BF.dB., size = BF.dB.), colour = "red", inherit.aes = FALSE) +
  scale_x_continuous(
    labels = label_number(scale = 1e-6),
    name = "Position on Chr 7 (Mb)"
  )  +
  #scale_x_continuous(label = c("X", "2", "3", "4", "5", "6", "7", "8"), breaks = axis_set$center) + 
  #scale_y_continuous(expand = c(0, 0), limits = c(0, 18)) +
  scale_size_continuous(range = c(0.5, 3)) +
  scale_color_manual(values = c("#276FBF", "#183059", "#276FBF", "#183059", "#276FBF", "#183059", "#276FBF", "#183059")) +
  labs(y = "BF (in dB)") +
  theme(legend.position="none") + 
  coord_cartesian(xlim = c(4e6,5e6)) + 
  ggtitle(paste("BayPass GEA for PC1"))
p
ggsave("results/ms_fig4_b.pdf", p, device=cairo_pdf, height = 6, width = 14)
