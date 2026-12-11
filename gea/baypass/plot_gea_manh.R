#source the baypass R functions (check PATH)
source("baypass_utils.R")
print("HELLO")
#upload the estimated Omega matrix
omega=as.matrix(read.table("results/ecorama_36pops_core_mat_omega.out"))
pop.names=unlist(read.delim("pop_names_order", header=F))
dimnames(omega)=list(pop.names,pop.names)

library(argparse)

parser <- ArgumentParser()
parser$add_argument('-b','--covariate', metavar='', help='which bioclim variable do you want to display a manhattan plot for')
parser$add_argument('-f', '--file', metavar='', help='the csv file made by make_csv.R, which includes added info')
parser$add_argument('-w', '--wzafile', metavar='', help='the output of wza')
parser$add_argument('-o', '--output', metavar='', help='name of plot output')
args <- parser$parse_args()

#read in the new cvs file
new <- read.csv(args$file)
wza <- read.csv(args$wzafile)

wza$window <- wza$index
wza <- subset(wza, !is.na(Z_pVal))                       # keep p = 0 windows
wza$padj <- p.adjust(wza$Z_pVal, method = "BH")           # BH over windows, not SNP rows
wza$plot_y <- -log10(pmax(wza$padj, min(wza$padj[wza$padj > 0])))   # finite y for p = 0

wza_new <- merge(wza[, c("window", "SNPs", "hits", "Z", "top_candidate_p",
                         "Z_pVal", "padj", "plot_y")],
                 new, by = "window", all = TRUE)
wza_new$CHR <- factor(wza_new$CHR, levels=c("X", "2", "3", "4", "5", "6", "7", "8"))
print(length(new)); print(length(wza)); print(length(wza_new))

#check behavior of the p-values associated to the XtXst estimator
pdf(paste("results/ecorama_36pops_covis_bio", args$covariate, "_BF_hist.pdf",sep=""), height=6, width=8)
hist(new$BF.dB.,freq=F,breaks=50,main=paste("BF for a GEA with bioclim", args$covariate))
abline(h=10)
dev.off()

#check behavior of the p-values associated to the wza estimator
pdf(paste("results/ecorama_36pops_covis_bio", args$covariate, "_wza_hist.pdf",sep=""), height=6, width=8)
hist(wza$Z_pVal,freq=F,breaks=50,main=paste("p-vals for a WZA with bioclim", args$covariate))
abline(h=0.05)
dev.off()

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

pdf(paste(args$output), height=6, width=14)
ggplot(wza_new, aes(POS.cum, BF.dB., color=CHR, size=BF.dB.)) +
	geom_hline(yintercept = 30, color = "grey40", linetype = "dashed") +
	geom_point_rast(alpha=0.75, dpi = 300) +
	scale_x_continuous(label = c("X", "2", "3", "4", "5", "6", "7", "8"), breaks = axis_set$center) + 
	#scale_y_continuous(expand = c(0, 0), limits = c(0, 18)) +
	scale_size_continuous(range = c(0.5, 3)) +
	scale_color_manual(values = c("#276FBF", "#183059", "#276FBF", "#183059", "#276FBF", "#183059", "#276FBF", "#183059")) +
	labs(x = "Chromosome",y = "BF (in dB)") +
	theme(legend.position="none") + 
	ggtitle(paste("GEA for bioclim", args$covariate))
dev.off()

pdf(paste("results/ecorama_36pops_covis_bio", args$covariate, "_manhattan_wza.pdf",sep=""), height=6, width=14)
ggplot(subset(wza_new, !is.na(padj)), aes(POS.cum, plot_y, color=CHR, size=plot_y)) +
	geom_hline(yintercept = -log10(0.05), color = "grey40", linetype = "dashed") +
	geom_point_rast(alpha=0.75, dpi = 300) +
	scale_x_continuous(label = c("X", "2", "3", "4", "5", "6", "7", "8"), breaks = axis_set$center) + 
	#scale_y_continuous(expand = c(0, 0), limits = c(0, 18)) +
	scale_size_continuous(range = c(0.5, 3)) +
	scale_color_manual(values = c("#276FBF", "#183059", "#276FBF", "#183059", "#276FBF", "#183059", "#276FBF", "#183059")) +
	labs(x = "Chromosome",y = "-log(WZA p-values)") +
	theme(legend.position="none") + 
	ggtitle(paste("WZA for bioclim", args$covariate))
dev.off()

write.csv(subset(wza_new, padj < 0.05), file=paste("results/bio", args$covariate, "_signifSNPs_wza.csv",sep=""))
