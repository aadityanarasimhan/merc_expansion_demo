#source the baypass R functions (check PATH)
source("baypass_utils.R")
print("HELLO")
#upload the estimated Omega matrix
omega=as.matrix(read.table("results/ecorama_36pops_core_mat_omega.out"))
pop.names=unlist(read.delim("pop_names_order", header=F))
dimnames(omega)=list(pop.names,pop.names)

# Visualization of the matrix
# Using SVD decomposition
pdf("results/ecorama_36pops_core_omega_svd.pdf", height=14, width=14)
plot.omega(omega=omega,pop.names=pop.names)
dev.off()
# as a correlation plot
#pdf("ecorama_26pops_covis_omega_corr.pdf", height=14, width=14)
require(corrplot)
cor.mat=cov2cor(omega)
#corrplot(cor.mat,method="color",mar=c(2,1,2,2)+0.1,
#main=expression("Correlation map based on"~hat(Omega)))
#dev.off()
# as a heatmap and hierarchical clustering tree (using the average agglomeration method)
hclust.ave <- function(x) hclust(x, method="average")
pdf("results/ecorama_36pops_core_omega_heatmap.pdf", height=14, width=14)
heatmap(1-cor.mat,hclustfun = hclust.ave,
main=expression("Heatmap of "~hat(Omega)~"("*d[ij]*"=1-"*rho[ij]*")"))
dev.off()

library(argparse)

parser <- ArgumentParser()
parser$add_argument('-b','--covariate', metavar='', help='which bioclim variable do you want to display a manhattan plot for')
parser$add_argument('-f', '--file', metavar='', help='the betai_reg file containing BF and regression coefs')
parser$add_argument('-g','--genotypefile', metavar='', help='genotype file used in baypass')
args <- parser$parse_args()
print(args$covariate)

#calculate global minor allele frequency: pool allele counts across pops, then fold
geno_file <- read.delim(args$genotypefile, h = F, sep = " ")
a1   <- rowSums(geno_file[, seq(1, ncol(geno_file), 2)])     # allele 1 count, all pops
a2   <- rowSums(geno_file[, seq(2, ncol(geno_file), 2)])     # allele 2 count, all pops
mafs <- pmin(a1, a2) / (a1 + a2)                             # global MAF

#Estimates of the XtX differentiation measures (using the calibrated XtXst estimator)
ecorama360_36pops_covis.snp.res=read.table(args$file,h=T)
#range(ecorama360_26pops_covis.snp.res$BF.dB.)
ecorama360_36pops_covis.snp.res=subset(ecorama360_36pops_covis.snp.res, COVARIABLE==args$covariate)
ecorama360_marker.positions=read.table("results/marker_bp_positions.txt",h=F)
colnames(ecorama360_marker.positions)=c("CHROM", "POS")
#ecorama360_marker.positions$POS.Mb=as.numeric(ecorama360_marker.positions$POS)/1e6 #get position in Mb
#short chromosome name
ecorama360_marker.positions$CHROM.s=substring(ecorama360_marker.positions$CHROM, nchar(ecorama360_marker.positions$CHROM) - 3, nchar(ecorama360_marker.positions$CHROM) - 2) 
new=cbind(ecorama360_36pops_covis.snp.res, ecorama360_marker.positions) 
new$av.maf <- mafs #add the mafs

#CHROMOSOME NAMES
#ENA|OW569312|OW569312.1 ----- LG3
#ENA|OW569313|OW569313.1 ----- LG2
#ENA|OW569314|OW569314.1 ----- LG5
#ENA|OW569315|OW569315.1 ----- LG7
#ENA|OW569316|OW569316.1 ----- LG6
#ENA|OW569317|OW569317.1 ----- LG4
#ENA|OW569318|OW569318.1 ----- LG8
#ENA|OW569319|OW569319.1 ----- LG1-X

chrom_real <- data.frame(CHROM.s = c("70", "71", "72", "73", "74", "75", "76", "77"),
						 CHR = c("X", "2", "3", "4", "5", "6", "7", "8"))

library(dplyr)

new <- new %>%
	inner_join(chrom_real, by="CHROM.s")
new$CHR <- factor(new$CHR, levels=c("X", "2", "3", "4", "5", "6", "7", "8"))
new_cum <- new %>%
	group_by(CHR) %>%
	summarise(max_bp=max(POS)) %>%
	mutate(bp_add=lag(cumsum(max_bp), default = 0)) %>%
	select(CHR, bp_add)
new <- new %>%
	inner_join(new_cum, by="CHR") %>%
	mutate(POS.cum=POS+bp_add)
new$BF.dB.<-as.numeric(new$BF.dB.)
#now, the positions are cumulative and not just within the same chromosome
new <- new %>%
	group_by(CHR) %>%
	mutate(window=paste(CHR,"_window_", as.character(floor(POS/2.5e4)), sep=""))
write.csv(new, paste("results/ecorama_36pops_covis_bio", args$covariate, "_BF_gea.csv",sep=""))
