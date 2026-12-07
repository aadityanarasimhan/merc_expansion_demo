library(ggplot2)
library(dplyr)
library(stringr)

setwd("~/Desktop/pd_data_analysis/popgen_ecorama/ld_decay")

# import the data
paths=list.files(path="output", pattern=".binned",full.names=TRUE)

print(paths)

process_to_table <- function(vcor_path) {
  ld <- read.table(vcor_path, header=F, sep="")

  colnames(ld) <- c("dist", "mean_R2", "count")

  return(ld)
}

ld_decay_datasets <- lapply(paths, function(x) { process_to_table(x) } )

print(ld_decay_datasets)

LD_decay <- ggplot() +
  geom_line(data=ld_decay_datasets[[1]], aes(x=dist, y=mean_R2, colour="adriatic"), linewidth=0.6, alpha=0.8)+
  geom_line(data=ld_decay_datasets[[2]], aes(x=dist, y=mean_R2, colour="central E"),linewidth=0.6, alpha=0.8)+
  geom_line(data=ld_decay_datasets[[3]], aes(x=dist, y=mean_R2, colour="leading edge"), linewidth=0.6, alpha=0.8)+
  geom_line(data=ld_decay_datasets[[4]], aes(x=dist, y=mean_R2, colour="central W"), linewidth=0.6, alpha=0.8)+
  geom_line(data=ld_decay_datasets[[5]], aes(x=dist, y=mean_R2, colour="rear edge"), linewidth=0.6, alpha=0.8)+
  geom_line(data=ld_decay_datasets[[6]], aes(x=dist, y=mean_R2, colour="all"), linewidth=0.6, alpha=0.8)+
  labs(x="Distance (Kb)", y=expression(LD~(r^{2})))+
  scale_colour_manual(name = 'cluster', 
                      values =  c('adriatic'='#D05F77', 'central E'='#C8743D', 'leading edge'='#2F8C6B',
                                  'central W'='#3D6BB1', 'rear edge'='#7C3DB1', "all"="black"))+
  scale_x_continuous(breaks=c(0,1e3,2e3,3e3,4e3,5e3,10e3,15e3,20e3,30e3,50e3), labels=c("0","1","2","3","4","5","10","15","20","30","50"))+
  theme_bw(base_size=16)

pdf(file="ecorama360_decay.pdf", width = 10, height = 6)
LD_decay
dev.off()
