library(ggplot2)
library(dplyr)
library(stringr)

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
  geom_line(data=ld_decay_datasets[[1]], aes(x=dist, y=mean_R2, colour="IT_adriatic"), linewidth=0.6, alpha=0.8)+
  geom_line(data=ld_decay_datasets[[2]], aes(x=dist, y=mean_R2, colour="cz_at"),linewidth=0.6, alpha=0.8)+
  geom_line(data=ld_decay_datasets[[3]], aes(x=dist, y=mean_R2, colour="leading_edge"), linewidth=0.6, alpha=0.8)+
  geom_line(data=ld_decay_datasets[[4]], aes(x=dist, y=mean_R2, colour="central"), linewidth=0.6, alpha=0.8)+
  geom_line(data=ld_decay_datasets[[5]], aes(x=dist, y=mean_R2, colour="rear_edge"), linewidth=0.6, alpha=0.8)+
  geom_line(data=ld_decay_datasets[[6]], aes(x=dist, y=mean_R2, colour="all"), linewidth=0.6, alpha=0.8)+
  labs(x="Distance (Kb)", y=expression(LD~(r^{2})))+
  scale_colour_manual(name = 'Population', 
                      values = c('IT_adriatic'='#984ea3', 'cz_at'='#377EB8', 'leading_edge'='#E41A1C',
                                'central'='#EA9999', 'rear_edge'='#E5B110', 'all'='black'))+
  scale_x_continuous(breaks=c(0,1e3,2e3,3e3,4e3,5e3,10e3,15e3,20e3,30e3,50e3), labels=c("0","1","2","3","4","5","10","15","20","30","50"))+
  theme_bw(base_size=16)

pdf(file="ecorama360_decay.pdf", width = 14, height = 10)
LD_decay
dev.off()
