source("FinestructureLibrary.R") # read in the R functions, which also calls the needed packages
source("FinestructureDendrogram.R")
library(dichromat)
options(bitmapType = 'cairo')

#select 6 contrasting colours
cols <- c(
  "#D05F77",  # 3  mid rose
  "#C8743D",  # 6  burnt orange
  "#2F8C6B",  # 12 pine
  "#3D6BB1",  # 16 royal blue
  "#7C3DB1",  # 20 purple
  "#333333"   # 23 grey final
  
)

### input files
chunkfile<-"ecorama360_fs_WAG_linked.chunkcounts.out" ## chromopainter chunkcounts file
mcmcfile<-"ecorama360_fs_WAG_linked_mcmc.xml" ## finestructure mcmc file
treefile<-"ecorama360_fs_WAG_linked_tree.xml" ## finestructure tree file

###### READ IN THE CHUNKCOUNT FILE
dataraw<-as.matrix(read.table(chunkfile,row.names=1,header=T,skip=1)) # read in the pairwise coincidence 

###### READ IN THE TREE FILES

treexml<-xmlTreeParse(treefile) ## read the tree as xml format
ttree<-extractTree(treexml) ## extract the tree into ape's phylo format
## If you dont want to plot internal node labels (i.e. MCMC posterior assignment probabilities)
## now is a good time to remove them via:
#     ttree$node.label<-NULL
## Will will instead remove "perfect" node labels
ttree$node.label[ttree$node.label=="1"] <-""
## And reduce the amount of significant digits printed:
ttree$node.label[ttree$node.label!=""] <-format(as.numeric(ttree$node.label[ttree$node.label!=""]),digits=2)

tdend<-myapetodend(ttree,factor=1) # convert to dendrogram format

library(dendextend)
library(ggplot2)
library(cowplot)
library(reshape2)

hc <- as.hclust(tdend)
dendro <- as.dendrogram(hc)
dend_col <- color_branches(dendro, k=5)
#dend_col <- set(dend_col, "labels", NULL)

k <- 5
clust_cols <- cols[c(1,2,3,4,5,6)]   # one colour per cluster ID 1..5
names(clust_cols) <- as.character(1:k)
# cutree cluster assignment (in dendrogram leaf order)
leaf_order   <- labels(dendro)                 # left-to-right leaves
clusters     <- cutree(dendro, k = k)          # named by sample, original order
clusters_ord <- clusters[leaf_order]           # reorder to match leaves
# colour branches explicitly by cluster ID, not by k
dend_col <- branches_attr_by_clusters(
  dendro,
  clusters = clusters_ord,                      # MUST be in leaf order
  values   = clust_cols[as.character(sort(unique(clusters_ord)))]
)
dendro_plot <- as.ggdend(dend_col) %>% ggplot(aes(size = 0.5)) + theme_void() +
  theme(
    axis.text.y = element_blank(), axis.ticks.y = element_blank(),
    axis.title.y = element_blank(), axis.title = element_blank(),
    axis.ticks.x = element_blank(), axis.title.x = element_blank(),
    axis.text.x = element_blank()
  ) + coord_cartesian(expand = FALSE)
dendro_plot

pdf(dendro_plot,file= "fig1_fs5_tree.pdf", height=6, width=14)
dendro_plot
dev.off()

#
library(paran)
library(GPArotation)
library(psych)
library(patchwork)
library(Polychrome)
library(RColorBrewer)
library(stringr)
## PCA Principal Components Analysis
pcares<-mypca(dataraw)
# For figuring out how many PCs are important; see Lawson & Falush 2012
(pcares$values/(sum(pcares$values)) )[1:10]
# You need packages GPArotation and paran
#tmap<-optimalMap(dataraw)
#thorn<-optimalHorn(dataraw)
#c(tmap,thorn) # 11 and 5. Horn typically underestimates, Map is usually better
pcanames<-rownames(dataraw)
pcapops<-str_split_fixed(pcanames, pattern="_", n=2)[,1]

pca_df <- as.data.frame(pcares$vectors)
pca_colnames<- c()
for (x in 1:360) { 
  pca_colnames <- c(pca_colnames,paste0("PC",x))
}

names(pca_df) <- pca_colnames
pca_df$Sample.Name <- pcanames

samples <- read.csv("metadata360_fs.csv")[,-c(1)]
colnames(samples)[1] = "Sample.Name"
pca_dataset <- merge(pca_df,samples,by="Sample.Name", keepall=TRUE)

library(ggplot2)
library(pals)
library(ggpubr)

pca_dataset$country <- as.factor(pca_dataset$country)
pca_dataset$sex <- as.factor(pca_dataset$sex)
pca_dataset$area <- as.factor(pca_dataset$area)

var_frac <- pcares$values/sum(pcares$values)

print(var_frac[1:20]*100)

### as per finestructure lvl 5 labelling (results in five populations)

fs_map <- c(
  "1" = "IT_adriatic",
  "2" = "cz_at",
  "3" = "leading_edge",
  "4" = "central",
  "5" = "rear_edge"
)
pca_dataset <- pca_dataset %>% mutate(fs_lv5=fs_map[fs_lv5])

eur_pc12 <- ggplot(pca_dataset, aes(PC1, PC2,colour=as.factor(fs_lv5))) + 
  geom_point(size=3) + theme_classic(base_size = 14)+
  theme(panel.border = element_rect(colour = "black", fill=NA, linewidth = 1))+
  labs (x = paste("PC1", " ", "(", signif(var_frac[1]*100, 3),"%", ")",  sep = ""), 
        y = paste("PC2", " ", "(", signif(var_frac[2]*100, 3), "%",")",  sep = ""),
        colour = "fs_lv5", shape = "Putative position in range") + 
  #theme(legend.position = "none") +
  scale_color_manual(values = c('IT_adriatic'='#D05F77', 'cz_at'='#C8743D', 'leading_edge'='#2F8C6B',
                                'central'='#3D6BB1', 'rear_edge'='#7C3DB1', "between" = "grey80"))

# PC1 vc PC3
eur_pc13 <- ggplot(pca_dataset, aes(PC1, PC3, colour=as.factor(fs_lv5))) + 
  geom_point(size=3) + theme_classic(base_size = 14)+
  theme(panel.border = element_rect(colour = "black", fill=NA, linewidth = 1))+
  labs (x = paste("PC1", " ", "(", signif(var_frac[1]*100, 3),"%", ")",  sep = ""), 
        y = paste("PC3", " ", "(", signif(var_frac[3]*100, 3), "%",")",  sep = ""),
        colour = "fs_lv5", shape = "Putative position in range") + 
  #theme(legend.position = "none") +
  scale_color_manual(values = c('IT_adriatic'='#D05F77', 'cz_at'='#C8743D', 'leading_edge'='#2F8C6B',
                                'central'='#3D6BB1', 'rear_edge'='#7C3DB1', "between" = "grey80")) 

#PC2 vs PC3
eur_pc23 <- ggplot(pca_dataset, aes(PC2, PC3, colour=as.factor(fs_lv5))) + 
  geom_point(size=3) + theme_classic(base_size = 14)+
  theme(panel.border = element_rect(colour = "black", fill=NA, linewidth = 1))+
  labs (x = paste("PC2", " ", "(", signif(var_frac[2]*100, 3),"%", ")",  sep = ""), 
        y = paste("PC3", " ", "(", signif(var_frac[3]*100, 3), "%",")",  sep = ""),
        colour = "fs_lv5", shape = "Putative position in range") + 
  #theme(legend.position = "none") +
  scale_color_manual(values = c('IT_adriatic'='#D05F77', 'cz_at'='#C8743D', 'leading_edge'='#2F8C6B',
                                'central'='#3D6BB1', 'rear_edge'='#7C3DB1', "between" = "grey80")) 

eur_all <- eur_pc12 + eur_pc13 + eur_pc23 + guide_area() + 
  plot_layout(guides = "collect") & guides(shape=guide_legend(order = 1, ncol = 2 ), colour = guide_legend(order = 2))

ggsave(eur_all, filename = "fig1_fs5_tree_pca_all.pdf", height = 14, width = 22, unit = "in")

pdf(eur_pc12, file="fig1_fs5_pca12.pdf", height=6, width=8) 
eur_pc12
dev.off()

