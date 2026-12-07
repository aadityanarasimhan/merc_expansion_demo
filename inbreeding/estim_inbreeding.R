library(hierfstat)
library(data.table)

dt <- fread("eco360_noX_filtered_dosage.tsv", header = TRUE, sep = "\t",
                  stringsAsFactors = FALSE)

ids <- colnames(dt)[-(1:4)]                 # sample names from header
mat <- as.matrix(dt[, -(1:4)])              # SNPs x individuals, numeric
storage.mode(mat) <- "numeric"
dos <- t(mat)                               # individuals x SNPs
rownames(dos) <- ids

res <- fs.dosage(dos, pop=sub("_.*$", "", ids))
Fi  <- res$Fs[2,] # pop specific F_as, relative to all the pops

saveRDS(res, file="fas_out.rds")
write.csv(Fi, file="fas.csv")

library(gaston)

get.funiw<-function(dos){
  
  if(!class(dos)[[1]]=="bed.matrix") stop("Argument must be of class bed.matrix. Exiting")
  p<-dos@p
  het<-2*p*(1-p)
  res<-apply(gaston:::as.matrix(dos),1,function(x) {
    nas<-which(is.na(x)); 
    xs<-x[-nas];
    ps<-p[-nas];
    hets<-het[-nas];
    sum(xs^2-(1+2*ps)*xs+2*ps^2)/sum(hets)
  }
  )
  return(Funi=unlist(res))
}

# read bed matrix
bed <- read.bed.matrix("filtered")
funiw <- get.funiw(bed)

write.csv(funiw, file="funiw.csv")

# --- Heatmap of the kinship matrix ---

library(pheatmap)

d <- as.dist(max(res$FsM, na.rm = TRUE) - res$FsM)
hc <- hclust(d, method = "average")

pdf("kinship.pdf", height=20, width=28)
pheatmap(res$FsM,
         color          = hcl.colors(50, "YlOrRd", rev = TRUE),
         cluster_rows   = hc,
         cluster_cols   = hc,
         treeheight_row = 50,
         treeheight_col = 50,
         #labels_row     = ids,
         #labels_col     = ids,
         main           = "Pairwise kinship (Weir & Goudet beta)")
dev.off()

# --- for ecorama only subsample ---

keep_pops <- c("UK","NL","IL","CH","CZ","FR","DE")
pat  <- paste0("^(", paste(keep_pops, collapse="|"), ")")
keep <- grepl(pat, ids)

ids <- ids[keep]
mat <- as.matrix(dt[, -(1:4)])[, keep, drop = FALSE]   
storage.mode(mat) <- "numeric"
dos <- t(mat)                                           
rownames(dos) <- ids

res <- fs.dosage(dos, pop=sub("_.*$", "", ids))
Fi  <- res$Fs[2,] # pop specific F_as, relative to all the pops
write.csv(Fi, file="fas_21pops.csv")
