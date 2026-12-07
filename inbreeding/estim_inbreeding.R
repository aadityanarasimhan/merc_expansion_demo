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
