library(argparse)
library(rangeExpansion)
library(sp)
library(viridis)
library(data.table)
library(cowplot)
library(parallel)
library(SNPRelate)
library(geosphere)
library(ggplot2)
library(vcfR)

# new functions and old ones 
# Kempainnen et al 2024 MBE
source("Functions.R")

parser <- ArgumentParser()
parser$add_argument('-b','--bed', metavar='', help='bed file of snps')
parser$add_argument('-c', '--coords', metavar='', help='coordinates and other metadata')
args <- parser$parse_args()

snp.file <- args$bed
coord.file <- args$coords
ploidy <- 2

snp.file <- "eco360_filt_LDp.bed"
coord.file <- "metadata2"

# ======= main analysis =========================
# run the directionality analysis
dat <- load.data(snp.file, coord.file, ploidy=ploidy)
#pop <- rangeExpansion::make.pop(dat, ploidy)
#saveRDS(pop, "pop_object.rds")
pop <- readRDS("pop_object.rds")

## now estimate psi with new function using mclapply and 
## calculate significance values using the binomial test

#t1 <- Sys.time()
#psi <- get.all.psi.mc.bin(pop,n=2,cores=4)
#t2 <- Sys.time()
#time_mod <- difftime(t2,t1)
#print(time_mod)

## this is the original implementation
#t1 <- Sys.time()
#psi_org <- get.all.psi(pop,n=2)
#t2 <- Sys.time()
#time_org <- difftime(t2,t1)
#print(time_org)

#saveRDS(psi, "psi.rds")
#saveRDS(psi_org, "psi_org.rds")
psi <- readRDS("psi.rds")
psi_org <- readRDS("psi_org.rds")

cat('done with psi \n')

pis <- pop$coords$hets
ij <- as.matrix(expand.grid(1:length(pis),1:length(pis)))
delta_pi <- matrix(NA, ncol = length(pis),nrow = length(pis))
delta_pi[as.matrix(ij)] <- apply(ij,1,function(x){
  pis[x[1]]-pis[x[2]]
})

pdf("diagnostics.pdf")
plot(delta_pi,psi$psi, main="new psi") # negatively correlated as should be expected
plot(delta_pi,psi_org, main="old psi") # positively correlated using original psi functions
dev.off()

## TDOA analyses 

region <- list(NULL)
#results <- run.regions(region=region, pop=pop, psi=psi$psi, exclude.ocean=FALSE)
#results_org <- run.regions(region=region, pop=pop, psi=psi_org, exclude.ocean=FALSE)
#saveRDS(results, file="dir_model.rds")
#saveRDS(results_org, file="dir_model_org.rds")
results <- readRDS("dir_model.rds")
results_org <- readRDS("dir_model_org.rds")

#write.table(psi$psi, file="psi_table.txt", sep="\t")
psi.results <- summary.origin.result.list(results)
#write.table(psi.results, file="result_summary.txt", sep="\t")

#psi <- read.table("psi_table.txt")
#psi.results <- read.table("result_summary.txt")

#plot psi values against lat/lon
t <- read.table(coord.file, header=TRUE, sep="\t")
library(stringr)
pop_names <- unique(str_split_fixed(t$id,pattern="_",n=2)[,1])
t$pop <- str_split_fixed(t$id,pattern="_",n=2)[,1]

# sum of psi_ij, gives the general tendency of the pop to be a donor or recipient
sum_psi_ij <- rowSums(psi$psi)

library(dplyr)

d <- t %>% 
  group_by(pop) %>% 
  summarise(
    latitude=mean(latitude),
    longitude=mean(longitude)
  )
d$sum_psi_ij <- sum_psi_ij

#dataset with psi_sums lat long hets
d<-merge(d, pop$coords, by=c("latitude","longitude")) 

library(ggplot2)
library(patchwork)

theme_set(theme_bw(base_size = 22) + 
            theme(panel.background = element_rect(fill="transparent"), 
                  axis.title.y = element_text(vjust = 3),
                  axis.title.x = element_text(vjust = -1), 
                  element_text(size = 22), 
                  panel.grid.major = element_blank(), panel.grid.minor = element_blank(), 
                  panel.border = element_rect(fill = "transparent"), 
                  legend.background = element_blank(),
                  plot.subtitle = element_text(hjust = 0.5)) +
            theme(strip.text.x = element_text(size = 20, color = "black"), 
                  strip.background = element_blank(), 
                  panel.spacing = unit(1, "mm")) +
            theme(legend.position = "right") ) 

#plot maps
pdf("dirmaps.pdf", height=10, width=24)
plot.origin.result.list(results, add.map=TRUE, 
                        add.sample.het=T, add.likely.origin=T)
dev.off()

pdf("psi_plot.pdf", height=10, width=24)
ggplot(d, aes(x=latitude,y=sum_psi_ij,fill=hets)) +
  geom_point(shape=21, size=7) +
  scale_fill_viridis_c(option="magma", name=expression(pi)) +
  ylab(expression(sum(psi[ij]))) + xlab("latitude") +
  geom_hline(yintercept=0, linetype="dashed") + 
ggplot(d, aes(x=longitude,y=sum_psi_ij,fill=hets)) +
  geom_point(shape=21, size=7) +
  scale_fill_viridis_c(option="magma", name=expression(pi)) +
  ylab(expression(sum(psi[ij]))) + xlab("longitude") +
  geom_hline(yintercept=0, linetype="dashed") +
plot_layout(axes="collect",guides="collect")
dev.off()

pdf("psi_plot.pdf", height=6, width=9)
ggplot(d, aes(x=latitude,y=sum_psi_ij,fill=hets)) +
  geom_point(shape=21, size=7) +
  scale_fill_viridis_c(option="magma", name=expression(pi)) +
  ylab(expression(sum(psi[ij]))) + xlab("latitude") +
  geom_hline(yintercept=0, linetype="dashed") 
dev.off()

pdf("het_plot.pdf", height = 10, width=24)
ggplot(d, aes(x=latitude,y=hets)) +
  geom_point(shape=21, size=7) + geom_smooth(method="loess") +
  ylab(expression(pi)) + xlab("latitude") +
ggplot(d, aes(x=longitude,y=hets)) +
  geom_point(shape=21, size=7) + geom_smooth(method="loess") +
  ylab(expression(pi)) + xlab("longitude") +
plot_layout(axes="collect",guides="collect")
dev.off()

cat('time for diagnostics \n')

#
# ===== diagnostics and stuff ====================

inv_psi <- psi$psi
inv_psi_pvals <- psi$pvals

# Calculating the % of significant comparisons
sum(inv_psi_pvals <= 0.05, na.rm=TRUE)/2
sum(inv_psi_pvals > 0, na.rm=TRUE)/2
(sum(inv_psi_pvals <= 0.05, na.rm=TRUE)/2) / (sum(inv_psi_pvals > 0, na.rm=TRUE)/2) 
# 93% are significant

# calculating fst values for this dataset 
library(adegenet)
library(StAMPP)

# read and convert to genlight format
vcf <- read.vcfR("eco360_filt.vcf.gz")
#vcf@gt <- vcf@gt[, colnames(vcf@gt) != "huetii_annua"]
gl  <- vcfR2genlight(vcf)

# need to add population info 
coords <- read.table(coord.file, header=T)
coords$pop <- stringr::str_split_fixed(coords$id, pattern="_", n=2)[,1]

ploidy(gl) <- 2
pop(gl) <- coords$pop

# StAMPP Fst
#fst_results <- stamppFst(gl, nboots = 100, percent = 95, nclusters = 4) 

# Save the results as an Rdata object
#saveRDS(fst_results, "stampp_fst_results.rds")

# Making a matrix of Fst values
stampp_fst <- readRDS("stampp_fst_results.rds")
stampp_fst_matrix <- as.matrix(stampp_fst[["Fsts"]])
stampp_fst_matrix[upper.tri(stampp_fst_matrix)] <- stampp_fst_matrix[lower.tri(stampp_fst_matrix)]

# geographic distance lat and lon
k <- geodist::geodist(unique(coords[,c(3,2)]), measure="geodesic")/1000
colnames(k) <- unique(coords$pop)
rownames(k) <- unique(coords$pop)

### Calculating the most likely expansion origin using the non-TDoA method ###
# Needed for checking where the standardised psi value fall in 
# Kemppainen et al.'s (2024) simulations
# i.e. in the false positive range or not
non_tdoa <- do.call(rbind, lapply(1:ncol(k), function(c){
  out <- cor.test(k[c,], inv_psi[c,])  # Perform correlation test
  r_squared <- out$estimate^2  # Square the correlation coefficient
  c(out$estimate, r_squared, out$p.value)  # Return r, r², and p-value
}))

# Convert to a matrix with proper column names
colnames(non_tdoa) <- c("r", "r_squared", "p_value")
rownames(non_tdoa) <- rownames(stampp_fst_matrix)

# Also make into a dataframe
non_tdoa_df <- as.data.frame(non_tdoa)

### Rescaling the mean absolute value of ψ by the mean pairwise FST 
# ε = |ψ| / mean(Fst)
mean_abs_psi <- mean(abs(inv_psi), na.rm = TRUE) 
mean_abs_psi # = 0.3671555
mean_fst <- mean(stampp_fst_matrix, na.rm = TRUE)
mean_fst # = 0.08901806

mean_abs_psi / mean_fst # = 4.124505

## loading pixy fst
fst_pixy <- read.csv("fst_df.csv")
fst_pixy$pair <- paste(fst_pixy$pop1, fst_pixy$pop2,sep="_")
colnames(fst_pixy)[3] <- "fst_pixy"

mean_abs_psi / mean(fst_pixy$fst_pixy) # = 2.283415
# for a high T-nonTDoA such as here (0.95)
# this is probably still above the threshold
# for detecting range expansion

library(lme4)
library(rlang)

fst_matrix_to_df <- function(mat) {
  idx <- which(upper.tri(mat), arr.ind = TRUE)
  df <- data.frame(
    pop1 = rownames(mat)[idx[, "row"]],
    pop2 = colnames(mat)[idx[, "col"]],
    fst  = mat[idx],
    stringsAsFactors = FALSE
  )
  df$pair <- paste(df$pop1, df$pop2, sep = "_")
  df[, c("pop1", "pop2", "pair", "fst")]
}
fst <- fst_matrix_to_df(stampp_fst_matrix)
dist <- fst_matrix_to_df(k)
colnames(dist)[4] <- "dist"
rownames(inv_psi) <- colnames(inv_psi) <- unique(coords$pop)
psi_df <- fst_matrix_to_df(inv_psi)
colnames(psi_df)[4] <- "psi"

d_psi_fst <- merge(fst, dist[,c("pair", "dist")], by = "pair")
d_psi_fst <- merge(d_psi_fst, psi_df[,c("pair", "psi")], by = "pair")
#rename some stuff
fst_pixy <- fst_pixy %>% 
  mutate(pair = recode(pair, "P12_P1" = "P1_P12", 
                       "P14_P1" = "P1_P14", 
                       "P15_P1" = "P1_P15",
                       "P16_P1" = "P1_P16", 
                       "P17_P1" = "P1_P17",
                       "P19_P1" = "P1_P19"))

d_psi_fst <- merge(d_psi_fst, fst_pixy[,c("pair", "fst_pixy")], by = "pair")

summary(lmer(fst ~ dist + (1|pop1) + (1|pop2), 
             data = d_psi_fst))
summary(lmer(fst_pixy ~ dist + (1|pop1) + (1|pop2), 
             data = d_psi_fst))
summary(lmer(abs(psi) ~ dist + (1|pop1) + (1|pop2), 
             data = d_psi_fst))
summary(lmer(abs(psi)/fst ~ dist + (1|pop1) + (1|pop2), 
             data = d_psi_fst))
summary(lmer(abs(psi)/fst_pixy ~ dist + (1|pop1) + (1|pop2), 
             data = d_psi_fst))

ggplot(d_psi_fst, aes(dist, abs(psi))) + 
  geom_point()
ggplot(d_psi_fst, aes(dist, abs(psi)/fst)) + 
  geom_point()
ggplot(d_psi_fst, aes(dist, abs(psi)/fst_pixy)) + 
  geom_point()

ggplot(d_psi_fst, aes(fst, fst_pixy)) + 
  geom_point()

summary(lmer(fst ~ fst_pixy + (1|pop1) + (1|pop2), 
             data = d_psi_fst))

#
# ===== proper plotting script ====================
library(sf)
library(ggplot2)
library(rnaturalearth)
library(scales)

origin_res <- results$tbl[[1]]

# ---- reconstruct the grid coordinates from bbox + dimensions ----
bbox <- origin_res$bbox          # rows = (lon, lat); cols = (min, max)
xlen <- origin_res$xlen
ylen <- origin_res$ylen

# bbox layout: [1, ] = longitude range, [2, ] = latitude range
lon_seq <- seq(bbox[1, 1], bbox[1, 2], length.out = xlen)
lat_seq <- seq(bbox[2, 1], bbox[2, 2], length.out = ylen)

rsq <- origin_res$rsq            # xlen x ylen matrix of R^2 values
d0  <- origin_res$d0             # xlen x ylen

rsq <- rsq * sign(d0) #converting this to a signed r2 will 
# add the correct source or sink
# with the old psi, now I get the source as UK !!

# build a long data frame: one row per grid cell
# rows of rsq indexed by longitude (xlen), cols by latitude (ylen)
surf <- expand.grid(lon = lon_seq, lat = lat_seq)
surf$rsq <- as.vector(rsq)       # column-major: matches expand.grid order

# drop any NA / non-finite cells (ocean or undefined)
surf <- surf[is.finite(surf$rsq), ]

# ---- ML origin = grid cell with maximum R^2 ----
best_idx <- which(rsq == max(rsq, na.rm = TRUE), arr.ind = TRUE)[1, ]
origin <- data.frame(
  lon = lon_seq[best_idx[1]],
  lat = lat_seq[best_idx[2]]
)
cat("ML origin (max R^2):  lon =", round(origin$lon, 3),
    " lat =", round(origin$lat, 3),
    " R^2 =", round(max(rsq, na.rm = TRUE), 4), "\n")

# ---- sample coordinates ----
samp <- origin_res$coords        # data.frame with 36 pops
lon_col <- samp$longitude
lat_col <- samp$latitude
samp_xy <- data.frame(lon = lon_col, lat = lat_col)

# ---- basemap ----
world <- ne_countries(scale = "medium", returnclass = "sf")
xlim <- range(lon_seq) + c(-2, 2)
ylim <- range(lat_seq) + c(-2, 2)

# ---- plot ----
p <- ggplot() +
  geom_sf(data = world, fill = "grey97", colour = "grey75", linewidth = 0.2) +
  geom_tile(data = surf, aes(x = lon, y = lat, fill = rsq), alpha = 0.75) +
  scale_fill_viridis_c(option = "magma", name = expression(R^2)) +
  # contour lines to show the gradient of support
  geom_contour(data = surf, aes(x = lon, y = lat, z = rsq),
               colour = "white", linewidth = 0.4, alpha = 0.6, bins = 8) +
  # sample populations
  geom_point(data = samp_xy, aes(x = lon, y = lat),
             shape = 21, fill = "white", colour = "black", size = 4) +
  # ML origin
  geom_point(data = origin, aes(x = lon, y = lat),
             shape = 4, size = 7, stroke = 2.5, colour = "magenta") +
  coord_sf(xlim = xlim, ylim = ylim, expand = FALSE) +
  labs(title = "Inferred expansion origin",
       subtitle = expression("surface = "*R^2*" of fit; X = best-supported origin"),
       x = NULL, y = NULL) +
  theme_minimal(base_size = 14) +
  theme(panel.background = element_rect(fill = "aliceblue", colour = NA),
        panel.grid = element_line(colour = "grey90", linewidth = 0.2))

p

pdf("origin_surface.pdf",height=10,width=14)
p
dev.off()

cat("wrote origin_surface_clean.png\n")

