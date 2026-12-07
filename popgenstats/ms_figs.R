setwd("~/Desktop/pd_data_analysis/popgen_ecorama/demog/dxy_div/")

library(tidyverse)
library(geodist)
library(patchwork)
library(scales)

#set theme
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
            theme(legend.position = "bottom") )

pi  <- list.files("data", pattern = "_pi.txt$",  full.names = TRUE) %>% map_dfr(read_tsv)
fst <- list.files("data", pattern = "_fst.txt$", full.names = TRUE) %>% map_dfr(read_tsv)
tajima <- list.files("data", pattern = "_tajima_d.txt$", full.names = TRUE) %>% map_dfr(read_tsv)


meta <- unique(read.csv("metadata360_fs.csv")[,c(4:7,10:12)])
colnames(meta)[1] <- "pop"
k <- geodist(meta[,c(5,6)], measure="geodesic")/1000
colnames(k) <- meta$pop
rownames(k) <- meta$pop
meta$dist_from_ref <- k["P20",]

cols <- c(
  "1"="#D05F77",  # 3  mid rose
  "2"="#C8743D",  # 6  burnt orange
  "3"="#2F8C6B",  # 12 pine
  "4"="#3D6BB1",  # 16 royal blue
  "5"="#7C3DB1",  # 20 purple
  "#333333"   # 23 grey final
)

fs_map <- c(
  "1" = "IT_adriatic",
  "2" = "central E",
  "3" = "leading_edge",
  "4" = "central W",
  "5" = "rear_edge"
)
plot_cols <- c('IT_adriatic'='#D05F77', 'central E'='#C8743D', 'leading_edge'='#2F8C6B',
               'central W'='#3D6BB1', 'rear_edge'='#7C3DB1')


# ============================================================
# HELPER FUNCTIONS
# ============================================================

conv_to_matrix <- function(df) {
  # df has columns: row_label, col_label, value
  # rename for clarity
  colnames(df) <- c("row", "col", "value")
  
  # get unique labels (preserves order)
  labels <- unique(c(df$row, df$col))
  
  # build empty matrix
  mat <- matrix(NA,
                nrow = length(labels),
                ncol = length(labels),
                dimnames = list(labels, labels)
  )
  
  # fill both directions to ensure symmetry
  mat[cbind(df$row, df$col)] <- df$value
  mat[cbind(df$col, df$row)] <- df$value
  
  return(mat)
}

# modified for pixy 2.2.3
parse_tajima_d_components <- function(value) {
  # Returns c(nsum, mut) for a single window row's tajima_d_components field.
  if (length(value) == 0 || is.na(value)) {
    return(c(nsum = 0, mut = 0))
  }
  value <- as.character(value)
  if (value == "" || value == "NA") {
    return(c(nsum = 0, mut = 0))
  }
  
  out <- c(nsum = 0, mut = 0)
  for (item in strsplit(value, ",", fixed = TRUE)[[1]]) {
    pair <- strsplit(item, "=", fixed = TRUE)[[1]]
    key <- pair[1]
    out[key] <- out[key] + as.numeric(pair[2])
  }
  out
}

combine_tajima_d_components <- function(values) {
  total <- c(nsum = 0, mut = 0)
  for (value in values) {
    comp <- parse_tajima_d_components(value)
    total["nsum"] <- total["nsum"] + comp["nsum"]
    total["mut"]  <- total["mut"]  + comp["mut"]
  }
  total
}

calc_tajima_d_stdev <- function(nsum, mut, no_sites) {
  # Variance term evaluated ONCE (Tajima 1989), 
  # All three inputs are additive across window pieces, 
  # so this is exact under aggregation.
  if (is.na(mut) || mut <= 0 || is.na(no_sites) || no_sites <= 0) {
    return(0)
  }
  n <- round(nsum / no_sites)
  if (is.na(n) || n < 2) {
    return(0)
  }
  
  i <- seq_len(n - 1)
  a1 <- sum(1 / i)
  a2 <- sum(1 / (i^2))
  b1 <- (n + 1) / (3 * (n - 1))
  b2 <- 2 * (n^2 + n + 3) / (9 * n * (n - 1))
  c1 <- b1 - (1 / a1)
  c2 <- b2 - ((n + 2) / (a1 * n)) + (a2 / (a1^2))
  e1 <- c1 / a1
  e2 <- c2 / (a1^2 + a2)
  
  s <- mut
  sqrt((e1 * s) + (e2 * s * (s - 1)))
}

aggregate_tajima_d <- function(rows) {
  
  raw_pi <- sum(rows$raw_pi, na.rm = TRUE)
  raw_watterson_theta <- sum(rows$raw_watterson_theta, na.rm = TRUE)
  no_sites <- sum(rows$no_sites, na.rm = TRUE)
  components <- combine_tajima_d_components(rows$tajima_d_components)
  tajima_d_stdev <- calc_tajima_d_stdev(
    nsum = components["nsum"],
    mut = components["mut"],
    no_sites = no_sites
  )
  tajima_d <- if (tajima_d_stdev <= 0) {
    NA_real_
  } else {
    (raw_pi - raw_watterson_theta) / tajima_d_stdev
  }
  
  data.frame(
    tajima_d = tajima_d,
    no_sites = no_sites,
    raw_pi = raw_pi,
    raw_watterson_theta = raw_watterson_theta,
    tajima_d_stdev = tajima_d_stdev
  )
}

# ============================================================
# genome wide metrics
# ============================================================

# Genome-wide π per population (weighted by comparisons)
pi_genome <- pi %>%
  group_by(pop) %>%
  summarise(
    pi = sum(count_diffs, na.rm = TRUE) / sum(count_comparisons, na.rm = TRUE)
  )

# Genome wide Tajima's D
t <- list()
for(i in as.vector(meta$pop)) {
  t[[i]] <- c(pop = i, as.vector(aggregate_tajima_d(subset(tajima, pop == i))))
}
td_genome <- do.call(rbind.data.frame, t)

# Genome-wide Fst per pair
fst_genome <- fst %>%
  group_by(pop1, pop2) %>%
  summarise(
    fst = sum(wc_fst_a, na.rm = TRUE) / 
      (sum(wc_fst_a, na.rm = TRUE) + 
         sum(wc_fst_b, na.rm = TRUE) + 
         sum(wc_fst_c, na.rm = TRUE))
  )

d <- merge(subset(pi_genome, pop !=  "huetii"), 
           meta, by="pop")
d <- merge(d, td_genome, by = "pop")
#d[is.na(d)] <- 0

d <- unique(d[,c("lat", "tajima_d", "pi", "fs_lv5", "pop", "dist_from_ref")])

pdf("plots/ms_fig1_piD.pdf",height=6,width=10)
ggplot(d, aes(lat, tajima_d, colour = as.factor(fs_lv5))) + 
  geom_point() + 
  scale_colour_manual(values=cols) + 
  theme(legend.position="none")+
  xlab("Latitude") +
  ylab(expression(paste("Tajima's ", italic("D"))))
ggplot(d, aes(lat, pi, colour = as.factor(fs_lv5))) + 
  geom_point() + 
  scale_colour_manual(values=cols) + 
  theme(legend.position="none")+
  xlab("Latitude") +
  ylab(expression(pi))
dev.off()

# ============================================================
# isolation by distance
# ============================================================

# rousset 1997
pair_dist <- data.frame(
  popA = rownames(k)[row(k)[upper.tri(k)]],
  popB = colnames(k)[col(k)[upper.tri(k)]],
  dist = k[upper.tri(k)]
)

fst_ibd <- subset(fst_genome, pop1 != "huetii" & pop2 != "huetii") %>%
  rename(popA = pop1, popB = pop2)

# ── Canonical pair key (sorted alphabetically) for both ──
#    so CH1-IL2 and IL2-CH1 map to the same key
fst_ibd <- fst_ibd %>%
  mutate(pair = pmap_chr(list(popA, popB), ~ paste(sort(c(...)), collapse = "_")))

pair_dist <- pair_dist %>%
  mutate(pair = pmap_chr(list(popA, popB), ~ paste(sort(c(...)), collapse = "_")))

ibd <- merge(fst_ibd[,c(3,4)], pair_dist, by = "pair")

meta_slim <- meta %>% select(pop, country, area, region, fs_lv5)
meta_slim <- unique(meta_slim)

ibd <- ibd %>%
  left_join(meta_slim, by = c("popA" = "pop")) %>%
  rename(country_A = country, area_A = area, region_A = region, fs_lv5_A = fs_lv5) %>%
  left_join(meta_slim, by = c("popB" = "pop")) %>%
  rename(country_B = country, area_B = area, region_B = region, fs_lv5_B = fs_lv5)

ibd$fst_re = ibd$fst / (1 - ibd$fst)

ibd <- ibd %>% mutate(fs_lv5_B=fs_map[fs_lv5_B], 
                      fs_lv5_A=fs_map[fs_lv5_A])

check <- function(a,b){
  all(sapply(list(a,b), function(x) a == b))
}
type <- c()
for(i in 1:length(ibd$pair)) {
  type <- c(type, ifelse(check(ibd$fs_lv5_A[i], ibd$fs_lv5_B[i]), ibd$fs_lv5_B[i], "between"))
}
ibd$comparison <- type

pdf("plots/ms_fig1_ibd.pdf",height=6, width=14)
ggplot(ibd, aes(dist, fst_re)) + 
  geom_point(aes(colour = comparison), alpha = 0.6, size = 2) +
  ylab(expression(F[ST]/(1-F[ST]))) +
  xlab(expression("Geographic distance (km)")) +
  scale_x_continuous(breaks=c(0,100,200,300,1000,2000,3000),labels=c("0", "", "", "", "1000", "2000", "3000")) +
  scale_colour_manual(name = 'Comparison', 
                      values = c('IT_adriatic'='#D05F77', 'central E'='#C8743D', 'leading_edge'='#2F8C6B',
                                 'central W'='#3D6BB1', 'rear_edge'='#7C3DB1', "between" = "grey80"))
dev.off()

ggplot(ibd, aes(comparison, fst_re)) + 
  geom_boxplot(aes(colour = comparison)) +
  ylab(expression(F[ST]/(1-F[ST]))) +
  xlab(expression("Comparison level")) +
  scale_colour_manual(name = 'Comparison', 
                      values = c('IT_adriatic'='#D05F77', 'central E'='#C8743D', 'leading_edge'='#2F8C6B',
                                 'central W'='#3D6BB1', 'rear_edge'='#7C3DB1', "between" = "grey80"))

#

# ============================================================
# Dxy and trees
# ============================================================

dxy <- list.files("data", pattern = "_dxy.txt$", full.names = TRUE) %>% map_dfr(read_tsv)

# Genome-wide dxy per pair
dxy_genome <- dxy %>%
  group_by(pop1, pop2) %>%
  summarise(
    dxy = sum(count_diffs, na.rm = TRUE) / sum(count_comparisons, na.rm = TRUE)
  )
dxy_mat <- conv_to_matrix(subset(dxy_genome, pop1!="huetii"&pop2!="huetii"))

#---- distance matrix ------------

# Get all population names
#dxy_genome <- subset(dxy_genome,pop1!="huetii"&pop2!="huetii")
pops <- sort(unique(c(dxy_genome$pop1, dxy_genome$pop2)))

# Dxy matrix
dxy_mat <- matrix(0, nrow = length(pops), ncol = length(pops),
                  dimnames = list(pops, pops))

for (i in seq_len(nrow(dxy_genome))) {
  p1 <- dxy_genome$pop1[i]
  p2 <- dxy_genome$pop2[i]
  dxy_mat[p1, p2] <- dxy_genome$dxy[i]
  dxy_mat[p2, p1] <- dxy_genome$dxy[i]
}

# Net divergence (Da) matrix
# Da = dxy - mean(π_pop1, π_pop2)
pi_lookup <- setNames(pi_genome$pi, pi_genome$pop)

da_mat <- dxy_mat
for (i in pops) {
  for (j in pops) {
    if (i != j) {
      da_mat[i, j] <- dxy_mat[i, j] - (pi_lookup[i] + pi_lookup[j]) / 2
    }
  }
}

#---- Neighbour joining tree ------------

library(ape)

# NJ tree from dxy
dxy_dist <- as.dist(dxy_mat)
nj_tree <- nj(dxy_dist)

# Root on outgroup
nj_tree_rooted <- root(nj_tree, outgroup = "huetii", resolve.root = TRUE)

# Plot
plot(nj_tree_rooted, type = "phylogram", main = "NJ tree (dxy)")
add.scale.bar()

# Bootstrap support (resample windows)
# Function to compute dxy matrix from a subset of windows
boot_tree <- function(dxy_raw, n_boot = 100) {
  windows <- dxy_raw %>%
    distinct(chromosome, window_pos_1) %>%
    mutate(window_id = row_number())
  
  trees <- lapply(1:n_boot, function(b) {
    sampled <- sample(windows$window_id, replace = TRUE)
    boot_data <- dxy_raw %>%
      left_join(windows, by = c("chromosome", "window_pos_1")) %>%
      filter(window_id %in% sampled)
    
    boot_dxy <- boot_data %>%
      group_by(pop1, pop2) %>%
      summarise(dxy = sum(count_diffs, na.rm = TRUE) / 
                  sum(count_comparisons, na.rm = TRUE), .groups = "drop")
    
    mat <- matrix(0, length(pops), length(pops), dimnames = list(pops, pops))
    for (i in seq_len(nrow(boot_dxy))) {
      mat[boot_dxy$pop1[i], boot_dxy$pop2[i]] <- boot_dxy$dxy[i]
      mat[boot_dxy$pop2[i], boot_dxy$pop1[i]] <- boot_dxy$dxy[i]
    }
    
    nj(as.dist(mat))
  })
  
  class(trees) <- "multiPhylo"
  trees
}

#boot_trees <- boot_tree(dxy, n_boot = 100)
#saveRDS(boot_trees, file = "data/boot_trees_100.rds")
boot_trees <- readRDS("data/boot_trees_100.rds")
boot_support <- prop.clades(nj_tree_rooted, boot_trees)

plot(nj_tree_rooted, type = "phylogram", main = "NJ tree (dxy) with bootstrap")
nodelabels(round(boot_support / 10, 0), cex = 0.7, bg = "white")
add.scale.bar()

#---- split time estimation ------------

mu <- 7e-9          # per site per generation (A. thaliana)
gen_time <- 0.7       # years per generation

# Split time: T = Da / (2µ)
split_times <- dxy_genome %>%
  mutate(
    pi_pop1 = pi_lookup[pop1],
    pi_pop2 = pi_lookup[pop2],
    da = dxy - (pi_pop1 + pi_pop2) / 2,
    T_generations = da / (2 * mu),
    T_years = T_generations * gen_time
  ) %>%
  select(pop1, pop2, dxy, da, T_generations, T_years) %>%
  arrange(T_years)

print(split_times)

split_mat <- conv_to_matrix(subset(split_times[,c(1,2,6)], pop1!="huetii"&pop2!="huetii"))
d <- merge(d, 
           data.frame(split_P20=split_mat[,"P20"], 
                      pop=rownames(split_mat)), 
           by="pop")
d <- d %>% mutate(fs_lv5=fs_map[fs_lv5])

ps <- ggplot(d, aes(dist_from_ref, split_P20, colour = fs_lv5)) + 
  geom_point() + 
  scale_colour_manual(values = plot_cols) + 
  scale_x_continuous(labels = label_number(scale = 1e-3)) +
  scale_y_continuous(labels = label_number(scale = 1e-3)) +
  xlab("Distance (x1000 km) from Rhodes") +
  ylab("Split time (kya)\nfrom Rhodes")
ggsave(ps, filename="plots/ms_dxy_split.pdf", height=6, width=14)

# bootstrap split times

boot_split_times <- function(dxy_raw, pi_raw, n_boot = 1000) {
  windows <- dxy_raw %>%
    distinct(chromosome, window_pos_1) %>%
    mutate(window_id = row_number())
  
  dxy_joined <- dxy_raw %>%
    left_join(windows, by = c("chromosome", "window_pos_1"))
  
  pi_joined <- pi_raw %>%
    left_join(windows, by = c("chromosome", "window_pos_1"))
  
  results <- lapply(1:n_boot, function(b) {
    sampled <- sample(windows$window_id, replace = TRUE)
    
    b_dxy <- dxy_joined %>%
      filter(window_id %in% sampled) %>%
      group_by(pop1, pop2) %>%
      summarise(dxy = sum(count_diffs, na.rm = TRUE) / 
                  sum(count_comparisons, na.rm = TRUE), .groups = "drop")
    
    b_pi <- pi_joined %>%
      filter(window_id %in% sampled) %>%
      group_by(pop) %>%
      summarise(pi = sum(count_diffs, na.rm = TRUE) / 
                  sum(count_comparisons, na.rm = TRUE), .groups = "drop")
    
    pi_look <- setNames(b_pi$pi, b_pi$pop)
    
    b_dxy %>%
      mutate(
        da = dxy - (pi_look[pop1] + pi_look[pop2]) / 2,
        T_years = (da / (2 * mu)) * gen_time,
        boot = b
      )
  })
  
  bind_rows(results)
}

boot_results <- boot_split_times(dxy, pi, n_boot = 100)

# Summary with 95% CI
split_ci <- boot_results %>%
  group_by(pop1, pop2) %>%
  summarise(
    T_mean = mean(T_years, na.rm = TRUE),
    T_median = median(T_years, na.rm = TRUE),
    T_lower = quantile(T_years, 0.025, na.rm = TRUE),
    T_upper = quantile(T_years, 0.975, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  arrange(T_median)

print(split_ci)

# ---- PLOTTING THE TREE -----

tip_data <- merge(data.frame(pop=nj_tree_rooted$tip.label),
                  rbind(meta_slim[,c(1,2,4,5)], 
                        c("huetii", "huetii", "Outgroup", "Outgroup")),
                  by="pop")
colnames(tip_data)[1] <- "label"
tip_data <- tip_data %>% mutate(fs_lv5=fs_map[fs_lv5])
tip_data[tip_data$label=="huetii",4] <- "Outgroup"

# Assign bootstrap values to the tree's internal nodes
nj_tree_rooted$node.label <- ifelse(
  boot_support >= 70, 
  boot_support, 
  ""
)

library(ggtree)

p <- ggtree(nj_tree_rooted, size = 1.2, ladderize = TRUE) %<+% tip_data +
  
  geom_tippoint(aes(color = fs_lv5), size = 5) +
  
  geom_tiplab(aes(color = fs_lv5, label = region), 
              size = 5, offset = 0.0002, fontface = "bold") +
  
  geom_nodelab(geom = "label",
               size = 4, fontface = "bold", color = "black",
               fill = "white", label.size = 0,          
               label.padding = unit(0.1, "lines"),
               hjust = 1.1, vjust = -0.3) +
  
  geom_treescale(x = 0, y = -0.5, fontsize = 3.5, linesize = 1, offset = 0.3) +
  
  scale_color_manual(values = plot_cols, name = "fineSTRUCTURE\ncluster") +
  
  theme_tree2() +
  theme(
    legend.position = c(1, 0.8),
    legend.text = element_text(size = 12),
    legend.title = element_text(size = 13, face = "bold"),
    legend.background = element_rect(fill = "white", color = "grey80", linewidth = 0.3),
    plot.margin = margin(10, 80, 10, 10)
  ) +
  xlim(NA, max(node.depth.edgelength(nj_tree_rooted)) * 1.3)

p
ggsave("plots/ms_dxy_tree.pdf", height=16, width=12)

# ============================================================
# MISC 
# ============================================================

library(lme4)
library(car)
m <- lmer(fst_re ~ dist*comparison + (1|popA) + (1|popB), 
          data = ibd)
summary(m)
Anova(m, type = 3)

summary(lmer(fst_re ~ log(dist) + (1|popA) + (1|popB), data = ibd))
summary(lmer(fst_re ~ log(dist) + (1|popA) + (1|popB), data = subset(ibd, comparison %in% c("IT_adriatic", "rear_edge"))))

1/(summary(lmer(fst_re ~ log(dist) + (1|popA) + (1|popB), data = ibd))$coef[2,1]*4*base::pi)

ggplot(subset(ibd, comparison %in% c("IT_adriatic", "rear_edge")), aes(dist, fst_re)) + 
  geom_point(aes(colour = comparison), alpha = 0.6, size = 2) +
  ylab(expression(F[ST]/(1-F[ST]))) +
  xlab(expression("Geographic distance (km)")) +
  scale_x_continuous(breaks=c(0,100,200,300,1000,2000,3000),labels=c("0", "", "", "", "1000", "2000", "3000")) +
  scale_colour_manual(name = 'Comparison', 
                      values = c('IT_adriatic'='#D05F77', 'central E'='#C8743D', 'leading_edge'='#2F8C6B',
                                 'central W'='#3D6BB1', 'rear_edge'='#7C3DB1', "between" = "grey80"))
