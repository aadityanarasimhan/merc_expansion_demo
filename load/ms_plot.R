setwd("~/Desktop/pd_data_analysis/popgen_ecorama/load/ml_pol/")

library(geodist)
library(dplyr)
library(RColorBrewer)
library(ggplot2)
library(patchwork)
library(stringr)
library(lme4)
library(car)
library(sjPlot)

metadata <- read.csv("metadata360_fs.csv")[,-c(1)]

k <- geodist(metadata[,c(9,10)], measure="geodesic")/1000
colnames(k) <- metadata$sample_name
rownames(k) <- metadata$sample_name
#lets take everything relative IL2
metadata$dist_from_ref <- k["P20_F1",]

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


#select 6 contrasting colours
cols <- c(
  "#D05F77",  # 3  mid rose
  "#C8743D",  # 6  burnt orange
  "#2F8C6B",  # 12 pine
  "#3D6BB1",  # 16 royal blue
  "#7C3DB1",  # 20 purple
  "#333333"   # 23 grey final
)
fs_map <- c(
  "1" = "IT_adriatic",
  "2" = "cz_at",
  "3" = "leading_edge",
  "4" = "central",
  "5" = "rear_edge"
)

plot_cols <- c('IT_adriatic'='#D05F77', 'cz_at'='#C8743D', 'leading_edge'='#2F8C6B',
               'central'='#3D6BB1', 'rear_edge'='#7C3DB1')

#### adding mutation load ####

load <- read.table("genload_counts.txt",header=T)
het <- read.table("ecorama_cds_pol_ann.het",header=T)
colnames(het)[1] <- "sample_name"
#load[load$sample_name=="FR1_F6",]$sample_name <- "FR1_F5"
#het[het$sample_name=="FR1_F6",]$sample_name <- "FR1_F5"

d <- merge(metadata, load, by="sample_name")
d <- merge(d, het, by="sample_name")

# Aggregate by SUMMING raw counts within population (pooled), then forming the
# same ratios on the pooled counts. 
agg_cols <- c("Syn_der","Syn_homDer","Syn_het","Syn_callable", "Syn_tot",
              "mod_der","mod_homDer","mod_het","mod_callable",
              "hi_der","hi_homDer","hi_het","hi_callable")
pp <- aggregate(d[, agg_cols], by = list(population = d$population), FUN = sum)

pp$realised_hi  <- pp$hi_homDer / pp$Syn_homDer
pp$total_hi  <- (pp$hi_homDer + pp$hi_het) / (pp$Syn_homDer + pp$Syn_het)
pp$burden_hi    <- pp$hi_der   / pp$Syn_der

pp <- merge(pp, unique(metadata[,c("population", "lat", "lon", "dist_from_ref", "country", "fs_lv5")]), 
            by = "population")

write.csv(pp[,c("population", "realised_hi", "total_hi", "burden_hi")], 
          file="load_pop_level.csv")

pdf("ms_fig3_loadplots.pdf", height=5, width=9)
ggplot(pp, aes(lat, total_hi)) + geom_point(aes(colour = as.character(fs_lv5))) +
  scale_color_manual(values=cols) + 
  geom_smooth(method="lm",colour="#333333",fill="#bdbdbd") + 
  xlab("Latitude") + ylab("Total load (LoF)") +
  theme(legend.position="none")
ggplot(pp, aes(lat, realised_hi)) + geom_point(aes(colour = as.character(fs_lv5))) +
  scale_color_manual(values=cols) + 
  geom_smooth(method="lm",colour="#333333",fill="#bdbdbd") + 
  xlab("Latitude") + ylab("Realised load (LoF)") +
  theme(legend.position="none")
ggplot(pp, aes(lat, burden_hi)) + geom_point(aes(colour = as.character(fs_lv5))) +
  scale_color_manual(values=cols) + 
  geom_smooth(method="lm",colour="#333333",fill="#bdbdbd") + 
  xlab("Latitude") + ylab("Deleterious burden (LoF)") +
  theme(legend.position="none")
dev.off()

summary(lm(total_hi ~ lat, data = pp))
summary(lm(realised_hi ~ lat, data = pp))
summary(lm(burden_hi ~ lat, data = pp))

#
#### also load inbreeding and piN piS data ####

d$realised_hi  <- d$hi_homDer / d$Syn_homDer
d$total_hi  <- (d$hi_homDer + d$hi_het) / (d$Syn_homDer + d$Syn_het)
d$burden_hi    <- d$hi_der   / d$Syn_der

fas <- read.csv("../froh_as/fas.csv")
colnames(fas) <- c("population", "f_as")
#funiw <- read.csv("../froh_as/funiw.csv")
#colnames(funiw) <- c("sample_name", "funiw")
#d <- merge(d, funiw, by = "sample_name")
pinpis <- read.csv("summary_div_stats_pinpis.csv")

d_pop <- d %>%
  group_by(population) %>%
  summarise(fs_lv5 = unique(fs_lv5), 
            total_hi = mean(total_hi), 
            realised_hi = mean(realised_hi), 
            #funiw = mean(funiw),
            het = mean(F),
            lat = mean(lat), 
            lon = mean(lon), 
            dist_from_ref = mean(dist_from_ref))

d_pop <- merge(d_pop, fas, by="population")
d_pop <- merge(d_pop, pinpis, by="population")

pdf("ms_fig3_fas.pdf", height=5, width=9)
ggplot(d_pop, aes(lat, f_as)) + geom_point(aes(colour = as.character(fs_lv5))) +
  scale_color_manual(values=cols) + 
  geom_smooth(method="lm",colour="#333333",fill="#bdbdbd") + 
  xlab("Latitude") + ylab(expression("F"[AS])) +
  theme(legend.position="none")
ggplot(d_pop, aes(f_as, total_hi)) + geom_point(aes(colour = as.character(fs_lv5))) +
  scale_color_manual(values=cols) + 
  geom_smooth(method="lm",colour="#333333",fill="#bdbdbd") + 
  ylab(expression("F"[AS])) + ylab("Total load (LoF)") +
  theme(legend.position="none")
ggplot(d_pop, aes(f_as, realised_hi)) + geom_point(aes(colour = as.character(fs_lv5))) +
  scale_color_manual(values=cols) + 
  geom_smooth(method="lm",colour="#333333",fill="#bdbdbd") + 
  ylab(expression("F"[AS])) + ylab("Realised load (LoF)") +
  theme(legend.position="none")
dev.off()

pdf("ms_fig3_pinpis.pdf", height=5, width=9)
ggplot(d_pop, aes(lat, piNpiS)) + geom_point(aes(colour = as.character(fs_lv5))) +
  scale_color_manual(values=cols) + 
  geom_smooth(method="lm",colour="#333333",fill="#bdbdbd") + 
  xlab("Latitude") + ylab(expression(pi[N]~"/"~pi[S])) +
  theme(legend.position="none")
ggplot(d_pop, aes(piNpiS, total_hi)) + geom_point(aes(colour = as.character(fs_lv5))) +
  scale_color_manual(values=cols) + 
  geom_smooth(method="lm",colour="#333333",fill="#bdbdbd") + 
  xlab(expression(pi[N]~"/"~pi[S])) + ylab("Total load (LoF)") +
  theme(legend.position="none")
ggplot(d_pop, aes(piNpiS, realised_hi)) + geom_point(aes(colour = as.character(fs_lv5))) +
  scale_color_manual(values=cols) + 
  geom_smooth(method="lm",colour="#333333",fill="#bdbdbd") + 
  xlab(expression(pi[N]~"/"~pi[S])) + ylab("Realised load (LoF)") +
  theme(legend.position="none")
dev.off()


summary(lm(f_as ~ lat, data = d_pop))
summary(lm(f_as ~ total_hi, data = d_pop))
summary(lm(f_as ~ realised_hi, data = d_pop))

summary(lm(piNpiS ~ lat, data = d_pop))


