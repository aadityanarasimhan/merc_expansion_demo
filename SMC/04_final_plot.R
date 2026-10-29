library(tidyverse)
library(jsonlite)
library(vegan)
library(geosphere)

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

metadata <- read.csv("metadata360_fs.csv")

plot_cols <- c('IT_adriatic'='#D05F77', 'cz_at'='#C8743D', 'leading_edge'='#2F8C6B',
               'central'='#3D6BB1', 'rear_edge'='#7C3DB1')

#==========================
# NORMAL TRAJECTORIES
#==========================

read_ne <- function(pop) {
  csv_path <- paste0("data_split/", pop, "/", pop, "_plot.csv")
  read_csv(csv_path, show_col_types = FALSE) %>%
    mutate(population = pop)
}

pop_coords <- metadata %>%
  mutate(pop_merged = case_when(
    grepl("^(CH|FR|CZ|DE|NL|UK|IL)[0-9]", trimws(population)) ~ gsub("[0-9]+$", "", trimws(population)),
    TRUE ~ trimws(population)
  )) %>%
  group_by(pop_merged) %>%
  summarise(lat = mean(lat), lon = mean(lon), country=unique(country), fs_pop=unique(fs_lv5), region=unique(region))

dist_LE <- c()
for(i in 1:length(pop_coords$lat)) {
  dist_LE <- c(dist_LE, distHaversine(c(28.03291, 36.37767), c(pop_coords$lon[i], pop_coords$lat[i])) / 1000)
}
pop_coords$dist_LE <- dist_LE
# Rhodes

colnames(pop_coords)[1] <- "population"
pops <- unique(pop_coords$population)

all_ne <- map_dfr(pops, read_ne)
all_ne <- merge(all_ne, pop_coords, by = "population")

# Ne vs dist
# Ne vs dist
mean_ne <- all_ne %>%
  group_by(population) %>%
  arrange(x, .by_group = TRUE) %>%
  distinct(x, .keep_all = TRUE) %>%
  filter(x >= 20, x <= 3e5) %>%   # relevant window to exclude noisy periods
  mutate(dt = lead(x) - x) %>%
  filter(!is.na(dt), dt > 0) %>%
  summarise(ne = sum(dt) / sum(dt / y),
            lat = mean(lat), lon = mean(lon), country = unique(country),
            fs_pop = unique(fs_pop), region = unique(region), dist_LE = unique(dist_LE))

ggplot(mean_ne, aes(dist_LE, ne)) +
  geom_point(aes(colour = as.character(fs_pop))) + geom_smooth(method="lm", color="#333333") +
  ylab(expression("N"["e"])) + xlab("Distance from Rhodes (Greece)") +
  theme(legend.position = "none") + 
  scale_color_manual(values=cols) 

summary(lm(ne ~ dist_LE, data = mean_ne))
# p-val < 1e-3

all_ne <- all_ne %>%   filter(x >= 20, x <= 3e5)  # relevant window to exclude noisy periods
some_ne <- subset(all_ne, population %in% c("CH", "UK", "IL", "CZ", "P20"))
pdf("plots/ms_fig2_ne_traj.pdf", height=3,width=14)
ggplot(some_ne, aes(x = 0.7*x, y = y, colour = as.character(fs_pop))) +
  geom_step(linewidth = 0.8) +
  scale_x_log10("Years ago", labels = scales::label_log(), 
                breaks = c(100, 1000, 1e4, 1e5, 1e6)) +
  scale_y_log10(expression("N"[e]), labels = scales::label_log(), 
                breaks = c(1e3, 1e4, 1e5, 1e6, 1e7)) +
  theme(legend.position = "none") + 
  annotation_logticks() +
  scale_color_manual(values=cols) +
  facet_wrap(~factor(region, levels=c("Oxford", "Lausanne", "Prague", "Rhodes_Island", "Tel-Aviv")), ncol=5)
dev.off()

pdf("plots/all_ne.pdf", height=7,width=14)
ggplot(all_ne, aes(x = 0.7*x, y = y, colour = as.character(fs_pop))) +
  geom_step(linewidth = 0.8) +
  scale_x_log10("Years ago", labels = scales::label_log(), 
                breaks = c(100, 1000, 1e4, 1e5, 1e6)) +
  scale_y_log10(expression("N"[e]), labels = scales::label_log(), 
                breaks = c(1e3, 1e4, 1e5, 1e6, 1e7)) +
  theme(legend.position = "none") + 
  annotation_logticks() +
  scale_color_manual(values=cols) +
  facet_wrap(~factor(region))
dev.off()

pdf("plots/ms_fig2_harmonic_Ne.pdf", height=4,width=8)
ggplot(mean_ne, aes(dist_LE, ne)) +
  geom_point(aes(colour = as.character(fs_pop))) + geom_smooth(method="lm", color="#333333") +
  ylab(expression("N"["e"])) + xlab("Distance from Rhodes (Greece)") +
  theme(legend.position = "none") + 
  scale_color_manual(values=cols) 
dev.off()


#==========================
# Ne vs load, pi, fas
#==========================

pi <- read.csv("../dxy_div/pi_pop.csv")
fas <- read.csv("../../load/froh_as/fas.csv")
load <- read.csv("../../load/ml_pol/load_pop_level.csv")[,-c(1)]

pi <- pi %>%
  mutate(population = case_when(
    grepl("^(CH|FR|CZ|DE|NL|UK|IL)[0-9]", trimws(pop)) ~ gsub("[0-9]+$", "", trimws(pop)),
    TRUE ~ trimws(pop)
  )) %>%
  group_by(population) %>%
  summarise(pi = mean(pi))

fas <- fas %>%
  mutate(population = case_when(
    grepl("^(CH|FR|CZ|DE|NL|UK|IL)[0-9]", trimws(X)) ~ gsub("[0-9]+$", "", trimws(X)),
    TRUE ~ trimws(X)
  )) %>%
  group_by(population) %>%
  summarise(fas = mean(x))

load <- load %>%
  mutate(population = case_when(
    grepl("^(CH|FR|CZ|DE|NL|UK|IL)[0-9]", trimws(population)) ~ gsub("[0-9]+$", "", trimws(population)),
    TRUE ~ trimws(population)
  )) %>%
  group_by(population) %>%
  summarise(realised_hi = mean(realised_hi), 
            burden_hi = mean(burden_hi), 
            total_hi = mean(total_hi))

ne_pi_ml <-merge(merge(merge(mean_ne, pi, by = "population"), 
                       fas, by = "population"), 
                 load, by = "population")

pdf("stats_vs_ne.pdf",  height=8,width=14)
( ggplot(ne_pi_ml, aes(ne, fas)) +
  geom_point(aes(colour = as.character(fs_pop))) + geom_smooth(method="lm", color="#333333") +
  xlab(expression("N"["e"])) + ylab(expression("F"[AS])) +
  theme(legend.position = "none") + 
  scale_color_manual(values=cols) +
    ggplot(ne_pi_ml, aes(ne, pi)) +
    geom_point(aes(colour = as.character(fs_pop))) + geom_smooth(method="lm", color="#333333") +
    xlab(expression("N"["e"])) + ylab(expression(pi)) +
    theme(legend.position = "none") + 
    scale_color_manual(values=cols) + 
    ggplot(ne_pi_ml, aes(ne, total_hi)) +
    geom_point(aes(colour = as.character(fs_pop))) + geom_smooth(method="lm", color="#333333") +
    xlab(expression("N"["e"])) + ylab("Total load (LoF)") +
    theme(legend.position = "none") + 
    scale_color_manual(values=cols) +
    ggplot(ne_pi_ml, aes(ne, realised_hi)) +
    geom_point(aes(colour = as.character(fs_pop))) + geom_smooth(method="lm", color="#333333") +
    xlab(expression("N"["e"])) + ylab("Realised load (LoF)") +
    theme(legend.position = "none") + 
    scale_color_manual(values=cols)
  ) + plot_layout(guides = "collect", axes = "collect")
dev.off()

summary(lm(fas ~ ne, data = ne_pi_ml))
summary(lm(pi ~ ne, data = ne_pi_ml))
summary(lm(total_hi ~ ne, data = ne_pi_ml))
summary(lm(burden_hi ~ ne, data = ne_pi_ml))
summary(lm(realised_hi ~ ne, data = ne_pi_ml))
