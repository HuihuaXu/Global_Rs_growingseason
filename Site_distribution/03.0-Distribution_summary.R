library(dplyr)
library(ggplot2)
library(ggtext)
out_dir <- "./3_Yearly_regression/1_results/01.0_distribution_summary/"
if(!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)

# 1. Input data ----
dt_srdb <- read.csv('./1_data_preprocess/2-input_data/1_SRDB/2_v2024_using/01.0_srdb_full.csv')
table(dt_srdb$Biome)
dt_srdb <- dt_srdb %>%
    filter(!is.na(Rs_annual) | !is.na(Rs_growingseason_yr)) %>%
    mutate(Biome = ifelse(Biome %in% names(which(table(Biome) < 15)), "Other", Biome),
           Period = ifelse(Study_midyear <= 2000, "Pre-2000", "Post-2000"),
           Rs_type = ifelse(!is.na(Rs_annual), "Annual <i>R</i><sub>s</sub>", ifelse(!is.na(Rs_growingseason_yr), "Growing-season <i>R</i><sub>s</sub>", "Other"))) 


# 2. Distribution summary ----
PTs <- theme(axis.text = element_markdown(size = 6, colour = "black"),
             axis.title.x = element_markdown(size = 6, colour = "black"),
             axis.title.y = element_markdown(size = 6, colour = "black", lineheight = 0.8, hjust = 0.5),
             axis.ticks = element_line(colour = "black", linewidth = 0.3), axis.ticks.length = unit(0.05, "cm"),
             legend.title = element_markdown(size = 6, colour = "black"),
             legend.text = element_markdown(size = 6, colour = "black"),
             legend.key.size = unit(0.35, "cm"),
             legend.margin = margin(0, unit = "cm"), legend.key.spacing = unit(0.1, "cm"),
             legend.position = "right", legend.box.margin = margin(t=0, r=0, b=0, l=-0.2, unit="cm"),
             strip.text = element_markdown(size = 6, colour = "black"),
             strip.background = element_rect(fill = "white", colour = "black", linewidth = 0.5),
             panel.background = element_blank(), panel.grid.major = element_blank(),
             panel.grid.minor = element_blank(),
             panel.border = element_rect(colour = "black", fill = NA, linewidth = 0.5))

## 2.1. counts of Biome and period (pre- & post-2000) ----
windows(9,7)
dt_period_plot <- dt_srdb %>%
    mutate(Period = factor(Period, levels = c("Pre-2000", "Post-2000")),
           Biome = factor(Biome, levels = names(sort(table(Biome), decreasing = TRUE))))
p_Biome_period <- ggplot(dt_period_plot, aes(x = Biome, fill = Period)) +
  geom_bar(position = "dodge") +
  facet_wrap(~Rs_type) +
  geom_text(stat = "count", aes(label = after_stat(count)), position = position_dodge(width = 0.9), vjust = -0.2, size = 2) +
  labs(y = "Count") + PTs + 
  theme(axis.title.x = element_blank(), axis.text.x = element_markdown(angle = 30, hjust = 1),
        legend.position = c(0.9, 0.8), legend.background = element_blank())
ggsave(p_Biome_period, filename = paste0(out_dir, "01_Biome_period.tiff"), width = 14, height = 7, units = "cm", dpi = 600)
ggsave(p_Biome_period, filename = paste0(out_dir, "01_Biome_period.pdf"), width = 14, height = 7, units = "cm", dpi = 600)

dt_period <- dt_srdb %>%
    group_by(Biome, Period, Rs_type) %>%
    summarise(Count = n(), .groups = "drop")
write.csv(dt_period, paste0(out_dir, "01_Biome_period_summary.csv"), row.names = FALSE)

## 2.2. counts for study biome and study midyear ----
dt_biome_year <- dt_srdb %>%
    group_by(Biome, Study_midyear, Rs_type) %>%
    summarise(Count = n(), .groups = "drop")
write.csv(dt_biome_year, paste0(out_dir, "02_Biome_year_summary.csv"), row.names = FALSE)

dt_year_plot <- dt_srdb %>%
    mutate(Biome = factor(Biome, levels = names(sort(table(Biome), decreasing = TRUE))))

p_biome_year_density <- ggplot(dt_year_plot, aes(x = Study_midyear, fill = Biome, color = Biome)) +
  geom_density(stat = "density", alpha = 0.5, position = "stack", linewidth = 0.2) +
  facet_wrap(~Rs_type, ncol = 2) +
  labs(x = "Study midyear", y = "Density") + 
  PTs + scale_fill_brewer(palette = "Set2") + scale_color_brewer(palette = "Set2")

p_Biome_year_hist <- ggplot(dt_year_plot, aes(x = Study_midyear, fill = Biome)) +
  geom_histogram(position = "stack", bins = 30, alpha = 0.7) +
  facet_wrap(~Rs_type, ncol = 2) +
  labs(x = "Study midyear", y = "Count") + 
  PTs + scale_fill_brewer(palette = "Set2")

p_Biome_year_freqpoly <- ggplot(dt_year_plot, aes(x = Study_midyear, y = after_stat(density), fill = Biome)) +
  geom_area(stat = "bin", position = "fill", bins = 30, alpha = 0.7) +
  facet_wrap(~Rs_type, ncol = 2) +
  labs(x = "Study midyear", y = "Proportion") + 
  PTs + scale_fill_brewer(palette = "Set2") + scale_y_continuous(labels = scales::percent_format())

ggsave(p_biome_year_density, filename = paste0(out_dir, "02.0_Biome_year_density.tiff"), width = 14, height = 7, units = "cm", dpi = 600)
ggsave(p_Biome_year_hist, filename = paste0(out_dir, "02.1_Biome_year_histogram.tiff"), width = 14, height = 7, units = "cm", dpi = 600)
ggsave(p_Biome_year_freqpoly, filename = paste0(out_dir, "02.2_Biome_year_freqpoly.tiff"), width = 14, height = 7, units = "cm", dpi = 600)

## 2.3. counts for latitude and study midyear ----
dt_lat_year <- dt_srdb %>%
    mutate(Latitude_bin = cut(Latitude, breaks = seq(-90, 90, by = 30), include.lowest = TRUE)) %>%
    group_by(Latitude_bin, Period, Rs_type) %>%
    summarise(Count = n(), .groups = "drop")
write.csv(dt_lat_year, paste0(out_dir, "03_Latitude_period_summary.csv"), row.names = FALSE)

dt_lat_year_plot <- dt_srdb %>%
    mutate(Biome = factor(Biome, levels = names(sort(table(Biome), decreasing = TRUE))),
           Latitude_bin = cut(Latitude, breaks = seq(-90, 90, by = 30), include.lowest = TRUE))

p_lat_year_hist <- ggplot(dt_lat_year_plot, aes(x = Study_midyear, fill = Latitude_bin)) +
    geom_histogram(position = "stack", bins = 30, alpha = 0.7) +
    facet_wrap(~Rs_type, ncol = 2) +
    labs(x = "Study midyear", y = "Count") +
    PTs + scale_fill_brewer(palette = "Set2")

p_lat_year_freqpoly <- ggplot(dt_lat_year_plot, aes(x = Study_midyear, y = after_stat(density), fill = Latitude_bin)) +
    geom_area(stat = "density", position = "fill", bw = 1, alpha = 0.7) +
    facet_wrap(~Rs_type, ncol = 2) +
    labs(x = "Study midyear", y = "Proportion") +
    PTs + scale_fill_brewer(palette = "Set2") + scale_y_continuous(labels = scales::percent_format())

ggsave(p_lat_year_hist, filename = paste0(out_dir, "03.0_Latitude_year_histogram.tiff"), width = 14, height = 7, units = "cm", dpi = 600)
ggsave(p_lat_year_freqpoly, filename = paste0(out_dir, "03.1_Latitude_year_freqpoly_density.tiff"), width = 14, height = 7, units = "cm", dpi = 600)

