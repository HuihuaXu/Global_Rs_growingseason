library(dplyr)
library(ggplot2)
library(patchwork)
source('./0_Function_plot.R')
output_path <- './6-Multivariate_linear_model/04_Climatic_regressions/wc_2609/'
dir.create(output_path, recursive = TRUE)


# 1. Input ====
dt_climatic <- read.csv('1_data_preprocess/2-input_data/6_climatic_data/2609/Time_Series_UniqueSites_Full_wc.csv')
colnames(dt_climatic)
# Use the same sites in every year and in all six temperature series.
tmp_years <- 1980:2020
tmp_vars <- c("TMP_Y", "TMP_Gs", "TMP_NGs", "TMP_Y_ano", "TMP_Gs_ano", "TMP_NGs_ano")
tmp_candidates <- dt_climatic %>% filter(Year %in% tmp_years)
if (anyNA(tmp_candidates$Site_ID) || anyDuplicated(tmp_candidates[c("Site_ID", "Year")])) {
  stop("Temperature analysis requires one record per Site_ID and Year, with non-missing Site_ID.")
}
dt_TMP <- tmp_candidates %>%
  mutate(.tmp_complete = if_all(all_of(tmp_vars), ~ is.finite(.x))) %>%
  group_by(Site_ID) %>%
  filter(n_distinct(Year) == length(tmp_years), all(.tmp_complete)) %>%
  ungroup() %>%
  select(-.tmp_complete) %>%
  arrange(Site_ID, Year)
if (nrow(dt_TMP) == 0L) stop("No sites have complete temperature data for all target years.")
# Check that every year contains the identical retained site set.
tmp_site_counts <- dt_TMP %>% count(Year, name = "Sites")
stopifnot(nrow(tmp_site_counts) == length(tmp_years),
          all(tmp_site_counts$Sites == n_distinct(dt_TMP$Site_ID)))
print(tmp_site_counts, n = length(tmp_years))
dt_PRE <- dt_climatic %>% filter(!is.na(PRE_Y) & !is.na(PRE_Y_ano))
dt_NDVI <- dt_climatic %>% filter(NDVI >= 0 & !is.na(NDVI_ano))
nrow(dt_TMP) / 41
### average over sites
dt_average <- dt_climatic %>%
  group_by(Year) %>%
  summarise(TMP_Y_mean = mean(TMP_Y, na.rm = TRUE), TMP_Y_sd = sd(TMP_Y, na.rm = TRUE),
            TMP_Gs_mean = mean(TMP_Gs, na.rm = TRUE), TMP_Gs_sd = sd(TMP_Gs, na.rm = TRUE),
            TMP_NGs_mean = mean(TMP_NGs, na.rm = TRUE), TMP_NGs_sd = sd(TMP_NGs, na.rm = TRUE),
            TMP_Y_ano_mean = mean(TMP_Y_ano, na.rm = TRUE), TMP_Y_ano_sd = sd(TMP_Y_ano, na.rm = TRUE),
            TMP_Gs_ano_mean = mean(TMP_Gs_ano, na.rm = TRUE), TMP_Gs_ano_sd = sd(TMP_Gs_ano, na.rm = TRUE),
            TMP_NGs_ano_mean = mean(TMP_NGs_ano, na.rm = TRUE), TMP_NGs_ano_sd = sd(TMP_NGs_ano, na.rm = TRUE),
            PRE_Y_mean = mean(PRE_Y, na.rm = TRUE), PRE_Y_sd = sd(PRE_Y, na.rm = TRUE),
            PRE_Gs_mean = mean(PRE_Gs, na.rm = TRUE), PRE_Gs_sd = sd(PRE_Gs, na.rm = TRUE),
            PRE_NGs_mean = mean(PRE_NGs, na.rm = TRUE), PRE_NGs_sd = sd(PRE_NGs, na.rm = TRUE),
            PRE_Y_ano_mean = mean(PRE_Y_ano, na.rm = TRUE), PRE_Y_ano_sd = sd(PRE_Y_ano, na.rm = TRUE),
            PRE_Gs_ano_mean = mean(PRE_Gs_ano, na.rm = TRUE), PRE_Gs_ano_sd = sd(PRE_Gs_ano, na.rm = TRUE),
            PRE_NGs_ano_mean = mean(PRE_NGs_ano, na.rm = TRUE), PRE_NGs_ano_sd = sd(PRE_NGs_ano, na.rm = TRUE),
            NDVI_mean = mean(NDVI[NDVI >= 0], na.rm = TRUE), NDVI_sd = sd(NDVI[NDVI >= 0], na.rm = TRUE),
            NDVI_ano_mean = mean(NDVI_ano, na.rm = TRUE), NDVI_ano_sd = sd(NDVI_ano, na.rm = TRUE)) %>%
  ungroup()
# Replace temperature summaries with the same balanced sample used by the models.
# Precipitation and NDVI retain their existing sample definitions.
dt_TMP_average <- dt_TMP %>%
  group_by(Year) %>%
  summarise(across(all_of(tmp_vars), list(mean = ~ mean(.x), sd = ~ sd(.x)),
                   .names = "{.col}_{.fn}"), .groups = "drop")
dt_average <- dt_average %>%
  select(-starts_with("TMP_")) %>%
  left_join(dt_TMP_average, by = "Year") %>%
  arrange(Year)

### calculate differences over the period
diff_TMP_NGs <- dt_average$TMP_NGs_mean[41] - dt_average$TMP_NGs_mean[1]
diff_TMP_Gs <- dt_average$TMP_Gs_mean[41] - dt_average$TMP_Gs_mean[1]
diff_TMP_Y <- dt_average$TMP_Y_mean[41] - dt_average$TMP_Y_mean[1]
diff_TMP_season <- diff_TMP_NGs - diff_TMP_Gs

diff_TMP_NGs_ano <- dt_average$TMP_NGs_ano_mean[41] - dt_average$TMP_NGs_ano_mean[1]
diff_TMP_Gs_ano <- dt_average$TMP_Gs_ano_mean[41] - dt_average$TMP_Gs_ano_mean[1]
diff_TMP_Y_ano <- dt_average$TMP_Y_ano_mean[41] - dt_average$TMP_Y_ano_mean[1]
diff_TMP_season_ano <- diff_TMP_NGs_ano - diff_TMP_Gs_ano

diff_PRE_Y <- dt_average$PRE_Y_mean[41] - dt_average$PRE_Y_mean[1]
diff_PRE_NGs <- dt_average$PRE_NGs_mean[41] - dt_average$PRE_NGs_mean[1]
diff_PRE_Gs <- dt_average$PRE_Gs_mean[41] - dt_average$PRE_Gs_mean[1]
diff_PRE_season <- diff_PRE_NGs - diff_PRE_Gs

diff_PRE_Y_ano <- dt_average$PRE_Y_ano_mean[41] - dt_average$PRE_Y_ano_mean[1]
diff_PRE_NGs_ano <- dt_average$PRE_NGs_ano_mean[41] - dt_average$PRE_NGs_ano_mean[1]
diff_PRE_Gs_ano <- dt_average$PRE_Gs_ano_mean[41] - dt_average$PRE_Gs_ano_mean[1]
diff_PRE_season_ano <- diff_PRE_NGs_ano - diff_PRE_Gs_ano

diff_NDVI <- dt_average$NDVI_mean[41] - dt_average$NDVI_mean[3]
diff_NDVI_ano <- dt_average$NDVI_ano_mean[41] - dt_average$NDVI_ano_mean[3]


# 2. Statistical model ====
### TMP
lm_TMP_Y <- lm(TMP_Y ~ Year, data = dt_TMP)
lm_TMP_Gs <- lm(TMP_Gs ~ Year, data = dt_TMP)
lm_TMP_NGs <- lm(TMP_NGs ~ Year, data = dt_TMP)
lm_TMP_Y_ano <- lm(TMP_Y_ano ~ Year, data = dt_TMP)
lm_TMP_Gs_ano <- lm(TMP_Gs_ano ~ Year, data = dt_TMP)
lm_TMP_NGs_ano <- lm(TMP_NGs_ano ~ Year, data = dt_TMP)
summary_TMP_Y <- summary(lm_TMP_Y)
summary_TMP_Gs <- summary(lm_TMP_Gs)
summary_TMP_NGs <- summary(lm_TMP_NGs)
summary_TMP_Y_ano <- summary(lm_TMP_Y_ano)
summary_TMP_Gs_ano <- summary(lm_TMP_Gs_ano)
summary_TMP_NGs_ano <- summary(lm_TMP_NGs_ano)
### PRE
lm_PRE_Y <- lm(PRE_Y ~ Year, data = dt_PRE)
lm_PRE_Gs <- lm(PRE_Gs ~ Year, data = dt_PRE)
lm_PRE_NGs <- lm(PRE_NGs ~ Year, data = dt_PRE)
lm_PRE_Y_ano <- lm(PRE_Y_ano ~ Year, data = dt_PRE)
lm_PRE_Gs_ano <- lm(PRE_Gs_ano ~ Year, data = dt_PRE)
lm_PRE_NGs_ano <- lm(PRE_NGs_ano ~ Year, data = dt_PRE)
summary_PRE_Y <- summary(lm_PRE_Y)
summary_PRE_Gs <- summary(lm_PRE_Gs)
summary_PRE_NGs <- summary(lm_PRE_NGs)
summary_PRE_Y_ano <- summary(lm_PRE_Y_ano)
summary_PRE_Gs_ano <- summary(lm_PRE_Gs_ano)
summary_PRE_NGs_ano <- summary(lm_PRE_NGs_ano)
### NDVI
lm_NDVI <- lm(NDVI ~ Year, data = dt_NDVI)
lm_NDVI_ano <- lm(NDVI_ano ~ Year, data = dt_NDVI)
summary_NDVI <- summary(lm_NDVI)
summary_NDVI_ano <- summary(lm_NDVI_ano)


# 3. Plot ====
windows(7,5)
### Theme setting ----
PTs = theme(axis.text   = element_text(size=7,colour = "black"), axis.title  = element_text(size=7, colour = "black"),
            axis.ticks = element_line(linewidth=0.3), axis.ticks.length = unit(0.05, "cm"),
            plot.title = element_text(size = 7, colour = "black"),
            panel.background=element_blank(),
            panel.grid.major = element_blank(),
            panel.grid.minor = element_blank(),
            panel.border = element_rect(colour = "black", fill=NA, linewidth=0.5),
            legend.position = "none",
            plot.margin = margin(0.1,0.1,0.1,0.1, "cm"))
### Plotting ----
p_TMP_Y_ano <- ggplot(dt_TMP, aes(x = Year, y = TMP_Y_ano)) +
  geom_point(alpha = 0.6, size = 0.5, stroke = 0.1, color = "#fbbdbf") +
  geom_errorbar(aes(ymin=TMP_Y_ano - TMP_Y_ano_sd, ymax=TMP_Y_ano + TMP_Y_ano_sd), linewidth=0.2, width=0.5, color = "#fbbdbf") +
  geom_smooth(method = 'lm', color = '#f9aeb0', fill = '#fce3e4', linetype = get_line_type(summary_TMP_Y_ano, "Year")) +
  annotate("text", x = -Inf, y = Inf, label = get_stat_label(summary_TMP_Y_ano, "Year"), hjust = -0.1, vjust = c(1.5, 3), size = 2.5, parse = TRUE) + 
  scale_x_continuous(breaks = seq(1980, 2020, by = 10), limits = c(1979, 2021)) +
  labs(x = 'Year', y = 'Δ TMP_Y (°C)') +
  PTs

p_TMP_Gs_ano <- ggplot(dt_TMP, aes(x = Year, y = TMP_Gs_ano)) +
  geom_point(alpha = 0.6, size = 0.5, stroke = 0.1, color = "#ef999b") +
  geom_smooth(method = 'lm', color = '#ee8386', fill = '#f4a3a6', linetype = get_line_type(summary_TMP_Gs_ano, "Year")) +
  annotate("text", x = -Inf, y = Inf, label = get_stat_label(summary_TMP_Gs_ano, "Year"), hjust = -0.1,vjust = c(1.5, 3), size = 2.5, parse = TRUE) + 
  scale_x_continuous(breaks = seq(1980, 2020, by = 10), limits = c(1979, 2021)) +
  labs(x = 'Year', y = 'Δ Temperature in growing season (°C)') +
  PTs

p_TMP_NGs <- ggplot(dt_TMP, aes(x = Year, y = TMP_NGs_ano)) +
  geom_point(alpha = 0.6, size = 0.5, stroke = 0.1, color = "#d95f62") +
  geom_smooth(method = 'lm', color = '#c44e52', fill = '#eba0a3', linetype = get_line_type(summary_TMP_NGs, "Year")) +
  annotate("text", x = -Inf, y = Inf, label = get_stat_label(summary_TMP_NGs, "Year"), hjust = -0.1,vjust = c(1.5, 3), size = 2.5, parse = TRUE) + 
  scale_x_continuous(breaks = seq(1980, 2020, by = 10), limits = c(1979, 2021)) +
  labs(x = 'Year', y = 'Temperature in non-growing season (°C)') +
  PTs
p_tmp <- (p_TMP_Y_ano | p_TMP_Gs_ano | p_TMP_NGs) + plot_annotation(tag_levels = 'a') &
          theme(plot.tag = element_text(size = 10, face = 'bold'), plot.tag.position = c(0.02, 0.98),
                plot.margin = margin(t=0.1,l=0.1,b=0.1,r=0.1, "cm"))
ggsave(paste0(output_path, 'TMP_Full.tiff'), p_tmp, width = 14, height = 4.5, units = 'cm', dpi = 600)

p_PRE_Y_ano <- ggplot(dt_MAP, aes(x = Year, y = MAP_ano)) +
  geom_point(alpha = 0.6, size = 0.5, stroke = 0.1, color = "#60b1f4") +
  geom_smooth(method = 'lm', color = '#43A3EF', fill = '#8cc4f3', linetype = get_line_type(summary_MAP_ano, "Year")) +
  annotate("text", x = -Inf, y = Inf, label = get_stat_label(summary_MAP_ano, "Year"), hjust = -0.1, vjust = c(1.5, 3), size = 2.5, parse = TRUE) + 
  scale_x_continuous(breaks = seq(1980, 2020, by = 10), limits = c(1979, 2021)) +
  labs(x = 'Year', y = 'Δ PRE_Y (mm)') +
  PTs

p_NDVI_ano <- ggplot(dt_NDVI, aes(x = Year, y = NDVI_ano)) +
  geom_point(alpha = 0.6, size = 0.5, stroke = 0.1, color = "#74c476") +
  geom_smooth(method = 'lm', color = '#64b067', fill = '#c7e9c0', linetype = get_line_type(summary_NDVI_ano, "Year")) +
  annotate("text", x = -Inf, y = Inf, label = get_stat_label(summary_NDVI_ano, "Year"), hjust = -0.1,vjust = c(1.5, 3), size = 2.5, parse = TRUE) + 
  scale_x_continuous(breaks = seq(1980, 2020, by = 10), limits = c(1979, 2021)) +
  labs(x = 'Year', y = 'Δ NDVI') +
  PTs

# 4. Sum up plots ====
p_all <- (p_MAT | p_MAP | p_NDVI) + plot_annotation(tag_levels = 'a') &
          theme(plot.tag = element_text(size = 10, face = 'bold'), plot.tag.position = c(0.02, 0.98),
                plot.margin = margin(t=0.1,l=0.1,b=0.1,r=0.1, "cm"))
ggsave(paste0(output_path, 'Climatic_factors_vs_Year_all_Full.tiff'), p_all, width = 14, height = 4.5, units = 'cm', dpi = 600)


# 5. plot of average climatic factors over years ====
## 5.1. Statistical model ----
lm_TMP_Y_avg <- lm(TMP_Y_mean ~ Year, data = dt_average)
lm_PRE_Y_avg <- lm(PRE_Y_mean ~ Year, data = dt_average)
lm_NDVI_avg <- lm(NDVI_mean ~ Year, data = dt_average)
lm_TMP_Gs_avg <- lm(TMP_Gs_mean ~ Year, data = dt_average)
lm_PRE_Gs_avg <- lm(PRE_Gs_mean ~ Year, data = dt_average)
lm_TMP_NGs_avg <- lm(TMP_NGs_mean ~ Year, data = dt_average)
lm_PRE_NGs_avg <- lm(PRE_NGs_mean ~ Year, data = dt_average)
lm_TMP_Y_ano_avg <- lm(TMP_Y_ano_mean ~ Year, data = dt_average)
lm_PRE_Y_ano_avg <- lm(PRE_Y_ano_mean ~ Year, data = dt_average)
lm_NDVI_ano_avg <- lm(NDVI_ano_mean ~ Year, data = dt_average)
lm_TMP_Gs_ano_avg <- lm(TMP_Gs_ano_mean ~ Year, data = dt_average)
lm_PRE_Gs_ano_avg <- lm(PRE_Gs_ano_mean ~ Year, data = dt_average)
lm_TMP_NGs_ano_avg <- lm(TMP_NGs_ano_mean ~ Year, data = dt_average)
lm_PRE_NGs_ano_avg <- lm(PRE_NGs_ano_mean ~ Year, data = dt_average)
summary_TMP_Y_avg <- summary(lm_TMP_Y_avg)
summary_PRE_Y_avg <- summary(lm_PRE_Y_avg)
summary_NDVI_avg <- summary(lm_NDVI_avg)
summary_TMP_Gs_avg <- summary(lm_TMP_Gs_avg)
summary_PRE_Gs_avg <- summary(lm_PRE_Gs_avg)
summary_TMP_NGs_avg <- summary(lm_TMP_NGs_avg)
summary_PRE_NGs_avg <- summary(lm_PRE_NGs_avg)
summary_TMP_Y_ano_avg <- summary(lm_TMP_Y_ano_avg)
summary_PRE_Y_ano_avg <- summary(lm_PRE_Y_ano_avg)
summary_NDVI_ano_avg <- summary(lm_NDVI_ano_avg)
summary_TMP_Gs_ano_avg <- summary(lm_TMP_Gs_ano_avg)
summary_PRE_Gs_ano_avg <- summary(lm_PRE_Gs_ano_avg)
summary_TMP_NGs_ano_avg <- summary(lm_TMP_NGs_ano_avg)
summary_PRE_NGs_ano_avg <- summary(lm_PRE_NGs_ano_avg)

## 5.2. Plotting ----
windows(7,5)
p_TMP_Y_ano_avg <- ggplot(dt_average, aes(x = Year, y = TMP_Y_ano_mean)) +
geom_point( size = 0.5, color = "#ef999b") +
geom_errorbar(aes(ymin=TMP_Y_ano_mean - TMP_Y_ano_sd, ymax=TMP_Y_ano_mean + TMP_Y_ano_sd), linewidth = 0.2, width=0.5, color = "#ef999b") +
geom_smooth(method = 'lm', color = '#ee8386', fill = '#f4a3a6', linetype = get_line_type(summary_TMP_Y_ano_avg, "Year"), linewidth = 0.8) +
annotate("text", x = -Inf, y = Inf, label = get_stat_label(summary_TMP_Y_ano_avg, "Year"), hjust = -0.1,vjust = c(1.5, 3), size = 2.5, parse = TRUE) + 
scale_x_continuous(breaks = seq(1980, 2020, by = 10), limits = c(1979, 2021)) +
labs(x = 'Year', y = 'Annual\ntemperature anomaly (°C)') +
PTs

p_TMP_Gs_ano_avg <- ggplot(dt_average, aes(x = Year, y = TMP_Gs_ano_mean)) +
geom_point( size = 0.5, color = "#e06b6e") +
geom_errorbar(aes(ymin=TMP_Gs_ano_mean - TMP_Gs_ano_sd, ymax=TMP_Gs_ano_mean + TMP_Gs_ano_sd), linewidth = 0.2, width=0.5, color = "#e06b6e") +
geom_smooth(method = 'lm', color = '#cf585b', fill = '#edb3b5', linetype = get_line_type(summary_TMP_Gs_ano_avg, "Year"), linewidth = 0.8) +
annotate("text", x = -Inf, y = Inf, label = get_stat_label(summary_TMP_Gs_ano_avg, "Year"), hjust = -0.1,vjust = c(1.5, 3), size = 2.5, parse = TRUE) + 
scale_x_continuous(breaks = seq(1980, 2020, by = 10), limits = c(1979, 2021)) +
labs(x = 'Year', y = 'Growing-season\ntemperature anomaly (°C)') +
PTs

p_TMP_NGs_ano_avg <- ggplot(dt_average, aes(x = Year, y = TMP_NGs_ano_mean)) +
geom_point( size = 0.5, color = "#c43d40") +
geom_errorbar(aes(ymin=TMP_NGs_ano_mean - TMP_NGs_ano_sd, ymax=TMP_NGs_ano_mean + TMP_NGs_ano_sd), linewidth=0.2, width=0.5, color = "#c43d40") +
geom_smooth(method = 'lm', color = '#ab2629', fill = '#e09496', linetype = get_line_type(summary_TMP_NGs_ano_avg, "Year"), linewidth = 0.8) +
annotate("text", x = -Inf, y = Inf, label = get_stat_label(summary_TMP_NGs_ano_avg, "Year"), hjust = -0.1,vjust = c(1.5, 3), size = 2.5, parse = TRUE) + 
scale_x_continuous(breaks = seq(1980, 2020, by = 10), limits = c(1979, 2021)) +
labs(x = 'Year', y = 'Non-growing season\ntemperature anomaly (°C)') +
PTs
### Sum plots
p_TMP <- (p_TMP_Y_ano_avg|p_TMP_Gs_ano_avg|p_TMP_NGs_ano_avg) + plot_annotation(tag_levels = 'a') &
    theme(plot.tag = element_text(size = 10, face = 'bold'), plot.tag.position = c(0.02, 0.98),
          plot.margin = margin(t=0.1,l=0.1,b=0.1,r=0.1, "cm"))
ggsave(paste0(output_path, '0_fig_s6.tiff'), p_TMP, width = 14, height = 4.5, units = 'cm', dpi = 600, compression = 'lzw')
ggsave(paste0(output_path, '0_fig_s6.pdf'), p_TMP, width = 14, height = 4.5, units = 'cm', dpi = 600)

## NDVI_ano ~ Year ----
p_NDVI_ano_avg <- ggplot(dt_average, aes(x = Year, y = NDVI_ano_mean)) +
geom_point( size = 0.8, color = "#74c476") +
geom_errorbar(aes(ymin=NDVI_ano_mean - NDVI_ano_sd, ymax=NDVI_ano_mean + NDVI_ano_sd), linewidth=0.5, width=0.8, color = "#74c476") +
geom_smooth(method = 'lm', color = '#64b067', fill = '#c7e9c0', linetype = get_line_type(summary_NDVI_ano_avg, "Year"), linewidth = 1) +
annotate("text", x = -Inf, y = Inf, label = get_stat_label(summary_NDVI_ano_avg, "Year"), hjust = -0.1,vjust = c(1.5, 3), size = 3, parse = TRUE) + 
scale_x_continuous(breaks = seq(1980, 2020, by = 10), limits = c(1979, 2021)) +
labs(x = 'Year', y = 'NDVI anomaly') + PTs + theme(axis.title = element_text(size=9), axis.text = element_text(size=9))

ggsave(paste0(output_path, '02.10_fig_s10.tiff'), p_NDVI_ano_avg, width = 9, height = 8, units = 'cm', dpi = 600, compression = 'lzw')
ggsave(paste0(output_path, '02.10_fig_s10.pdf'), p_NDVI_ano_avg, width = 9, height = 8, units = 'cm')  

