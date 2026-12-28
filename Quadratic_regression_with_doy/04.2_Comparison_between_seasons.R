library(dplyr)
library(rstatix)
library(ggplot2)

# 1. Processing Data ====
dt_warming <- read.csv('./1_data_preprocess/2-input_data/2_warming_experiment/0-warming_matched_2608.csv') %>%
  filter(Biome != "Desert") %>%
  # Filter sites containing both seasons
  group_by(site_ID) %>%
  filter(all(c("Growing", "NonGrowing") %in% Season)) %>%
  ungroup() %>%
  # Calculate ratios and filter
  mutate(Ratio = ((Rs_rate_mean.x - Rs_rate_mean.y) / Rs_rate_mean.y) * 100) %>%
  filter(Warming_tmp_mean > 0) %>%
  mutate(Ratio_rel = Ratio / Warming_tmp_mean) %>%
  filter(!is_outlier(Ratio_rel, coef = 3)) %>%
  mutate(Season = factor(Season, levels = c("Growing", "NonGrowing"))) %>%
  drop_na(Ratio_rel)

write.csv(dt_warming, '7_Quadratic_regression_with_DOY/2-Change_comparison_between_seasons_2608.csv', row.names = FALSE)


# 2. Statistics for Labeling ====
# Calculate means and percentage increase
means <- tapply(dt_warming$Ratio_rel, dt_warming$Season, mean)
pct_increase <- (means["NonGrowing"] - means["Growing"]) / means["Growing"] * 100
label_inc <- sprintf("Relative increase in non-growing season: %.1f%%", pct_increase)

# Significance test
stat_test <- dt_warming %>% wilcox_test(Ratio_rel ~ Season) %>% add_significance()
p_signif <- stat_test$p.signif[1]

# Plot limits
y_max <- max(dt_warming$Ratio_rel)
y_rng <- diff(range(dt_warming$Ratio_rel))
if (y_rng == 0) y_rng <- 1
y_line <- y_max + 0.05 * y_rng
y_text <- y_line + 0.02 * y_rng

# 3. Plotting ====
library(ggtext)
windows(7,5)
set.seed(123) # Fix jitter position
p_box <- ggplot(dt_warming, aes(x = Season, y = Ratio_rel, color = Season)) +
  stat_boxplot(geom = "errorbar", width = 0.2) +
  geom_boxplot(width = 0.45, fill = NA, outlier.shape = NA) +
  geom_jitter(width = 0.16, alpha = 0.4, size = 1) +
  stat_summary(fun = mean, geom = "point", shape = 24, size = 1.5, fill = "white") +
  # Annotation lines
  annotate("segment", x = c(1, 1, 2), xend = c(1, 2, 2),
           y = c(y_line - 0.02*y_rng, y_line, y_line - 0.02*y_rng),
           yend = y_line, linewidth = 0.4) +
  annotate("text", x = 1.5, y = y_text, label = p_signif, size = 3) +
  annotate("text", x = -Inf, y = Inf, label = label_inc, hjust = -0.05, vjust = 1.8, size = 3) +
  scale_color_manual(values = c("Growing" = "#0072B2", "NonGrowing" = "#886494")) +
  scale_x_discrete(labels = c("Growing season", "Non-growing season")) +
  scale_y_continuous(breaks = seq(-50, 100, by = 50), limits = c(-75,110))+
  labs(x = NULL, y = "<i>R</i><sub>s</sub> change by warming (%)") +
  theme(
    panel.background = element_blank(),
    panel.grid = element_blank(),
    panel.border = element_rect(colour = "black", fill = NA, linewidth = 0.5),
    axis.text = element_text(size = 9, color = "black"),
    axis.title.y = element_markdown(size = 10, color = "black"),
    axis.title.x = element_text(size = 10, color = "black"),
    legend.position = "none")

ggsave('7_Quadratic_regression_with_DOY/01_results/01_fig_s7_2608.tiff', p_box, dpi = 300, width = 10, height = 9, unit = "cm")
ggsave('7_Quadratic_regression_with_DOY/01_results/01_fig_s7_2608.pdf', p_box, dpi = 300, width = 10, height = 9, unit = "cm")
