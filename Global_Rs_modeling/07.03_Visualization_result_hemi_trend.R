library(dplyr)
library(terra)
library(ggplot2)
library(tidyr)
library(ggtext)
library(ggbreak)

output_path <- "./10-1_Global_Rs_Modeling_WC/05_figures/260711_final_8020/"
dir.create(output_path, recursive = TRUE, showWarnings = FALSE)
  
# 1. Load inputs ====
pred_dir_annual <- "./10-1_Global_Rs_Modeling_WC/04_Global_Predict/260715/Pred_annual_onlyNDVI/"
pred_dir_gs <- "./10-1_Global_Rs_Modeling_WC/04_Global_Predict/260716/Pred_gsyr_onlyNDVI/"
pred_dir_ngs <- "./10-1_Global_Rs_Modeling_WC/04_Global_Predict/260716/Pred_ngs_onlyNDVI/"
grid_template_path <- "./10-1_Global_Rs_Modeling_WC/03_Global_Mapping/260701_full/Global_Grid_1982.rds"
year_start <- 1980
year_end <- 2020
years_40yr <- year_start:year_end

template_df <- readRDS(grid_template_path) %>% dplyr::filter(!is.na(LC_type))
r_template <- terra::rast(res = 0.05, xmin = -180, xmax = 180, ymin = -90, ymax = 90, crs = "OGC:CRS84")
cell_area <- terra::cellSize(r_template, unit = "km")
grid_area <- template_df %>%
  dplyr::mutate(Longitude = round(Longitude, 3), Latitude = round(Latitude, 3),
                Grid_area_km2 = terra::extract(cell_area, cbind(Longitude, Latitude))[, 1],
                Grid_area_m2 = Grid_area_km2 * 1e6,
                Hemisphere = ifelse(Latitude >= 0, "North", "South")) %>%
  dplyr::filter(!is.na(Grid_area_km2)) %>%
  dplyr::select(Longitude, Latitude, Grid_area_km2, Grid_area_m2, Hemisphere) %>%
  dplyr::distinct(Longitude, Latitude, .keep_all = TRUE) %>%
  tidyr::drop_na(Longitude, Latitude, Grid_area_km2, Grid_area_m2)

# 2. Helpers ====
load_pred_year <- function(pred_dir, year, grid_area_df) {
  readRDS(file.path(pred_dir, paste0("Rs_pred_", year, ".rds"))) %>%
    dplyr::rename(Longitude = 1, Latitude = 2) %>%
    dplyr::transmute(Longitude = round(Longitude, 3), Latitude = round(Latitude, 3),
                     Rs_pred_mean, Rs_pred_sd_model) %>%
    dplyr::inner_join(grid_area_df, by = c("Longitude", "Latitude"))
}

process_yearly_hemi <- function(years) {
  cat("Processing hemisphere yearly trends:", min(years), "-", max(years), "\n")
  dplyr::bind_rows(lapply(years, function(yr) {
    cat("  Year:", yr, "\n")
    ann <- load_pred_year(pred_dir_annual, yr, grid_area) %>%
      dplyr::select(Longitude, Latitude, Grid_area_m2, Grid_area_km2, Hemisphere,
                    Rs_Ann = Rs_pred_mean, SD_Ann = Rs_pred_sd_model)
    gs <- load_pred_year(pred_dir_gs, yr, grid_area) %>%
      dplyr::select(Longitude, Latitude, Rs_GS = Rs_pred_mean, SD_GS = Rs_pred_sd_model)
    ann %>% dplyr::inner_join(gs, by = c("Longitude", "Latitude")) %>%
      dplyr::mutate(Rs_NGS = Rs_Ann - Rs_GS, SD_NGS = sqrt(SD_Ann^2 + SD_GS^2)) %>%
      dplyr::group_by(Hemisphere) %>%
      dplyr::summarise(Year = yr,
                       Annual_PgC = sum(Rs_Ann * Grid_area_m2, na.rm = TRUE) * 1e-15,
                       Gs_PgC = sum(Rs_GS * Grid_area_m2, na.rm = TRUE) * 1e-15,
                       NGs_PgC = sum(Rs_NGS * Grid_area_m2, na.rm = TRUE) * 1e-15,
                       Annual_SD_PgC = sum(SD_Ann * Grid_area_m2, na.rm = TRUE) * 1e-15,
                       Gs_SD_PgC = sum(SD_GS * Grid_area_m2, na.rm = TRUE) * 1e-15,
                       NGs_SD_PgC = sum(SD_NGS * Grid_area_m2, na.rm = TRUE) * 1e-15,
                       .groups = "drop")
  }))
}

get_stat_label_md <- function(model_summary, var_name) {
  coefs <- model_summary$coefficients
  if (!var_name %in% rownames(coefs)) return("")
  format_value <- function(value, digits) sub("^-", "\u2212", formatC(value, format = "f", digits = digits))
  p_val <- coefs[var_name, "Pr(>|t|)"]
  p_text <- if (p_val < 0.001) "<i>P</i> < 0.001" else paste0("<i>P</i> = ", format_value(p_val, 3))
  Label = paste0("slope = ", format_value(coefs[var_name, "Estimate"], 3), ", ", p_text)
  df_text = data.frame(Label = Label)
  return(df_text)
}

# 3. Plot settings ====
library(ggtext)
PTs <- theme(panel.grid = element_blank(), panel.background = element_blank(),
             panel.border = element_rect(color = "black", fill = NA, linewidth = 0.5),
             axis.ticks = element_line(linewidth = 0.3, color = "black"),
             axis.ticks.length = unit(0.05, "cm"),
             axis.text = element_markdown(size = 6, color = "black"),
             axis.title = element_markdown(size = 6, color = "black", hjust = 0.5),
             plot.title = element_markdown(size = 6, hjust = 0.5, color = "black", margin = margin(b = 0.1)),
             legend.title = element_markdown(size = 6),
             legend.text = element_text(size = 6),
             plot.margin = margin(0.1, 0.1, 0.1, 0.1, "cm"))

# 4. Hemisphere trends of global annual totals ====
hemi_trend <- process_yearly_hemi(years_40yr)
trend_long <- hemi_trend %>%
  dplyr::select(Year, Hemisphere, Annual_PgC, Gs_PgC, NGs_PgC, Annual_SD_PgC, Gs_SD_PgC, NGs_SD_PgC) %>%
  tidyr::pivot_longer(cols = c(Annual_PgC, Gs_PgC, NGs_PgC, Annual_SD_PgC, Gs_SD_PgC, NGs_SD_PgC),
                      names_to = c("Type", ".value"), names_pattern = "(Annual|Gs|NGs)_(PgC|SD_PgC)") %>%
  dplyr::mutate(Type = dplyr::recode(Type, Annual = "Annual", Gs = "Growing Season", NGs = "Non-growing Season"),
                Type = factor(Type, levels = c("Annual", "Growing Season", "Non-growing Season")),
                Hemisphere = factor(Hemisphere, levels = c("North", "South")))
write.csv(trend_long, file.path(output_path, "Rs_pgC_trend_hemi.csv"), row.names = FALSE)

PTs_trend <- PTs + theme(legend.position = c(0.98, 0.02), legend.justification = c(1, 0),
                         legend.background = element_blank(), legend.key = element_blank(),
                         legend.title = element_blank(), legend.text = element_text(size = 5.5),
                         legend.key.height = unit(0.18, "cm"), legend.spacing.y = unit(0, "cm"),
                         legend.margin = margin(0, 0, 0, 0))
hemi_colors <- c("North" = "#a63603", "South" = "#fb6824")
hemi_colors_gs <- c("North" = "#1a61a0", "South" = "#66a7de")
hemi_colors_ngs <- c("North" = "#6f3a8f", "South" = "#b48acb")

data_ann_all <- trend_long %>% dplyr::filter(Type == "Annual") %>%
  dplyr::mutate(Hemisphere = factor(Hemisphere, levels = c("North", "South")))
data_gs_all <- trend_long %>% dplyr::filter(Type == "Growing Season") %>%
  dplyr::mutate(Hemisphere = factor(Hemisphere, levels = c("North", "South")))
data_ngs_all <- trend_long %>% dplyr::filter(Type == "Non-growing Season") %>%
  dplyr::mutate(Hemisphere = factor(Hemisphere, levels = c("North", "South")))

summary_ann_n <- summary(lm(PgC ~ Year, data = dplyr::filter(data_ann_all, Hemisphere == "North")))
summary_ann_s <- summary(lm(PgC ~ Year, data = dplyr::filter(data_ann_all, Hemisphere == "South")))
summary_gs_n <- summary(lm(PgC ~ Year, data = dplyr::filter(data_gs_all, Hemisphere == "North")))
summary_gs_s <- summary(lm(PgC ~ Year, data = dplyr::filter(data_gs_all, Hemisphere == "South")))
summary_ngs_n <- summary(lm(PgC ~ Year, data = dplyr::filter(data_ngs_all, Hemisphere == "North")))
summary_ngs_s <- summary(lm(PgC ~ Year, data = dplyr::filter(data_ngs_all, Hemisphere == "South")))
windows(7,5)
p_ann <- ggplot(data_ann_all, aes(x = Year, y = PgC, group = Hemisphere)) +
  geom_ribbon(aes(ymin = PgC - SD_PgC, ymax = PgC + SD_PgC, fill = Hemisphere), alpha = 0.12) +
  geom_line(aes(color = Hemisphere), linewidth = 0.5) +
  geom_richtext(data = get_stat_label_md(summary_ann_n, "Year"), aes(x = -Inf, y = Inf, label = Label),
                inherit.aes = FALSE, hjust = -0.05, vjust = 1.5, size = 2, color = hemi_colors["North"],
                fill = NA, label.color = NA, label.padding = unit(0, "pt")) +
  geom_richtext(data = get_stat_label_md(summary_ann_s, "Year"), aes(x = -Inf, y = Inf, label = Label),
                inherit.aes = FALSE, hjust = -0.05, vjust = 3, size = 2, color = hemi_colors["South"],
                fill = NA, label.color = NA, label.padding = unit(0, "pt")) +
  scale_color_manual(values = hemi_colors) + scale_fill_manual(values = hemi_colors, guide = "none") +
  guides(color = guide_legend(override.aes = list(fill = NA, alpha = 1, linewidth = 0.8), keyheight = unit(0.18, "cm"))) +
  labs(y = "Annual <i>R</i><sub>s</sub><br>(Pg C yr<sup>-1</sup>)", x = "Year") +
  scale_y_continuous(limits = c(31, 66)) +
  scale_y_break(c(38, 54), scales = "fixed", ticklabels = c(54, 58, 62, 66), expand = expansion(add = c(0, 0)), space = 0.1) +
  scale_x_continuous(limits = c(1980, 2020), breaks = seq(1980, 2020, 10)) +
  PTs_trend + theme(axis.text.y.right = element_blank(), axis.ticks.y.right = element_blank(), 
                    axis.title.y = element_markdown(size = 6, lineheight = 0.9, colour = "black", hjust = 0.5, angle = 90))
ggsave(file.path(output_path, "03.2_Rs_ann_trend_hemi.tiff"), p_ann, width = 5, height = 6, units = "cm", dpi = 600)
ggsave(file.path(output_path, "03.2_Rs_ann_trend_hemi.pdf"), p_ann, width = 5, height = 6, units = "cm", dpi = 600)

p_gs <- ggplot(data_gs_all, aes(x = Year, y = PgC, group = Hemisphere)) +
  geom_ribbon(aes(ymin = PgC - SD_PgC, ymax = PgC + SD_PgC, fill = Hemisphere), alpha = 0.12) +
  geom_line(aes(color = Hemisphere), linewidth = 0.5) +
  geom_richtext(data = get_stat_label_md(summary_gs_n, "Year"), aes(x = -Inf, y = Inf, label = Label),
                inherit.aes = FALSE, hjust = -0.05, vjust = 1.5, size = 2, color = hemi_colors_gs["North"],
                fill = NA, label.color = NA, label.padding = unit(0, "pt")) +
  geom_richtext(data = get_stat_label_md(summary_gs_s, "Year"), aes(x = -Inf, y = Inf, label = Label),
                inherit.aes = FALSE, hjust = -0.05, vjust = 3, size = 2, color = hemi_colors_gs["South"],
                fill = NA, label.color = NA, label.padding = unit(0, "pt")) +
  scale_color_manual(values = hemi_colors_gs) + scale_fill_manual(values = hemi_colors_gs, guide = "none") +
  guides(color = guide_legend(override.aes = list(fill = NA, alpha = 1, linewidth = 0.8), keyheight = unit(0.18, "cm"))) +
  labs(y = "Growing-season <i>R</i><sub>s</sub><br>(Pg C yr<sup>-1</sup>)", x = "Year") +
  scale_y_continuous(limits = c(21, 58)) +
  scale_y_break(c(28, 46), scales = "fixed", ticklabels = c(46, 50, 54, 58), expand = expansion(add = c(0, 0)), space = 0.1) +
  scale_x_continuous(limits = c(1980, 2020), breaks = seq(1980, 2020, 10)) +
  PTs_trend + theme(axis.text.y.right = element_blank(), axis.ticks.y.right = element_blank(),
                    axis.title.y = element_markdown(size = 6, lineheight = 0.9, colour = "black", hjust = 0.5, angle = 90))
ggsave(file.path(output_path, "03.2_Rs_gs_trend_hemi.tiff"), p_gs, width = 5, height = 6, units = "cm", dpi = 600)
ggsave(file.path(output_path, "03.2_Rs_gs_trend_hemi.pdf"), p_gs, width = 5, height = 6, units = "cm", dpi = 600)

p_ngs <- ggplot(data_ngs_all, aes(x = Year, y = PgC, group = Hemisphere)) +
  geom_ribbon(aes(ymin = PgC - SD_PgC, ymax = PgC + SD_PgC, fill = Hemisphere), alpha = 0.12) +
  geom_line(aes(color = Hemisphere), linewidth = 0.5) +
  geom_richtext(data = get_stat_label_md(summary_ngs_n, "Year"), aes(x = -Inf, y = Inf, label = Label),
                inherit.aes = FALSE, hjust = -0.05, vjust = 1.5, size = 2, color = hemi_colors_ngs["North"],
                fill = NA, label.color = NA, label.padding = unit(0, "pt")) +
  geom_richtext(data = get_stat_label_md(summary_ngs_s, "Year"), aes(x = -Inf, y = Inf, label = Label),
                inherit.aes = FALSE, hjust = -0.05, vjust = 3, size = 2, color = hemi_colors_ngs["South"],
                fill = NA, label.color = NA, label.padding = unit(0, "pt")) +
  scale_color_manual(values = hemi_colors_ngs) + scale_fill_manual(values = hemi_colors_ngs, guide = "none") +
  guides(color = guide_legend(override.aes = list(fill = NA, alpha = 1, linewidth = 0.8), keyheight = unit(0.18, "cm"))) +
  labs(y = "Non-growing season <i>R</i><sub>s</sub><br>(Pg C yr<sup>-1</sup>)", x = "Year") +
  scale_y_continuous(limits = c(0, 15)) +
  scale_x_continuous(limits = c(1980, 2020), breaks = seq(1980, 2020, 10)) +
  PTs_trend + theme(axis.title.y = element_markdown(size = 6, lineheight = 0.9, colour = "black", hjust = 0.5),
                    plot.margin = margin(t = 0.4, r = 0.2, b = 0.4, l = 0.2, unit = "cm"))
ggsave(file.path(output_path, "03.2_Rs_ngs_trend_hemi.tiff"), p_ngs, width = 5, height = 6, units = "cm", dpi = 600)
ggsave(file.path(output_path, "03.2_Rs_ngs_trend_hemi.pdf"), p_ngs, width = 5, height = 6, units = "cm", dpi = 600)

