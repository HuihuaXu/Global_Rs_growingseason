library(dplyr)
library(rstatix)
library(terra)
library(vroom)
library(ggplot2)
library(ggfx)
library(patchwork)
library(sf)
library(rnaturalearth)
library(rnaturalearthdata)
library(ggrastr)
library(cowplot)
library(tidyr)
library(ggtext)
setwd("F:/1-Scientific_Work/2-Global Rs Growingseason/1-analysis/")

output_path <- "./10-1_Global_Rs_Modeling_WC/05_figures/260711_final_8220/"
dir.create(output_path, recursive = TRUE, showWarnings = FALSE)
source("./10-1_Global_Rs_Modeling_WC/0_Functions_for_Plot.R")

# 1. Distribution and trends during 1982-2018 ====
## 1.1. Load input paths ----
pred_dir_annual <- "./10-1_Global_Rs_Modeling_WC/04_Global_Predict/260715/Pred_annual_onlyNDVI/"
pred_dir_gs <- "./10-1_Global_Rs_Modeling_WC/04_Global_Predict/260716/Pred_gsyr_onlyNDVI_strict/"
pred_dir_ngs <- "./10-1_Global_Rs_Modeling_WC/04_Global_Predict/260716/Pred_ngs_onlyNDVI_strict/"
grid_template_path <- "./10-1_Global_Rs_Modeling_WC/03_Global_Mapping/260701_full/Global_Grid_1982.rds"
year_start <- 1982
year_end <- 2020
pred_check <- readRDS(file.path(pred_dir_annual, "Rs_pred_1982.rds"))
head(pred_check)

## 1.2. Load grid area data ----
template_df <- readRDS(grid_template_path) %>% filter(!is.na(LC_type))
print(head(template_df))
r_template <- terra::rast(res = 0.05, xmin = -180, xmax = 180, ymin = -90, ymax = 90, crs = "OGC:CRS84")
cell_area <- terra::cellSize(r_template, unit = "km")
grid_area <- template_df %>%
  dplyr::mutate(Longitude = round(Longitude, 3), Latitude = round(Latitude, 3),
                Grid_area_km2 = terra::extract(cell_area, cbind(Longitude, Latitude))[,1]) %>%
  dplyr::filter(!is.na(Grid_area_km2)) %>%
  dplyr::mutate(Grid_area_m2 = Grid_area_km2 * 1e6) %>%
  dplyr::select(Longitude, Latitude, Grid_area_km2, Grid_area_m2) %>%
  distinct(Longitude, Latitude, .keep_all = TRUE) %>%
  drop_na()
print(head(grid_area))
nrow(grid_area)

## 1.3. Helper functions ----
load_pred_year <- function(pred_dir, year, grid_area_df) {
  f <- file.path(pred_dir, paste0("Rs_pred_", year, ".rds"))
  if (!file.exists(f)) stop("Prediction file not found: ", f)
  readRDS(f) %>%
    dplyr::rename(Longitude = 1, Latitude = 2) %>%
    dplyr::mutate(Longitude = round(Longitude, 3), Latitude = round(Latitude, 3)) %>%
    dplyr::inner_join(grid_area_df, by = c("Longitude", "Latitude"))
}

process_yearly_data <- function(pred_dir, years, grid_area_df, type_name) {
  dplyr::bind_rows(lapply(years, function(yr) {
    cat("Processing year:", yr, "\n")
    dt <- load_pred_year(pred_dir, yr, grid_area_df)
    dt %>%
      dplyr::summarise(
        Year = yr,
        Pixel_Count = n(),
        Land_area_km2 = sum(Grid_area_km2, na.rm = TRUE),
        Global_Mean_Flux = sum(Rs_pred_mean * Grid_area_m2, na.rm = TRUE) / sum(Grid_area_m2, na.rm = TRUE),
        Global_Total_PgC = sum(Rs_pred_mean * Grid_area_m2, na.rm = TRUE) * 1e-15,
        Global_SD_Flux = sum(Rs_pred_sd_model * Grid_area_m2, na.rm = TRUE) / sum(Grid_area_m2, na.rm = TRUE),
        Global_SD_PgC = sum(Rs_pred_sd_model * Grid_area_m2, na.rm = TRUE) * 1e-15,
        Global_SE_Flux = sqrt(sum((Rs_pred_sd_model * Grid_area_m2)^2, na.rm = TRUE)) / sum(Grid_area_m2, na.rm = TRUE),
        Global_SE_PgC = sqrt(sum((Rs_pred_sd_model * Grid_area_m2)^2, na.rm = TRUE)) * 1e-15,
        Type = type_name)
  }))
}

get_grid_diff_rs <- function(pred_dir, start_year, end_year, grid_area_df, type_name) {
  dt_start <- load_pred_year(pred_dir, start_year, grid_area_df) %>%
    dplyr::select(Longitude, Latitude, Value_Start = Rs_pred_mean)
  dt_end <- load_pred_year(pred_dir, end_year, grid_area_df) %>%
    dplyr::select(Longitude, Latitude, Value_End = Rs_pred_mean)
  dt_start %>% dplyr::inner_join(dt_end, by = c("Longitude", "Latitude")) %>%
    dplyr::mutate(Diff = Value_End - Value_Start, Type = type_name)
}

get_lat_trend <- function(df, type_name) {
  df %>%
    group_by(Latitude) %>%
    summarise(Mean_Diff = mean(Diff, na.rm = TRUE), SD_Diff = sd(Diff, na.rm = TRUE),
              n_pixels = n(), Type = type_name, .groups = "drop")
}

get_stat_label_md <- function(model_summary, var_name) {
  coefs <- model_summary$coefficients
  if (!var_name %in% rownames(coefs)) return("")
  format_value <- function(value, digits) sub("^-", "\u2212", formatC(value, format = "f", digits = digits))
  slope_str <- format_value(round(coefs[var_name, "Estimate"], 3), 3)
  p_val <- round(coefs[var_name, "Pr(>|t|)"], 3)
  p_text <- if (p_val < 0.001) "<i>P</i> < 0.001" else paste0("<i>P</i> = ", format_value(p_val, 3))
  paste0("slope = ", slope_str, ", ", p_text)
}

# 2. Difference maps and latitude distributions ====
## 2.1. Get diff of 2020 - 1982 ----
annual_diff <- get_grid_diff_rs(pred_dir_annual, year_start, year_end, grid_area, "Annual")
gs_diff <- get_grid_diff_rs(pred_dir_gs, year_start, year_end, grid_area, "Growing Season")
ngs_diff <- get_grid_diff_rs(pred_dir_ngs, year_start, year_end, grid_area, "Non-growing Season")
print(head(annual_diff))
print(head(gs_diff))
print(head(ngs_diff))

## 2.2. Plot settings ----
PTs_map <- theme(panel.grid = element_blank(), panel.background = element_blank(),
                 panel.border = element_rect(color = "black", fill = NA, linewidth = 0.5),
                 plot.title = element_markdown(size = 6, hjust = 0.5, color = "black", margin = margin(b = 0.1)),
                 axis.ticks = element_line(linewidth = 0.3, color = "black"),
                 axis.ticks.length = unit(0.05, "cm"),
                 axis.text = element_text(size = 6, color = "black"),
                 axis.title = element_markdown(size = 6, color = "black", hjust = 0.5),
                 axis.title.y = element_markdown(hjust = 0.5, vjust = 1),
                 plot.margin = unit(c(0.1,0.1,0.1,0.1),"cm"))
world_map <- ne_coastline(scale = "medium", returnclass = "sf")
lim_val <- quantile(abs(c(annual_diff$Diff, gs_diff$Diff, ngs_diff$Diff)), 0.98, na.rm = TRUE)
color_bar <- c("#0e52aa", "#91bfdb", "#e0f3f8","#fee090", "#fc8d59", "#c91a11")
lat_ylim <- c(-60, 85)
map_x_range <- c(-180, 180)

p_map_annual1 <-  ggplot(annual_diff) +
    rasterise(geom_tile(aes(x = Longitude, y = Latitude, fill = Diff)), dpi = 600) +
    rasterise(geom_sf(data = world_map, fill = NA, color = "#343333", linewidth = 0.05), dpi = 600) +
    scale_fill_gradientn(colors = color_bar, limits = c(-lim_val, lim_val), oob = scales::squish,
                         name = "&Delta; <i>R</i><sub>s</sub> (g C m<sup>&minus;2</sup> yr<sup>&minus;1</sup>)") +
    coord_sf(xlim = map_x_range, ylim = lat_ylim, expand = FALSE, clip = "on") +
    labs(title = "Annual &Delta; <i>R</i><sub>s</sub> (2020 &minus; 1982)", y = "Latitude") +
    PTs_map + theme(axis.title.x = element_blank())

p_map_gs1 <-  ggplot(gs_diff) +
    rasterise(geom_tile(aes(x = Longitude, y = Latitude, fill = Diff)), dpi = 600) +
    rasterise(geom_sf(data = world_map, fill = NA, color = "#343333", linewidth = 0.05), dpi = 600) +
    scale_fill_gradientn(colors = color_bar, limits = c(-lim_val, lim_val), oob = scales::squish,
                         name = "&Delta; <i>R</i><sub>s</sub> (g C m<sup>&minus;2</sup> yr<sup>&minus;1</sup>)") +
    coord_sf(xlim = map_x_range, ylim = lat_ylim, expand = FALSE, clip = "on") +
    labs(title = "Growing-season &Delta; <i>R</i><sub>s</sub> (2020 &minus; 1982)", y = "Latitude") +
    PTs_map + theme(axis.title.x = element_blank())

p_map_ngs1 <- ggplot(ngs_diff) +
    rasterise(geom_tile(aes(x = Longitude, y = Latitude, fill = Diff)), dpi = 600) +
    rasterise(geom_sf(data = world_map, fill = NA, color = "#343333", linewidth = 0.05), dpi = 600) +
    scale_fill_gradientn(colors = color_bar, limits = c(-lim_val, lim_val), oob = scales::squish,
                         name = "&Delta; <i>R</i><sub>s</sub> (g C m<sup>&minus;2</sup> yr<sup>&minus;1</sup>)") +
    coord_sf(xlim = map_x_range, ylim = lat_ylim, expand = FALSE, clip = "on") +
    labs(title = "Non-growing season &Delta; <i>R</i><sub>s</sub> (2020 &minus; 1982)", x = "Longitude", y = "Latitude") +
    PTs_map + theme(axis.title.x = element_markdown(size = 6, color = "black"))

p_map_40yrs <- (p_map_annual1 / p_map_gs1 / p_map_ngs1) + plot_layout(ncol = 1, guides = "collect") +
  plot_annotation(tag_levels = list(c("a","b","c"))) &
  theme(legend.position = "bottom", legend.direction = "horizontal",
        legend.key.width = unit(0.5, "cm"), legend.key.height = unit(0.15, "cm"),
        legend.box.spacing = unit(0.05, "cm"), legend.key.spacing = unit(0.05, "cm"),
        legend.title = element_markdown(size=6, hjust = 0.5, vjust = 0.5),
        legend.text = element_text(size=6), legend.title.position = "top",
        plot.title = element_markdown(size = 6, hjust = 0.5, color = "black", margin = margin(b = 0.1)),
        plot.tag = element_markdown(size = 10, face = "bold"), plot.tag.position = c(0, 0.98),
        panel.spacing.y = unit(0.2, "cm"),
        plot.margin = margin(t=0.1, r=0.05, b=0.1, l=0.1, "cm"))
ggsave(file.path(output_path, "01.1_fig4_map.tiff"), p_map_40yrs, width = 9.5, height = 12, units = "cm", dpi = 600, compress = "lzw")
#ggsave(file.path(output_path, "01.1_fig4_map.pdf"), p_map_40yrs, width = 9.5, height = 11.5, units = "cm", dpi = 600)

## 2.3. Latitude distribution of diff ----
lat_trend_annual <- get_lat_trend(annual_diff, "Annual")
lat_trend_gs <- get_lat_trend(gs_diff, "Growing Season")
lat_trend_ngs <- get_lat_trend(ngs_diff, "Non-growing Season")
output_lat_annual <- lat_trend_annual[,-5] %>% dplyr::rename(Annual_diff = Mean_Diff, Annual_sd = SD_Diff)
output_lat_gs <- lat_trend_gs[,-5] %>% dplyr::rename(GS_diff = Mean_Diff, GS_sd = SD_Diff)
output_lat_ngs <- lat_trend_ngs[,-5] %>% dplyr::rename(NGS_diff = Mean_Diff, NGS_sd = SD_Diff)
lat_diff <- left_join(output_lat_annual, output_lat_gs, by = c("Latitude", "n_pixels")) %>%
  left_join(., output_lat_ngs, by = c("Latitude", "n_pixels"))
write.csv(lat_diff, file.path(output_path, "Rs_diff_latitude_distribution.csv"), row.names = FALSE)
aspect_right <- diff(lat_ylim) / diff(map_x_range) * 4

p_lat_a <-  ggplot(lat_trend_annual, aes(x = Mean_Diff, y = Latitude)) +
    geom_path(aes(group = 1), color = "#a63603", linewidth = 0.3) +
    geom_vline(xintercept = 0, linetype = "dashed", color = "black", linewidth = 0.1) +
    scale_y_continuous(breaks = seq(-60, 80, 20), limits = lat_ylim, expand = c(0, 0)) +
    scale_x_continuous(breaks = seq(-75, 150, 75), limits = c(-110, 150)) +
    PTs_map + theme(axis.title.x = element_blank(), axis.title.y = element_blank(), axis.text.y = element_blank(),
                    aspect.ratio = aspect_right)

p_lat_gs <-  ggplot(lat_trend_gs, aes(x = Mean_Diff, y = Latitude)) +
    geom_path(aes(group = 1), color = "#1a61a0", linewidth = 0.3) +
    geom_vline(xintercept = 0, linetype = "dashed", color = "black", linewidth = 0.1) +
    scale_y_continuous(breaks = seq(-60, 80, 20), limits = lat_ylim, expand = c(0, 0)) +
    scale_x_continuous(breaks = seq(-75, 150, 75), limits = c(-110, 150)) +
    PTs_map + theme(axis.title.x = element_blank(), axis.title.y = element_blank(), axis.text.y = element_blank(),
                    aspect.ratio = aspect_right)

p_lat_ngs <-  ggplot(lat_trend_ngs, aes(x = Mean_Diff, y = Latitude)) +
    geom_path(aes(group = 1), color = "#9963b8", linewidth = 0.3) +
    geom_vline(xintercept = 0, linetype = "dashed", color = "black", linewidth = 0.1) +
    scale_y_continuous(breaks = seq(-60, 80, 20), limits = lat_ylim, expand = c(0, 0)) +
    scale_x_continuous(breaks = seq(-75, 150, 75), limits = c(-105, 150)) +
    PTs_map + theme(axis.title.x = element_blank(), axis.title.y = element_blank(), axis.text.y = element_blank(),
                    aspect.ratio = aspect_right)

p_map_lat <- ((p_map_annual1|p_lat_a) / (p_map_gs1|p_lat_gs) / (p_map_ngs1|p_lat_ngs)) + 
  plot_layout(guides = "collect", widths = c(7, 1)) +
  plot_annotation(tag_levels = list(c("a","", "b","", "c"))) &
  theme(plot.tag = element_markdown(size = 10, face = "bold"), plot.tag.position = c(0.02, 1),
        legend.position = "bottom", legend.direction = "horizontal",
        legend.key.width = unit(1, "cm"), legend.key.height = unit(0.15, "cm"),
        legend.box.spacing = unit(0.05, "cm"),
        legend.key.spacing = unit(0.05, "cm"), legend.margin = margin(t = 0.1, r = 0, b = 0, l = 0),
        legend.title = element_markdown(size=6, hjust = 0.5, vjust = 0.5),
        legend.text = element_text(size=6), legend.title.position = "top",
        plot.margin = margin(t=0.05, r=0.15, b=0.05, l=0.05, "cm"))
#ggsave(file.path(output_path, "01.1_fig4_abc.tiff"), p_map_lat, width = 10, height = 12, units = "cm", dpi = 300)
#ggsave(file.path(output_path, "01.1_fig4_abc.pdf"), p_map_lat, width = 10, height = 12, units = "cm", dpi = 300, compress = TRUE)

# 3. Trends during 1982(2)-2020 ====
## 3.1. Summary of yearly data ----
years_40yr <- year_start:year_end
annual_df_40yr <- process_yearly_data(pred_dir_annual, years_40yr, grid_area, "Annual") %>%
  dplyr::rename(Annual_Flux = Global_Mean_Flux, Annual_PgC = Global_Total_PgC,
                Annual_SD_Flux = Global_SD_Flux, Annual_SD_PgC = Global_SD_PgC,
                Annual_SE_Flux = Global_SE_Flux, Annual_SE_PgC = Global_SE_PgC)
write.csv(annual_df_40yr, file.path(output_path, "Annual_Rs_Yearly_Trend.csv"), row.names = FALSE)

gs_df_40yr <- process_yearly_data(pred_dir_gs, years_40yr, grid_area, "Growing Season") %>%
  dplyr::rename(Gs_Flux = Global_Mean_Flux, Gs_PgC = Global_Total_PgC,
                Gs_SD_Flux = Global_SD_Flux, Gs_SD_PgC = Global_SD_PgC,
                Gs_SE_Flux = Global_SE_Flux, Gs_SE_PgC = Global_SE_PgC)
write.csv(gs_df_40yr, file.path(output_path, "GS_Rs_Yearly_Trend.csv"), row.names = FALSE)

ngs_df_40yr <- process_yearly_data(pred_dir_ngs, years_40yr, grid_area, "Non-growing Season") %>%
  dplyr::rename(NGs_Flux = Global_Mean_Flux, NGs_PgC = Global_Total_PgC,
                NGs_SD_Flux = Global_SD_Flux, NGs_SD_PgC = Global_SD_PgC,
                NGs_SE_Flux = Global_SE_Flux, NGs_SE_PgC = Global_SE_PgC)
write.csv(ngs_df_40yr, file.path(output_path, "NGS_Rs_Yearly_Trend.csv"), row.names = FALSE)

## 3.3. Plot trends ----
annual_df_40yr <- read.csv(file.path(output_path, "Annual_Rs_Yearly_Trend.csv"))
gs_df_40yr <- read.csv(file.path(output_path, "GS_Rs_Yearly_Trend.csv"))
ngs_df_40yr <- read.csv(file.path(output_path, "NGS_Rs_Yearly_Trend.csv"))

###
PTs_trend = theme(axis.text = element_text(size=6, colour = "black"),
                  axis.title.x = element_markdown(size=6, lineheight = 0.9, colour = "black", hjust = 0.5),
                  axis.title.y = element_markdown(size=6, lineheight = 0.9, colour = "black", hjust = 0.5),
                  axis.ticks = element_line(size=0.3, colour = "black"),
                  axis.ticks.length = unit(0.05, "cm"),
                  panel.background=element_blank(),
                  panel.grid.major = element_blank(), panel.grid.minor = element_blank(),
                  panel.border = element_rect(colour = "black", fill=NA, linewidth=0.5),
                  legend.position = "none",
                  plot.margin = margin(0.1,0.1,0.1,0.1, "cm"))

make_trend_plot <- function(df, y_col, sd_col, color, y_label) {
  trend_summary <- summary(lm(stats::as.formula(paste(y_col, "~ Year")), data = df))
  ggplot(df, aes(x = Year, y = .data[[y_col]])) +
    geom_ribbon(aes(ymin = .data[[y_col]] - .data[[sd_col]],
                    ymax = .data[[y_col]] + .data[[sd_col]]),
                fill = color, alpha = 0.1) +
    geom_line(color = color, linewidth = 0.5) +
    geom_richtext(data = data.frame(x = -Inf, y = Inf, label = get_stat_label_md(trend_summary, "Year")),
                  aes(x = x, y = y, label = label), inherit.aes = FALSE,
                  hjust = -0.05, vjust = 2, size = 2.2, fill = NA, label.color = NA, label.padding = unit(0, "pt")) +
    labs(x = "Year", y = y_label) +
    scale_x_continuous(breaks = seq(1982, 2020, 12), limits = c(1982, 2020)) +
    PTs_trend
}
p_trend_annual <- make_trend_plot(annual_df_40yr, "Annual_PgC", "Annual_SD_PgC", "#a63603", "Annual <i>R</i><sub>s</sub><br>(Pg C yr<sup> &minus;1</sup>)")
p_trend_gs <- make_trend_plot(gs_df_40yr, "Gs_PgC", "Gs_SD_PgC", "#1a61a0", "Growing-season <i>R</i><sub>s</sub><br>(Pg C yr<sup> &minus;1</sup>)")
p_trend_ngs <- make_trend_plot(ngs_df_40yr, "NGs_PgC", "NGs_SD_PgC", "#9963b8", "Non-growing season <i>R</i><sub>s</sub><br>(Pg C yr<sup> &minus;1</sup>)")

p_40yrs_trend <- (p_trend_annual / p_trend_gs / p_trend_ngs) +
  plot_layout(ncol = 1, guides = "collect") +
  plot_annotation(tag_levels = list(c("d", "e", "f"))) &
  theme(plot.tag = element_markdown(size = 10, face = "bold"), plot.tag.position = c(0.02, 0.98),
        plot.margin = margin(t = 0.1, r = 0.05, b = 0.1, l = 0.05, "cm"))
ggsave(file.path(output_path, "01.2_fig4_def.tiff"), p_40yrs_trend, width = 5, height = 11, units = "cm", dpi = 600, compress = "lzw")
ggsave(file.path(output_path, "01.2_fig4_def.pdf"), p_40yrs_trend, width = 5, height = 11, units = "cm", dpi = 600)


# 4. Sum up plots ====
fig4_up <- (p_map_lat | p_40yrs_trend) + plot_layout(ncol = 2, widths = c(2.5, 1)) +
  plot_annotation(tag_levels = list(c("a","", "b","", "c","", "d", "e", "f"))) &
  theme(plot.title = element_markdown(size = 6, hjust = 0.5, color = "black", margin = margin(b = 0.1)),
        panel.spacing.y = unit(0.1, "cm"), panel.spacing.x = unit(0.1, "cm"),
        plot.tag = element_markdown(size = 9, face = "bold"), plot.tag.position = c(0.02, 0.95),
        plot.margin = margin(t = 0.05, r = 0.05, b = 0.05, l = 0.05, "cm"))
ggsave(file.path(output_path, "01.0_fig4_up.tiff"), fig4_up, width = 15, height = 12.5, units = "cm", dpi = 600, compress = "lzw")
ggsave(file.path(output_path, "01.0_fig4_up1.pdf"), fig4_up, width = 15, height = 12.5, units = "cm")

