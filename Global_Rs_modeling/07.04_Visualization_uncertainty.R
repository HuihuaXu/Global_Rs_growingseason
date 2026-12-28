library(dplyr)
library(terra)
library(ggplot2)
library(patchwork)
library(sf)
library(rnaturalearth)
library(rnaturalearthdata)
library(ggrastr)
library(tidyr)
library(ggtext)
library(RANN)

output_path <- "./10-1_Global_Rs_Modeling_WC/05_figures/260711_final_8020/"
dir.create(output_path, recursive = TRUE, showWarnings = FALSE)

# 1. Spatial model-uncertainty analysis during 1980(2)-2020 ====
## 1.1. Load input paths ----
pred_dir_annual <- "./10-1_Global_Rs_Modeling_WC/04_Global_Predict/260715/Pred_annual_onlyNDVI/"
pred_dir_gs <- "./10-1_Global_Rs_Modeling_WC/04_Global_Predict/260716/Pred_gsyr_onlyNDVI/"
pred_dir_ngs <- "./10-1_Global_Rs_Modeling_WC/04_Global_Predict/260716/Pred_ngs_onlyNDVI/"
grid_template_path <- "./10-1_Global_Rs_Modeling_WC/03_Global_Mapping/260701_full/Global_Grid_1982.rds"
year_start <- 1980
year_end <- 2020
years_40yr <- year_start:year_end
pred_check <- readRDS(file.path(pred_dir_ngs, "Rs_pred_1980.rds"))

## 1.2. Load grid area and Koppen biome data ----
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
  drop_na(Longitude, Latitude, Grid_area_km2, Grid_area_m2)

kp_rast <- rast("./10-1_Global_Rs_Modeling_WC/01_Data_for_Modeling/Biome_Data/Koppen/koppen_geiger_1991_2020_reclassed_0.05deg.tif")
kp_levels <- c("Tropical", "Subtropical", "Temperate", "Mediterranean", "Boreal", "Arctic")
kp_extract <- terra::extract(kp_rast, cbind(grid_area$Longitude, grid_area$Latitude))[[1]]
grid_area$Biome <- kp_extract
biome_na <- which(is.na(grid_area$Biome))
if (length(biome_na) > 0) {
  biome_valid <- grid_area %>% dplyr::filter(!is.na(Biome))
  biome_nn <- RANN::nn2(as.matrix(biome_valid[, c("Longitude", "Latitude")]),
                        as.matrix(grid_area[biome_na, c("Longitude", "Latitude")]), k = 1)
  grid_area$Biome[biome_na] <- biome_valid$Biome[biome_nn$nn.idx[, 1]]
}
grid_area$Biome <- factor(grid_area$Biome, levels = kp_levels)
print(head(grid_area))
nrow(grid_area)


# 2. Calculate spatial model uncertainty ====
## Function to accumulate uncertainty
accumulate_uncertainty <- function(pred_dir, type_label) {
  acc <- NULL
  for (yr in years_40yr) {
    cat("Processing year:", yr, "\n")
    yr_sum <- readRDS(file.path(pred_dir, paste0("Rs_pred_", yr, ".rds"))) %>% rename(Longitude = 1, Latitude = 2) %>%
              transmute(Longitude = round(Longitude, 3), Latitude = round(Latitude, 3),
                       Sum_Flux = Rs_pred_mean, Sum_Model_SD = Rs_pred_sd_model,
                       N_Years = 1L)
    if (is.null(acc)) acc <- yr_sum 
    else {
      acc$Sum_Flux <- acc$Sum_Flux + yr_sum$Sum_Flux
      acc$Sum_Model_SD <- acc$Sum_Model_SD + yr_sum$Sum_Model_SD
      acc$N_Years <- acc$N_Years + yr_sum$N_Years
    }
  }
  acc %>% dplyr::transmute(Longitude, Latitude, Mean_Flux = Sum_Flux / N_Years, 
                           Mean_Model_SD = Sum_Model_SD / N_Years,
                           N_Years, Type = type_label)
}

## Summarize uncertainty
annual_summary <- accumulate_uncertainty(pred_dir_annual, "Annual")
gs_summary <- accumulate_uncertainty(pred_dir_gs, "Growing Season")
ngs_summary <- accumulate_uncertainty(pred_dir_ngs, "Non-growing Season")

uncertainty_grid <- dplyr::bind_rows(annual_summary, gs_summary, ngs_summary) %>%
  dplyr::inner_join(grid_area, by = c("Longitude", "Latitude")) %>%
  dplyr::mutate(Type = factor(Type, levels = c("Annual", "Growing Season", "Non-growing Season")),
    Hemisphere = dplyr::case_when(Latitude >= 0 ~ "Northern Hemisphere", Latitude < 0 ~ "Southern Hemisphere"))

lat_uncertainty <- uncertainty_grid %>%
  dplyr::filter(!is.na(Mean_Model_SD), is.finite(Mean_Model_SD)) %>%
  dplyr::group_by(Type, Latitude) %>%
  dplyr::summarise(Mean_SD = weighted.mean(Mean_Model_SD, Grid_area_m2, na.rm = TRUE),
                   Median_SD = median(Mean_Model_SD, na.rm = TRUE),
                   Q25_SD = quantile(Mean_Model_SD, 0.25, na.rm = TRUE),
                   Q75_SD = quantile(Mean_Model_SD, 0.75, na.rm = TRUE), iqr_SD = Q75_SD - Q25_SD,
                   n_pixels = n(), .groups = "drop")
biome_uncertainty <- uncertainty_grid %>%
  dplyr::filter(!is.na(Biome), !is.na(Mean_Model_SD), is.finite(Mean_Model_SD)) %>%
  dplyr::group_by(Type, Biome) %>%
  dplyr::summarise(Mean_SD = weighted.mean(Mean_Model_SD, Grid_area_m2, na.rm = TRUE),
                   Median_SD = median(Mean_Model_SD, na.rm = TRUE),
                   Q25_SD = quantile(Mean_Model_SD, 0.25, na.rm = TRUE),
                   Q75_SD = quantile(Mean_Model_SD, 0.75, na.rm = TRUE), iqr_SD = Q75_SD - Q25_SD,
                   Area_Mkm2 = sum(Grid_area_km2, na.rm = TRUE) / 1e6,
                   n_pixels = n(), .groups = "drop")
hemi_uncertainty <- uncertainty_grid %>%
  dplyr::filter(!is.na(Hemisphere), !is.na(Mean_Model_SD), is.finite(Mean_Model_SD)) %>%
  dplyr::group_by(Type, Hemisphere) %>%
  dplyr::summarise(Mean_SD = weighted.mean(Mean_Model_SD, Grid_area_m2, na.rm = TRUE),
                   Test_Mean_SD = mean(Mean_Model_SD, na.rm = TRUE),
                   Test_SD_SD = sd(Mean_Model_SD, na.rm = TRUE),
                   Median_SD = median(Mean_Model_SD, na.rm = TRUE),
                   Q25_SD = quantile(Mean_Model_SD, 0.25, na.rm = TRUE),
                   Q75_SD = quantile(Mean_Model_SD, 0.75, na.rm = TRUE), iqr_SD = Q75_SD - Q25_SD,
                   n_pixels = n(), .groups = "drop")

write.csv(lat_uncertainty, file.path(output_path, "Model_Uncertainty_Latitude.csv"), row.names = FALSE)
write.csv(biome_uncertainty, file.path(output_path, "Model_Uncertainty_Biome.csv"), row.names = FALSE)
write.csv(hemi_uncertainty, file.path(output_path, "Model_Uncertainty_Hemisphere.csv"), row.names = FALSE)

## 3. Plot settings ----
PTs_map <- theme(panel.grid = element_blank(), panel.background = element_blank(),
                 panel.border = element_rect(color = "black", fill = NA, linewidth = 0.5),
                 plot.title = element_markdown(size = 6, hjust = 0.5, color = "black", margin = margin(b = 0.1)),
                 axis.ticks = element_line(size = 0.3, color = "black"),
                 axis.ticks.length = unit(0.05, "cm"),
                 axis.text = element_markdown(size = 6, color = "black"),
                 axis.title = element_markdown(size = 6, color = "black", hjust = 0.5),
                 axis.title.y = element_markdown(hjust = 0.5, vjust = 1),
                 plot.margin = unit(c(0.1,0.1,0.1,0.1),"cm"))
PTs_box <- theme(axis.text = element_markdown(size = 6, colour = "black"),
                 axis.title = element_markdown(size = 6, colour = "black"),
                 axis.ticks = element_line(size = 0.3, colour = "black"),
                 axis.ticks.length = unit(0.05, "cm"),
                 plot.title = element_markdown(size = 6, hjust = 0.5, colour = "black"),
                 panel.background = element_blank(),
                 panel.grid.major = element_blank(), panel.grid.minor = element_blank(),
                 panel.border = element_rect(colour = "black", fill = NA, linewidth = 0.5),
                 legend.position = "none",
                 plot.margin = margin(0.1,0.1,0.1,0.1, "cm"))
world_map <- ne_coastline(scale = "medium", returnclass = "sf")
color_bar_uncertainty <- c("#fff7bc", "#fee391", "#d8b365", "#8c6d31", "#4d2c19")
type_colors <- c("Annual" = "#a63603", "Growing Season" = "#1a61a0", "Non-growing Season" = "#9963b8")
hemi_colors <- c("Northern Hemisphere" = "#4d4d4d", "Southern Hemisphere" = "#bdbdbd")
lat_ylim <- c(-60, 85)
map_x_range <- c(-180, 180)
aspect_right <- diff(lat_ylim) / diff(map_x_range) * 4

sig_label <- function(p_value) {
  dplyr::case_when(is.na(p_value) ~ "NA", p_value < 0.001 ~ "***",
                   p_value < 0.01 ~ "**", p_value < 0.05 ~ "*", TRUE ~ "ns")
}
hemi_sig_test <- function(summary_dat) {
  summary_dat %>% dplyr::group_by(Type_text) %>% dplyr::group_modify(~{
    north <- .x %>% dplyr::filter(Hemisphere == "Northern Hemisphere")
    south <- .x %>% dplyr::filter(Hemisphere == "Southern Hemisphere")
    p_value <- tryCatch({
      v_n <- north$Test_SD_SD^2 / north$n_pixels
      v_s <- south$Test_SD_SD^2 / south$n_pixels
      t_value <- (north$Test_Mean_SD - south$Test_Mean_SD) / sqrt(v_n + v_s)
      df <- (v_n + v_s)^2 /
        (v_n^2 / (north$n_pixels - 1) + v_s^2 / (south$n_pixels - 1))
      2 * stats::pt(-abs(t_value), df = df)
    }, error = function(e) NA_real_)
    data.frame(p_value = p_value,
               y_bracket = max(.x$ymax, na.rm = TRUE) * 1.08)
  }) %>% dplyr::ungroup() %>%
    dplyr::mutate(label = sig_label(p_value), x = as.numeric(Type_text),
                  x_start = x - 0.18, x_end = x + 0.18, y_text = y_bracket * 1.03)
}


# 4. Absolute uncertainty: SD plot ====
sd_lim <- 160

## Maps
p_map_annual_sd <- ggplot(uncertainty_grid %>% filter(Type == "Annual")) +
  rasterise(geom_tile(aes(x = Longitude, y = Latitude, fill = Mean_Model_SD)), dpi = 600) +
  rasterise(geom_sf(data = world_map, fill = NA, color = "#343333", linewidth = 0.05), dpi = 600) +
  scale_fill_gradientn(colors = color_bar_uncertainty, limits = c(0, sd_lim), oob = scales::squish, name = "Mean model SD (g C m<sup>&minus;2</sup> yr<sup>&minus;1</sup>)") +
  coord_sf(xlim = map_x_range, ylim = lat_ylim, expand = FALSE, clip = "on") +
  labs(title = "Annual <i>R</i><sub>s</sub> model uncertainty (SD)", x = "", y = "Latitude") +
  PTs_map + theme(axis.title.x = element_blank())
p_map_gs_sd <- ggplot(uncertainty_grid %>% filter(Type == "Growing Season")) +
  rasterise(geom_tile(aes(x = Longitude, y = Latitude, fill = Mean_Model_SD)), dpi = 600) +
  rasterise(geom_sf(data = world_map, fill = NA, color = "#343333", linewidth = 0.05), dpi = 600) +
  scale_fill_gradientn(colors = color_bar_uncertainty, limits = c(0, sd_lim), oob = scales::squish, name = "Mean model SD (g C m<sup>&minus;2</sup> yr<sup>&minus;1</sup>)") +
  coord_sf(xlim = map_x_range, ylim = lat_ylim, expand = FALSE, clip = "on") +
  labs(title = "Growing-season <i>R</i><sub>s</sub> model uncertainty (SD)", x = "", y = "Latitude") +
  PTs_map + theme(axis.title.x = element_blank())
p_map_ngs_sd <- ggplot(uncertainty_grid %>% filter(Type == "Non-growing Season")) +
  rasterise(geom_tile(aes(x = Longitude, y = Latitude, fill = Mean_Model_SD)), dpi = 600) +
  rasterise(geom_sf(data = world_map, fill = NA, color = "#343333", linewidth = 0.05), dpi = 600) +
  scale_fill_gradientn(colors = color_bar_uncertainty, limits = c(0, sd_lim), oob = scales::squish, name = "Mean model SD (g C m<sup>&minus;2</sup> yr<sup>&minus;1</sup>)") +
  coord_sf(xlim = map_x_range, ylim = lat_ylim, expand = FALSE, clip = "on") +
  labs(title = "Non-growing season <i>R</i><sub>s</sub> model uncertainty (SD)", x = "Longitude", y = "Latitude") +
  PTs_map

## Latitudinal uncertainty
p_lat_annual_sd <- ggplot(lat_uncertainty %>% filter(Type == "Annual"), aes(x = Mean_SD, y = Latitude)) +
  geom_path(aes(group = 1), color = type_colors["Annual"], linewidth = 0.3) +
  geom_vline(xintercept = mean(lat_uncertainty[lat_uncertainty$Type == "Annual", ]$Mean_SD), linetype = "dashed", color = "black", linewidth = 0.1) +
  scale_x_continuous(limits = c(30, 160), breaks = seq(40, 160, 40)) +
  scale_y_continuous(breaks = seq(-60, 80, 20), limits = lat_ylim, expand = c(0, 0)) +
  labs(x = NULL, y = NULL) +
  PTs_map + theme(axis.title.y = element_blank(), axis.text.y = element_blank(), aspect.ratio = aspect_right)
p_lat_gs_sd <- ggplot(lat_uncertainty %>% filter(Type == "Growing Season"), aes(x = Mean_SD, y = Latitude)) +
  geom_path(aes(group = 1), color = type_colors["Growing Season"], linewidth = 0.3) +
  geom_vline(xintercept = mean(lat_uncertainty[lat_uncertainty$Type == "Growing Season", ]$Mean_SD), linetype = "dashed", color = "black", linewidth = 0.1) +
  scale_x_continuous(limits = c(30, 160), breaks = seq(40, 160, 40)) +
  scale_y_continuous(breaks = seq(-60, 80, 20), limits = lat_ylim, expand = c(0, 0)) +
  labs(x = NULL, y = NULL) +
  PTs_map + theme(axis.title.y = element_blank(), axis.text.y = element_blank(), aspect.ratio = aspect_right)
p_lat_ngs_sd <- ggplot(lat_uncertainty %>% filter(Type == "Non-growing Season"), aes(x = Mean_SD, y = Latitude)) +
  geom_path(aes(group = 1), color = type_colors["Non-growing Season"], linewidth = 0.3) +
  geom_vline(xintercept = mean(lat_uncertainty[lat_uncertainty$Type == "Non-growing Season", ]$Mean_SD), linetype = "dashed", color = "black", linewidth = 0.1) +
  scale_x_continuous(limits = c(30, 160), breaks = seq(40, 160, 40)) +
  scale_y_continuous(breaks = seq(-60, 80, 20), limits = lat_ylim, expand = c(0, 0)) +
  labs(x = NULL, y = NULL) +
  PTs_map + theme(axis.title.y = element_blank(), axis.text.y = element_blank(), aspect.ratio = aspect_right)

## Biome uncertainty
p_biome_annual_sd <- ggplot(biome_uncertainty %>% filter(Type == "Annual"), aes(x = Biome, y = Mean_SD)) + 
  geom_point(size = 0.8, color = type_colors["Annual"]) +
  geom_errorbar(aes(ymin = Q25_SD, ymax = Q75_SD), width = 0.18, color = type_colors["Annual"], linewidth = 0.25) +
  geom_hline(yintercept = mean(biome_uncertainty[biome_uncertainty$Type == "Annual", ]$Mean_SD), linetype = "dashed", color = "black", linewidth = 0.1) +
  coord_cartesian(ylim = c(20, 150)) + 
  labs(x = NULL, y = "Mean SD<br>(g C m<sup>&minus;2</sup> yr<sup> &minus;1</sup>)") +
  PTs_box + theme(axis.text.x = element_markdown(angle = 30, hjust = 1), axis.title.x = element_blank())
p_biome_gs_sd <- ggplot(biome_uncertainty %>% filter(Type == "Growing Season"), aes(x = Biome, y = Mean_SD)) +
  geom_point(size = 0.8, color = type_colors["Growing Season"]) +
  geom_errorbar(aes(ymin = Q25_SD, ymax = Q75_SD), width = 0.18, color = type_colors["Growing Season"], linewidth = 0.25) +
  geom_hline(yintercept = mean(biome_uncertainty[biome_uncertainty$Type == "Growing Season", ]$Mean_SD), linetype = "dashed", color = "black", linewidth = 0.1) +
  coord_cartesian(ylim = c(20, 150)) + 
  labs(x = NULL, y = "Mean SD<br>(g C m<sup>&minus;2</sup> yr<sup> &minus;1</sup>)") +
  PTs_box + theme(axis.text.x = element_markdown(angle = 30, hjust = 1), axis.title.x = element_blank())
p_biome_ngs_sd <- ggplot(biome_uncertainty %>% filter(Type == "Non-growing Season"), aes(x = Biome, y = Mean_SD)) +
  geom_point(size = 0.8, color = type_colors["Non-growing Season"]) +
  geom_errorbar(aes(ymin = Q25_SD, ymax = Q75_SD), width = 0.18, color = type_colors["Non-growing Season"], linewidth = 0.25) +
  geom_hline(yintercept = mean(biome_uncertainty[biome_uncertainty$Type == "Non-growing Season", ]$Mean_SD), linetype = "dashed", color = "black", linewidth = 0.1) +
  coord_cartesian(ylim = c(20, 150)) + 
  labs(x = NULL, y = "Mean SD<br>(g C m<sup>&minus;2</sup> yr<sup> &minus;1</sup>)") +
  PTs_box + theme(axis.text.x = element_markdown(angle = 30, hjust = 1), axis.title.x = element_blank())
p_biome_sd <- (p_biome_annual_sd / p_biome_gs_sd / p_biome_ngs_sd)

## sum up
p_map_lat_sd <- ((p_map_annual_sd | p_lat_annual_sd) / (p_map_gs_sd | p_lat_gs_sd) / (p_map_ngs_sd | p_lat_ngs_sd))
p_biome_sd <- (p_biome_annual_sd / p_biome_gs_sd / p_biome_ngs_sd)
p_sd <- (p_map_lat_sd | p_biome_sd) + plot_layout(guides = "collect", widths = c(2.5, 1)) +
           plot_annotation(tag_levels = list(c("a","", "b","", "c", "", "d", "e", "f"))) &
           theme(axis.title.y = element_markdown(size=6, vjust = 0.5, color = "black"), 
                 legend.position = "bottom", legend.direction = "horizontal",
                 legend.key.width = unit(0.8, "cm"), legend.key.height = unit(0.15, "cm"),
                 legend.box.spacing = unit(0.05, "cm"), legend.key.spacing = unit(0.05, "cm"),
                 legend.title = element_markdown(size=6, hjust = 0.5, vjust = 0.5),
                 legend.text = element_text(size=6), legend.title.position = "top",
                 plot.margin = margin(t=0.1, r=0.05, b=0.1, l=0.1, "cm"), 
                 plot.tag = element_markdown(size = 9, face = "bold"), 
                 plot.tag.position = c(0.01, 0.98))
ggsave(file.path(output_path, "02.3_uncertainty_sd_Legend.tiff"), p_sd, width = 14, height = 12, units = "cm", dpi = 600, compression = "lzw")
ggsave(file.path(output_path, "02.3_uncertainty_sd_Legend.pdf"), p_sd, width = 14, height = 12, units = "cm", dpi = 300, device = cairo_pdf)
