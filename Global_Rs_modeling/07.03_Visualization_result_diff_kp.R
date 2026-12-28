library(dplyr)
library(terra)
library(ggplot2)
library(patchwork)
library(tidyr)
library(ggtext)
library(RANN)
setwd("F:/1-Scientific_Work/2-Global Rs Growingseason/1-analysis/")
output_path <- "./10-1_Global_Rs_Modeling_WC/05_figures/260711_final_8220/"
dir.create(output_path, recursive = TRUE, showWarnings = FALSE)


# 1. Load inputs ====
pred_dir_annual <- "./10-1_Global_Rs_Modeling_WC/04_Global_Predict/260715/Pred_annual_onlyNDVI/"
pred_dir_gs <- "./10-1_Global_Rs_Modeling_WC/04_Global_Predict/260716/Pred_gsyr_onlyNDVI_strict/"
pred_dir_ngs <- "./10-1_Global_Rs_Modeling_WC/04_Global_Predict/260716/Pred_ngs_onlyNDVI_strict/"
grid_template_path <- "./10-1_Global_Rs_Modeling_WC/03_Global_Mapping/260701_full/Global_Grid_1982.rds"
year_start <- 1982
year_end <- 2020
years_40yr <- year_start:year_end

template_df <- readRDS(grid_template_path) %>% dplyr::filter(!is.na(LC_type))
r_template <- terra::rast(res = 0.05, xmin = -180, xmax = 180, ymin = -90, ymax = 90, crs = "OGC:CRS84")
cell_area <- terra::cellSize(r_template, unit = "km")
grid_area <- template_df %>%
  dplyr::mutate(Longitude = round(Longitude, 3), Latitude = round(Latitude, 3),
                Grid_area_km2 = terra::extract(cell_area, cbind(Longitude, Latitude))[, 1],
                Grid_area_m2 = Grid_area_km2 * 1e6) %>%
  dplyr::filter(!is.na(Grid_area_km2)) %>%
  dplyr::select(Longitude, Latitude, Grid_area_km2, Grid_area_m2) %>%
  dplyr::distinct(Longitude, Latitude, .keep_all = TRUE) %>%
  tidyr::drop_na(Longitude, Latitude, Grid_area_km2, Grid_area_m2)

kp_biome_path <- "./10-1_Global_Rs_Modeling_WC/01_Data_for_Modeling/Biome_Data/Koppen/koppen_geiger_0p00833333_1991_2020.tif"
biome_levels <- c("Tropical", "Subtropical", "Temperate", "Mediterranean", "Boreal", "Arctic")

koppen_code_lookup <- c(
  "1" = "Af", "2" = "Am", "3" = "Aw",
  "4" = "BWh", "5" = "BWk", "6" = "BSh", "7" = "BSk",
  "8" = "Csa", "9" = "Csb", "10" = "Csc",
  "11" = "Cwa", "12" = "Cwb", "13" = "Cwc",
  "14" = "Cfa", "15" = "Cfb", "16" = "Cfc",
  "17" = "Dsa", "18" = "Dsb", "19" = "Dsc", "20" = "Dsd",
  "21" = "Dwa", "22" = "Dwb", "23" = "Dwc", "24" = "Dwd",
  "25" = "Dfa", "26" = "Dfb", "27" = "Dfc", "28" = "Dfd",
  "29" = "ET", "30" = "EF"
)

classify_koppen_biome <- function(koppen_code) {
  kp <- koppen_code_lookup[as.character(koppen_code)]
  dplyr::case_when(
    kp %in% c("Af", "Am", "Aw") ~ "Tropical",
    kp %in% c("BWh", "BSh", "Cwa", "Cfa") ~ "Subtropical",
    kp %in% c("Csa", "Csb", "Csc") ~ "Mediterranean",
    kp %in% c("BWk", "BSk", "Cfb", "Cwb", "Cfc", "Cwc", "Dsa", "Dwa", "Dfa") ~ "Temperate",
    kp %in% c("Dsb", "Dwb", "Dfb", "Dsc", "Dwc", "Dfc", "Dsd", "Dwd", "Dfd") ~ "Boreal",
    kp %in% c("ET", "EF") ~ "Arctic",
    TRUE ~ NA_character_
    )}

kp_rast <- terra::rast(kp_biome_path)
kp_extract <- terra::extract(kp_rast, grid_area[, c("Longitude", "Latitude")])
kp_values <- kp_extract[[2]]
kp_df <- grid_area %>%
  dplyr::mutate(
    Koppen_Code = kp_values,
    Koppen_Class = koppen_code_lookup[as.character(Koppen_Code)],
    Biome = classify_koppen_biome(Koppen_Code)
  ) %>%
  dplyr::select(Longitude, Latitude, Koppen_Code, Koppen_Class, Biome)

grid_area_kp <- grid_area %>% dplyr::left_join(kp_df, by = c("Longitude", "Latitude"))
biome_na <- which(is.na(grid_area_kp$Biome))
if (length(biome_na) > 0) {
  biome_valid <- grid_area_kp %>% dplyr::filter(!is.na(Biome))
  biome_nn <- RANN::nn2(as.matrix(biome_valid[, c("Longitude", "Latitude")]),
                        as.matrix(grid_area_kp[biome_na, c("Longitude", "Latitude")]), k = 1)
  grid_area_kp$Biome[biome_na] <- biome_valid$Biome[biome_nn$nn.idx[, 1]]
}
grid_area_kp <- grid_area_kp %>%
  dplyr::mutate(Biome = factor(Biome, levels = biome_levels)) %>%
  tidyr::drop_na(Biome)

kp_area_summary <- grid_area_kp %>%
  dplyr::group_by(Biome) %>%
  dplyr::summarise(Land_area_km2 = sum(Grid_area_km2, na.rm = TRUE), .groups = "drop")
write.csv(kp_area_summary, file.path(output_path, "Rs_koppen_biome_area_8020_new.csv"), row.names = FALSE)

# 2. Helpers ====
load_pred_year <- function(pred_dir, year, grid_area_df) {
  readRDS(file.path(pred_dir, paste0("Rs_pred_", year, ".rds"))) %>%
    dplyr::rename(Longitude = 1, Latitude = 2) %>%
    dplyr::transmute(Longitude = round(Longitude, 3), Latitude = round(Latitude, 3),
                     Rs_pred_mean, Rs_pred_sd_model) %>%
    dplyr::inner_join(grid_area_df, by = c("Longitude", "Latitude"))
}

get_grid_diff_rs <- function(pred_dir, start_year, end_year, grid_area_df, type_name) {
  dt_start <- load_pred_year(pred_dir, start_year, grid_area_df) %>%
    dplyr::select(Longitude, Latitude, Grid_area_km2, Grid_area_m2, Biome, Value_Start = Rs_pred_mean)
  dt_end <- load_pred_year(pred_dir, end_year, grid_area_df) %>%
    dplyr::select(Longitude, Latitude, Value_End = Rs_pred_mean)
  dt_start %>% dplyr::inner_join(dt_end, by = c("Longitude", "Latitude")) %>%
    dplyr::mutate(Diff = Value_End - Value_Start, Type = type_name)
}

# 3. Diff map and biome box plot ====
annual_diff <- get_grid_diff_rs(pred_dir_annual, year_start, year_end, grid_area_kp, "Annual")
gs_diff <- get_grid_diff_rs(pred_dir_gs, year_start, year_end, grid_area_kp, "Growing Season")
ngs_diff <- get_grid_diff_rs(pred_dir_ngs, year_start, year_end, grid_area_kp, "Non-growing Season")
diff_all <- dplyr::bind_rows(annual_diff, gs_diff, ngs_diff) %>%
  dplyr::mutate(Type = factor(Type, levels = c("Annual", "Growing Season", "Non-growing Season")))

diff_box <- diff_all %>%
  group_by(Type, Biome) %>%
  summarise(ymin = quantile(Diff, 0.05, na.rm = TRUE), lower = quantile(Diff, 0.25, na.rm = TRUE),
            middle = median(Diff, na.rm = TRUE), upper = quantile(Diff, 0.75, na.rm = TRUE),
            ymax = quantile(Diff, 0.95, na.rm = TRUE), mean_diff = mean(Diff, na.rm = TRUE), .groups = "drop") %>%
  mutate(Type_text = recode(Type, Annual = "Annual <i>R</i><sub>s</sub>", `Growing Season` = "Growing-season <i>R</i><sub>s</sub>", `Non-growing Season` = "Non-growing season <i>R</i><sub>s</sub>"))
write.csv(diff_box, file.path(output_path, "Rs_diff_koppen_summary_8020_new.csv"), row.names = FALSE)

biome_flux_diff <- diff_all %>%
  dplyr::group_by(Type, Biome) %>%
  dplyr::summarise(
    Land_area_km2 = sum(Grid_area_km2, na.rm = TRUE),
    Mean_diff_gC_m2_yr = sum(Diff * Grid_area_m2, na.rm = TRUE) / sum(Grid_area_m2, na.rm = TRUE),
    Total_diff_PgC_yr = sum(Diff * Grid_area_m2, na.rm = TRUE) * 1e-15,
    .groups = "drop") %>%
  dplyr::mutate(
    Type = factor(Type, levels = c("Annual", "Growing Season", "Non-growing Season")),
    Biome = factor(Biome, levels = biome_levels),
    Type_text = dplyr::recode(Type, Annual = "Annual <i>R</i><sub>s</sub>",
                              `Growing Season` = "Growing-season <i>R</i><sub>s</sub>",
                              `Non-growing Season` = "Non-growing season <i>R</i><sub>s</sub>"))

write.csv(biome_flux_diff, file.path(output_path, "Rs_total_flux_diff_koppen_biome_8020_new.csv"), row.names = FALSE)


# 4. Biome plot of Rs diff ====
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

type_colors <- c("Annual" = "#a63603", "Growing Season" = "#1a61a0", "Non-growing Season" = "#9963b8")
biome_colors <- c("Tropical" = "#D95F5F", "Subtropical" = "#E69F00",
                  "Temperate" = "#4DAF4A", "Mediterranean" = "#B56A1E",
                  "Boreal" = "#377EB8", "Arctic" = "#8E6BBE")

p_diff_biome <- ggplot(diff_box, aes(x = Biome, fill = Biome, color = Biome)) +
  geom_boxplot(aes(ymin = ymin, lower = lower, middle = middle, upper = upper, ymax = ymax),
               stat = "identity", linewidth = 0.2, alpha = 0.5) +
  geom_point(aes(y = mean_diff), shape = 24, size = 1, stroke = 0.2, fill = "white") +
  geom_hline(yintercept = 0, linetype = "dashed", color = "black", linewidth = 0.1) +
  facet_wrap(~ Type_text, nrow = 1) +
  scale_fill_manual(values = biome_colors) +
  scale_color_manual(values = biome_colors) +
  labs(x = NULL, y = "\u0394 <i>R</i><sub>s</sub> (2020 &minus; 1982)<br>(g C m<sup>&minus;2</sup> yr<sup>&minus;1</sup>)") +
  PTs + theme(axis.title.x = element_blank(), axis.text.x = element_text(size = 6, angle = 30, hjust = 1),
              legend.position = "none", strip.background = element_blank(),
              strip.text = element_markdown(size = 6, color = "black", hjust = 0),
              axis.title.y = element_markdown(size = 6, lineheight = 0.9, colour = "black", hjust = 0.5),
              axis.ticks.y = element_line(linewidth = 0.3, color = "black"))

ggsave(file.path(output_path, "03.1_rs_diff_koppen_8020_new.tiff"), p_diff_biome, width = 14, height = 6.5, units = "cm", dpi = 600, compression = "lzw")
ggsave(file.path(output_path, "03.1_rs_diff_koppen_8020_new.pdf"), p_diff_biome, width = 14, height = 6.5, units = "cm", dpi = 300, device = cairo_pdf)

p_flux_diff_biome <- ggplot(biome_flux_diff, aes(x = Biome, y = Total_diff_PgC_yr, fill = Biome, color = Biome)) +
  geom_col(width = 0.85, linewidth = 0.3, alpha = 0.5) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "black", linewidth = 0.1) +
  facet_wrap(~ Type_text, nrow = 1, axis.labels = "all_y") +
  scale_fill_manual(values = biome_colors) +
  scale_color_manual(values = biome_colors) +
  labs(x = NULL, y = "\u0394 <i>R</i><sub>s</sub> total flux (2020 &minus; 1982)<br>(Pg C yr<sup>&minus;1</sup>)") +
  PTs + theme(axis.title.x = element_blank(), axis.text.x = element_text(size = 6, angle = 30, hjust = 1),
              legend.position = "none", strip.background = element_blank(),
              strip.text = element_markdown(size = 6, color = "black", hjust = 0),
              axis.title.y = element_markdown(size = 6, lineheight = 0.9, colour = "black", hjust = 0.5),
              axis.ticks.y = element_line(linewidth = 0.3, color = "black"),
              panel.spacing.x = unit(0.16, "cm"),
              plot.margin = margin(0.08, 0.08, 0.08, 0.08, "cm"))
ggsave(file.path(output_path, "03.1_rs_total_flux_diff_koppen_biome_8020_new.tiff"), p_flux_diff_biome, width = 14.5, height = 6.5, units = "cm", dpi = 600, compression = "lzw")
ggsave(file.path(output_path, "03.1_rs_total_flux_diff_koppen_biome_8020_new.pdf"), p_flux_diff_biome, width = 14.5, height = 6.5, units = "cm", dpi = 300, device = cairo_pdf)

p_biome_diff <- (p_diff_biome / p_flux_diff_biome) + plot_layout(heights = c(1, 1))
ggsave(file.path(output_path, "03.0_Rs_diff_kp_8020_full_new.tiff"), p_biome_diff, width = 14.5, height = 13, units = "cm", dpi = 600, compression = "lzw")
ggsave(file.path(output_path, "03.0_Rs_diff_kp_8020_full_new.pdf"), p_biome_diff, width = 14.5, height = 13, units = "cm", dpi = 300, device = cairo_pdf)
