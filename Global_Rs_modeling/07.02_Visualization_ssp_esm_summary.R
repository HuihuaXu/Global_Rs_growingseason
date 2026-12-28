rm(list=ls())
library(dplyr)
library(tidyr)
library(ggplot2)
library(ggtext)
library(vroom)
library(readr)
library(terra)
library(purrr)
library(patchwork)
source("./10-1_Global_Rs_Modeling_WC/0_Functions_for_Plot.R")

pred_root_a <- "./10-1_Global_Rs_Modeling_WC/04_Global_Predict/260704_ssp/"
pred_root_gs <- "./10-1_Global_Rs_Modeling_WC/04_Global_Predict/260716_ssp_strict/"
grid_root <- "./10-1_Global_Rs_Modeling_WC/03_Global_Mapping/260704_ssp/"
output_root <- "./10-1_Global_Rs_Modeling_WC/05_figures/260711_final_8220/ssp/"

for (ssp in list.dirs(pred_root_gs, full.names = FALSE, recursive = FALSE)) {
  for (esm in list.dirs(file.path(pred_root_gs, ssp, "Pred_gsyr_onlyNDVI"),
                       full.names = FALSE, recursive = FALSE)) {
    pred_path_a <- file.path(pred_root_a, ssp, "Pred_annual_onlyNDVI", esm)
    pred_path_gs <- file.path(pred_root_gs, ssp, "Pred_gsyr_onlyNDVI", esm)
    grid_path <- file.path(grid_root, ssp, esm, "Global_Grid_2015.rds")
    output_path <- file.path(output_root, ssp, esm)
    dir.create(output_path, recursive = TRUE, showWarnings = FALSE)
# 1. Build grid-area lookup ====
template_df <- readRDS(grid_path)
### Create a raster template to calculate cell area
r_template <- terra::rast(res = 0.5, xmin = -180, xmax = 180, ymin = -90, ymax = 90, crs = "OGC:CRS84")
cell_area <- terra::cellSize(r_template, unit = "km")
template_df <- rename(template_df, Longitude = x, Latitude = y)

### Extract area values
grid_area <- template_df %>%
  dplyr::select(Longitude, Latitude) %>%
  dplyr::mutate(
    # Round coordinates to ensure matching
    Longitude = round(Longitude, 3),
    Latitude = round(Latitude, 3),
    Grid_area_km2 = terra::extract(cell_area, cbind(Longitude, Latitude))[,1]
  ) %>%
  dplyr::filter(!is.na(Grid_area_km2)) %>%
  dplyr::mutate(
    Grid_area_m2 = Grid_area_km2 * 1e6
  ) %>%
  dplyr::select(Longitude, Latitude, Grid_area_km2, Grid_area_m2) %>%
  distinct() %>% # Ensure unique grid cells
  drop_na()
# 2. Process Combined Data (Optimized) ====
## 2.1 Helper Function: Calc Global Stats ----
calc_global_stats <- function(df, val_col, sd_col, year_val) {
  df %>%
    dplyr::summarise(
      Year = year_val,
      Land_area_km2 = sum(Grid_area_km2, na.rm = TRUE),
      Global_Mean_Flux = sum(.data[[val_col]] * Grid_area_m2, na.rm = TRUE) / sum(Grid_area_m2, na.rm = TRUE),
      Global_Total_PgC = sum(.data[[val_col]] * Grid_area_m2, na.rm = TRUE) * 1e-15,
      Global_SD_Flux   = sum(.data[[sd_col]] * Grid_area_m2, na.rm = TRUE) / sum(Grid_area_m2, na.rm = TRUE),
      Global_SD_PgC    = sum(.data[[sd_col]] * Grid_area_m2, na.rm = TRUE) * 1e-15,
      Global_SE_Flux   = (sum(.data[[sd_col]] * Grid_area_m2, na.rm = TRUE) / sum(Grid_area_m2, na.rm = TRUE)) / sqrt(n()),
      Global_SE_PgC    = (sum(.data[[sd_col]] * Grid_area_m2, na.rm = TRUE) * 1e-15) / sqrt(n())
    )
}

## 2.2 Main Processing Loop ----
year_range <- 2015:2100
all_years_ann <- list()
all_years_gs  <- list()
all_years_ngs <- list()

for (yr in year_range) {
  f_annual <- file.path(pred_path_a, paste0("Rs_pred_", yr, ".rds"))
  dt_annual <- readRDS(f_annual) %>%
    dplyr::rename(Longitude = 1, Latitude = 2, Rs_pred_mean_ann = Rs_pred_mean, Rs_pred_sd_ann = Rs_pred_sd_model) %>%
    dplyr::mutate(Longitude = round(Longitude, 3), Latitude = round(Latitude, 3))
  
  f_gs <- file.path(pred_path_gs, paste0("Rs_pred_", yr, ".rds"))
  dt_gs <- readRDS(f_gs) %>%
    dplyr::rename(Longitude = 1, Latitude = 2, Rs_pred_mean_gs = Rs_pred_mean, Rs_pred_sd_gs = Rs_pred_sd_model) %>%
    dplyr::mutate(Longitude = round(Longitude, 3), Latitude = round(Latitude, 3))
  
  dt_calc <- dt_gs %>%
    dplyr::inner_join(dt_annual, by = c("Longitude", "Latitude")) %>%
    dplyr::inner_join(grid_area, by = c("Longitude", "Latitude")) %>%
    dplyr::mutate(
        Ann_Flux = Rs_pred_mean_ann,  Ann_SD = Rs_pred_sd_ann,
        GS_Flux  = Rs_pred_mean_gs, GS_SD = Rs_pred_sd_gs,
        NGS_Flux = Ann_Flux - GS_Flux, NGS_SD = sqrt(Ann_SD^2 + GS_SD^2))

  all_years_ann[[as.character(yr)]] <- calc_global_stats(dt_calc, "Ann_Flux", "Ann_SD", yr)
  all_years_gs[[as.character(yr)]]  <- calc_global_stats(dt_calc, "GS_Flux",  "GS_SD",  yr)
  all_years_ngs[[as.character(yr)]] <- calc_global_stats(dt_calc, "NGS_Flux", "NGS_SD", yr)
  
  rm(dt_gs, dt_annual, dt_calc); gc() 
}

# 6. Bind and Save
df_annual <- dplyr::bind_rows(all_years_ann) %>% mutate(Type = "Annual Rs")
write_csv(df_annual, file.path(output_path, "Annual_Rs_SSP_Trend.csv"))

df_gs <- dplyr::bind_rows(all_years_gs) %>% mutate(Type = "Growing Season Rs")
write_csv(df_gs, file.path(output_path, "GS_Rs_SSP_Trend.csv")) # Fixed filename

df_ngs <- dplyr::bind_rows(all_years_ngs) %>% mutate(Type = "Non-Growing Season Rs")
write_csv(df_ngs, file.path(output_path, "NGS_Rs_SSP_Trend.csv")) # Fixed filename


# 3. Plot ====
## 3.1. Trend plots (Ribbon for Uncertainty) ----
### Theme setting
PTs = theme(axis.text   = element_markdown(size=6,color = "black"),
            axis.title  = element_markdown(size=7,color = "black"),
            plot.title = element_markdown(size = 7,color = "black"),
            panel.background=element_blank(),
            panel.grid.major = element_blank(),
            panel.grid.minor = element_blank(),
            panel.border = element_rect(colour = "black", fill=NA, linewidth=0.5),
            legend.position = "none",
            plot.margin = margin(0.1,0.1,0.1,0.1, "cm"))
### Annual Rs (Pg C)
(summary_annual_pgc <- summary(lm(Global_Total_PgC ~ Year, data = df_annual)))
annual_pgc_label <- data.frame(Label = paste0("slope = ", round(summary_annual_pgc$coefficients["Year", "Estimate"], 3),
                                 ", <i>P</i> ", ifelse(summary_annual_pgc$coefficients["Year", "Pr(>|t|)"] < 0.001, "< 0.001", paste0("= ", round(summary_annual_pgc$coefficients["Year", "Pr(>|t|)"], 3)))))
p_annual_pgc <- ggplot(df_annual, aes(x = Year, y = Global_Total_PgC)) + 
  geom_point(color = "#2171b5", size = 0.5, stroke = 0.2) +
  geom_line(color = "#2171b5", linewidth = 0.3) +
  geom_richtext(data = annual_pgc_label, aes(x =-Inf, y = Inf, label = Label),
            inherit.aes = FALSE, hjust = -0.02,vjust = 1.3, size = 2.5, label.colour = NA, fill = NA) +
  labs(x = "Year", y = expression("Annual Rs (Pg C)")) +
  scale_x_continuous(breaks = seq(2020, 2100, 20), limits = c(2015, 2100)) +
  PTs
ggsave(file.path(output_path, "01.1_Annual_Rs_SSP_Trend_pgc.tiff"), p_annual_pgc, width = 7, height = 5, unit = "cm", dpi = 600)
### GS Rs (Pg C)
(summary_gs_pgc <- summary(lm(Global_Total_PgC ~ Year, data = df_gs)))
gs_pgc_label <- data.frame(Label = paste0("slope = ", round(summary_gs_pgc$coefficients["Year", "Estimate"], 3),
                                 ", <i>P</i> ", ifelse(summary_gs_pgc$coefficients["Year", "Pr(>|t|)"] < 0.001, "< 0.001", paste0("= ", round(summary_gs_pgc$coefficients["Year", "Pr(>|t|)"], 3)))))
p_gs_pgc <- ggplot(df_gs, aes(x = Year, y = Global_Total_PgC)) + 
  geom_point(color = "#756bb1", size = 0.5, stroke = 0.2) +
  geom_line(color = "#756bb1", linewidth = 0.3) +
  geom_richtext(data = gs_pgc_label, aes(x =-Inf, y = Inf, label = Label),
            inherit.aes = FALSE, hjust = -0.02,vjust = 1.3, size = 2.5, label.colour = NA, fill = NA) +
  labs(x = "Year", y = expression("Growing-season Rs (Pg C)")) +
  scale_x_continuous(breaks = seq(2020, 2100, 20), limits = c(2015, 2100)) +
  PTs
ggsave(file.path(output_path, "01.2_GS_Rs_SSP_Trend_pgc.tiff"), p_gs_pgc, width = 7, height = 5, unit = "cm", dpi = 600)
### NGS Rs (Pg C)
(summary_ngs_pgc <- summary(lm(Global_Total_PgC ~ Year, data = df_ngs)))
ngs_pgc_label <- data.frame(Label = paste0("slope = ", round(summary_ngs_pgc$coefficients["Year", "Estimate"], 3),
                                 ", <i>P</i> ", ifelse(summary_ngs_pgc$coefficients["Year", "Pr(>|t|)"] < 0.001, "< 0.001", paste0("= ", round(summary_ngs_pgc$coefficients["Year", "Pr(>|t|)"], 3)))))

p_ngs_pgc <- ggplot(df_ngs, aes(x = Year, y = Global_Total_PgC)) + 
  geom_point(color = "#e6550d", size = 0.5, stroke = 0.2) +
  geom_line(color = "#e6550d", linewidth = 0.3) +
  geom_richtext(data = ngs_pgc_label, aes(x =-Inf, y = Inf, label = Label),
            hjust = -0.02,vjust = 1.3, size = 2.5, label.colour = NA, fill = NA) +
  labs(x = "Year", y = expression("Non-growing-season Rs (Pg C)")) +
  scale_x_continuous(breaks = seq(2020, 2100, 20), limits = c(2015, 2100)) +
  PTs
ggsave(file.path(output_path, "01.3_NGS_Rs_SSP_Trend_pgc.tiff"), p_ngs_pgc, width = 7, height = 5, unit = "cm", dpi = 600)
### Combined Plot Pg C
p_trend_pgc <- p_annual_pgc | p_gs_pgc | p_ngs_pgc
ggsave(file.path(output_path, "01.0_Rs_SSP_Trend_Combine_pgc.tiff"), p_trend_pgc, width = 21, height = 5, unit = "cm", dpi = 600)
  }
}
