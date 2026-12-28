library(dplyr)
library(ggplot2)
library(vroom)
library(terra)
library(patchwork)
library(rnaturalearth)
library(rnaturalearthdata)
library(tidyr)

# 1. Settings
output_path <- "./10-1_Global_Rs_Modeling_WC/05_figures/260711_final_8020/ssp/diff_map/"
dir.create(output_path, showWarnings = FALSE, recursive = TRUE)
esm_models <- c("ACCESS-ESM1-5", "CESM2", "MIROC-ES2L", "MPI-ESM1-2-LR", "UKESM1-0-LL")
ssp_scenarios <- c("126", "245", "585")
r_templ <- terra::rast(res = 0.5, xmin = -180, xmax = 180, ymin = -90, ymax = 90, crs = "OGC:CRS84")
as_num <- function(x) as.numeric(as.character(x))


# 3. Process Models
all_ssp_data <- list()
for (ssp in ssp_scenarios) {
  cat(paste0("### Processing SSP ", ssp, "...\n"))
  
  path_ann <- paste0("./10-1_Global_Rs_Modeling_WC/04_Global_Predict/260704_ssp/ssp", ssp, "/Pred_annual_onlyNDVI/")
  path_gs  <- paste0("./10-1_Global_Rs_Modeling_WC/04_Global_Predict/260716_ssp/ssp", ssp, "/Pred_gsyr_onlyNDVI/")
  
  model_list <- list()
  for (m in esm_models) {
    cat("  ->", m, "\n")
    # Read 2015 and 2100 files
    f_a15 <- file.path(path_ann, m, "Rs_pred_2015.rds")
    f_a00 <- file.path(path_ann, m, "Rs_pred_2100.rds")
    f_g15 <- file.path(path_gs,  m, "Rs_pred_2015.rds")
    f_g00 <- file.path(path_gs,  m, "Rs_pred_2100.rds")
    
    if(!all(file.exists(f_a15, f_a00, f_g15, f_g00))) {
      warning(paste("Missing files for", m, "SSP", ssp))
      next
    }

    # Read Data
    d_a15 <- readRDS(f_a15)[, c(1, 2, 4)] %>%
      setNames(c("Longitude","Latitude","Val")) %>%
      mutate(Longitude = round(Longitude, 3),
             Latitude = round(Latitude, 3),
             Val = Val)
    d_a00 <- readRDS(f_a00)[[4]]
    d_g15 <- readRDS(f_g15)[[4]]
    d_g00 <- readRDS(f_g00)[[4]]
    
    # Compute Absolute Diff
    model_list[[m]] <- d_a15 %>%
      mutate(
        diff_a = d_a00 - Val,
        diff_g = d_g00 - d_g15
      ) %>%
      mutate(
        Diff_Ann = diff_a,
        Diff_GS  = diff_g,
        Diff_NGS = diff_a - diff_g
      ) %>%
      select(Longitude, Latitude, Diff_Ann, Diff_GS, Diff_NGS)
  }
  
  if(length(model_list) > 0){
    # Average Ensemble
    df_mean <- bind_rows(model_list) %>%
      group_by(Longitude, Latitude) %>%
      summarise(across(starts_with("Diff"), \(x) mean(x, na.rm = TRUE)), .groups = "drop") %>%
      mutate(SSP = paste0("SSP", ssp))
    
    all_ssp_data[[ssp]] <- df_mean
  }
}

final_df <- bind_rows(all_ssp_data) %>%
  tidyr::pivot_longer(cols = c(Diff_Ann, Diff_GS, Diff_NGS), names_to = "Rs_Type", values_to = "Value")
head(final_df)
final_df <- final_df %>%
  mutate(SSP = recode(SSP, "SSP126" = "SSP 1-2.6", "SSP245" = "SSP 2-4.5", "SSP585" = "SSP 5-8.5"),
         Rs_Type = recode(Rs_Type, "Diff_Ann" = "Annual Rs", "Diff_GS" = "Growing-season Rs", "Diff_NGS" = "Non-growing season Rs"),
         Rs_text = recode(Rs_Type, "Annual Rs" = "Annual <i>R</i><sub>s</sub>", "Growing-season Rs" = "Growing-season <i>R</i><sub>s</sub>", "Non-growing season Rs" = "Non-growing season <i>R</i><sub>s</sub>")) %>%
  mutate(SSP = factor(SSP, levels = c("SSP 1-2.6", "SSP 2-4.5", "SSP 5-8.5")),
         Rs_Type = factor(Rs_Type, levels = c("Annual Rs", "Growing-season Rs", "Non-growing season Rs")))


# 4. Plotting
library(ggtext)
PTs <- theme(panel.grid = element_blank(), panel.background = element_blank(),
             panel.border = element_rect(color = "black", fill = NA, linewidth = 0.5),
             axis.ticks = element_line(color = "black", linewidth = 0.2), axis.ticks.length = unit(0.05, "cm"),
             plot.title = element_markdown(size = 6, hjust = 0.5, face = "bold"),
             axis.text = element_markdown(size = 6,color = "black"), axis.title = element_blank(), 
             plot.margin = unit(c(0.1,0.1,0.2,0.1),"cm"),
             strip.background = element_rect(color = "black", fill = NA, linewidth = 0.5), 
             strip.text = element_markdown(size = 6))

# Determine color limits (98th percentile)
lim_val <- quantile(abs(final_df$Value), 0.98, na.rm=T)
color_bar <- c("#4575b4", "#91bfdb", "#e0f3f8", "#fee090", "#fc8d59", "#d73027")
world_map <- ne_coastline(scale = "medium", returnclass = "sf")

p_grid <- ggplot(final_df) +
  geom_tile(aes(x = Longitude, y = Latitude, fill = Value)) +
  scale_fill_gradientn(colors = color_bar, limits = c(-lim_val, lim_val), oob = scales::squish, 
                       name = "\u0394 <i>R</i><sub>s</sub> (g C m<sup>&minus;2</sup> yr<sup> &minus;1</sup>)") +
  geom_sf(data = world_map, fill = NA, color = "#343333", linewidth = 0.05) +
  coord_sf(xlim = c(-180, 180), ylim = c(-65, 90), expand = FALSE) +
  scale_y_continuous(breaks = seq(-60, 90, 30), limits = c(-65, 90)) +
  facet_grid(SSP ~ Rs_text) +
  PTs +
  theme(legend.position = "bottom", legend.direction = "horizontal",
        legend.key.width = unit(1.5, "cm"), legend.key.height = unit(0.2, "cm"), 
        legend.text = element_text(size=6),
        legend.margin = margin(0, 0, 0, 0)) + 
  guides(fill = guide_colorbar(title.position = "top", title.hjust = 0.5,
                               title.theme = element_markdown(size = 6, hjust = 0.5)))

ggsave(file.path(output_path, "Map_Diff_Combined_All_SSPs_new.tiff"), p_grid, width = 15, height = 9.5, units = "cm", dpi = 600, compression = "lzw")
ggsave(file.path(output_path, "Map_Diff_Combined_All_SSPs_new.pdf"), p_grid, width = 15, height = 9.5, units = "cm", dpi = 600, device = cairo_pdf)

