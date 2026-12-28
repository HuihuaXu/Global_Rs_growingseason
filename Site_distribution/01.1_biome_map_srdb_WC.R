library(terra)
library(ggplot2)
library(ggtext)
library(plotbiomes)
library(viridis)
library(dplyr)
library(rnaturalearth)
library(ggnewscale)
library(patchwork)
out_path <- "2_site_distribution/results_260715/"
dir.create(out_path, recursive = TRUE, showWarnings = FALSE)

# 1. input data ====
dt_srdb <- read.csv("./1_data_preprocess/2-input_data/1_SRDB/2_v2024_using/01.0_srdb_full.csv")

dt_site <- dt_srdb %>%
  group_by(Latitude,Longitude) %>%
  mutate(Rs_annual_avg = mean(Rs_annual, na.rm = TRUE),
         Rs_gs_avg = mean(Rs_growingseason_yr, na.rm = TRUE)) %>%
  distinct(Latitude, Longitude, Rs_annual_avg, Rs_gs_avg, .keep_all = TRUE) %>% dplyr::select(6:7, 9:10, 25:26)
dt_site_annual <- dt_site %>% filter(Rs_annual_avg > 0)
dt_site_gs <- dt_site %>% filter(Rs_gs_avg > 0)


# 3. base map with biomes ====
biome_df <- read.csv("./2_Site_distribution/results_wc/01.3_whittaker_biome_map_0.05.csv")
### get coastline boundary
coastline_sf <- ne_coastline(scale = "medium", returnclass = "sf")
### theme set
PTs <- theme(panel.background=element_blank(),
             panel.border = element_rect(colour = "black", fill = NA, linewidth = 0.5),
             axis.title = element_markdown(size = 6, color = "black"),
             axis.text = element_markdown(size = 6, color = "black"),
             axis.ticks = element_line(linewidth = 0.3,, color = "black"),
             axis.ticks.length = unit(0.05, "cm"),
             legend.position = c(0.05, 0.35), legend.background = element_blank(),
             legend.key.width = unit(0.25, "cm"), legend.key.height = unit(0.4, "cm"),
             legend.box = "vertical", legend.box.spacing = unit(0.1, "cm"),
             legend.spacing = unit(0.1, "cm"), 
             legend.text = element_text(size = 6, color = "black"),
             legend.title = element_markdown(size = 6, color = "black", hjust = 0), legend.title.position = "top",
             panel.grid = element_blank(),
             plot.margin = margin(t = 0.1, r = 0, b = 0.1, l = 0, unit = "cm"))


### 3.6.1. annual Rs ----
head(biome_df)
p_annual <- ggplot() +
  ggrastr::rasterise(geom_tile(data = biome_df, aes(x = x, y = y, fill = biome_code), alpha = 0.6), dpi = 600) +
  scale_fill_manual(name = "Whittaker Biomes", values = Ricklefs_colors, na.value = "white") +
  ggrastr::rasterise(geom_sf(data = coastline_sf, color = "grey", linewidth = 0.1), dpi = 600) + 
  guides(fill = "none") + 
  new_scale_fill() +
  geom_point(data = dt_site_annual %>% arrange(Rs_annual_avg), aes(x = Longitude, y = Latitude, fill = Rs_annual_avg), shape = 21, color = "black", stroke = 0.1, size = 1) + 
  scale_fill_gradientn(name = "Annual <i>R</i><sub>s</sub><br>(g C m<sup> -2</sup> yr<sup> -1</sup>)", colours = c("#FDC086", "#e76f51", "#8B0000"), breaks = seq(0,3000,1000), limits = c(0,3300), na.value = NA) +
  labs(x = "Longitude", y = "Latitude") +
  coord_sf(xlim = c(-180, 180), ylim = c(-85, 85), expand = FALSE) +
  guides(fill = guide_colorbar(barwidth = unit(0.25, "cm"), barheight = unit(1.5, "cm"))) + PTs + theme(axis.title.x = element_blank(), legend.position = c(0.11, 0.35))

### 3.6.2. growing season Rs ----
# Create the map part
p_gs_map <- ggplot() +
  ggrastr::rasterise(geom_tile(data = biome_df, aes(x = x, y = y, fill = biome_code), alpha = 0.6), dpi = 600) +
  scale_fill_manual(name = "Whittaker Biomes", values = Ricklefs_colors, na.value = "white") +
  ggrastr::rasterise(geom_sf(data = coastline_sf, color = "grey", linewidth = 0.1), dpi = 600) + 
  guides(fill = "none") + 
  new_scale_fill() +
  geom_point(data = dt_site_gs %>% arrange(Rs_gs_avg), aes(x = Longitude, y = Latitude, fill = Rs_gs_avg), shape = 24, color = "black", stroke = 0.15, size = 1) +
  scale_fill_gradientn(name = "Growing-season <i>R</i><sub>s</sub><br>(g C m<sup> -2</sup> yr<sup> -1</sup>)", colours = c("#99CCFF", "#4A90E2", "#003366"), breaks = seq(0,3000,1000), limits = c(0,3300), na.value = NA) +
  labs(x = "Longitude", y = "Latitude") + 
  coord_sf(xlim = c(-180, 180), ylim = c(-85, 85), expand = FALSE) +
  guides(fill = guide_colorbar(barwidth = unit(0.25, "cm"), barheight = unit(1.5, "cm"))) + PTs + 
  theme(legend.position = c(0.11, 0.35))

# Extract biome legend
p_wb_leg <- ggplot(biome_df, aes(x=1, y=1, fill=biome_code)) + geom_tile(alpha = 0.6) + 
  scale_fill_manual(name = "Whittaker Biomes", values = Ricklefs_colors) +
  guides(fill = guide_legend(nrow = 3, title.position = "top", title.hjust = 0, byrow = TRUE)) +
  theme(legend.position = "bottom", legend.text = element_markdown(size = 6), legend.title = element_text(size = 6),
        legend.key.height = unit(0.25, "cm"), legend.key.spacing.y = unit(0.05,"cm"), legend.margin = margin(t = -0.5, r = 0, b = 0, l = 0, unit = "cm"))

get_legend <- function(a.gplot){
  tmp <- ggplot_gtable(ggplot_build(a.gplot))
  leg <- which(sapply(tmp$grobs, function(x) x$name) == "guide-box")
  legend <- tmp$grobs[[leg]]
  return(legend)
}
biome_leg <- get_legend(p_wb_leg)

p_map <- p_annual/p_gs_map/wrap_elements(biome_leg) + plot_layout(heights = c(4,4,1)) + 
  plot_annotation(tag_levels = list(c("a","b",""))) & 
  theme(plot.tag = element_markdown(size = 10, face = "bold"),
        plot.margin = margin(t = 0, r = 0, b = 0, l = 0, unit = "cm"))
#ggsave(paste0(out_path, "01.2_fig_s1ab.tiff"), plot = p_map, width = 13, height = 13, unit = "cm", dpi = 300)


# 4. biome point plot ====
## 4.1. get MAT & MAP ====
rast_wb_vars <- rast("./2_Site_distribution/results_wc/01.2_whittaker_biome_map_0.05.tif")
sites_vect <- vect(dt_site, geom = c("Longitude", "Latitude"), crs = "EPSG:4326")

MAT_val <- extract(rast_wb_vars["tmp_c"], sites_vect, method = "simple")
MAP_val <- extract(rast_wb_vars["prec_cm"], sites_vect, method = "simple")

dt_matched <- dt_site
dt_matched$MAT_cel <- MAT_val[, 2]
dt_matched$MAP_cm <- MAP_val[, 2]

dt_point <- dt_matched %>% group_by(MAT_cel, MAP_cm) %>%
  distinct(MAT_cel, MAP_cm, .keep_all = TRUE) %>% ungroup()

## 4.2. combine annual & gs Rs ----
dt_point_annual <- dt_point %>% filter(!is.na(Rs_annual_avg)) %>%arrange(Rs_annual_avg)
dt_point_gs <- dt_point %>% filter(!is.na(Rs_gs_avg)) %>%arrange(Rs_gs_avg)

## 4.3. point plot ----
p_point <- ggplot() + 
   geom_polygon(data = Whittaker_biomes, aes(x = temp_c, y = precp_cm, fill = biome), alpha = 0.6, color = "white", linewidth = 0.5) + 
   scale_fill_manual(name = "Whittaker Biomes", values = Ricklefs_colors, na.value = "white") +
   
   new_scale_fill() +
   geom_point(data = dt_point_annual, aes(x = MAT_cel, y = MAP_cm, fill = Rs_annual_avg), size = 1, stroke = 0.1, shape = 21, na.rm = TRUE) +
   scale_fill_gradientn(name = "Annual 𝘙ₛ\n(g C m⁻² yr⁻¹)", colours = c("#FDC086", "#e76f51", "#8B0000"), na.value = NA) +
   guides(fill = "none") + 
  
   new_scale_fill() +
   geom_point(data = dt_point_gs, aes(x = MAT_cel, y = MAP_cm, fill = Rs_gs_avg), size = 1, stroke = 0.1, shape = 24, na.rm = TRUE) +
   scale_fill_gradientn(name = "Growing-season 𝘙ₛ\n(g C m⁻² yr⁻¹)", colours = c("#99CCFF", "#4A90E2", "#003366"), na.value = NA) +
   guides(fill = "none") + 
   labs(x = expression("Mean annual temperature ("*degree*"C)"),
        y = "Mean annual precipitation (cm)") +
   PTs + 
   theme(legend.position = "none", plot.margin = margin(t = 0.1, r = 0.1, b = 0.1, l = 0.2, unit = "cm"))

ggsave(paste0(out_path, "01.3_fig_s1c1.tiff"), p_point, width = 7, height = 5, unit = "cm", dpi = 600)



# 5. biome bar & pie plot ====
## 5.1. preprocess ----
unique(dt_srdb$Biome)
dt_srdb_uni <- dt_srdb %>% 
  mutate(Record_number = as.numeric(gsub("^[AG]_", "", Record_number))) %>%
  group_by(Record_number) %>%
  mutate(Rs_annual = !is.na(Rs_annual)[1], Rs_growingseason_yr = !is.na(Rs_growingseason_yr)[1]) %>%
  distinct(Record_number, Rs_annual, Rs_growingseason_yr, .keep_all = TRUE) %>% ungroup()

dt_biome <- dt_srdb_uni %>%
  group_by(Biome) %>%
  mutate(Biome = ifelse(sum(!is.na(Biome))<=5, "Other", Biome)) %>% # Other includes Terrestrial, Semiarid, Grassland, Continental monsoon, Continental
  mutate(Biome_count = sum(!is.na(Biome))) %>%
  ungroup() %>%
  distinct(Biome, Biome_count) %>%
  arrange(desc(Biome_count)) %>%
  mutate(Biome = factor(Biome, levels = rev(Biome)),
         Biome_percent = round((Biome_count / sum(Biome_count)) * 100, 1),
         Biome_label = ifelse(Biome_percent >= 5, paste0(Biome_percent,"%"), ""))

## 5.2. bar & pie plot ----
### color set
biome_colors <- c("Boreal" = "#55A0FB",  "Temperate" = "#72b063", "Tropical" = "#DE767C", "Mediterranean" = "#e29135", "Arctic" = "#6c61af",  "Subtropical" = "#FFD373", "Alpine" = "#3B5BA8", "Other" = "#99989b")
### plotting
p_pie <- ggplot(dt_biome, aes(x = 1, y = Biome_count, fill = Biome)) +
    geom_col(width = 0.5, color = "white", linewidth = 0.2) +
    scale_fill_manual(values = biome_colors) +
    geom_text(aes(x = 1.05, label = Biome_label), position = position_stack(vjust = 0.5), size = 1.8) +
    coord_polar("y", start = 0) +
    theme_void() + theme(legend.position = "none")

p_bar <- ggplot() + 
    geom_col(data = dt_biome, aes(x = Biome_count, y = Biome, fill = Biome)) + 
    scale_fill_manual(values = biome_colors) +
    geom_text(data = dt_biome, aes(x = Biome_count, y = Biome, label = Biome_count), hjust = -0.1, size = 1.8) +
    guides(color = "none", fill = "none") + 
    labs(x = "Count", y = "") + 
    scale_x_continuous(limits = c(0, 2700), breaks = c(0,500,1000,1500,2000,2500)) +
    PTs+ theme(legend.position = "none")
### combine ----
pie_grob <- ggplotGrob(p_pie)
p_combine <- p_bar + annotation_custom(grob = pie_grob, xmin = max(dt_biome$Biome_count) * 0.05, xmax = max(dt_biome$Biome_count)*1.4, ymin = 0.2, ymax = 7) + theme(plot.margin = margin(t = 0.1, r = 0.1, b = 0.1, l = 0.1, unit = "cm"))
ggsave(paste0(out_path, "01.4_fig_s1d.tiff"), p_combine, width = 7, height = 5, unit = "cm", dpi = 300)
ggsave(paste0(out_path, "01.4_fig_s1d.pdf"), p_combine, width = 7, height = 5, unit = "cm", dpi = 300)

### Sum plot ====
fig_s1 <- p_map / (p_point | p_combine) + 
  plot_layout(heights = c(4,4,0.8,2.5)) + 
  plot_annotation(tag_levels = list(c('a','b','','c','d'))) & 
  theme(plot.tag = element_markdown(size = 10, face = "bold"), plot.tag.position = c(0.05, 0.98),
        plot.margin = margin(t = 0, r = 0.12, b = 0.1, l = 0.12, unit = "cm"))
ggsave(paste0(out_path, "0_fig_s1n_line.tiff"), fig_s1, width = 13, height = 17.5, units = "cm", dpi = 300)
ggsave(paste0(out_path, "0_fig_s1n_line.pdf"), fig_s1, width = 13, height = 17.5, units = "cm")








