library(plotbiomes) # for biome plot
library(ggplot2)
library(viridis)    # for color set
library(dplyr)
library(tidyr)
library(rnaturalearth)
library(raster)
library(terra)
library(sf)
library(ggnewscale)
library(grid)
library(patchwork)
library(magick)

# 1. input data ====
dt_warming <- read.csv("./1_data_preprocess/2-input_data/2_warming_experiment/0-warming_matched_2608.csv")
print(head(dt_warming))
# Load WorldClim data
tmp_path <- "G:/1-Scientific_Work/2-Global Rs Growingseason/1-analysis/1_data_preprocess/2-input_data/6_climatic_data/02_WC/01_temp_mean"
prec_path <- "G:/1-Scientific_Work/2-Global Rs Growingseason/1-analysis/1_data_preprocess/2-input_data/6_climatic_data/02_WC/02_prec"
tmp_files <- list.files(tmp_path, pattern = ".tif$", full.names = TRUE)
prec_files <- list.files(prec_path, pattern = ".tif$", full.names = TRUE)
r_tmp <- rast(tmp_files)
r_prec <- rast(prec_files)
### basic settings
years_start <- (1980-1951)*12 + 1
years_end <- (2020-1951 + 1)*12
available_layers <- seq(years_start, years_end, 1)
indices <- which(1:nlyr(r_tmp) %in% available_layers)
year_idx <- rep(1:(length(indices)/12), each = 12)
### calculate mean annual temperature and total annual precipitation
temp_terra <- mean(r_tmp[[indices]], na.rm = TRUE)
precp_annual <- tapp(r_prec[[indices]], index = year_idx, fun = sum, na.rm = TRUE)
precp_terra <- mean(precp_annual, na.rm = TRUE) / 10 # change unit into cm
clim_map <- raster::brick(raster::raster(temp_terra), raster::raster(precp_terra))
names(clim_map) <- c("temp_c", "precp_cm") # unify variable names of whittaker biomes


# 2. srdb sites preprocess ====
colnames(dt_warming)
print(head(dt_warming))
dt_site <- dt_warming %>%
  distinct(site_ID, Latitude, Longitude, Biome) %>%
  dplyr::select(,c("site_ID","Longitude", "Latitude", "Biome"))

table(dt_site$Biome)
nrow(dt_site)  #  n=45

# 3. base map with biomes ====
## 3.1. create a blank raster ----
biome_raster <- raster::raster(temp_terra)  # create a blank raster in same size of climate raster
values(biome_raster) <- NA
## 3.2. get list of biomes ----
biome_type <- unique(Whittaker_biomes$biome)
## 3.3. value extraction ----
clim_point_df <- as.data.frame(rasterToPoints(clim_map))
names(clim_point_df) <- c("x", "y", "temp_c", "precp_cm")
point_biome_index <- rep(NA, nrow(clim_point_df))

## 3.4. loop of getting biomes to each point ----
for (bio in biome_type) {
  biome_poly <- Whittaker_biomes %>%
    filter(biome == bio) %>%
    dplyr::select(temp_c, precp_cm)
  ### extraction
  inside <- sp::point.in.polygon(point.x = clim_point_df$temp_c,
                                 point.y = clim_point_df$precp_cm,
                                 pol.x = biome_poly$temp_c,
                                 pol.y = biome_poly$precp_cm)
  point_biome_index[inside %in% c(1,2,3)] <- which(biome_type == bio)
}

biome_raster[cellFromXY(biome_raster, clim_point_df[, c("x", "y")])] <- point_biome_index

biome_raster <- as.factor(biome_raster)
levels(biome_raster) <- data.frame(ID = seq_along(biome_type), biome = biome_type)

## 3.5. transform the raster to table ====
biome_df <- as.data.frame(rasterToPoints(biome_raster))
names(biome_df) <- c("x", "y", "biome_code")
## transform to factor
biome_df$biome <- factor(biome_df$biome_code,
                         levels = levels(biome_raster)[[1]]$ID,
                         labels = levels(biome_raster)[[1]]$biome)
biome_df$biome <- factor(biome_df$biome, levels = names(plotbiomes::Ricklefs_colors))
biome_colors_map <- plotbiomes::Ricklefs_colors


## 3.6. biome map ====
### get countries boundary
coastline_sf <- ne_coastline(scale = "medium", returnclass = "sf")
### theme set
PTs <- theme(panel.background=element_blank(),
             panel.border = element_rect(colour = "black", fill = NA, linewidth = 0.5),
             axis.title = element_text(size = 6, color = "black"),
             axis.ticks = element_line(linewidth = 0.3, color = "black"),
             axis.ticks.length = unit(0.05, "cm"),
             axis.text = element_text(size = 6, color = "black"),
             legend.position = c(0.08, 0.35), legend.background = element_blank(),
             legend.key.width = unit(0.25, "cm"), legend.key.height = unit(0.4, "cm"),
             legend.box = "vertical", legend.box.spacing = unit(0.1, "cm"),
             legend.spacing = unit(0.1, "cm"), 
             legend.text = element_text(size = 6, color = "black"),
             legend.title = element_text(size = 6, color = "black", hjust = 0), legend.title.position = "top",
             panel.grid = element_blank(),
             plot.margin = margin(t = 0.1, r = 0, b = 0.1, l = 0, unit = "cm"))

p_warming <- ggplot() +
  ggrastr::rasterise(geom_tile(data = biome_df, aes(x = x, y = y, fill = biome), alpha = 0.6), dpi = 600) +
  scale_fill_manual(name = "Whittaker Biomes", values = biome_colors_map, na.value = "white", guide = "none") +
  ggrastr::rasterise(geom_sf(data = coastline_sf, fill = NA, color = "grey", linewidth = 0.1), dpi = 600) + 
  geom_point(data = dt_site, aes(x = Longitude, y = Latitude), shape = 21, size = 1.5, stroke = 0.15, fill = "#c17cfc", colour = "black") +
  labs(x = "Longitude", y = "Latitude") +
  coord_sf(xlim = c(-185, 185), ylim = c(-90, 90), expand = FALSE) + PTs

p_dummy_leg <- ggplot(biome_df, aes(x=1, y=1, fill=biome)) + geom_tile(alpha = 0.6) + 
  scale_fill_manual(name = "Whittaker Biomes", values = biome_colors_map) +
  guides(fill = guide_legend(nrow = 3, title.position = "top", title.hjust = 0, byrow = TRUE)) +
  theme(legend.position = "bottom", legend.text = element_text(size = 6), legend.title = element_text(size = 6),
        legend.key.height = unit(0.25, "cm"), legend.key.spacing.y = unit(0.05,"cm"), legend.margin = margin(t = -0.5, r = 0, b = 0, l = 0, unit = "cm"))

get_legend <- function(a.gplot){
  tmp <- ggplot_gtable(ggplot_build(a.gplot))
  leg <- which(sapply(tmp$grobs, function(x) x$name) == "guide-box")
  legend <- tmp$grobs[[leg]]
  return(legend)
}
biome_leg <- get_legend(p_dummy_leg)

p_map <- p_warming/wrap_elements(biome_leg) + plot_layout(heights = c(4,1)) & 
  theme(plot.margin = margin(t = 0.1, r = 0, b = 0.1, l = 0, unit = "cm"))
ggsave("2_site_distribution/results_wc/02.1fig_s2a.tiff", plot = p_map, width = 13, height = 8, unit = "cm", dpi = 600, compression = "lzw")


# 4. biome point plot ====
## 4.1. get MAT & MAP ====
# Use the mean rasters calculated in Section 1
sites_vect <- vect(
  dt_site,
  geom = c("Longitude", "Latitude"),
  crs = "EPSG:4326")

MAT_val <- extract(temp_terra, sites_vect, method = "simple")
MAP_val <- extract(precp_terra, sites_vect, method = "simple")

dt_matched <- dt_site
dt_matched$MAT_cel <- MAT_val[, 2]
dt_matched$MAP_cm <- MAP_val[, 2] # already in cm

dt_point <- dt_matched %>%
  group_by(MAT_cel, MAP_cm) %>%
  distinct(MAT_cel, MAP_cm, .keep_all = TRUE) %>%
  ungroup() # n=42 


## 4.2. point plot ----
p_point <- ggplot() + 
   geom_polygon(data = Whittaker_biomes, aes(x = temp_c, y = precp_cm, fill = biome), alpha = 0.6, color = "white", linewidth = 0.5) + 
   scale_fill_manual(name = "Whittaker Biomes", values = Ricklefs_colors, na.value = "white") +
   geom_point(data = dt_point, aes(x = MAT_cel, y = MAP_cm), size = 1.5, stroke = 0.15, shape = 21, fill = "#c17cfc", colour = "black", na.rm = TRUE) +
   labs(x = expression("Mean annual temperature ("*degree*"C)"),
        y = "Mean annual precipitation (cm)") +
   PTs + 
   theme(legend.position = "none", plot.margin = unit(c(0.2,0.2,0.2,0.2), "cm"))

ggsave("2_site_distribution/results_wc/02.2_figs2_b.tiff", p_point, width = 7, height = 5, unit = "cm", dpi = 600, compression = "lzw")



# 5. biome bar & pie plot ====
## 5.1. preprocess ----
unique(dt_site$Biome)
dt_biome <- dt_site %>%
  group_by(Biome) %>%
  mutate(Biome_count = sum(!is.na(Biome))) %>%
  ungroup() %>%
  distinct(Biome, Biome_count) %>%
  arrange(desc(Biome_count)) %>%
  mutate(Biome = factor(Biome, levels = rev(Biome)),
         Biome_percent = round((Biome_count / sum(Biome_count)) * 100, 1),
         Biome_label = ifelse(Biome_percent >= 3, paste0(Biome_percent,"%"), ""))

## 5.2. bar & pie plot ----
### color set
biome_colors <- c("Boreal" = "#55A0FB",  "Temperate" = "#72b063", "Tropical" = "#DE767C", "Mediterranean" = "#e29135", "Arctic" = "#6c61af",  "Subtropical" = "#FFD373", "Alpine" = "#3B5BA8", "Other" = "#99989b")
### plotting
p_pie <- ggplot(dt_biome, aes(x = "", y = Biome_count, fill = Biome)) +
    geom_col(width = 1, color = "white",linewidth=0.2) +
    scale_fill_manual(values = biome_colors) +
    geom_text(aes(x=1.1,label = Biome_label), position = position_stack(vjust = 0.5), size = 1.8) +
    coord_polar("y", start = 0) +
    theme_void() + theme(legend.position = "none")

p_bar <- ggplot() + 
    geom_col(data = dt_biome, aes(x = Biome_count, y = Biome, fill = Biome)) + 
    scale_fill_manual(values = biome_colors) +
    geom_text(data = dt_biome, aes(x = Biome_count, y = Biome, label = Biome_count), hjust = -0.2, size = 1.8) +
    guides(color = "none", fill = "none") + 
    labs(x = "Count", y = "") + 
    scale_x_continuous(limits = c(0, max(dt_biome$Biome_count) * 1.1), breaks = c(200,400,600,800)) + PTs

pie_grob <- ggplotGrob(p_pie)
p_combine <- p_bar + annotation_custom(grob = pie_grob, xmin = max(dt_biome$Biome_count) * 0.2, xmax = max(dt_biome$Biome_count)*1.2, ymin = 0.2, ymax = 5.5)
ggsave("2_site_distribution/results_wc/02.3_figs2_c.tiff", p_combine, width = 7, height = 4, unit = "cm", dpi = 600, compression = "lzw")
ggsave("2_site_distribution/results_wc/02.3_figs2_c.pdf", p_combine, width = 7, height = 3.85, unit = "cm", dpi = 600)

### Sum plot ----
fig_s2 <- p_map / (p_point | p_combine) + 
  plot_layout(heights = c(4,0.8,2.5)) + 
  plot_annotation(tag_levels = list(c('a','','b','c'))) & 
  theme(plot.tag = element_text(size = 10, face = "bold"), plot.tag.position = c(0.02, 0.98), 
        plot.margin = margin(t = 0, r = 0.1, b = 0.1, l = 0.1, unit = "cm"))
ggsave("2_site_distribution/results_wc/0_fig_s2.tiff", fig_s2, width = 13, height = 11.5, units = "cm", dpi = 600, compression = "lzw")
ggsave("2_site_distribution/results_wc/0_fig_s2.pdf", fig_s2, width = 13, height = 11.5, units = "cm", dpi = 600, compression = "lzw")

