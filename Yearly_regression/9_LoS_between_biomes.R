library(dplyr)
library(ggplot2)
library(gridExtra)
library(patchwork)
setwd('F:/2-Scientific-Work/4-Global Rs Growingseason/1-analysis/')

# input
dt_srdb <- read.csv('1_data_preprocess/2-input_data/1_SRDB/2_v2024_using/2_srdb_matched_annual_flux.csv')

dt_srdb <- dt_srdb %>%
  filter(Biome %in% c('Arctic','Boreal','Alpine','Temperate','Mediterranean','Subtropical','Tropical'),
         !is.na(Los_mean))

# boxplot
biome_colors <- c(
  "Arctic" = "#66C2A5",       
  "Boreal" = "#FC8D62",       
  "Alpine" = "#8DA0CB",       
  "Temperate" = "#E78AC3",    
  "Mediterranean" = "#A6D854",
  "Subtropical" = "#FFD92F",  
  "Tropical" = "#E5C494"      
)
# Theme
PTs <- theme(axis.text.y = element_text(size = 8),
             axis.text.x = element_text(size = 8),
             axis.title.y = element_text(size = 10),
             axis.title.x = element_text(size = 10),
             panel.background = element_blank(),
             panel.grid.major = element_blank(),
             panel.grid.minor = element_blank(),
             panel.border = element_rect(colour = "black", fill = NA, linewidth = 1),
             legend.position = c(0.99, 0.01),
             legend.justification = c(1, 0),
             legend.key.spacing.y = unit(0.2, "cm"),
             legend.text = element_text(size = 8),
             legend.title = element_text(size = 10))

# Plot
(Los_plot <- ggplot(dt_srdb, aes(x = Biome, y = Los_mean, fill = Biome, color = Biome)) +
  geom_boxplot(width = 0.6, linewidth = 0.3, notchwidth = 0.5, staplewidth = 0.5, outlier.size = 1, alpha = 0.5) +  # box border = fill color
    stat_summary(fun = mean, geom = "point", 
                 shape = 21, size = 1.5, stroke = 0.5, 
                 fill = "white", aes(color = Biome)) +
  stat_summary(fun = median, geom = "crossbar", width = 0.6, fatten = 0, 
                linewidth = 0.5) +  # median line darker
  scale_fill_manual(values = biome_colors) +
  scale_color_manual(values = biome_colors) +
  labs(x = "Biome", y = "Growing Season Length (days)",
       title = "Length of Growing Season by Biome", size=3) +
  PTs +
  theme(legend.position = "none"))

ggsave('9_LoS_between_biomes/1_results/Los_by_biome.tiff', Los_plot, width = 6, height = 4, dpi = 600)
