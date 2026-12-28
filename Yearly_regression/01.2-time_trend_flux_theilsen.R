library(dplyr)
library(mblm)
library(trend)
library(ggplot2)
library(ggtext)
library(patchwork)
setwd("F:/1-Scientific_Work/2-Global Rs Growingseason/1-analysis/")
source("./3_Yearly_regression/0_Function_plot.R")
out_dir <- "./3_Yearly_regression/1_results/02_theilsen/"
dir.create(out_dir, recursive = TRUE)


# 1. Input data ====
dt_srdb <- read.csv('./1_data_preprocess/2-input_data/1_SRDB/2_v2024_using/01.0_srdb_full.csv') %>% mutate(Biome = ifelse(Biome %in% names(which(table(Biome) < 15)), "Other", Biome))

Biome_levels <- c("Tropical","Subtropical","Temperate","Boreal","Mediterranean","Arctic","Alpine","Other")
dt_srdb$Biome <- factor(dt_srdb$Biome, levels = Biome_levels)

dt_annual <- dt_srdb %>% filter(Rs_annual > 0)
dt_gs     <- dt_srdb %>% filter(Rs_growingseason_yr > 0)


# 2. Base model with Theil-Sen estimator ====
ts_annual <- mblm(Rs_annual ~ Study_midyear, data = dt_annual, repeated = TRUE)
p_ts_annual <- mk.test(dt_annual[order(dt_annual$Study_midyear), 'Rs_annual'])$p.value
ts_gs <- mblm(Rs_growingseason_yr ~ Study_midyear, data = dt_gs, repeated = TRUE)
p_ts_gs <- mk.test(dt_gs[order(dt_gs$Study_midyear), 'Rs_growingseason_yr'])$p.value

label_annual <- data.frame(Rs_type = "Annual", est = formatC(coef(ts_annual)[2], format = "f", digits = 3), p_val = formatC(p_ts_annual, format = "f", digits = 3))%>%
    mutate(Label = paste0("slope = ", est, "<br><i>P </i>", ifelse(p_val < 0.001, "< 0.001", paste0("= ", p_val))))
label_gs <- data.frame(Rs_type = "Gs", est = formatC(coef(ts_gs)[2], format = "f", digits = 3), p_val = formatC(p_ts_gs, format = "f", digits = 3)) %>%
    mutate(Label = paste0("slope = ", est, "<br><i>P </i>", ifelse(p_val < 0.001, "< 0.001", paste0("= ", p_val))))

x_pred <- data.frame(Study_midyear = seq(1980, 2020, length.out = 200))
pred_annual <- x_pred %>%
  mutate(Rs_annual = unname(coef(ts_annual)[1] + coef(ts_annual)[2] * Study_midyear))
pred_gs <- x_pred %>%
  mutate(Rs_growingseason_yr = unname(coef(ts_gs)[1] + coef(ts_gs)[2] * Study_midyear))

# 3. Plot ====
p_annual <- ggplot(dt_annual, aes(x = Study_midyear, y = Rs_annual)) +
  geom_point(size=1,stroke = 0.1 , aes(color=Biome), alpha=0.6) +
  geom_line(data = pred_annual, aes(x = Study_midyear, y = Rs_annual),
          inherit.aes = FALSE, color = "#8B0000", linewidth = 1) +
  geom_richtext(data=label_annual, aes(x=-Inf,y=Inf,label=Label),size=2.3,color="#8B0000",
              hjust=0,vjust=1.1,inherit.aes=FALSE,fill=NA,label.color=NA, show.legend=FALSE) +
  coord_cartesian(ylim = c(0,4050), xlim = c(1980,2020)) +
  labs(x = "Study midyear", y = "Annual <i>R</i><sub>s</sub><br>(g C m<sup>-2</sup> yr<sup> -1</sup>)") +
  scale_color_manual(values = biome_colors) +
  PTs

p_gs <- ggplot(dt_gs, aes(x = Study_midyear, y = Rs_growingseason_yr)) +
  geom_point(size=1,stroke = 0.1 , aes(color=Biome), alpha=0.6) +
  geom_line(data = pred_gs, aes(x = Study_midyear, y = Rs_growingseason_yr),
          inherit.aes = FALSE, color = "#003366", linetype = "dashed", linewidth = 1) +
  geom_richtext(data=label_gs, aes(x=-Inf,y=Inf,label=Label),size=2.3,color="#003366",
              hjust=0,vjust=1.1,inherit.aes=FALSE,fill=NA,label.color=NA, show.legend=FALSE) +
  coord_cartesian(ylim = c(0,4050), xlim = c(1980,2020)) +
  labs(x = "Study midyear", y = "Growing-season <i>R</i><sub>s</sub><br>(g C m<sup>-2</sup> yr<sup> -1</sup>)") +
  scale_color_manual(values = biome_colors) +
  PTs

p_ts <- (p_annual + p_gs) + plot_layout(guides="collect") + plot_annotation(tag_levels = "a") & 
         theme(legend.position="bottom",legend.key.size = unit(0.3, "cm"), legend.margin = margin(t = 0, unit='cm'), 
               plot.tag = element_text(size=9, face="bold"), plot.tag.position = c(0.02, 0.98), 
               plot.margin = margin(t=0.1, r=0.1, b=0, l=0.1, unit="cm"))

ggsave(paste0(out_dir, "01_figs3.tiff"), p_ts, width = 15, height = 6, units = "cm", dpi = 600)
ggsave(paste0(out_dir, "01_figs3.pdf"), p_ts, width = 15, height = 6, units = "cm", device = cairo_pdf)
