library(rstatix)
library(lmerTest)
library(partR2)
library(relaimpo)
library(visreg)
library(dplyr)
library(ggplot2)
library(ggtext)
library(patchwork)
source("./6-Multivariate_linear_model/0_Functions_for_Plot.R")
output_path <- './6-Multivariate_linear_model/02_partial_residual_plot/yw_260722_sensitive/'
dir.create(output_path, recursive = TRUE)

# 1. Input ====
dt_srdb <- read.csv('1_data_preprocess/2-input_data/1_SRDB/2_v2024_using/02.1_srdb_matched_period_wc_withNA.csv') %>% filter(NDVI >=0)
summary(dt_srdb$MAT_ano)
dt_annual <- dt_srdb %>%  filter(Rs_annual > 0)
dt_gs <- dt_srdb %>%  filter(Rs_growingseason_yr > 0, Study_midyear < 2017)


# 2. Anomaly LM  & Residual plot====
## 2.1. Anomaly LM  ----
lm_RES_a <- lm(Rs_annual ~ MAT_ano + NDVI_ano, data = dt_annual, na.action = na.exclude, weights = YearsOfData)
(summary_RES_a <- summary(lm_RES_a))
(rel_imp_a <- calc.relimp(lm_RES_a, type = "lmg", rela = TRUE))
names(rel_imp_a$lmg)
lm_RES_gs <- lm(Rs_growingseason_yr ~ GS_MAT_ano + NDVI_ano, data = dt_gs, na.action = na.exclude, weights = YearsOfData)
(summary_RES_gs <- summary(lm_RES_gs))
(rel_imp_gs <- calc.relimp(lm_RES_gs, type = "lmg", rela = TRUE))
summary(lm(Study_midyear ~ NDVI_ano, data = dt_gs))
## 2.2. Plot settings ----
### Get label
label_annual <- data.frame(Variable = names(rel_imp_a$lmg), rel_imp = rel_imp_a$lmg, p_val = summary_RES_a$coefficients[-1, 4]) %>% mutate(Label = paste0("<i>R</i><sup>2</sup><sub>lmg</sub> = ", formatC(rel_imp,format="f",digits=3),"<br><i>P</i>", ifelse(p_val < 0.001, "< 0.001", paste0(" = ", formatC(p_val,format="f",digits=3)))))
label_growingseason <- data.frame(Variable = names(rel_imp_gs$lmg), rel_imp = rel_imp_gs$lmg, p_val = summary_RES_gs$coefficients[-1, 4]) %>% mutate(Label = paste0("<i>R</i><sup>2</sup><sub>lmg</sub> = ", formatC(rel_imp,format="f",digits=3),"<br><i>P</i>", ifelse(p_val < 0.001, "< 0.001", paste0(" = ", formatC(p_val,format="f",digits=3)))))

### Theme settings
PTs <- theme(panel.background = element_blank(), panel.border = element_rect(colour = "black", fill = NA, linewidth = 0.5),
             axis.text = element_text(size = 8, colour = "black"),
             axis.title.x = element_markdown(size = 8, colour = "black"),
             axis.title.y = element_markdown(size = 8, colour = "black", lineheight = 0.8, hjust = 0.5),
             axis.ticks = element_line(colour = "black", linewidth = 0.5), axis.ticks.length = unit(0.05, "cm"))

## 2.3. Residual Plots ----
### Plots
a <- visreg(lm_RES_a, "MAT_ano", gg = TRUE,
         points = list(size = 0.6, pch = 16, alpha = 0.3, col = "#b63c04"),
         fill = list(fill = "#a63603", alpha = 0.2),
         line = list(col = "#a63603", size = 0.6, lty = get_line_type(summary_RES_a, "MAT_ano"))) +
         geom_richtext(data = label_annual[1, ], aes(x = -Inf, y = Inf, label = Label), hjust = -0.15, vjust = 1.1, size = 2.5, fill = NA, label.color = NA, show.legend = FALSE) +
   labs(y="Annual <i>R</i><sub>s</sub><br>(g C m<sup> -2</sup> yr<sup> -1</sup>)") + PTs + theme(axis.title.x = element_blank())

b <- visreg(lm_RES_a, "NDVI_ano", gg = TRUE,
         points = list(size = 0.6, pch = 16, alpha = 0.3, col = "#1a61a0"),  
         fill = list(fill = "#1a61a0", alpha = 0.2),
         line = list(col = "#1a61a0", size = 0.6, lty = get_line_type(summary_RES_a, "NDVI_ano"))) +
         geom_richtext(data = label_annual[2, ], aes(x = -Inf, y = Inf, label = Label), hjust = -0.15, vjust = 1.1, size = 2.5, fill = NA, label.color = NA, show.legend = FALSE) +
   PTs + theme(axis.title.x = element_blank(), axis.title.y = element_blank())

c <- visreg(lm_RES_gs, "GS_MAT_ano", gg = TRUE,
         points = list(size = 0.6, pch = 16, alpha = 0.3, col = "#b63c04"),
         fill = list(fill = "#a63603", alpha = 0.2),
         line = list(col = "#a63603", size = 0.6, lty = get_line_type(summary_RES_gs, "GS_MAT_ano"))) +
         geom_richtext(data = label_growingseason[1, ], aes(x = -Inf, y = Inf, label = Label), hjust = -0.15, vjust = 1.1, size = 2.5, fill = NA, label.color = NA, show.legend = FALSE) +
   #scale_x_continuous(breaks = seq(-4,4,2), limits = c(-4.5,4.5)) +
   labs(x="Mean temperature anomaly (°C)", y="Growing-season <i>R</i><sub>s</sub><br>(g C m<sup> -2</sup> yr<sup> -1</sup>)") + PTs

d <- visreg(lm_RES_gs, "NDVI_ano", gg = TRUE,
         points = list(size = 0.6, pch = 16, alpha = 0.3, col = "#1a61a0"),  
         fill = list(fill = "#1a61a0", alpha = 0.2),
         line = list(col = "#1a61a0", size = 0.6, lty = get_line_type(summary_RES_gs, "NDVI_ano"))) +
         geom_richtext(data = label_growingseason[2, ], aes(x = -Inf, y = Inf, label = Label), hjust = -0.15, vjust = 1.1, size = 2.5, fill = NA, label.color = NA, show.legend = FALSE) +
   #scale_x_continuous(breaks = seq(-0.1,0.1, 0.05), limits = c(-0.1, 0.1)) + 
      labs(x="Mean NDVI anomaly") + PTs + theme(axis.title.y = element_blank())

p_residual <- (a|b) / (c|d) +
  plot_annotation(tag_levels = 'a') &
  theme(plot.tag = element_text(size = 10, face = "bold"), plot.tag.position = c(0.02,1),
        plot.margin = margin(t=0.1,r=0.2,b=0.1,l=0.1, "cm"))

ggsave(paste0(output_path, "01.2_fig2_ndvi.tiff"), p_residual, width = 14, height = 10, unit = "cm", dpi = 600) 
ggsave(paste0(output_path, "01.2_fig2_ndvi.pdf"), p_residual, width = 14, height = 10, unit = "cm", dpi = 600)


