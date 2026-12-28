library(dplyr)
setwd("F:/1-Scientific_Work/2-Global Rs Growingseason/1-analysis/")
source("./3_Yearly_regression/0_Function_plot.R")
out_dir <- "./3_Yearly_regression/1_results/0_Figure_1/"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
mod1 <- "Rs ~ Study_midyear"

func_text <- function(lm) {
  sum = summary(lm)
  coef = sum$coefficients
  slope = formatC(coef["Study_midyear", "Estimate"], digits = 3, format = "f")
  P_val = formatC(coef["Study_midyear", "Pr(>|t|)"], digits = 3, format = "f")
  Label = paste0("slope = ", slope,
                 "<br><i>P</i>", ifelse(P_val < 0.001, " < 0.001", paste0(" = ", P_val)))
  linetype = ifelse(P_val < 0.05, "solid", "dashed")
  return(data.frame(slope = slope, P_val = P_val, Label = Label, linetype = linetype))
}

# 1. Input data ====
dt_srdb <- read.csv('./1_data_preprocess/2-input_data/1_SRDB/2_v2024_using/01.0_srdb_full.csv') %>%
          mutate(Biome = ifelse(Biome %in% names(which(table(Biome) < 15)), "Other", Biome)) %>%
          mutate(Biome = factor(Biome, levels = c("Tropical", "Subtropical", "Temperate", "Mediterranean", "Boreal", "Arctic", "Alpine","Other")),
                 Biome_broad = 
                 case_when(Biome %in% c("Tropical", "Subtropical") ~ "Tropical/Subtropical",
                           Biome %in% c("Temperate", "Mediterranean") ~ "Temperate/Mediterranean",
                           Biome %in% c("Boreal", "Arctic") ~ "Arctic/Boreal",
                           TRUE ~ NA))
dt_annual <- dt_srdb %>% filter(Rs_annual > 0) %>% mutate(Rs = Rs_annual)
dt_gs <- dt_srdb %>% filter(Rs_growingseason_yr > 0) %>% mutate(Rs = Rs_growingseason_yr)


# 2. Linear regression ====
options(contrasts = c("contr.sum", "contr.poly"))
## 2.1. LM 1 ----
lm1_a <- lm(as.formula(mod1), data = dt_annual, weights = YearsOfData)
lm1_gs <- lm(as.formula(mod1), data = dt_gs, weights = YearsOfData)

text_lm1_a <- func_text(lm1_a) %>% mutate(Rs_type = "Annual")
text_lm1_gs <- func_text(lm1_gs) %>% mutate(Rs_type = "Growing Season")
text_lm1 <- bind_rows(text_lm1_a, text_lm1_gs) %>% mutate(Model = mod1, Data = "LM1: All data")
write.csv(text_lm1, file = file.path(out_dir, "mod1_LM1_summary.csv"), row.names = FALSE)


# 3. Moving window regression ====
rcdata_a = dt_annual %>%
  dplyr::select(Latitude,Rs_annual,Study_midyear) 
t=q=30;p=1;i=1
ord = c();Lat.Area=c();Slope=c();R.square=c();P.value=c();Num=Mid.Lat = c()
while (t <= max(rcdata_a$Latitude)+p+0.1) {
  i = i+1
  win = filter(rcdata_a,Latitude >= t-q & Latitude <t)
  eq= lm_eqn(df=win)
  Lat.Area=c(Lat.Area,paste0((t-q),'-',t))
  Slope=c(Slope,eq[1])
  R.square=c(R.square,eq[2])
  P.value=c(P.value,eq[3])
  Num = c(Num,nrow(win))
  t = t+p
}
winresult_a = data.frame(Lat.Area_a = Lat.Area, R.square_a = R.square, Num_a = Num)
winresult_a$P.value_a = as.numeric(P.value)
winresult_a$Slope_a = as.numeric(Slope)

winresult_a$Lat.Area_a <- factor(winresult_a$Lat.Area_a,levels=c(winresult_a$Lat.Area_a))#prevent the reorder of levels 
winresult_a$sig_a = ''
winresult_a[winresult_a$P.value_a<0.1,which(colnames(winresult_a)=='sig_a')] = '·'
winresult_a[winresult_a$P.value_a<0.05,which(colnames(winresult_a)=='sig_a')] = '*'
winresult_a[winresult_a$P.value_a<0.01,which(colnames(winresult_a)=='sig_a')]= '**'
winresult_a[winresult_a$P.value_a<0.001,which(colnames(winresult_a)=='sig_a')]= '***'

### gs Rs
rcdata_g = dt_gs %>%
  dplyr::select(Latitude,Rs_growingseason_yr,Study_midyear) 
t=q=30;p=1;i=1
ord = c();Lat.Area=c();Slope=c();R.square=c();P.value=c();Num=Mid.Lat = c(); Lat.Area = c()
while (t <= max(rcdata_g$Latitude)+p+0.1) {
  i = i+1
  win = filter(rcdata_g,Latitude >= t-q & Latitude <t)
  eq= lm_eqn(df=win)
  Lat.Area=c(Lat.Area,paste0((t-q),'-',t))
  Slope=c(Slope,eq[1])
  R.square=c(R.square,eq[2])
  P.value=c(P.value,eq[3])
  Num = c(Num,nrow(win))
  t = t+p
}
winresult_g = data.frame(Lat.Area_g = Lat.Area,R.square_g = R.square,Num_g = Num)
winresult_g$P.value_g = as.numeric(P.value)
winresult_g$Slope_g = as.numeric(Slope)

winresult_g$Lat.Area_g <- factor(winresult_g$Lat.Area_g,levels=c(winresult_g$Lat.Area_g))#prevent the reorder of levels 
winresult_g$sig_g = ''
winresult_g[winresult_g$P.value_g<0.1,which(colnames(winresult_g)=='sig_g')] = '·'
winresult_g[winresult_g$P.value_g<0.05,which(colnames(winresult_g)=='sig_g')] = '*'
winresult_g[winresult_g$P.value_g<0.01,which(colnames(winresult_g)=='sig_g')]= '**'
winresult_g[winresult_g$P.value_g<0.001,which(colnames(winresult_g)=='sig_g')]= '***'

write.csv(winresult_a, paste0(out_dir, "02.3_year_windo_annual.csv"), row.names = F)
write.csv(winresult_g, paste0(out_dir, "02.3_win_year_gs.csv"), row.names = F)



# 4. Plots ====
source("./3_Yearly_regression/0_Function_plot.R")
library(ggplot2); library(ggtext); library(patchwork)
windows(7,5)
## 3.1. Figure1 ab ----
p_lm1_a <- ggplot(dt_annual, aes(Study_midyear, Rs_annual)) +
  geom_point(size=0.8,stroke = 0.1 , aes(color=Biome), alpha=0.7) +
  geom_smooth(method = "lm", se = TRUE, color = "#a63603", fill = "#fdae6b", alpha=0.3, linetype = text_lm1_a$linetype, linewidth = 0.8) +
  geom_richtext(data=text_lm1_a, aes(x=1980,y=Inf,label=Label),size=2.3,color="#a63603",
                hjust=0,vjust=1.1,inherit.aes=FALSE,fill=NA,label.color=NA) +
  coord_cartesian(ylim = c(0,4050), xlim = c(1980,2020)) +
  labs(x = "Study midyear", y = "Annual <i>R</i><sub>s</sub><br>(g C m<sup>&minus;2</sup> yr<sup> &minus;1</sup>)") +
  scale_color_manual(values=biome_colors, name = "Biome") + PTs

p_lm1_gs <- ggplot(dt_gs, aes(Study_midyear, Rs_growingseason_yr)) +
  geom_point(size=0.8,stroke = 0.1 , aes(color=Biome), alpha=0.7) +
  geom_smooth(method = "lm", se = TRUE, color = "#1a61a0", fill = "#9ecae1", alpha=0.3, linetype = text_lm1_gs$linetype, linewidth = 0.8) +
  geom_richtext(data=text_lm1_gs, aes(x=1980,y=Inf,label=Label),size=2.3,color="#1a61a0",
                hjust=0,vjust=1.1,inherit.aes=FALSE,fill=NA,label.color=NA) +
  coord_cartesian(ylim = c(0,4050), xlim = c(1980,2020)) +
  labs(x = "Study midyear", y = "Growing-season <i>R</i><sub>s</sub><br>(g C m<sup>&minus;2</sup> yr<sup> &minus;1</sup>)") +
  scale_color_manual(values=biome_colors, name = "Biome") + PTs

p_lm1 <- (p_lm1_a | p_lm1_gs) + plot_layout(guides = "collect") + plot_annotation(tag_levels = 'a') & 
          theme(plot.tag = element_text(size = 9, face = "bold"), plot.tag.position = c(0.02, 0.99), 
                legend.position = "bottom", legend.direction = "horizontal",
                legend.key.height = unit(0.2, "cm"),  
                panel.spacing.x = unit(0.5, "cm"), plot.margin = margin(t=0.1, r=0.1, b=0.1, l=0.1, unit="cm")) &
          guides(color = guide_legend(override.aes = list(size=1), nrow = 2))
ggsave(file.path(out_dir, "0_p_lm1_fig1_ab.tiff"), plot = p_lm1, width = 14, height = 6, units = "cm", dpi = 600, compress = "lzw")
ggsave(file.path(out_dir, "0_p_lm1_fig1_ab.pdf"), plot = p_lm1, width = 14, height = 6, units = "cm", dpi = 600)

## 3.2. Figure1 c ----
star_p_a = c(winresult_a$Slope_a[1:3]-0.8, winresult_a$Slope_a[4:10]+0.2, winresult_a$Slope_a[11:13]-0.8, winresult_a$Slope_a[14:50]+0.2)
star_p_g = c(winresult_g$Slope_g[1]+0.55,winresult_g$Slope_g[2:3]-1,winresult_g$Slope_g[4]+0.55,winresult_g$Slope_g[5:34]-1,winresult_g$Slope_g[35:50]+0.55)

PTs_m <- theme(panel.background=element_blank(),
               panel.border = element_rect(colour = "black", fill=NA, linewidth=0.5),
               axis.title.y = element_markdown(size = 7, colour = "black", lineheight = 0.8, hjust = 0.5), 
               axis.title.x = element_markdown(size = 7, colour = "black"),
               axis.text.x = element_text(angle=45,size=6, hjust = 1,vjust = 1, colour = "black"),
               axis.text.y = element_text(size=6, colour = "black"),
               axis.ticks = element_line(colour = "black", linewidth = 0.2), axis.ticks.length = unit(0.05, "cm"),
               plot.margin = margin(t=0.1, r=0.1, b=0.1, l=0.1, unit = "cm"),
               legend.position = c(0.85, 0.3), legend.background = element_blank(),
               legend.key.height = unit(0.2, "cm"), legend.key.width = unit(0.3, "cm"),
               legend.key.spacing.y = unit(0.05, "cm"), legend.text = element_markdown(size = 7, colour = "black"))

p_window_lat <- ggplot() + 
    geom_bar(data = winresult_g, aes(x = Lat.Area_g, y = Slope_g, fill="gs"), stat="identity", alpha = 0.4, color = "#1a61a0", linewidth = 0.1) + 
    geom_text(data = winresult_g, aes(x=Lat.Area_g, y=star_p_g,label = sig_g),vjust=0.5,size=1.5, color = "#1a61a0", fontface = "bold") +
    geom_text(data = winresult_g, aes(x=Lat.Area_g, y=-32,label = Num_g),vjust=0.5, hjust=0,size=1.5, fontface = "bold", color = "#1a61a0",angle=90) +
    geom_bar(data = winresult_a, aes(x = Lat.Area_a, y = Slope_a, fill="annual"), stat="identity", alpha = 0.4, color = "#a63603", linewidth = 0.1) + 
    geom_text(data = winresult_a, aes(x=Lat.Area_a, y=star_p_a,label = sig_a),vjust=0.4,size=1.5, color = "#a63603", fontface = "bold") +
    geom_text(data = winresult_a, aes(x=Lat.Area_a, y=Inf,label = Num_a),vjust=0.5, hjust=1.3, size=1.5, fontface = "bold", color = "#a63603", angle=90) +
    scale_fill_manual(name = NULL, values = c("annual" = "#a63603", "gs" = "#1a61a0"), labels = c("annual" = "Annual <i>R</i><sub>s</sub>", "gs" = "Growing-season <i>R</i><sub>s</sub>")) +
    coord_cartesian(ylim = c(-30, 24)) + 
    labs(x = "Latitude (<sup>&deg;</sup>)", y = "<i>R</i><sub>s</sub> change rate<br>(g C m<sup>&minus;2</sup> yr<sup> &minus;2</sup>)") + PTs_m 
ggsave(paste0(out_dir,"figs1_c.tiff"), p_window_lat,width=15,height = 5,units = 'cm', dpi = 600, compress = "lzw")
ggsave(paste0(out_dir,"figs1_c.pdf"), p_window_lat,width=14,height = 5,units = 'cm', dpi = 600 )

## 3.3. Figure1 abc ----
p_fig1 <- (p_lm1 / p_window_lat) + plot_annotation(tag_levels = "a") & 
          theme(plot.tag = element_text(size = 9, face = "bold"), plot.tag.position = c(0.02, 0.99),
                plot.margin = margin(t=0.1, r=0.1, b=0.1, l=0.1, unit="cm"))

ggsave(paste0(out_dir,"0_fig1.tiff"), p_fig1,width=15,height = 11,units = 'cm', dpi = 600, compress = "lzw")
ggsave(paste0(out_dir,"0_fig1.pdf"), p_fig1,width=15,height = 11,units = 'cm', dpi = 600)
