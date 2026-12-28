library(dplyr)
setwd("F:/1-Scientific_Work/2-Global Rs Growingseason/1-analysis/")
source("./3_Yearly_regression/0_Function_plot.R")
out_dir <- "./3_Yearly_regression/1_results/01.0_LM_yw_260721/"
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
                 Biome_broad = case_when(Biome %in% c("Tropical", "Subtropical") ~ "Tropical/Subtropical",
                                      Biome %in% c("Temperate", "Mediterranean") ~ "Temperate/Mediterranean",
                                      Biome %in% c("Boreal", "Arctic") ~ "Arctic/Boreal",
                                      TRUE ~ NA))
dt_annual <- dt_srdb %>% filter(Rs_annual > 0) %>% mutate(Rs = Rs_annual)
dt_gs <- dt_srdb %>% filter(Rs_growingseason_yr > 0) %>% mutate(Rs = Rs_growingseason_yr)


# 2. Simple Linear regression ====
options(contrasts = c("contr.sum", "contr.poly"))
## 2.1. LM 1 ----
lm1_a <- lm(as.formula(mod1), data = dt_annual, weights = YearsOfData)
lm1_gs <- lm(as.formula(mod1), data = dt_gs, weights = YearsOfData)

text_lm1_a <- func_text(lm1_a) %>% mutate(Rs_type = "Annual")
text_lm1_gs <- func_text(lm1_gs) %>% mutate(Rs_type = "Growing Season")
text_lm1 <- bind_rows(text_lm1_a, text_lm1_gs) %>% mutate(Model = mod1, Data = "LM1: All data")
write.csv(text_lm1, file = file.path(out_dir, "mod1_LM1_summary.csv"), row.names = FALSE)

## 2.2. LM 2: post-2000 ----
dt_annual_p2000 <- dt_annual %>% filter(Study_midyear >= 2000)
dt_gs_p2000 <- dt_gs %>% filter(Study_midyear >= 2000)

lm2_a <- lm(as.formula(mod1), data = dt_annual_p2000, weights = YearsOfData)
lm2_gs <- lm(as.formula(mod1), data = dt_gs_p2000, weights = YearsOfData)

text_lm2_a <- func_text(lm2_a) %>% mutate(Rs_type = "Annual")
text_lm2_gs <- func_text(lm2_gs) %>% mutate(Rs_type = "Growing Season")
text_lm2 <- bind_rows(text_lm2_a, text_lm2_gs) %>% mutate(Model = mod1, Data = "LM2: Post-2000")
write.csv(text_lm2, file = file.path(out_dir, "mod1_LM2_summary.csv"), row.names = FALSE)

## 2.3. LM 3: exclude tropical ----
dt_annual_no_tropics <- dt_annual %>% filter(Biome!= "Tropical")
dt_gs_no_tropics <- dt_gs %>% filter(Biome != "Tropical")
nrow(dt_annual_no_tropics) + nrow(dt_gs_no_tropics)

lm3_a <- lm(as.formula(mod1), data = dt_annual_no_tropics, weights = YearsOfData)
lm3_gs <- lm(as.formula(mod1), data = dt_gs_no_tropics, weights = YearsOfData)

text_lm3_a <- func_text(lm3_a) %>% mutate(Rs_type = "Annual")
text_lm3_gs <- func_text(lm3_gs) %>% mutate(Rs_type = "Growing Season")
text_lm3 <- bind_rows(text_lm3_a, text_lm3_gs) %>% mutate(Model = mod1, Data = "LM3: Exclude Tropical")
write.csv(text_lm3, file = file.path(out_dir, "mod1_LM3_summary.csv"), row.names = FALSE)

## 2.4. LM 4: exclude tropical and subtropical ----
dt_annual_no_tropics_subtropics <- dt_annual %>% filter(!Biome %in% c("Tropical", "Subtropical"))
dt_gs_no_tropics_subtropics <- dt_gs %>% filter(!Biome %in% c("Tropical", "Subtropical"))
nrow(dt_annual_no_tropics_subtropics) + nrow(dt_gs_no_tropics_subtropics)

lm4_a <- lm(as.formula(mod1), data = dt_annual_no_tropics_subtropics, weights = YearsOfData)
lm4_gs <- lm(as.formula(mod1), data = dt_gs_no_tropics_subtropics, weights = YearsOfData)

text_lm4_a <- func_text(lm4_a) %>% mutate(Rs_type = "Annual")
text_lm4_gs <- func_text(lm4_gs) %>% mutate(Rs_type = "Growing Season")
text_lm4 <- bind_rows(text_lm4_a, text_lm4_gs) %>% mutate(Model = mod1, Data = "LM4: Exclude Tropical and Subtropical")
write.csv(text_lm4, file = file.path(out_dir, "mod1_LM4_summary.csv"), row.names = FALSE)

## 2.5. LM 5: post-2000 and exclude tropical ----
dt_annual_p2000_no_tropics <- dt_annual_p2000 %>% filter(Biome != "Tropical")
dt_gs_p2000_no_tropics <- dt_gs_p2000 %>% filter(Biome != "Tropical")

lm5_a <- lm(as.formula(mod1), data = dt_annual_p2000_no_tropics, weights = YearsOfData)
lm5_gs <- lm(as.formula(mod1), data = dt_gs_p2000_no_tropics, weights = YearsOfData)

text_lm5_a <- func_text(lm5_a) %>% mutate(Rs_type = "Annual")
text_lm5_gs <- func_text(lm5_gs) %>% mutate(Rs_type = "Growing Season")
text_lm5 <- bind_rows(text_lm5_a, text_lm5_gs) %>% mutate(Model = mod1, Data = "LM5: Post-2000 and Exclude Tropical")
write.csv(text_lm5, file = file.path(out_dir, "mod1_LM5_summary.csv"), row.names = FALSE)

## 2.6. LM 6: post-2000 and exclude tropical and subtropical ----
dt_annual_p2000_no_tropics_subtropics <- dt_annual_p2000 %>% filter(!Biome %in% c("Tropical", "Subtropical"))
dt_gs_p2000_no_tropics_subtropics <- dt_gs_p2000 %>% filter(!Biome %in% c("Tropical", "Subtropical"))

lm6_a <- lm(as.formula(mod1), data = dt_annual_p2000_no_tropics_subtropics, weights = YearsOfData)
lm6_gs <- lm(as.formula(mod1), data = dt_gs_p2000_no_tropics_subtropics, weights = YearsOfData)

text_lm6_a <- func_text(lm6_a) %>% mutate(Rs_type = "Annual")
text_lm6_gs <- func_text(lm6_gs) %>% mutate(Rs_type = "Growing Season")
text_lm6 <- bind_rows(text_lm6_a, text_lm6_gs) %>% mutate(Model = mod1, Data = "LM6: Post-2000 and Exclude Tropical and Subtropical")
write.csv(text_lm6, file = file.path(out_dir, "mod1_LM6_summary.csv"), row.names = FALSE)

## 2.7. LM 7: by broad Biome ----
dt_annual_lm7 <- dt_annual %>% filter(!is.na(Biome_broad))
dt_gs_lm7 <- dt_gs %>% filter(!is.na(Biome_broad))

lm7_a <- list(); text_lm7_a <- list()
for(biome in unique(dt_annual_lm7$Biome_broad)) {
  cat("\n###################################\n")
  cat("Processing biome:", biome, "\n")

  lm7_a[[biome]] <- lm(as.formula(mod1), data = dt_annual_lm7 %>% filter(Biome_broad == biome), weights = YearsOfData)
  text_lm7_a[[biome]] <- func_text(lm7_a[[biome]]) %>% mutate(Biome_broad = biome)
  
  cat("anova Summary for:", biome,"\n")
  print(text_lm7_a[[biome]])
  cat("\n####################################################\n")
}
text_lm7_a <- bind_rows(text_lm7_a) %>% mutate(Rs_type = "Annual")

lm7_gs <- list(); text_lm7_gs <- list()
for(biome in unique(dt_gs_lm7$Biome_broad)) {
  cat("\n###################################\n")
  cat("Processing biome:", biome, "\n")

  lm7_gs[[biome]] <- lm(as.formula(mod1), data = dt_gs_lm7 %>% filter(Biome_broad == biome), weights = YearsOfData)
  text_lm7_gs[[biome]] <- func_text(lm7_gs[[biome]]) %>% mutate(Biome_broad = biome)
  
  cat("anova Summary for:", biome,"\n")
  print(text_lm7_gs[[biome]])
  cat("\n####################################################\n")
}
text_lm7_gs <- bind_rows(text_lm7_gs) %>% mutate(Rs_type = "Growing Season")

text_mod1 <- bind_rows(text_lm7_a, text_lm7_gs)
write.csv(text_mod1, file = file.path(out_dir, "01_mod1_LM_summary.csv"), row.names = FALSE)


# 3. Plots ====
source("./3_Yearly_regression/0_Function_plot.R")
library(ggplot2); library(ggtext); library(patchwork)
windows(9,7)
## 3.1. Plot LM 1 results ----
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

p_lm1 <- (p_lm1_a | p_lm1_gs) + plot_layout(guides = "collect") + plot_annotation(tag_levels = 'a') & theme(plot.tag = element_text(size = 9, face = "bold"), 
             plot.tag.position = c(0.02, 0.99),
             legend.position = "right", legend.direction = "vertical",
             panel.spacing.x = unit(0.5, "cm"), 
             plot.margin = margin(t=0.1, r=0.1, b=0.1, l=0.1, unit="cm")) &
        guides(color = guide_legend(override.aes = list(size=1)))
ggsave(file.path(out_dir, "0_p_lm1_fig1.tiff"), plot = p_lm1, width = 15, height = 5, units = "cm", dpi = 600)
ggsave(file.path(out_dir, "0_p_lm1_fig1.pdf"), plot = p_lm1, width = 15, height = 5, units = "cm", dpi = 600)

## 3.2. Plot LM 7 results ----
dt_annual_lm7 <- dt_annual_lm7 %>% full_join(text_lm7_a %>% select(Biome_broad, linetype), by = "Biome_broad")
dt_gs_lm7 <- dt_gs_lm7 %>% full_join(text_lm7_gs %>% select(Biome_broad, linetype), by = "Biome_broad")
p_lm7_a <- ggplot(dt_annual_lm7, aes(Study_midyear, Rs_annual)) +
  geom_point(size=1,stroke = 0.1 , aes(color=Biome), alpha=0.7) +
  geom_smooth(aes(linetype = linetype, group = Biome_broad),method = "lm", se = TRUE, color = "#a63603", fill = "#fdae6b", alpha=0.3, linewidth = 0.8) +
  geom_richtext(data=text_lm7_a, aes(x=1980,y=Inf,label=Label),size=2.3,color="#a63603", 
                hjust=0, vjust=1.1, inherit.aes=FALSE, fill=NA, label.color=NA) +
  coord_cartesian(xlim = c(1980,2020)) +
  facet_wrap(~factor(Biome_broad, levels = c("Tropical/Subtropical", "Temperate/Mediterranean", "Arctic/Boreal")), nrow = 1) +
  labs(x = "Study midyear", y = "Annual <i>R</i><sub>s</sub><br>(g C m<sup>-2</sup> yr<sup> -1</sup>)") +
  scale_color_manual(values=biome_colors, name = "Biome") + scale_linetype_identity(guide = "none") +
  PTs + 
  theme(axis.title.x = element_blank(),strip.text = element_text(size = 7), strip.background = element_rect(fill = "white", color = "black"))

p_lm7_gs <- ggplot(dt_gs_lm7, aes(Study_midyear, Rs_growingseason_yr)) +
  geom_point(size=1,stroke = 0.1 , aes(color=Biome), alpha=0.7) +
  geom_smooth(aes(linetype = linetype, group = Biome_broad),method = "lm", se = TRUE, color = "#1a61a0", fill = "#9ecae1", alpha=0.3, linewidth = 0.8) +
  geom_richtext(data=text_lm7_gs, aes(x=1980,y=Inf,label=Label),size=2.3,color="#1a61a0",
                hjust=0, vjust=1.1, inherit.aes=FALSE, fill=NA, label.color=NA) +
  coord_cartesian(xlim = c(1980,2020)) +
  facet_wrap(~factor(Biome_broad, levels = c("Tropical/Subtropical", "Temperate/Mediterranean", "Arctic/Boreal")), nrow = 1) +
  labs(x = "Study midyear", y = "Growing-season <i>R</i><sub>s</sub><br>(g C m<sup>-2</sup> yr<sup> -1</sup>)") +
  scale_color_manual(values=biome_colors, name = "Biome") + scale_linetype_identity(guide = "none") +
  PTs + 
  theme(strip.text = element_blank(), strip.background = element_blank())

p_lm7 <- (p_lm7_a / p_lm7_gs) + plot_layout(guides = "collect") + plot_annotation(tag_levels = 'a') & theme(plot.tag = element_text(size = 9, face = "bold"), 
             plot.tag.position = c(0.02, 0.99),
             legend.position = "bottom", legend.direction = "horizontal",
             panel.spacing.x = unit(0.5, "cm"), 
             plot.margin = margin(t=0.1, r=0.1, b=0.1, l=0.1, unit="cm")) &
        guides(color = guide_legend(override.aes = list(size=1), nrow = 1))
ggsave(file.path(out_dir, "0_p_lm7_figs5.tiff"), plot = p_lm7, width = 14, height = 8.5, units = "cm", dpi = 600)
ggsave(file.path(out_dir, "0_p_lm7_figs5.pdf"), plot = p_lm7, width = 14, height = 8.5, units = "cm", dpi = 600)

## 3.3. LM 2: post-2000 sensitivity analysis ----
p_lm2_a <- ggplot(dt_annual_p2000, aes(Study_midyear, Rs_annual)) +
  geom_point(size=0.8,stroke = 0.1 , aes(color=Biome), alpha=0.5) +
  geom_smooth(method = "lm", se = TRUE, color = "#a63603", fill = "#fdae6b", alpha=0.3, linetype = text_lm2_a$linetype, linewidth = 0.8) +
  geom_richtext(data=text_lm2_a, aes(x=2000,y=Inf,label=Label), size = 2.3,
                hjust=0, vjust=1.1, inherit.aes=FALSE, fill=NA, label.color=NA) +
  coord_cartesian(xlim = c(2000,2020)) +
  labs(x = "Study midyear", y = "Annual <i>R</i><sub>s</sub><br>(g C m<sup>-2</sup> yr<sup> -1</sup>)") +
  scale_color_manual(values=biome_colors, name = "Biome") + PTs

p_lm2_gs <- ggplot(dt_gs_p2000, aes(Study_midyear, Rs_growingseason_yr)) +
  geom_point(size=0.8,stroke = 0.1 , aes(color=Biome), alpha=0.5) +
  geom_smooth(method = "lm", se = TRUE, color = "#1a61a0", fill = "#9ecae1", alpha=0.3, linetype = text_lm2_gs$linetype, linewidth = 0.8) +
  geom_richtext(data=text_lm2_gs, aes(x=2000,y=Inf,label=Label), size = 2.3,
                hjust=0, vjust=1.1, inherit.aes=FALSE, fill=NA, label.color=NA) +
  coord_cartesian(xlim = c(2000,2020)) +
  labs(x = "Study midyear", y = "Growing-season <i>R</i><sub>s</sub><br>(g C m<sup>-2</sup> yr<sup> -1</sup>)") +
  scale_color_manual(values=biome_colors, name = "Biome") + PTs

p_lm2 <- (p_lm2_a | p_lm2_gs) + plot_layout(guides = "collect") + plot_annotation(tag_levels = 'a') & 
          theme(plot.tag = element_text(size = 9, face = "bold"), plot.tag.position = c(0.02, 0.99),
                legend.position = "bottom", legend.direction = "horizontal",
                plot.margin = margin(t=0.1, r=0.1, b=0.1, l=0.1, unit="cm"))
ggsave(file.path(out_dir, "0_p_lm2_p2000.tiff"), plot = p_lm2, width = 14, height = 6, units = "cm", dpi = 600)
ggsave(file.path(out_dir, "0_p_lm2_p2000.pdf"), plot = p_lm2, width = 14, height = 6, units = "cm", dpi = 600)

## 3.4. LM 3: exclude tropical sensitivity analysis ----
p_lm3_a <- ggplot(dt_annual_no_tropics, aes(Study_midyear, Rs_annual)) +
  geom_point(size=0.8,stroke = 0.1 , aes(color=Biome), alpha=0.5) +
  geom_smooth(method = "lm", se = TRUE, color = "#a63603", fill = "#fdae6b", alpha=0.3, linetype = text_lm3_a$linetype, linewidth = 0.8) +
  geom_richtext(data=text_lm3_a, aes(x=1980,y=Inf,label=Label), size = 2.3,
                hjust=0,vjust=1.1,inherit.aes=FALSE,fill=NA,label.color=NA) +
  coord_cartesian(xlim = c(1980,2020)) +
  labs(x = "Study midyear", y = "Annual <i>R</i><sub>s</sub><br>(g C m<sup>-2</sup> yr<sup> -1</sup>)") +
  scale_color_manual(values=biome_colors, name = "Biome") + PTs

p_lm3_gs <- ggplot(dt_gs_no_tropics, aes(Study_midyear, Rs_growingseason_yr)) +
  geom_point(size=0.8,stroke = 0.1 , aes(color=Biome), alpha=0.5) +
  geom_smooth(method = "lm", se = TRUE, color = "#1a61a0", fill = "#9ecae1", alpha=0.3, linetype = text_lm3_gs$linetype, linewidth = 0.8) +
  geom_richtext(data=text_lm3_gs, aes(x=1980,y=Inf,label=Label), size = 2.3,
                hjust=0,vjust=1.1,inherit.aes=FALSE,fill=NA,label.color=NA) +
  coord_cartesian(xlim = c(1980,2020)) +
  labs(x = "Study midyear", y = "Growing-season <i>R</i><sub>s</sub><br>(g C m<sup>-2</sup> yr<sup> -1</sup>)") +
  scale_color_manual(values=biome_colors, name = "Biome") + PTs

p_lm3 <- (p_lm3_a | p_lm3_gs) + plot_layout(guides = "collect") + plot_annotation(tag_levels = 'a') &
          theme(plot.tag = element_text(size = 9, face = "bold"), plot.tag.position = c(0.02, 0.99), 
                legend.position = "bottom", legend.direction = "horizontal",
                plot.margin = margin(t=0.1, r=0.1, b=0.1, l=0.1, unit="cm"))
ggsave(file.path(out_dir, "0_p_lm3_no_tropics.tiff"), plot = p_lm3, width = 14, height = 6, units = "cm", dpi = 600)
ggsave(file.path(out_dir, "0_p_lm3_no_tropics.pdf"), plot = p_lm3, width = 14, height = 6, units = "cm", dpi = 600)

## 3.5. LM 4: exclude tropical and subtropical sensitivity analysis ----
p_lm4_a <- ggplot(dt_annual_no_tropics_subtropics, aes(Study_midyear, Rs_annual)) +
  geom_point(size=0.8,stroke = 0.1 , aes(color=Biome), alpha=0.5) +
  geom_smooth(method = "lm", se = TRUE, color = "#a63603", fill = "#fdae6b", alpha=0.3, linetype = text_lm4_a$linetype, linewidth = 0.8) +
  geom_richtext(data=text_lm4_a, aes(x=1980,y=Inf,label=Label), size = 2.3,
                hjust=0,vjust=1.1,inherit.aes=FALSE,fill=NA,label.color=NA) +
  coord_cartesian(xlim = c(1980,2020)) +
  labs(x = "Study midyear", y = "Annual <i>R</i><sub>s</sub><br>(g C m<sup>-2</sup> yr<sup> -1</sup>)") +
  scale_color_manual(values=biome_colors, name = "Biome") + PTs

p_lm4_gs <- ggplot(dt_gs_no_tropics_subtropics, aes(Study_midyear, Rs_growingseason_yr)) +
  geom_point(size=0.8,stroke = 0.1 , aes(color=Biome), alpha=0.5) +
  geom_smooth(method = "lm", se = TRUE, color = "#1a61a0", fill = "#9ecae1", alpha=0.3, linetype = text_lm4_gs$linetype, linewidth = 0.8) +
  geom_richtext(data=text_lm4_gs, aes(x=1980,y=Inf,label=Label), size = 2.3,
                hjust=0,vjust=1.1,inherit.aes=FALSE,fill=NA,label.color=NA) +
  coord_cartesian(xlim = c(1980,2020)) +
  labs(x = "Study midyear", y = "Growing-season <i>R</i><sub>s</sub><br>(g C m<sup>-2</sup> yr<sup> -1</sup>)") +
  scale_color_manual(values=biome_colors, name = "Biome") + PTs

p_lm4 <- (p_lm4_a | p_lm4_gs) + plot_layout(guides = "collect") + plot_annotation(tag_levels = 'a') &
          theme(plot.tag = element_text(size = 9, face = "bold"), plot.tag.position = c(0.02, 0.99), 
                legend.position = "bottom", legend.direction = "horizontal",
                plot.margin = margin(t=0.1, r=0.1, b=0.1, l=0.1, unit="cm"))
ggsave(file.path(out_dir, "0_p_lm4_no_tropics_subtropics.tiff"), plot = p_lm4, width = 14, height = 6, units = "cm", dpi = 600)
ggsave(file.path(out_dir, "0_p_lm4_no_tropics_subtropics.pdf"), plot = p_lm4, width = 14, height = 6, units = "cm", dpi = 600)

## 3.6. LM 5: post-2000 and exclude tropical sensitivity analysis ----
p_lm5_a <- ggplot(dt_annual_p2000_no_tropics, aes(Study_midyear, Rs_annual)) +
  geom_point(size=0.8,stroke = 0.1 , aes(color=Biome), alpha=0.5) +
  geom_smooth(method = "lm", se = TRUE, color = "#a63603", fill = "#fdae6b", alpha=0.3, linetype = text_lm5_a$linetype, linewidth = 0.8) +
  geom_richtext(data=text_lm5_a, aes(x=2000,y=Inf,label=Label), size = 2.3,
                hjust=0,vjust=1.1,inherit.aes=FALSE,fill=NA,label.color=NA) +
  coord_cartesian(xlim = c(2000,2020)) +
  labs(x = "Study midyear", y = "Annual <i>R</i><sub>s</sub><br>(g C m<sup>-2</sup> yr<sup> -1</sup>)") +
  scale_color_manual(values=biome_colors, name = "Biome") + PTs

p_lm5_gs <- ggplot(dt_gs_p2000_no_tropics, aes(Study_midyear, Rs_growingseason_yr)) +
  geom_point(size=0.8,stroke = 0.1 , aes(color=Biome), alpha=0.5) +
  geom_smooth(method = "lm", se = TRUE, color = "#1a61a0", fill = "#9ecae1", alpha=0.3, linetype = text_lm5_gs$linetype, linewidth = 0.8) +
  geom_richtext(data=text_lm5_gs, aes(x=2000,y=Inf,label=Label), size = 2.3,
                hjust=0,vjust=1.1,inherit.aes=FALSE,fill=NA,label.color=NA) +
  coord_cartesian(xlim = c(2000,2020)) +
  labs(x = "Study midyear", y = "Growing-season <i>R</i><sub>s</sub><br>(g C m<sup>-2</sup> yr<sup> -1</sup>)") +
  scale_color_manual(values=biome_colors, name = "Biome") + PTs

p_lm5 <- (p_lm5_a | p_lm5_gs) + plot_layout(guides = "collect") + plot_annotation(tag_levels = 'a') &
          theme(plot.tag = element_text(size = 9, face = "bold"), plot.tag.position = c(0.02, 0.99), 
                legend.position = "bottom", legend.direction = "horizontal",
                plot.margin = margin(t=0.1, r=0.1, b=0.1, l=0.1, unit="cm"))
ggsave(file.path(out_dir, "0_p_lm5_p2000_no_tropics.tiff"), plot = p_lm5, width = 14, height = 6, units = "cm", dpi = 600)
ggsave(file.path(out_dir, "0_p_lm5_p2000_no_tropics.pdf"), plot = p_lm5, width = 14, height = 6, units = "cm", dpi = 600)

## 3.7. LM 6: post-2000 and exclude tropical and subtropical sensitivity analysis ----
p_lm6_a <- ggplot(dt_annual_p2000_no_tropics_subtropics, aes(Study_midyear, Rs_annual)) +
  geom_point(size=0.8,stroke = 0.1 , aes(color=Biome), alpha=0.5) +
  geom_smooth(method = "lm", se = TRUE, color = "#a63603", fill = "#fdae6b", alpha=0.3, linetype = text_lm6_a$linetype, linewidth = 0.8) +
  geom_richtext(data=text_lm6_a, aes(x=2000,y=Inf,label=Label), size = 2.3,
                hjust=0,vjust=1.1,inherit.aes=FALSE,fill=NA,label.color=NA) +
  coord_cartesian(xlim = c(2000,2020)) +
  labs(x = "Study midyear", y = "Annual <i>R</i><sub>s</sub><br>(g C m<sup>-2</sup> yr<sup> -1</sup>)") +
  scale_color_manual(values=biome_colors, name = "Biome") + PTs

p_lm6_gs <- ggplot(dt_gs_p2000_no_tropics_subtropics, aes(Study_midyear, Rs_growingseason_yr)) +
  geom_point(size=0.8,stroke = 0.1 , aes(color=Biome), alpha=0.5) +
  geom_smooth(method = "lm", se = TRUE, color = "#1a61a0", fill = "#9ecae1", alpha=0.3, linetype = text_lm6_gs$linetype, linewidth = 0.8) +
  geom_richtext(data=text_lm6_gs, aes(x=2000,y=Inf,label=Label), size = 2.3,
                hjust=0,vjust=1.1,inherit.aes=FALSE,fill=NA,label.color=NA) +
  coord_cartesian(xlim = c(2000,2020)) +
  labs(x = "Study midyear", y = "Growing-season <i>R</i><sub>s</sub><br>(g C m<sup>-2</sup> yr<sup> -1</sup>)") +
  scale_color_manual(values=biome_colors, name = "Biome") + PTs

p_lm6 <- (p_lm6_a | p_lm6_gs) + plot_layout(guides = "collect") + plot_annotation(tag_levels = 'a') &
          theme(plot.tag = element_text(size = 9, face = "bold"), plot.tag.position = c(0.02, 0.99), 
                legend.position = "bottom", legend.direction = "horizontal",
                plot.margin = margin(t=0.1, r=0.1, b=0.1, l=0.1, unit="cm"))
ggsave(file.path(out_dir, "0_p_lm6_p2000_no_tropics_subtropics.tiff"), plot = p_lm6, width = 14, height = 6, units = "cm", dpi = 600)
ggsave(file.path(out_dir, "0_p_lm6_p2000_no_tropics_subtropics.pdf"), plot = p_lm6, width = 14, height = 6, units = "cm", dpi = 600)
