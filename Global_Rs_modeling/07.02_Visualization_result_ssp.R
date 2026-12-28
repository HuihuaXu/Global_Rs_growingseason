library(dplyr)
library(tidyr)
library(ggplot2)
library(ggtext)
library(readr)
library(patchwork)
library(magick)
source("./10-1_Global_Rs_Modeling_WC/0_Functions_for_Plot.R")


# 1. Input 2015-2018 reference data for bias correction ====
ref_annual <- read_csv("./10-1_Global_Rs_Modeling_WC/05_figures/260711_final_8220/Annual_Rs_Yearly_Trend.csv", show_col_types = FALSE) %>%
              filter(Year >= 2015 & Year <= 2020) %>%
              summarise(Ref_Flux = mean(Annual_Flux, na.rm = TRUE),
                        Ref_PgC  = mean(Annual_PgC, na.rm = TRUE))
ref_gs <- read_csv("./10-1_Global_Rs_Modeling_WC/05_figures/260711_final_8220/GS_Rs_Yearly_Trend.csv", show_col_types = FALSE) %>%
              filter(Year >= 2015 & Year <= 2020) %>%
              summarise(Ref_Flux = mean(Gs_Flux, na.rm = TRUE),
                        Ref_PgC  = mean(Gs_PgC, na.rm = TRUE))
ref_ngs <- read_csv("./10-1_Global_Rs_Modeling_WC/05_figures/260711_final_8220/NGS_Rs_Yearly_Trend.csv", show_col_types = FALSE) %>%
              filter(Year >= 2015 & Year <= 2020) %>%
              summarise(Ref_Flux = mean(NGs_Flux, na.rm = TRUE),
                        Ref_PgC  = mean(NGs_PgC, na.rm = TRUE))


# 2. Vsualize SSP trends after correcting the bias (using 2015-2018 as reference) ====
## 2.1. Settings / Paths ====
base_vis_path <- "./10-1_Global_Rs_Modeling_WC/05_figures/260711_final_8220/ssp/"
output_path   <- file.path(base_vis_path, "ndvi_corrected/")
dir.create(output_path, showWarnings = FALSE)

# SSMs and Colors
ssps <- c("ssp126", "ssp245", "ssp585")
# List all potential model names. Code will check which exist in folders.
esm_search_list <- c("ACCESS-ESM1-5", "CESM2", "MIROC-ES2L", "MPI-ESM1-2-LR", 
                     "UKESM1-0-LL")

# Colors for SSPs
col_ssp <- c("ssp126" = "#2a9d8f", "ssp245" = "#e9c46a", "ssp585" = "#e76f51")
ssp_labels <- c("ssp126" = "SSP1-2.6", "ssp245" = "SSP2-4.5", "ssp585" = "SSP5-8.5")

# Theme
PTs = theme(axis.text   = element_markdown(size=6, color="black"),
            axis.title.x  = element_markdown(size=6, color="black"),
            axis.title.y  = element_markdown(size=6, color="black"),
            axis.ticks = element_line(color="black", linewidth=0.2),
            axis.ticks.length = unit(0.05, "cm"),
            plot.title  = element_markdown(size=6, color="black", face="bold"),
            panel.background=element_blank(),
            panel.grid.major = element_blank(),
            panel.grid.minor = element_blank(),
            panel.border = element_rect(colour = "black", fill=NA, linewidth=0.5),
            legend.position = c(0.15, 0.85),
            legend.key = element_blank(),
            legend.background = element_blank(),
            legend.title = element_blank(),
            legend.text = element_text(size=6),
            plot.margin = margin(t=0.1, r=0.3, b=0.1, l=0.1, "cm"))

# 2. Data Loading Function ====
load_ssp_data <- function(ssp) {
  ssp_dir <- file.path(base_vis_path, ssp)
  
  # Find model folders existing in this SSP directory
  avail_models <- list.dirs(ssp_dir, full.names = FALSE, recursive = FALSE)
  valid_models <- intersect(avail_models, esm_search_list)
  
  cat(paste0("Processing ", ssp, " with models: ", paste(valid_models, collapse=", "), "\n"))
  
  load_file_type <- function(filename, type_name) {
    list_dat <- list()
    for (m in valid_models) {
      f_path <- file.path(ssp_dir, m, filename)
      if (file.exists(f_path)) {
        d <- read_csv(f_path, show_col_types = FALSE) %>%
             dplyr::select(Year, Global_Mean_Flux, Global_Total_PgC) %>%
             mutate(Model = m, Type = type_name, SSP = ssp)
        list_dat[[m]] <- d
      }
    }
    bind_rows(list_dat)
  }
  
  df_ann <- load_file_type("Annual_Rs_SSP_Trend.csv", "Annual Rs")
  df_gs  <- load_file_type("GS_Rs_SSP_Trend.csv", "Growing Season Rs")
  df_ngs <- load_file_type("NGS_Rs_SSP_Trend.csv", "Non-Growing Season Rs")
  
  bind_rows(df_ann, df_gs, df_ngs)
}

# 3. Load & Aggregate Data ====
cat("### Loading data for all SSPs...\n")
df_all_raw <- bind_rows(lapply(ssps, load_ssp_data))

# Aggregate: Calculate Ensemble Mean and Inter-model SD by SSP
df_ensemble <- df_all_raw %>%
  group_by(Year, Type, SSP) %>%
  summarise(
    Ens_Mean_Flux = mean(Global_Mean_Flux, na.rm = TRUE),
    Ens_Mean_PgC  = mean(Global_Total_PgC, na.rm = TRUE),
    Ens_SD_Flux   = sd(Global_Mean_Flux, na.rm = TRUE),
    Ens_SD_PgC    = sd(Global_Total_PgC, na.rm = TRUE),
    n_models = n(),
    .groups = "drop")
write_csv(df_ensemble, file.path(output_path, "Ensemble_Stats_All_SSP.csv"))


# 4. Bias Correction ====
# Bias Corrected = Ref_Base + (Ensemble - Ensemble_Base)
# Ref_Base: 2015-2018 mean from observation
# Ensemble_Base: 2015-2018 mean from SSP models (for each SSP group)

# Calculate Ensemble Base (2015-2018 mean per SSP and Type)
df_ensemble_base <- df_ensemble %>%
  filter(Year >= 2015 & Year <= 2020) %>%
  group_by(SSP, Type) %>%
  summarise(
    Ens_Base_Flux = mean(Ens_Mean_Flux, na.rm = TRUE),
    Ens_Base_PgC = mean(Ens_Mean_PgC, na.rm = TRUE),
    .groups = "drop"
  )

df_ensemble1 <- df_ensemble %>%
  mutate(
    Ref_Base_Flux = case_when(
        Type == "Annual Rs" ~ ref_annual$Ref_Flux,
        Type == "Growing Season Rs" ~ ref_gs$Ref_Flux,
        Type == "Non-Growing Season Rs" ~ ref_ngs$Ref_Flux
    ),
    Ref_Base_PgC = case_when(
        Type == "Annual Rs" ~ ref_annual$Ref_PgC,
        Type == "Growing Season Rs" ~ ref_gs$Ref_PgC,
        Type == "Non-Growing Season Rs" ~ ref_ngs$Ref_PgC
    )
  ) %>%
  # Join Ensemble Base (Model 2015-2018)
  left_join(df_ensemble_base, by = c("SSP", "Type")) %>%
  # Calculate Corrected
  mutate(
    # Delta = Current - Model_Base
    # Corrected = Ref_Base + Delta
    Bias_Corrected_Mean_Flux = Ref_Base_Flux + (Ens_Mean_Flux - Ens_Base_Flux),
    Bias_Corrected_Mean_PgC = Ref_Base_PgC + (Ens_Mean_PgC - Ens_Base_PgC)
  )
write.csv(df_ensemble1, file.path(output_path, "Ensemble_Stats_Bias_Corrected_All_SSP.csv"), row.names = FALSE)


# 5. Generate Plots ====
### Annual
df_ann <- df_ensemble1 %>% filter(Type == "Annual Rs")
ann_labels <- df_ann %>%
  dplyr::group_by(SSP) %>%
  dplyr::summarise(Slope = coef(lm(Bias_Corrected_Mean_PgC ~ Year))[["Year"]],
                   P = summary(lm(Bias_Corrected_Mean_PgC ~ Year))$coefficients["Year", "Pr(>|t|)"],
                   .groups = "drop") %>%
  dplyr::mutate(Label = ifelse(P < 0.001,
                               paste0("slope = ", formatC(Slope, format = "f", digits = 3), ", <i>P</i> < 0.001"),
                               paste0("slope = ", formatC(Slope, format = "f", digits = 3), ", <i>P</i> = ", formatC(P, format = "f", digits = 3))))
p_ann_pgc <- ggplot(df_ann, aes(x = Year, group = SSP)) +
  geom_ribbon(aes(ymin = Bias_Corrected_Mean_PgC - Ens_SD_PgC,
                  ymax = Bias_Corrected_Mean_PgC + Ens_SD_PgC, fill = SSP),
              alpha = 0.2, color = NA) +
  geom_line(aes(y = Bias_Corrected_Mean_PgC, color = SSP), linewidth = 0.5) +
  geom_richtext(data = ann_labels, aes(x = -Inf, y = Inf, label = Label, color = SSP),
                hjust = -0.02, vjust = c(1.1,1.7,2.3), size = 2, fill = NA,
                label.color = NA, show.legend = FALSE) +
  scale_color_manual(values = col_ssp, breaks = ssps, labels = ssp_labels) +
  scale_fill_manual(values = col_ssp, breaks = ssps, labels = ssp_labels) +
  scale_x_continuous(breaks = seq(2020, 2100, 20), limits = c(2015, 2100), expand = c(0,0)) +
  labs(x = "Year", y = "Annual <i>R</i><sub>s</sub><br>(Pg C yr<sup>-1</sup>)") +
  PTs + theme(legend.position = "none")
ggsave(file.path(output_path, "02.1_Annual_PgC.tiff"), p_ann_pgc, width = 7, height = 5, unit = "cm", dpi = 600)

### GS
df_gs <- df_ensemble1 %>% filter(Type == "Growing Season Rs")
gs_labels <- df_gs %>%
  dplyr::group_by(SSP) %>%
  dplyr::summarise(Slope = coef(lm(Bias_Corrected_Mean_PgC ~ Year))[["Year"]],
                   P = summary(lm(Bias_Corrected_Mean_PgC ~ Year))$coefficients["Year", "Pr(>|t|)"],
                   .groups = "drop") %>%
  dplyr::mutate(Label = ifelse(P < 0.001,
                               paste0("slope = ", formatC(Slope, format = "f", digits = 3), ", <i>P</i> < 0.001"),
                               paste0("slope = ", formatC(Slope, format = "f", digits = 3), ", <i>P</i> = ", formatC(P, format = "f", digits = 3))))
p_gs_pgc <- ggplot(df_gs, aes(x = Year, group = SSP)) +
  geom_ribbon(aes(ymin = Bias_Corrected_Mean_PgC - Ens_SD_PgC,
                  ymax = Bias_Corrected_Mean_PgC + Ens_SD_PgC, fill = SSP),
              alpha = 0.2, color = NA) +
  geom_line(aes(y = Bias_Corrected_Mean_PgC, color = SSP), linewidth = 0.5) +
  geom_richtext(data = gs_labels, aes(x = -Inf, y = Inf, label = Label, color = SSP),
                hjust = -0.02, vjust = c(1.1,1.7,2.3), size = 2, fill = NA,
                label.color = NA, show.legend = FALSE) +
  scale_color_manual(values = col_ssp, breaks = ssps, labels = ssp_labels) +
  scale_fill_manual(values = col_ssp, breaks = ssps, labels = ssp_labels) +
  scale_x_continuous(breaks = seq(2020, 2100, 20), limits = c(2015, 2100), expand = c(0,0)) +
  labs(x = "Year", y = "Growing-season <i>R</i><sub>s</sub><br>(Pg C yr<sup>-1</sup>)") +
  PTs + theme(legend.position = "none")
ggsave(file.path(output_path, "02.2_GS_PgC.tiff"), p_gs_pgc, width = 7, height = 5, unit = "cm", dpi = 600)

### NGS
df_ngs <- df_ensemble1 %>% filter(Type == "Non-Growing Season Rs")
ngs_labels <- df_ngs %>%
  dplyr::group_by(SSP) %>%
  dplyr::summarise(Slope = coef(lm(Bias_Corrected_Mean_PgC ~ Year))[["Year"]],
                   P = summary(lm(Bias_Corrected_Mean_PgC ~ Year))$coefficients["Year", "Pr(>|t|)"],
                   .groups = "drop") %>%
  dplyr::mutate(Label = ifelse(P < 0.001,
                               paste0("slope = ", formatC(Slope, format = "f", digits = 3), ", <i>P</i> < 0.001"),
                               paste0("slope = ", formatC(Slope, format = "f", digits = 3), ", <i>P</i> = ", formatC(P, format = "f", digits = 3))))
p_ngs_pgc <- ggplot(df_ngs, aes(x = Year, group = SSP)) +
  geom_ribbon(aes(ymin = Bias_Corrected_Mean_PgC - Ens_SD_PgC,
                  ymax = Bias_Corrected_Mean_PgC + Ens_SD_PgC, fill = SSP),
              alpha = 0.2, color = NA) +
  geom_line(aes(y = Bias_Corrected_Mean_PgC, color = SSP), linewidth = 0.5) +
  geom_richtext(data = ngs_labels, aes(x = -Inf, y = Inf, label = Label, color = SSP),
                hjust = -0.02, vjust = c(1.1,1.7,2.3), size = 2, fill = NA,
                label.color = NA, show.legend = FALSE) +
  scale_color_manual(values = col_ssp, breaks = ssps, labels = ssp_labels) +
  scale_fill_manual(values = col_ssp, breaks = ssps, labels = ssp_labels) +
  scale_x_continuous(breaks = seq(2020, 2100, 20), limits = c(2015, 2100), expand = c(0,0)) +
  labs(x = "Year", y = "Non-growing season <i>R</i><sub>s</sub><br>(Pg C yr<sup>-1</sup>)") +
  PTs + theme(legend.position = "none")
ggsave(file.path(output_path, "02.3_NGS_PgC.tiff"), p_ngs_pgc, width = 7, height = 5, unit = "cm", dpi = 600)

p_combine_pgc <- (p_ann_pgc | p_gs_pgc | p_ngs_pgc) +
                 plot_layout(guides = "collect") +
                 plot_annotation(tag_levels = list(c("g", "h", "i"))) &
                 theme(plot.tag = element_markdown(size = 10, face = "bold"), 
                       plot.tag.position = c(0.02, 0.98),
                       legend.position = "bottom", legend.direction = "horizontal",
                       legend.key.width = unit(0.5, "cm"), legend.key.height = unit(0.4, "cm"),
                       legend.margin = margin(0,0,0,0), legend.box.margin = margin(-5,0,-5,0),
                       plot.margin = margin(t=0.1, r=0.125, b=0.1, l=0.2, "cm"))
ggsave(file.path(output_path, "0_Fig4_bottom.tiff"), p_combine_pgc, width = 15, height = 4.5, unit = "cm", dpi = 600, compress = "lzw")
ggsave(file.path(output_path, "0_Fig4_bottom.pdf"), p_combine_pgc, width = 15, height = 4.5, unit = "cm", dpi = 600)
cat("All processing done. Results saved to:", output_path, "\n")
