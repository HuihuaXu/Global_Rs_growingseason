library(dplyr)
library(tidyr)
library(ggplot2)
library(readr)
library(patchwork)

source("./10-1_Global_Rs_Modeling_WC/0_Functions_for_Plot.R")

# 1. Settings / Paths ====
root_vis_path <- "./10-1_Global_Rs_Modeling_WC/05_figures/260711_final_8020/ssp/ssp585/"

esm_models <- c("ACCESS-ESM1-5", "CESM2", "MIROC-ES2L", "MPI-ESM1-2-LR", "MIROC-ES2L", "UKESM1-0-LL")

# Colors
col_annual <- "#e76f51"
col_gs     <- "#4A90E2"
col_ngs    <- "#9963b8"

# Theme
PTs = theme(axis.text   = element_text(size=6),
            axis.title  = element_text(size=7),
            plot.title = element_text(size = 7),
            panel.background=element_blank(),
            panel.grid.major = element_blank(),
            panel.grid.minor = element_blank(),
            panel.border = element_rect(colour = "black", fill=NA, linewidth=0.5),
            legend.position = "none",
            plot.margin = margin(t=0.1, r=0.1, b=0.1, l=0.1, "cm"))


# 2. Data Loading Function ====
load_and_combine <- function(filename, type_name) {
  list_data <- list()
  for (m in esm_models) {
    f_path <- file.path(root_vis_path, m, filename)
    if (file.exists(f_path)) {
      temp <- read_csv(f_path, show_col_types = FALSE) %>%
        dplyr::select(Year, Global_Mean_Flux, Global_Total_PgC) %>%
        dplyr::mutate(Model = m, Type = type_name)
      list_data[[m]] <- temp
    } else {
      warning(paste("Missing file for model:", m, "path:", f_path))
    }
  }
  bind_rows(list_data)
}

# 3. Load & Aggregate Data ====
cat("### Loading data for all ESMs...\n")

# Load raw data
df_annual_raw <- load_and_combine("Annual_Rs_SSP_Trend.csv", "Annual Rs")
df_gs_raw     <- load_and_combine("GS_Rs_SSP_Trend.csv", "Growing Season Rs")
df_ngs_raw    <- load_and_combine("NGS_Rs_SSP_Trend.csv", "Non-Growing Season Rs")

# Combine all types
df_all_raw <- bind_rows(df_annual_raw, df_gs_raw, df_ngs_raw)

# Aggregate: Calculate Ensemble Mean and Inter-model SD
df_ensemble <- df_all_raw %>%
  group_by(Year, Type) %>%
  summarise(
    # Means
    Ens_Mean_Flux = mean(Global_Mean_Flux, na.rm = TRUE),
    Ens_Mean_PgC  = mean(Global_Total_PgC, na.rm = TRUE),
    # Standard Deviations (Inter-model)
    Ens_SD_Flux   = sd(Global_Mean_Flux, na.rm = TRUE),
    Ens_SD_PgC    = sd(Global_Total_PgC, na.rm = TRUE),
    n_models = n(),
    .groups = "drop"
  )

write_csv(df_ensemble, file.path(root_vis_path, "Ensemble_Stats_SSP_Trend.csv"))
cat("### Ensemble statistics saved.\n")


# 4. Generate Plots (Pg C) ====
cat("### Generating Pg C plots...\n")

### Annual Rs (Pg C)
df_ann_pgc <- df_ensemble %>% filter(Type == "Annual Rs")
sum_ann_pgc <- summary(lm(Ens_Mean_PgC ~ Year, data = df_ann_pgc))
p_ann_pgc <- ggplot(df_ann_pgc, aes(x = Year)) + 
  geom_ribbon(aes(ymin = Ens_Mean_PgC - Ens_SD_PgC, ymax = Ens_Mean_PgC + Ens_SD_PgC), 
              fill = col_annual, alpha = 0.2, outline.type = "both", size = 0) +
  geom_line(aes(y = Ens_Mean_PgC), color = col_annual, size = 0.5) +
  annotate("text", x=-Inf, y=Inf, label=get_stat_label(sum_ann_pgc, "Year"), 
           hjust=-0.1, vjust=c(1.5,3,5), size=2.5, parse=TRUE) +
  labs(x = "Year", y = expression("Annual Rs (Pg C)")) +
  scale_x_continuous(breaks = seq(2020, 2100, 20), limits = c(2015, 2100)) +
  PTs
ggsave(file.path(root_vis_path, "02.1_MMM_Annual_PgC.tiff"), p_ann_pgc, width = 7, height = 5, unit = "cm", dpi = 600)

### Growing Season Rs (Pg C)
df_gs_pgc <- df_ensemble %>% filter(Type == "Growing Season Rs")
sum_gs_pgc <- summary(lm(Ens_Mean_PgC ~ Year, data = df_gs_pgc))
p_gs_pgc <- ggplot(df_gs_pgc, aes(x = Year)) + 
  geom_ribbon(aes(ymin = Ens_Mean_PgC - Ens_SD_PgC, ymax = Ens_Mean_PgC + Ens_SD_PgC), 
              fill = col_gs, alpha = 0.2, outline.type = "both", size = 0) +
  geom_line(aes(y = Ens_Mean_PgC), color = col_gs, size = 0.5) +
  annotate("text", x=-Inf, y=Inf, label=get_stat_label(sum_gs_pgc, "Year"), 
           hjust=-0.1, vjust=c(1.5,3,5), size=2.5, parse=TRUE) +
  labs(x = "Year", y = expression("Growing-season Rs (Pg C)")) +
  scale_x_continuous(breaks = seq(2020, 2100, 20), limits = c(2015, 2100)) +
  PTs
ggsave(file.path(root_vis_path, "02.2_MMM_GS_PgC.tiff"), p_gs_pgc, width = 7, height = 5, unit = "cm", dpi = 600)

### Non-Growing Season Rs (Pg C)
df_ngs_pgc <- df_ensemble %>% filter(Type == "Non-Growing Season Rs")
sum_ngs_pgc <- summary(lm(Ens_Mean_PgC ~ Year, data = df_ngs_pgc))
p_ngs_pgc <- ggplot(df_ngs_pgc, aes(x = Year)) + 
  geom_ribbon(aes(ymin = Ens_Mean_PgC - Ens_SD_PgC, ymax = Ens_Mean_PgC + Ens_SD_PgC), 
              fill = col_ngs, alpha = 0.2, outline.type = "both", size = 0) +
  geom_line(aes(y = Ens_Mean_PgC), color = col_ngs, size = 0.5) +
  annotate("text", x=-Inf, y=Inf, label=get_stat_label(sum_ngs_pgc, "Year"), 
           hjust=-0.1, vjust=c(1.5,3,5), size=2.5, parse=TRUE) +
  labs(x = "Year", y = expression("Non-growing-season Rs (Pg C)")) +
  scale_x_continuous(breaks = seq(2020, 2100, 20), limits = c(2015, 2100)) +
  PTs
ggsave(file.path(root_vis_path, "02.3_MMM_NGS_PgC.tiff"), p_ngs_pgc, width = 7, height = 5, unit = "cm", dpi = 600)

### Combined Pg C
p_combine_pgc <- (p_ann_pgc / p_gs_pgc / p_ngs_pgc) +
                 plot_annotation(tag_levels = list(c("a", "b", "c"))) &
                 theme(plot.tag = element_text(size = 12, face = "bold"), plot.tag.position = c(0.06, 1.1),
                       plot.margin = margin(t = 0.3, r = 0.1, b = 0.1, l = 0.1, "cm"))
ggsave(file.path(root_vis_path, "02.0_MMM_PgC_Combined.tiff"), p_combine_pgc, width = 5, height = 12.5, unit = "cm", dpi = 600)


