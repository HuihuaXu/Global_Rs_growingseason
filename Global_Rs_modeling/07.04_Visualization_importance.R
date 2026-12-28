library(dplyr)
library(ggplot2)
library(ggtext)

output_path <- "./10-1_Global_Rs_Modeling_WC/05_figures/260711_final_8020/"
dir.create(output_path, recursive = TRUE, showWarnings = FALSE)
source("./10-1_Global_Rs_Modeling_WC/0_Functions_for_Plot.R")

# 1. Load importance data ====
imp_a <- read.csv("./10-1_Global_Rs_Modeling_WC/02_MCML/260716/RF_annual_onlyNDVI/01.2_Variable_importance_by_fold.csv")
imp_gs <- read.csv("./10-1_Global_Rs_Modeling_WC/02_MCML/260716/RF_gsyr_onlyNDVI/01.2_Variable_importance_by_fold.csv")

# 2. Summarize IncNodePurity across the 10 fold models ====
calc_importance_summary <- function(df_imp, model_name) {
  df_by_model <- df_imp %>%
    filter(!is.na(Increase_Node_Purity)) %>%
    transmute(Fold, Variable, IncNodePurity = Increase_Node_Purity, Model = model_name)

  df_summary <- df_by_model %>%
    group_by(Model, Variable) %>%
    summarise(IncNodePurity_mean = mean(IncNodePurity, na.rm = TRUE),
              IncNodePurity_sd = sd(IncNodePurity, na.rm = TRUE),
              N_model = n_distinct(Fold),
              .groups = "drop") %>%
    arrange(Model, desc(IncNodePurity_mean)) %>%
    group_by(Model) %>%
    mutate(Rank = row_number()) %>%
    ungroup()

  list(by_model = df_by_model, summary = df_summary)
}

imp_a_summary <- calc_importance_summary(imp_a, "Annual")
imp_gs_summary <- calc_importance_summary(imp_gs, "Growing season")

df_imp_by_model <- bind_rows(imp_a_summary$by_model, imp_gs_summary$by_model)
df_imp_summary <- bind_rows(imp_a_summary$summary, imp_gs_summary$summary) %>%
  mutate(Variable = case_when(Variable == "cec" ~ "CEC",
                              Variable == "bdod" ~ "SBD",
                              Variable == "ocs" ~ "SOC",
                              Variable == "cfvo" ~ "CF",
                              Variable == "clay" ~ "Clay",
                              Variable == "nitrogen" ~ "Nitrogen",
                              Variable == "phh2o" ~ "pH",
                              TRUE ~ Variable)) %>%
  mutate(Variable_plot = factor(paste0(Variable, "_", Model),
                                levels = paste0(Variable, "_", Model)[order(Model, IncNodePurity_mean)]),
         Model_text = case_when(Model == "Annual" ~ "Annual <i>R</i><sub>s</sub> model",
                           Model == "Growing season" ~ "Growing-season <i>R</i><sub>s</sub> model",
                           TRUE ~ Model))

write.csv(df_imp_by_model, file.path(output_path, "01.1_Variable_IncNodePurity_by_model.csv"), row.names = FALSE)
write.csv(df_imp_summary, file.path(output_path, "01.2_Variable_IncNodePurity_summary.csv"), row.names = FALSE)

# 3. Plot mean IncNodePurity ====
PTs <- theme(axis.text = element_markdown(size = 8, color = "black"),
        axis.title.x = element_markdown(size = 8, color = "black"),
        axis.ticks = element_line(linewidth = 0.25, color = "black"),
        axis.line = element_line(linewidth = 0.3, color = "black"),
        strip.background = element_blank(),
        strip.text = element_markdown(size = 8, color = "black", face = "bold"),
        plot.margin = margin(0.1, 0.1, 0.1, 0.1, "cm"), panel.background = element_blank(),
        panel.grid = element_blank(), legend.position = "none",
        panel.spacing = unit(0.3,"cm"))

p_imp <- ggplot(df_imp_summary,
                aes(x = IncNodePurity_mean / 1e7, y = Variable_plot,
                    color = Model, fill = Model)) +
  geom_col(alpha = 0.1, width = 0.7, linewidth = 0.2) +
  geom_errorbar(aes(xmin = pmax(0, IncNodePurity_mean - IncNodePurity_sd) / 1e7,
                    xmax = (IncNodePurity_mean + IncNodePurity_sd) / 1e7),
                orientation = "y", width = 0.2, linewidth = 0.25) +
  geom_richtext(aes(label = sprintf("%.1f", IncNodePurity_mean / 1e7)),
                 hjust = -0.2, size = 2.2, color = "black", fill = NA, label.color = NA) +
  facet_wrap(~ Model_text, scales = "free_y") +
  scale_y_discrete(labels = function(x) sub("_.*$", "", x)) +
  scale_x_continuous(breaks = seq(0, 10, by = 2), limits = c(0, 10),
                     expand = expansion(mult = c(0, 0.1))) +
  scale_color_manual(values = c("Annual" = "#a63603", "Growing season" = "#1a61a0")) + 
  scale_fill_manual(values = c("Annual" = "#a63603", "Growing season" = "#1a61a0")) +
  labs(x = "Mean increase in node purity (&times;10^7^)", y = NULL) +
  PTs
ggsave(file.path(output_path, "01.3_Variable_IncNodePurity.tiff"), p_imp, width = 12, height = 7, units = "cm", dpi = 600, compression = "lzw")
ggsave(file.path(output_path, "01.3_Variable_IncNodePurity.pdf"), p_imp, width = 12, height = 7, units = "cm", dpi = 600)
