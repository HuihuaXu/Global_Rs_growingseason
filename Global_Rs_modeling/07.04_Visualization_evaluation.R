library(dplyr)
library(ggplot2)
library(ggtext)
library(RANN)

output_path <- "./10-1_Global_Rs_Modeling_WC/05_figures/260711_final_8020/"
dir.create(output_path, recursive = TRUE, showWarnings = FALSE)

# 1. Load ensemble-level prediction and evaluation data ====
annual_dir <- "./10-1_Global_Rs_Modeling_WC/02_MCML/260716/RF_annual_onlyNDVI/"
gs_dir <- "./10-1_Global_Rs_Modeling_WC/02_MCML/260716/RF_gsyr_onlyNDVI/"

pred_a <- read.csv(file.path(annual_dir, "02.2_Predictions_ensemble_level.csv")) %>%
  mutate(Model = "Annual")
pred_gs <- read.csv(file.path(gs_dir, "02.2_Predictions_ensemble_level.csv")) %>%
  mutate(Model = "Growing season")

eval_sum_a <- read.csv(file.path(annual_dir, "0.1_Evaluation_summary_ensemble_level.csv")) %>%
  mutate(Model = "Annual")
eval_sum_gs <- read.csv(file.path(gs_dir, "0.1_Evaluation_summary_ensemble_level.csv")) %>%
  mutate(Model = "Growing season")

# 2. Summarize evaluation data for plotting ====
df_pred_eval <- bind_rows(pred_a, pred_gs) %>%
  filter(Dataset %in% c("Full train set", "Test set")) %>%
  mutate(Dataset_plot = recode(Dataset,
                               "Full train set" = "Train set",
                               "Test set" = "Test set"),
         Dataset_plot = factor(Dataset_plot, levels = c("Train set", "Test set")),
         Model_text = recode(Model,
                             "Annual" = "Annual <i>R</i><sub>s</sub> model",
                             "Growing season" = "Growing season <i>R</i><sub>s</sub> model"),
         Model_text = factor(Model_text, levels = c("Annual <i>R</i><sub>s</sub> model", "Growing season <i>R</i><sub>s</sub> model")),
         Plot_group = paste(Model, Dataset_plot, sep = " - "))
head(df_pred_eval)
df_count <- df_pred_eval %>%
  group_by(Model, Dataset_plot) %>%
  summarise(Count = n(), .groups = "drop") %>%
  mutate(Plot_group = paste(Model, Dataset_plot, sep = " - ")) %>% ungroup() %>% distinct(Plot_group, Count)

df_eval_metrics <- bind_rows(eval_sum_a, eval_sum_gs) %>%
  filter(Dataset %in% c("Full train set", "Test set")) %>%
  mutate(Dataset_plot = recode(Dataset,
                               "Full train set" = "Train set",
                               "Test set" = "Test set"),
         Dataset_plot = factor(Dataset_plot, levels = c("Train set", "Test set")),
         Model_text = recode(Model,
                             "Annual" = "Annual <i>R</i><sub>s</sub> model",
                             "Growing season" = "Growing season <i>R</i><sub>s</sub> model"),
         Model_text = factor(Model_text, levels = c("Annual <i>R</i><sub>s</sub> model", "Growing season <i>R</i><sub>s</sub> model")), 
         Plot_group = paste(Model, Dataset_plot, sep = " - ")) %>%
  left_join(df_count, by = "Plot_group")
 
write.csv(df_pred_eval, file.path(output_path, "Evaluation_observed_predicted_points.csv"), row.names = FALSE)
write.csv(df_eval_metrics, file.path(output_path, "Evaluation_ensemble_metrics_for_plot.csv"), row.names = FALSE)

df_label <- df_eval_metrics %>%
  mutate(Label = paste0(Dataset_plot, " (n = ", Count, "):<br><i>R</i><sup>2</sup> = ", round(deter_R2, 3), ", RMSE = ", round(RMSE, 3))) %>%
  select(Dataset_plot, Model_text, Label, Model, Plot_group, Count)


# 3. Plot observed vs predicted ====
PTs <- theme(axis.text = element_markdown(size = 8, color = "black"),
        axis.title.x = element_markdown(size = 8, color = "black"),
        axis.title.y = element_markdown(size = 8, color = "black"),
        axis.ticks = element_line(linewidth = 0.25, color = "black"),
        axis.line = element_line(linewidth = 0.3, color = "black"),
        strip.background = element_blank(),
        strip.text = element_markdown(size = 8, color = "black", face = "bold"),
        plot.margin = margin(0.1, 0.1, 0.1, 0.1, "cm"), panel.background = element_blank(),
        panel.grid = element_blank(), legend.position = "none",
        panel.spacing = unit(0.3,"cm"))
head(df_pred_eval)
eval_cols <- c("Annual - Train set" = "#e8a67f",
               "Annual - Test set" = "#a63603",
               "Growing season - Train set" = "#9ecae1",
               "Growing season - Test set" = "#1a61a0")

p_eval_obs_pred <- ggplot(df_pred_eval, aes(x = Observed, y = Predicted_mean, color = Plot_group, fill = Plot_group)) +
  geom_point(data = df_pred_eval %>% filter(Dataset_plot == "Train set"),
             alpha = 0.5, size = 1, stroke = 0.1) +
  geom_smooth(data = df_pred_eval %>% filter(Dataset_plot == "Train set"),
              method = "lm", se = FALSE, linewidth = 0.8) +
  geom_point(data = df_pred_eval %>% filter(Dataset_plot == "Test set"),
             alpha = 0.8, size = 1, stroke = 0.1) +
  geom_smooth(data = df_pred_eval %>% filter(Dataset_plot == "Test set"),
              method = "lm", se = FALSE, linewidth = 0.8) +
  geom_richtext(data = df_label, aes(x = 0, y = Inf, label = Label, color = Plot_group), 
                hjust = 0,vjust = c(1.1,2.1,1.1,2.1), size = 2.2, fill = NA, label.colour = NA) +
  facet_wrap(~ Model_text, scales = "free") +
  scale_color_manual(values = eval_cols) +
  scale_fill_manual(values = eval_cols) +
  coord_cartesian(ylim = c(0, 3500)) +
  labs(x = "Observed *R*<sub>s</sub> (g C m<sup>-2</sup> yr<sup>-1</sup>)",
       y = "Predicted *R*<sub>s</sub> (g C m<sup>-2</sup> yr<sup>-1</sup>)") +
  PTs

ggsave(file.path(output_path, "02.3_Evaluation_observed_predicted.tiff"),
       p_eval_obs_pred, width = 14, height = 6.5, units = "cm", dpi = 600, compression = "lzw")
ggsave(file.path(output_path, "02.3_Evaluation_observed_predicted.pdf"),
       p_eval_obs_pred, width = 14, height = 6.5, units = "cm", dpi = 600)


# 4. Regional-specific evaluation statistics ====
func_eval_metrics <- function(obs, pred, tree_sd = NULL, tree_cv = NULL){
  ok <- complete.cases(obs, pred)
  obs_ok <- obs[ok]
  pred_ok <- pred[ok]
  sst <- sum((obs_ok - mean(obs_ok, na.rm = TRUE))^2, na.rm = TRUE)

  data.frame(Count = length(obs_ok), RMSE = sqrt(mean((pred_ok - obs_ok)^2, na.rm = TRUE)),
    corr_R2 = ifelse(length(unique(obs_ok)) > 1, cor(obs_ok, pred_ok, use = "complete.obs")^2, NA_real_),
    deter_R2 = ifelse(sst > 0, 1 - sum((obs_ok - pred_ok)^2, na.rm = TRUE) / sst, NA_real_),
    MAE = mean(abs(pred_ok - obs_ok), na.rm = TRUE),
    Tree_SD_mean = mean(tree_sd, na.rm = TRUE), Tree_CV_mean =  mean(tree_cv, na.rm = TRUE))
}

df_pred_eval_hemi <- df_pred_eval %>%
  mutate(Hemisphere = case_when(Latitude >= 0 ~ "Northern Hemisphere", Latitude < 0 ~ "Southern Hemisphere",
                                TRUE ~ NA),
  Hemisphere = factor(Hemisphere, levels = c("Northern Hemisphere", "Southern Hemisphere")),
  Hemi_plot_group = paste(Model, Hemisphere, sep = " - "))

df_eval_metrics_hemi <- df_pred_eval_hemi %>%
  filter(!is.na(Hemisphere)) %>%
  group_by(Model_text, Hemisphere, Hemi_plot_group) %>%
  group_modify(~ func_eval_metrics(.x$Observed, .x$Predicted_mean,
                                   .x$Tree_SD_mean, .x$Tree_CV_mean)) %>%
  ungroup()

write.csv(df_pred_eval_hemi, file.path(output_path, "Evaluation_by_hemisphere.csv"), row.names = FALSE)
write.csv(df_eval_metrics_hemi, file.path(output_path, "Evaluation_by_hemisphere.csv"), row.names = FALSE)

## plotting 
df_label_hemi <- df_eval_metrics_hemi %>%
  mutate(Label = paste0(Hemisphere, " (n = ", Count, "):<br><i>R</i><sup>2</sup> = ", round(deter_R2, 3), ", RMSE = ", round(RMSE, 3))) %>% select(Hemi_plot_group, Model_text, Label, Count)

hemi_cols <- c("Annual - Northern Hemisphere" = "#e8a67f", "Annual - Southern Hemisphere" = "#a63603",
               "Growing season - Northern Hemisphere" = "#9ecae1", "Growing season - Southern Hemisphere" = "#1a61a0")

p_eval_hemi <- ggplot(df_pred_eval_hemi, aes(x = Observed, y = Predicted_mean, color = Hemi_plot_group, fill = Hemi_plot_group)) +
  geom_point(data = df_pred_eval_hemi %>% filter(Hemisphere == "Northern Hemisphere"),
             alpha = 0.5, size = 1, stroke = 0.1) +
  geom_smooth(data = df_pred_eval_hemi %>% filter(Hemisphere == "Northern Hemisphere"),
              method = "lm", se = FALSE, linewidth = 0.8) +
  geom_point(data = df_pred_eval_hemi %>% filter(Hemisphere == "Southern Hemisphere"),
             alpha = 0.8, size = 1, stroke = 0.1) +
  geom_smooth(data = df_pred_eval_hemi %>% filter(Hemisphere == "Southern Hemisphere"),
              method = "lm", se = FALSE, linewidth = 0.8) +
  geom_richtext(data = df_label_hemi, aes(x = 0, y = Inf, label = Label, color = Hemi_plot_group), 
                hjust = 0,vjust = c(1.1,2.1,1.1,2.1), size = 2.2, fill = NA, label.colour = NA) +
  facet_wrap(~ Model_text, scales = "free") +
  scale_color_manual(values = hemi_cols) +
  scale_fill_manual(values = hemi_cols) +
  coord_cartesian(ylim = c(0, 3500)) +
  labs(x = "Observed *R*<sub>s</sub> (g C m<sup>-2</sup> yr<sup>-1</sup>)",
       y = "Predicted *R*<sub>s</sub> (g C m<sup>-2</sup> yr<sup>-1</sup>)")+PTs
ggsave(file.path(output_path, "02.4_Evaluation_observed_predicted_by_hemisphere.tiff"),
       p_eval_hemi, width = 14, height = 6.5, units = "cm", dpi = 600, compression = "lzw")
ggsave(file.path(output_path, "02.4_Evaluation_observed_predicted_by_hemisphere.pdf"),
       p_eval_hemi, width = 14, height = 6.5, units = "cm", dpi = 600)

