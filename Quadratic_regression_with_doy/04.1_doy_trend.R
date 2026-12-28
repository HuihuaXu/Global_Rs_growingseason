library(dplyr)
library(ggplot2)
library(scales)
library(patchwork)
library(rstatix)
library(agricolae)
library(tidyr)
library(lme4)
library(lmerTest)
library(MuMIn)
library(purrr)
folder='./7_Quadratic_regression_with_DOY/01_results_2609/'
dir.create(folder)

# 1. input data ====
dt_complete <- read.csv("1_data_preprocess\\2-input_data\\2_warming_experiment\\0-warming_matched1.csv") %>% filter(!Biome %in% c("Desert"))
table(dt_complete$Biome)
nrow(dt_complete)

# 2. change ratio ====
dt_complete$ratio <- ((dt_complete$Rs_rate_mean.x - dt_complete$Rs_rate_mean.y) / dt_complete$Rs_rate_mean.y) * 100
summary(dt_complete$ratio)
dt_complete_filter <- dt_complete %>% filter(!is_outlier(ratio, coef = 3)) %>% 
                      mutate(plot_ID = paste0(site_ID, "_", plot_ID)) %>%
                      group_by(Biome) %>% filter(n() > 1) %>% ungroup()
table(dt_complete_filter$Biome)


# 3. BIOME: linear & plot ====
## 3.1. linear (Grouped by Biomes) ----
lmm_results_df <- dt_complete_filter %>%
  group_by(Biome) %>%
  nest() %>%
  mutate(
    # Fit LMM: Checks random effect levels to avoid singularity errors
    model = map(data, function(df) {
      n_sites <- length(unique(df$site_ID))
      n_plots <- length(unique(df$plot_ID))
      n_years <- length(unique(df$Year))
      n_obs <- nrow(df)
      if (n_sites > 1 && n_years > 1) {
        lmer(ratio ~ poly(DOY, 2, raw = TRUE) + (1 | Year) + (1|site_ID), data = df, REML = TRUE)
        } else{
        # Only year random effect
        lmer(ratio ~ poly(DOY, 2, raw = TRUE) + (1 | Year), data = df, REML = TRUE)
      }
    }),
    # Extract coefficients (beta1 for DOY, beta2 for DOY^2)
    b1_vals = map_dbl(model, ~ {
      coefs <- summary(.)$coefficients
      target_row <- grep("1$", rownames(coefs)) # Row for DOY (1st degree)
      coefs[target_row, "Estimate"]
    }),
    b2_vals = map_dbl(model, ~ {
      coefs <- summary(.)$coefficients
      target_row <- grep("2$", rownames(coefs)) # Row for DOY (2nd degree)
      coefs[target_row, "Estimate"]
    }),
    
    # Extract P-value for the quadratic term (poly 2nd degree)
    p_raw = map_dbl(model, ~ {
      coefs <- summary(.)$coefficients
      # Find the row corresponding to the 2nd degree polynomial
      target_row <- grep("2$", rownames(coefs)) 
      coefs[target_row, "Pr(>|t|)"]
    })
  )

# Create the annotation dataframe (matching your original style)
dt_text2 <- lmm_results_df %>%
  mutate(
    p_label = ifelse(p_raw < 0.001,
                     "P < 0.001",
                     paste0("P = ", formatC(p_raw, format = 'f', digits = 3))),
    text = paste0("β1 = ", formatC(b1_vals, format = "f", digits = 3), ", β2 = ", formatC(b2_vals, format = "f", digits = 3), "\n", p_label),
    significant = p_raw < 0.05
  ) %>%
  select(Biome, text, p_raw, significant) %>%
  ungroup()

# Merge p_values back to main data for linetype control in plot
dt_complete_filter <- dt_complete_filter %>%
  select(-matches("p_value")) %>% # Remove old p_value column if exists
  left_join(dt_text2 %>% select(Biome, p_raw), by = "Biome") %>%
  rename(p_value = p_raw)

# Check the annotation text
print(dt_text2)[1,]

# Generate predictions for LMM
dt_preds_biome <- lmm_results_df %>%
  mutate(pred_data = map2(model, data, function(mod, df_orig) {
    # Create a sequence of DOY across the range of the data in this biome
    doy_seq <- seq(min(df_orig$DOY), max(df_orig$DOY), length.out = 100)
    newdata <- data.frame(DOY = doy_seq)
    # Predict (Fixed effects only)
    newdata$ratio <- predict(mod, newdata = newdata, re.form = NA)
    return(newdata)
  })) %>%
  select(Biome, pred_data) %>%
  unnest(pred_data) %>%
  left_join(dt_text2 %>% select(Biome, significant), by = "Biome")


## 3.2. plot ----

my_theme <- theme_bw() + 
  theme(
    panel.grid = element_blank(),
    panel.border = element_rect(color = "black", fill = NA, linewidth = 0.5),
    panel.spacing.x = unit(0.3, "cm"), panel.spacing.y = unit(0.1, "cm"),
    axis.ticks = element_line(linewidth = 0.3), axis.ticks.length = unit(0.05,"cm"),
    strip.background = element_rect(fill = "white", color = "black"),
    strip.text = element_text(color = "black", size = 6),
    axis.text = element_text(color = "black", size = 6),
    axis.title = element_text(color = "black", size = 6),
    legend.position = "bottom", legend.direction = "horizontal",
    legend.text = element_text(size = 6, colour = "black"),
    legend.key.size = unit(0.3, "cm")
  )

biome_colors <- c("Boreal" = "#55A0FB",  "Temperate" = "#72b063", "Tropical" = "#DE767C", "Mediterranean" = "#e29135", "Arctic" = "#6c61af",  "Alpine" = "#3B5BA8", "Other" = "#99989b", "Subtropical" = "#A68A2D")

# Filter out Subtropical for plotting only
dt_plot_biome <- dt_complete_filter %>% filter(Biome != "Subtropical")
dt_preds_biome_plot <- dt_preds_biome %>% filter(Biome != "Subtropical")
dt_text2_plot <- dt_text2 %>% filter(Biome != "Subtropical")
plot_biome <- ggplot(dt_plot_biome, aes(x = DOY, y = ratio)) +
    geom_point(aes(fill = Biome, color = Biome), shape = 21, stroke = 0.1, size = 0.8, alpha = 0.5) +
    # geom_smooth(method = lm, formula = y ~ x + I(x^2), aes(color = Biome, fill = Biome, linetype = p_value < 0.05), alpha = 0.2) +
    geom_line(data = dt_preds_biome_plot, aes(y = ratio, color = Biome, linetype = significant), linewidth = 0.5) +
    scale_linetype_manual(values = c("TRUE" = "solid", "FALSE" = "dashed"), guide = "none") + 
    scale_y_continuous(breaks = seq(-50, 150, 50), limits = c(-75, 175)) +
    scale_color_manual(values = biome_colors, guide = "none") +
    scale_fill_manual(values = biome_colors, guide = guide_legend(override.aes = list(size = 1.2, nrow = 1))) +
    geom_text(data = dt_text2_plot, aes(label = text, x = -Inf, y = Inf), inherit.aes = FALSE, vjust = 1.2, hjust = -0.05, size = 2.2) +
    facet_wrap(~ Biome, nrow = 2, ncol = 3) +
    labs(x = "DOY", y = "Rs change by warming (%)") +
    my_theme
ggsave(paste0(folder, "/0_fig3_biome.tiff"),plot_biome, dpi=600, width=9, height=7, unit="cm")
ggsave(paste0(folder, "/0_fig3_biome.pdf"),plot_biome, dpi=600, width=9, height=7, unit="cm")

# 4. ALL: Linear & Plot ====
## 4.1. all eco_types ----
# linear mixed model
names(dt_complete_filter)

m1 <- lmer(
  ratio ~ poly(DOY, 2, raw = TRUE) +
    (1 | site_ID) + 
    (1 | Year),
  data = dt_complete_filter,
  REML = TRUE
)
summary(dt_complete_filter$ratio)
summary(m1)

#r2_list <- r.squaredGLMM(m1)
#r2_val <- r2_list[1, "R2c"]

coefs <- summary(m1)$coefficients
p_raw <- coefs["poly(DOY, 2, raw = TRUE)2", "Pr(>|t|)"]
beta1_global <- coefs["poly(DOY, 2, raw = TRUE)1", "Estimate"]
beta2_global <- coefs["poly(DOY, 2, raw = TRUE)2", "Estimate"]

p_text <- ifelse(p_raw < 0.001,
                 "P < 0.001",
                 paste0("P = ", formatC(p_raw, format = 'f', digits = 3)))

text_content <- paste0("β1 = ", formatC(beta1_global, format = "f", digits = 3), ", β2 = ", formatC(beta2_global, format = "f", digits = 3), "\n", p_text)

dt_text <- data.frame(text = text_content, p_value = p_raw) %>%
  mutate(Biome_label = "Global")

# PREDICT GLOBAL LMM
new_dat_global <- data.frame(DOY = seq(min(dt_complete_filter$DOY), max(dt_complete_filter$DOY), length.out = 100))
new_dat_global$ratio <- predict(m1, newdata = new_dat_global, re.form = NA)
new_dat_global$Biome_label <- "Global"

### plot
plot_all <- dt_complete_filter %>%
    mutate(Biome_label = "Global") %>%
    ggplot(aes(x = DOY, y = ratio)) +
    geom_point(aes(color=Biome,fill=Biome),shape=21,stroke=0.1,size=0.8,alpha = 0.5)+
    # geom_smooth(method=lm, formula=y ~ x + I(x^2), alpha = 0.5, color = "black",
    #            fill="grey", linetype = ifelse(dt_text$p_value < 0.05, "solid", "dashed")) +
    geom_line(data = new_dat_global, aes(y = ratio), color = "black", linewidth = 0.5,
              linetype = ifelse(dt_text$p_value < 0.05, "solid", "dashed")) +
    scale_color_manual(values = biome_colors)+
    scale_fill_manual(values = biome_colors)+
    geom_text(data = dt_text, aes(label = text, x = -Inf, y = Inf), inherit.aes = FALSE, vjust = 1.2, hjust = -0.05, size = 2.2)+
    facet_wrap(~ Biome_label)+
    scale_y_continuous(breaks = seq(-50, 150, 50), limits = c(-75, 175)) +
    labs(x = "DOY", y = "Rs change by warming (%)") +
    my_theme + theme(legend.position = "bottom", legend.direction = "horizontal",
                     legend.text = element_text(size = 6, colour = "black"),
                     legend.title = element_text(size = 6, colour = "black"),
                     legend.key.size = unit(0.3, "cm")) + 
    guides(fill = guide_legend(nrow = 1, override.aes = list(size = 1.2)),
           colour = guide_legend(nrow = 1))

ggsave(paste0(folder, "/0_fig3-Percent_change_noDesert.pdf"), plot_all, dpi=600, width=15, height=7.5, unit="cm")

# 5. SUM PLOT ====
combined_plot <- (plot_all | plot_biome) + plot_annotation(tag_levels = 'a') +
  plot_layout(ncol = 2, widths = c(1, 2.2)) &
  theme(plot.tag = element_text(size = 14, face = "bold"),
        plot.tag.position = c(0.02, 0.98),
        plot.margin = margin(t=0.1,r=0.1,b=0.1,l=0.1, "cm"))
ggsave(paste0(folder, "/0_fig3_upper1.tiff"),combined_plot,dpi=600, width=15, height=7, units = "cm", compression = "lzw")
ggsave(paste0(folder, "/0_fig3_upper1.pdf"),combined_plot,dpi=600, width=15, height=7, units = "cm")


# OU site ====
dt_ou <- read.csv("1_data_preprocess\\2-input_data\\2_warming_experiment\\0-warming_ou_matched.csv") %>%
  mutate(ratio = ((Rs_rate_mean.x - Rs_rate_mean.y) / Rs_rate_mean.y) * 100) %>%
  filter(!is_outlier(ratio, coef = 3))
lmm_ou <- lmer(ratio ~ poly(DOY, 2, raw = TRUE) + (1|Year) + (1|plot_ID),  data = dt_ou, REML = TRUE)
summary(lmm_ou)
beta1_ou <- summary(lmm_ou)$coefficients["poly(DOY, 2, raw = TRUE)1", "Estimate"]
beta2_ou <- summary(lmm_ou)$coefficients["poly(DOY, 2, raw = TRUE)2", "Estimate"]
r2_ou <- r.squaredGLMM(lmm_ou)[1, "R2c"]
p_ou <- summary(lmm_ou)$coefficients["poly(DOY, 2, raw = TRUE)2", "Pr(>|t|)"]
p_text_ou <- ifelse(p_ou < 0.001, "P < 0.001",
                    paste0("P = ", formatC(p_ou, format = 'f', digits = 3)))
text_content_ou <- paste0("β1 = ", formatC(beta1_ou, format = "f", digits = 3), ", β2 = ", formatC(beta2_ou, format = "f", digits = 3), "\n", p_text_ou)
dt_text_ou <- data.frame(text = text_content_ou, p_value = p_ou)

# PREDICT OU SITE
new_dat_ou <- data.frame(DOY = seq(min(dt_ou$DOY), max(dt_ou$DOY), length.out = 100))
new_dat_ou$ratio <- predict(lmm_ou, newdata = new_dat_ou, re.form = NA)
new_dat_ou$Biome <- unique(dt_ou$Biome)[1]

### plot 
plot_ou <- ggplot(dt_ou, aes(x = DOY, y = ratio)) +
  geom_point(aes(fill = Biome, color = Biome), shape = 21, stroke = 0.1, size = 1, alpha = 0.5) +
  # geom_smooth(method = lm, formula = y ~ x + I(x^2), aes(color = Biome, fill = Biome), alpha = 0.2, linetype = ifelse(p_ou < 0.05, "solid", "dashed")) +
  geom_line(data = new_dat_ou, aes(y = ratio, color = Biome), linewidth = 0.5, linetype = ifelse(p_ou < 0.05, "solid", "dashed")) +
  annotate("text", x = -Inf, y = Inf, label = dt_text_ou$text,
           vjust = 2, hjust = -0.05, size = 3) +
  #scale_y_continuous(breaks = seq(-50, 150, 50), limits = c(-75, 180)) +
  scale_color_manual(values = biome_colors) +
  scale_fill_manual(values = biome_colors) +
  labs(x = "DOY", y = "Percent change in Rs (%)") +
  my_theme + theme(axis.text = element_text(size=8,color="black"),
                   axis.title = element_text(size=9,color="black"))
ggsave(paste0(folder, "/0_fig_ou_site.tiff"), dpi=600, width=9, height=9.5, units = "cm")
ggsave(paste0(folder, "/0_fig_ou_site.pdf"), dpi=600, width=9, height=9.5, units = "cm")
