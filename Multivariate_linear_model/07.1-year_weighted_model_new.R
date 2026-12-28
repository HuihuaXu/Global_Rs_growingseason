library(dplyr)
library(lmerTest)
library(performance)
source("./6-Multivariate_linear_model/0_Functions_for_linear_model.R")
output_path <- './6-Multivariate_linear_model/01_Multivariate_linear_model/yw_260720/'
dir.create(output_path, recursive = TRUE)


# 1. Input ====
dt_srdb <- read.csv('./1_data_preprocess/2-input_data/1_SRDB/2_v2024_using/02.1_srdb_matched_period_wc_withNA.csv') %>%
  mutate(Meas_method = factor(Meas_method),
         Period = ifelse(Study_midyear < 2000, "Pre-2000", "Post-2000"),
         Biome_broad = case_when(
           Biome %in% c("Tropical","Subtropical") ~ "Tropical/Subtropical",
           Biome %in% c("Temperate","Mediterranean") ~ "Temperate/Mediterranean",
           Biome %in% c("Boreal","Arctic") ~ "Boreal/Arctic",
           TRUE ~ NA_character_))

dt_annual <- dt_srdb %>% filter(Rs_annual > 0) %>%
  group_by(Ecosystem_type) %>% mutate(n_eco = n()) %>%
  group_by(Biome, add = TRUE) %>%  mutate(n_biome = n()) %>% ungroup() %>%
  filter(n_biome >= 15, n_eco >= 15) %>% dplyr::select(-n_biome, -n_eco) %>%
  mutate(Study_midyear_s = Study_midyear - 1980, Latitude_s = scale(Latitude),
         OCS_s = scale(OCS), MAT_s = scale(MAT), MAP_s = scale(MAP), NDVI_s = scale(NDVI))

dt_gs <- dt_srdb %>% filter(Rs_growingseason_yr > 0) %>%
  group_by(Ecosystem_type) %>% mutate(n_eco = n()) %>%
  group_by(Biome, add = TRUE) %>%  mutate(n_biome = n()) %>% ungroup() %>%
  filter(n_biome >= 15, n_eco >= 15) %>% dplyr::select(-n_biome, -n_eco) %>%
  mutate(Study_midyear_s = Study_midyear - 1980, Latitude_s = scale(Latitude),
         OCS_s = scale(OCS), MAT_s = scale(MAT), MAP_s = scale(MAP), NDVI_s = scale(NDVI))


# 2. Year weighted LM ====
options(contrasts = c("contr.sum", "contr.poly"))
## 2.1. Annual Rs model ----
lm_YW_a <- lm(Rs_annual ~ Study_midyear_s * (Latitude_s + OCS_s + Biome + Ecosystem_type + Meas_method) + MAT_s + MAP_s + NDVI_s, data = dt_annual, weights = YearsOfData)
summary(lm_YW_a)
Anova(lm_YW_a, type = "III")
summary_YW_a <- export_model_results(lm_YW_a, "01_lm_YW_a.csv")

## 2.2. Growing-season Rs model ----
lm_YW_gs <- lm(Rs_growingseason_yr ~ Study_midyear_s * (Latitude_s + OCS_s + Biome + Ecosystem_type + Meas_method) + MAT_s + MAP_s + NDVI_s, data = dt_gs, weights = YearsOfData)
summary(lm_YW_gs)
Anova(lm_YW_gs, type = "III")
summary_YW_gs <- export_model_results(lm_YW_gs, "02_lm_YW_gs.csv")


# 3. Year weighted LMM ====
## 3.1. Annual Rs model ----
lmm_YW_a <- lmerTest::lmer(Rs_annual ~ Study_midyear_s * (Latitude_s + OCS_s + Biome + Ecosystem_type) + MAT_s + MAP_s + NDVI_s + (1|Meas_method), data = dt_annual, weights = YearsOfData, REML = FALSE)
summary(lmm_YW_a)
anova(lmm_YW_a, type = "III")
export_model_results(lmm_YW_a, "03_lmm_YW_a.csv")

## 3.2. Growing-season Rs model ----
lmm_YW_gs <- lmerTest::lmer(Rs_growingseason_yr ~ Study_midyear_s * (Latitude_s + OCS_s + Biome + Ecosystem_type) + MAT_s + MAP_s + NDVI_s + (1|Meas_method), data = dt_gs, weights = YearsOfData, REML = FALSE)
summary(lmm_YW_gs)
anova(lmm_YW_gs, type = "III")
export_model_results(lmm_YW_gs, "04_lmm_YW_gs.csv")

