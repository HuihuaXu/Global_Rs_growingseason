rm(list=ls())
library(dplyr)
library(tidyr)
library(caret)
library(ggplot2)
library(ranger)
setwd("F:/1-Scientific_Work/2-Global Rs Growingseason/1-analysis/")
folder <- "./10-1_Global_Rs_Modeling_WC/02_MCML/260716/RF_annual_onlyNDVI/"
dir.create(folder, recursive = TRUE, showWarnings = FALSE)

# Basic settings ====
long.lat.name <- c("Longitude", "Latitude")
year.name <- "Study_midyear"
D.Var <- "Rs_annual"
P.Var <- c("MAT","MAP",
           "NDVI",
           "bdod","cec","cfvo","clay","nitrogen","ocs","phh2o")
vars <- c("D.Var", P.Var)
rf_formula <- as.formula(paste("D.Var ~", paste(P.Var, collapse=" + ")))

holdout_seed <- 666
fold_seed <- 42
Nthreads <- min(15, parallel::detectCores())
cat("===== RF 10-fold CV Modeling Start =====\n")
cat("# Holdout seed:", holdout_seed, "\n")
cat("# Fold seed:", fold_seed, "\n")
cat("# Threads:", Nthreads, "\n\n")

# 1. Input data ====
dt.input <- read.csv("./10-1_Global_Rs_Modeling_WC/01_Data_for_Modeling/260706/01.1_Data_for_model_training_refilled.csv") %>% filter(!is.na(Rs_annual))
cat("# Raw rows:", nrow(dt.input), "\n")
dt_annual <- dt.input %>%
  filter(!is.na(LC_type),!is.na(koppen_climate)) %>%
  rename("Longitude"=long.lat.name[1],"Latitude"=long.lat.name[2],"Year"=year.name[1],"D.Var"=D.Var[1]) %>%
  mutate(Latitude_mod=abs(Latitude),Longitude_mod=abs(Longitude)) %>%
  select(all_of(c(long.lat.name,"Year","YearsOfData","D.Var",P.Var))) %>% drop_na()
cat("# Filtered rows:", nrow(dt_annual), "\n")


# 2. Holdout test data ====
set.seed(holdout_seed)
dt_annual <- dt_annual %>% mutate(GroupID=paste(Latitude, Longitude, Year, YearsOfData, sep="_"))
grp_all <- unique(dt_annual$GroupID)
grp_hold <- sample(grp_all, size=floor(length(grp_all)*0.1))
dt_test <- dt_annual %>% filter(GroupID %in% grp_hold)
dt_modeling <- dt_annual %>% filter(!GroupID %in% grp_hold)
write.csv(dt_test, paste0(folder,"/03.1_Test_data.csv"), row.names=FALSE)
write.csv(dt_modeling, paste0(folder,"/03.2_Modeling_data.csv"), row.names=FALSE)

cat("# Total:", nrow(dt_annual), "\n")
cat("# Modeling / training pool:", nrow(dt_modeling), "\n")
cat("# 10% holdout:", nrow(dt_test), "\n")
cat("# Groups:", length(grp_all), "\n\n")


# 3. Functions for modeling and evaluation ====
## 3.1. Function to split data into 10 folds
func_split <- function(dt, seed=42){
  set.seed(seed)
  n <- nrow(dt)
  fold_assign <- rep(1:10, length.out=n)
  fold_assign <- sample(fold_assign)
  dt$Fold <- fold_assign

  index_list <- list()
  index_out_list <- list()
  for(k in 1:10){
    index_list[[paste0("Fold",k)]] <- which(dt$Fold != k)
    index_out_list[[paste0("Fold",k)]] <- which(dt$Fold == k)
  }
  attr(index_list,"index_out") <- index_out_list
  return(index_list)
}
## 3.2. Function to predict using ranger model and summarize tree-level predictions
func_predict <- function(model, newdata){
  pred_all <- predict(model, data=newdata, predict.all=TRUE)$predictions
  pred_mean <- rowMeans(pred_all, na.rm=TRUE)
  pred_sd <- apply(pred_all, 1, sd, na.rm=TRUE)
  pred_cv <- ifelse(is.na(pred_mean) | pred_mean == 0, NA_real_, pred_sd / pred_mean)
  data.frame(Predicted=pred_mean, Tree_SD=pred_sd, Tree_CV=pred_cv)
}
## 3.3. Function to calculate RMSE, R2, and MAE
func_evaluation <- function(obs, pred){
  data.frame(RMSE = sqrt(mean((pred - obs)^2, na.rm=TRUE)),
             corr_R2 = ifelse(length(unique(obs)) > 1, cor(obs, pred, use="complete.obs")^2, NA_real_),
             deter_R2 = 1 - sum((obs - pred)^2, na.rm=TRUE) / sum((obs - mean(obs, na.rm=TRUE))^2, na.rm=TRUE),
             MAE = mean(abs(pred - obs), na.rm=TRUE))
}


# 4. Split the training data into 10 folds ====
folds_index <- func_split(dt_modeling, fold_seed)
index_out <- attr(folds_index, "index_out")


# 5. Pre-experiment tuning on the 90% training pool ====
mtry_grid <- sort(c(2, 4, 6, 8, 10))
tunegrid <- expand.grid(mtry = mtry_grid, splitrule = "variance", min.node.size = c(2, 3, 5))
fitControl_tune <- trainControl(method = "cv", index = folds_index, indexOut = index_out,
                                savePredictions = "final", allowParallel = FALSE)
cat("===== Pre-experiment tuning =====\n")
cat("# Tuning rows:", nrow(tunegrid), "\n")
print(tunegrid)

set.seed(2026)
tune_model <- train(D.Var ~ ., data = dt_modeling[,vars], method = "ranger",
                    trControl = fitControl_tune, tuneGrid = tunegrid, metric = "RMSE",
                    maximize = FALSE, importance = "impurity", 
                    num.trees = 100, num.threads = Nthreads)
importance(tune_model$finalModel)
varImp(tune_model, scale = FALSE)
best_tune <- tune_model$bestTune
best_tune <- best_tune %>% mutate(splitrule = as.character(splitrule))
cat("# Best tune selected by out-of-fold RMSE:\n")
print(best_tune)
cat("\n")

write.csv(best_tune, paste0(folder,"/04.0_Best_tune.csv"), row.names=FALSE)
write.csv(tune_model$results, paste0(folder,"/04.1_Tuning_results.csv"), row.names=FALSE)
saveRDS(tune_model, paste0(folder,"/04.2_Tuning_model.rds"))


# 6. Formal model training and evaluation ====
cat("===== Formal 10-fold CV with fixed best tune =====\n")

## 6.1. Loop for 10-fold CV with evaluation ----
fold_metrics <- list()
fold_predictions <- list()
fold_importance <- list()
fold_models <- list()
for(k in 1:10){
  fold_name <- paste0("Fold", k)
  train_idx <- folds_index[[fold_name]]
  valid_idx <- index_out[[fold_name]]
  dt_train_fold <- dt_modeling[train_idx, ]
  dt_valid_fold <- dt_modeling[valid_idx, ]

  cat("-----", fold_name, "-----\n")
  cat("# Train fold:", nrow(dt_train_fold), "\n Validation fold:", nrow(dt_valid_fold), "\n Test set:", nrow(dt_test), "\n")
  set.seed(1000 + k)
  rf_fold <- ranger(formula = rf_formula, data = dt_train_fold[,vars],
                    num.trees = 100, mtry = best_tune$mtry[1], splitrule = best_tune$splitrule[1],
                    min.node.size = best_tune$min.node.size[1],
                    importance = "impurity",
                    num.threads = Nthreads, seed = 1000 + k)
  
  pred_train <- func_predict(rf_fold, dt_train_fold[,P.Var])
  pred_valid <- func_predict(rf_fold, dt_valid_fold[,P.Var])
  pred_test <- func_predict(rf_fold, dt_test[,P.Var])
  pred_full_train <- func_predict(rf_fold, dt_modeling[,P.Var])

  pred_train_df <- dt_train_fold %>%
    mutate(Fold=fold_name, Dataset="Train fold", RowIndex=train_idx, Observed=D.Var,
           Predicted=pred_train$Predicted, Tree_SD=pred_train$Tree_SD, Tree_CV=pred_train$Tree_CV) %>%
    select(Fold, Dataset, RowIndex, Longitude, Latitude, Year, YearsOfData, GroupID, Observed, Predicted, Tree_SD, Tree_CV)

  pred_valid_df <- dt_valid_fold %>%
    mutate(Fold=fold_name, Dataset="Validation fold", RowIndex=valid_idx, Observed=D.Var,
           Predicted=pred_valid$Predicted, Tree_SD=pred_valid$Tree_SD, Tree_CV=pred_valid$Tree_CV) %>%
    select(Fold, Dataset, RowIndex, Longitude, Latitude, Year, YearsOfData, GroupID, Observed, Predicted, Tree_SD, Tree_CV)

  pred_full_train_df <- dt_modeling %>%
    mutate(Fold=fold_name, Dataset="Full train set", RowIndex=row_number(), Observed=D.Var,
           Predicted=pred_full_train$Predicted, Tree_SD=pred_full_train$Tree_SD, Tree_CV=pred_full_train$Tree_CV) %>%
    select(Fold, Dataset, RowIndex, Longitude, Latitude, Year, YearsOfData, GroupID, Observed, Predicted, Tree_SD, Tree_CV)

  pred_test_df <- dt_test %>%
    mutate(Fold=fold_name, Dataset="Test set", RowIndex=row_number(), Observed=D.Var,
           Predicted=pred_test$Predicted, Tree_SD=pred_test$Tree_SD, Tree_CV=pred_test$Tree_CV) %>%
    select(Fold, Dataset, RowIndex, Longitude, Latitude, Year, YearsOfData, GroupID, Observed, Predicted, Tree_SD, Tree_CV) 

  fold_predictions[[fold_name]] <- bind_rows(pred_train_df, pred_valid_df, pred_test_df, pred_full_train_df)

  metric_train <- func_evaluation(dt_train_fold$D.Var, pred_train$Predicted) %>%
    mutate(Fold=fold_name, Dataset="Train fold",
           Tree_SD_mean=mean(pred_train$Tree_SD, na.rm=TRUE),
           Tree_CV_mean=mean(pred_train$Tree_CV, na.rm=TRUE))
  metric_full_train <- func_evaluation(dt_modeling$D.Var, pred_full_train$Predicted) %>%
    mutate(Fold=fold_name, Dataset="Full train set",
           Tree_SD_mean=mean(pred_full_train$Tree_SD, na.rm=TRUE),
           Tree_CV_mean=mean(pred_full_train$Tree_CV, na.rm=TRUE))
  metric_test <- func_evaluation(dt_test$D.Var, pred_test$Predicted) %>%
    mutate(Fold=fold_name, Dataset="Test set",
           Tree_SD_mean=mean(pred_test$Tree_SD, na.rm=TRUE),
           Tree_CV_mean=mean(pred_test$Tree_CV, na.rm=TRUE))

  fold_metrics[[fold_name]] <- bind_rows(metric_train, metric_test, metric_full_train)

  imp_val <- ranger::importance(rf_fold)
  imp <- data.frame(Variable = names(imp_val),
                    Increase_Node_Purity = as.numeric(imp_val), Fold = fold_name)
  fold_importance[[fold_name]] <- imp
  fold_models[[fold_name]] <- rf_fold

  cat("Train fold -> RMSE:", round(metric_train$RMSE,3), "corr_R2:", round(metric_train$corr_R2,3), "deter_R2: ", round(metric_train$deter_R2,3), "MAE:", round(metric_train$MAE,3), "\n")
  cat("Full train set -> RMSE:", round(metric_full_train$RMSE,3), "corr_R2:", round(metric_full_train$corr_R2,3), "deter_R2: ", round(metric_full_train$deter_R2,3), "MAE:", round(metric_full_train$MAE,3), "\n\n")
  cat("Test set -> RMSE:", round(metric_test$RMSE,3), "corr_R2:", round(metric_test$corr_R2,3), "deter_R2: ", round(metric_test$deter_R2,3), "MAE:", round(metric_test$MAE,3), "\n")
}


df_fold_predictions <- bind_rows(fold_predictions)
df_fold_metrics <- bind_rows(fold_metrics) %>%
  select(Fold, Dataset, RMSE, corr_R2, deter_R2, MAE, Tree_SD_mean, Tree_CV_mean)

df_valid_metrics <- df_fold_predictions %>%
  filter(Dataset == "Validation fold") %>%
  summarise(RMSE = sqrt(mean((Predicted - Observed)^2, na.rm=TRUE)),
            corr_R2 = ifelse(length(unique(Observed)) > 1, cor(Observed, Predicted, use="complete.obs")^2, NA_real_),
            deter_R2 = 1 - sum((Observed - Predicted)^2, na.rm=TRUE) /
                         sum((Observed - mean(Observed, na.rm=TRUE))^2, na.rm=TRUE),
            MAE = mean(abs(Predicted - Observed), na.rm=TRUE),
            Tree_SD_mean = mean(Tree_SD, na.rm=TRUE),
            Tree_CV_mean = mean(Tree_CV, na.rm=TRUE),
            .groups = "drop") %>%
  mutate(Fold = "All", Dataset = "Validation fold") %>%
  select(Fold, Dataset, RMSE, corr_R2, deter_R2, MAE, Tree_SD_mean, Tree_CV_mean)
cat("Validation fold OOF -> RMSE:", round(df_valid_metrics$RMSE,3), "corr_R2:", round(df_valid_metrics$corr_R2,3),
    "deter_R2:", round(df_valid_metrics$deter_R2,3), "MAE:", round(df_valid_metrics$MAE,3), "\n")

df_fold_metrics <- bind_rows(df_fold_metrics, df_valid_metrics) %>%
  select(Fold, Dataset, RMSE, corr_R2, deter_R2, MAE, Tree_SD_mean, Tree_CV_mean)

## 6.2. Summary evaluation metrics ----
df_valid_summary <- df_valid_metrics %>%
  transmute(Dataset, Summary_method = "oof", RMSE_mean = RMSE, RMSE_sd = NA_real_,
            corr_R2_mean = corr_R2, corr_R2_sd = NA_real_, deter_R2_mean = deter_R2, deter_R2_sd = NA_real_,
            MAE_mean = MAE, MAE_sd = NA_real_,
            Tree_SD_mean = Tree_SD_mean, Tree_SD_sd = NA_real_,
            Tree_CV_mean = Tree_CV_mean, Tree_CV_sd = NA_real_)

df_metric_summary <- df_fold_metrics %>%
  filter(Dataset != "Validation fold") %>%
  group_by(Dataset) %>%
  summarise(RMSE_mean = mean(RMSE, na.rm=TRUE), RMSE_sd = sd(RMSE, na.rm=TRUE),
            corr_R2_mean = mean(corr_R2, na.rm=TRUE), corr_R2_sd = sd(corr_R2, na.rm=TRUE),
            deter_R2_mean = mean(deter_R2, na.rm=TRUE), deter_R2_sd = sd(deter_R2, na.rm=TRUE),
            MAE_mean = mean(MAE, na.rm=TRUE), MAE_sd = sd(MAE, na.rm=TRUE),
            Tree_SD_mean = mean(Tree_SD_mean, na.rm=TRUE), Tree_SD_sd = sd(Tree_SD_mean, na.rm=TRUE),
            Tree_CV_mean = mean(Tree_CV_mean, na.rm=TRUE), Tree_CV_sd = sd(Tree_CV_mean, na.rm=TRUE),
            .groups = "drop") %>%
  mutate(Summary_method = "fold_mean_sd") %>%
  select(Dataset, Summary_method, RMSE_mean, RMSE_sd, corr_R2_mean, corr_R2_sd, deter_R2_mean, deter_R2_sd,
         MAE_mean, MAE_sd, Tree_SD_mean, Tree_SD_sd, Tree_CV_mean, Tree_CV_sd) %>%
  bind_rows(df_valid_summary) %>%
  arrange(factor(Dataset, levels=c("Train fold", "Full train set", "Validation fold", "Test set")))

df_ensemble_predictions <- df_fold_predictions %>%
  filter(!Dataset %in% "Validation fold") %>%
  group_by(Dataset, RowIndex, Longitude, Latitude, Year, YearsOfData, GroupID, Observed) %>%
  summarise(Predicted_mean = mean(Predicted, na.rm=TRUE),
            Predicted_sd = sd(Predicted, na.rm=TRUE),
            Predicted_cv = ifelse(is.na(Predicted_mean) | Predicted_mean == 0, NA_real_, Predicted_sd / Predicted_mean),
            Tree_SD_mean = mean(Tree_SD, na.rm=TRUE),
            Tree_CV_mean = mean(Tree_CV, na.rm=TRUE),
            .groups = "drop")

df_ensemble_metrics <- df_ensemble_predictions %>%
  group_by(Dataset) %>%
  group_modify(~ {
    metric <- func_evaluation(.x$Observed, .x$Predicted_mean)
    metric$Tree_SD_mean <- mean(.x$Tree_SD_mean, na.rm=TRUE)
    metric$Tree_CV_mean <- mean(.x$Tree_CV_mean, na.rm=TRUE)
    metric
  }) %>%
  ungroup() %>%
  bind_rows(df_valid_metrics[,-1]) %>%
  arrange(factor(Dataset, levels=c("Train fold", "Full train set", "Validation fold", "Test set")))

## 6.3. Variable importance summary ----
df_imp <- bind_rows(fold_importance)
df_imp_summary <- df_imp %>% group_by(Variable) %>%
  summarise(Increase_Node_Purity_mean = mean(Increase_Node_Purity, na.rm=TRUE),
            Increase_Node_Purity_sd = sd(Increase_Node_Purity, na.rm=TRUE), .groups = "drop") %>%
  arrange(desc(Increase_Node_Purity_mean))

saveRDS(list(bestTune = best_tune, foldModels = fold_models), paste0(folder,"/00_RF_models.rds"))

# 7. Output ====
### Predictions
write.csv(df_fold_predictions, paste0(folder,"/02.1_Predictions_fold_level.csv"), row.names=FALSE)
write.csv(df_ensemble_predictions, paste0(folder,"/02.2_Predictions_ensemble_level.csv"), row.names=FALSE)
### Evaluation summary
write.csv(df_ensemble_metrics, paste0(folder,"/0.1_Evaluation_summary_ensemble_level.csv"), row.names=FALSE)
write.csv(df_metric_summary, paste0(folder,"/0.2_Evaluation_summary_fold_level.csv"), row.names=FALSE)
write.csv(df_fold_metrics, paste0(folder,"/0.3_Evaluation_all_results_fold_level.csv"), row.names=FALSE)
write.csv(df_imp_summary, paste0(folder,"/01.1_Variable_importance_summary.csv"), row.names=FALSE)
write.csv(df_imp, paste0(folder,"/01.2_Variable_importance_by_fold.csv"), row.names=FALSE)

cat("===== Summary =====\n")
print(df_metric_summary)
cat("\n# Ensemble mean prediction metrics:\n")
print(df_ensemble_metrics)
cat("\n# Variable importance summary:\n")
print(df_imp_summary)
cat("===== Finished =====\n")
