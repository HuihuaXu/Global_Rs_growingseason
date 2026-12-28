# Global annual prediction from 10-fold RF ensemble ----
rm(list=ls())
library(dplyr)
library(ranger)
library(doParallel)
library(foreach)

# 1. Basic settings ====
mod <- file.path("./10-1_Global_Rs_Modeling_WC/02_MCML/260716/RF_annual_onlyNDVI/00_RF_models.rds")
ssp_names <- c("ssp126", "ssp245", "ssp585")
grid_base_dir <- file.path("./10-1_Global_Rs_Modeling_WC/03_Global_Mapping/260704_ssp/")
output_base_dir <- file.path("./10-1_Global_Rs_Modeling_WC/04_Global_Predict/260716_ssp")

years_predict <- 2015:2100
esm_names <- c("ACCESS-ESM1-5", "CESM2", "MIROC-ES2L", "MPI-ESM1-2-LR", "UKESM1-0-LL")
required_vars <- c("MAT","MAP","NDVI",
                   "bdod","cec","cfvo","clay","ocs","nitrogen","phh2o")
Nthreads <- min(15, parallel::detectCores())
Threads_per_model <- 3
save_combined_output <- FALSE # Per-year fold-level files are very large.


# 2. Load fold models ====
model_object <- readRDS(mod)

fold_models <- model_object$foldModels
cat("### Loaded", length(fold_models), "fold models\n")

expected_fold_names <- paste0("Fold", 1:10)
fold_models <- fold_models[expected_fold_names]


# 3. Prediction function ====
## 3.1. Function to predict with each model ----
predict_one_model <- function(rf_mod, model_input) {
  pred_all <- predict(rf_mod, data=model_input, predict.all=TRUE, num.threads=Threads_per_model)$predictions
  pred_mean <- rowMeans(pred_all, na.rm=TRUE)
  pred_sd <- apply(pred_all, 1, sd, na.rm=TRUE)
  pred_cv <- ifelse(is.na(pred_mean) | pred_mean == 0, NA_real_, pred_sd / pred_mean)
  data.frame(pred_mean=pred_mean, tree_sd=pred_sd, tree_cv=pred_cv)
}

## 3.2. Function to predict for each year ----
predict_year <- function(year, esm_name) {
  cat("#####################################\n")
  cat("### Processing ESM:", esm_name, "year:", year, "\n")
  flush.console()
  start_time <- Sys.time()
  esm_output_dir <- file.path(output_dir, esm_name)
  dir.create(esm_output_dir, showWarnings = FALSE, recursive = TRUE)
  out_file <- file.path(esm_output_dir, paste0("Rs_pred_", year, ".rds"))

### Grab grid data for the year
  grid_file <- file.path(grid_dir, esm_name, paste0("Global_Grid_", year, ".rds"))
  input_data <- readRDS(grid_file) %>% rename(Longitude=x, Latitude=y)
  rename_map <- c(SOC="ocs", SBD="bdod", CEC="cec", CF="cfvo", Clay="clay")
  for (old_name in names(rename_map)) {
    names(input_data)[names(input_data) == old_name] <- rename_map[[old_name]]
  }

### check for predictors
  filter_vars <- c(required_vars, "LC_type")
  missing_vars <- setdiff(filter_vars, names(input_data))
    if (length(missing_vars) > 0) {
      stop("Missing required variables in grid data for ", esm_name, " year ", year, ": ",
           paste(missing_vars, collapse=", "))
           }

### remove grids with NA in prediction variables and LC_type
  newdata <- input_data[complete.cases(input_data[, filter_vars]), ]
    cat("### Valid grid records:", nrow(newdata), "\n")
    flush.console()
    if (nrow(newdata) == 0) return(NULL)
  model_input <- newdata[, required_vars]

### Prediction 
  pred_list <- lapply(fold_models, predict_one_model, model_input=model_input)
  model_pred_matrix <- do.call(cbind, lapply(pred_list, `[[`, "pred_mean"))
  colnames(model_pred_matrix) <- paste0("Rs_pred_", names(fold_models))
  tree_sd_matrix <- do.call(cbind, lapply(pred_list, `[[`, "tree_sd"))
  tree_cv_matrix <- do.call(cbind, lapply(pred_list, `[[`, "tree_cv"))
### Summarize predictions & uncertainty
  pred_mean <- rowMeans(model_pred_matrix, na.rm=TRUE)
  pred_sd_model <- apply(model_pred_matrix, 1, sd, na.rm=TRUE)
  pred_cv_model <- ifelse(is.na(pred_mean) | pred_mean == 0, NA_real_, pred_sd_model / pred_mean)

  cols_to_keep <- intersect(c("Longitude", "Latitude", "LC_type"), names(newdata))
  output <- newdata %>%
    select(all_of(cols_to_keep)) %>%
    mutate(Rs_pred_mean = pred_mean, Rs_pred_sd_model = pred_sd_model,
           Rs_pred_cv_model = pred_cv_model, Rs_pred_tree_sd_mean = rowMeans(tree_sd_matrix, na.rm=TRUE),
           Rs_pred_tree_cv_mean = rowMeans(tree_cv_matrix, na.rm=TRUE), ESM = esm_name, Year = year) %>%
    bind_cols(as.data.frame(model_pred_matrix, check.names=FALSE))

### Save output
  saveRDS(output, out_file)
  cat("### Output saved for year", year, "\n")
  cat("### Time used:", round(as.numeric(difftime(Sys.time(), start_time, units="secs")), 1), "seconds\n")
  cat("#####################################\n")
  flush.console()
  out_file
}

process_esm <- function(esm_name) {
  dir.create(file.path(output_dir, esm_name), showWarnings = FALSE, recursive = TRUE)
  output_files <- list()
  for (yr in years_predict) {
    result <- predict_year(yr, esm_name)
    output_files[[as.character(yr)]] <- result
  }

  output_files <- unlist(output_files, use.names=FALSE)
  output_files <- output_files[!is.na(output_files) & file.exists(output_files)]
  if (save_combined_output && length(output_files) > 0) {
    combined_output <- bind_rows(lapply(output_files, readRDS))
    saveRDS(combined_output, file.path(output_dir, esm_name, "Rs_pred_all_years.rds"))
    cat("### Combined output saved for", esm_name, "\n")
    flush.console()
  }
  output_files
}


# 5. Run predictions ====
## 5.1. Start parallel cluster ----
Nworkers <- max(1, min(5, length(esm_names), floor(Nthreads / Threads_per_model)))
cat("### Parallel plan:", Nworkers, "ESM workers x", Threads_per_model, "threads/model =~", Nworkers * Threads_per_model, "threads\n")
cat("### Starting ESM parallel cluster with", Nworkers, "cores\n")
cl <- makeCluster(Nworkers, outfile="")
registerDoParallel(cl)

## 5.2. Formal prediction ----
tryCatch({
  output_files <- list()
  for (ssp_name in ssp_names) {
    cat("### Starting SSP:", ssp_name, "\n")
    grid_dir <- file.path(grid_base_dir, ssp_name)
    output_dir <- file.path(output_base_dir, ssp_name, "Pred_annual_onlyNDVI")
    dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

    output_files[[ssp_name]] <- foreach(esm_name=esm_names, .packages=c("dplyr","ranger"), .export=c("predict_one_model", "predict_year", "process_esm", "years_predict", "grid_dir", "output_dir", "required_vars", "fold_models", "Threads_per_model", "save_combined_output")) %dopar% {
      process_esm(esm_name)
    }
    cat("### SSP completed:", ssp_name, "\n")
    flush.console()
  }
}, error=function(e) {
  cat("### Error occurred:", e$message, "\n")
  stop(e)
}, finally={
  cat("### Stopping cluster...\n")
  stopCluster(cl)
})

cat("### All annual predictions completed!\n")
