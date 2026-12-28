# Global annual prediction from 10-fold RF ensemble ----
library(dplyr)
library(ranger)
library(doParallel)
library(foreach)

# 1. Basic settings ====
project_dir <- if (dir.exists("./10-1_Global_Rs_Modeling_WC")) {
  "./10-1_Global_Rs_Modeling_WC"
} else "."
mod <- file.path(project_dir, "02_MCML/260716/RF_annual_onlyNDVI/00_RF_models.rds")
grid_dir <- file.path(project_dir, "03_Global_Mapping/260701_full")
output_dir <- file.path(project_dir, "04_Global_Predict/260715/Pred_annual_onlyNDVI")
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

years_predict <- 1980:2020
required_vars <- c("MAT","MAP","NDVI",
                   "bdod","cec","cfvo","clay","ocs","nitrogen","phh2o")
Nthreads <- 20
Threads_per_model <- 2
save_combined_output <- FALSE # Per-year fold-level files are very large.


# 2. Load fold models ====
if (!file.exists(mod)) stop("RF model RDS not found: ", mod)
model_object <- readRDS(mod)
if (!("foldModels" %in% names(model_object))) {
  stop("The model RDS does not contain `foldModels`: ", mod)
}

fold_models <- model_object$foldModels
if (length(fold_models) == 0) stop("No fold models found in: ", mod)

cat("### Loaded", length(fold_models), "fold models\n")
if ("bestTune" %in% names(model_object)) {
  cat("### Best tune:\n")
  print(model_object$bestTune)
}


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
predict_year <- function(year) {
  cat("#####################################\n")
  cat("### Processing year:", year, "\n")
  start_time <- Sys.time()
  out_file <- file.path(output_dir, paste0("Rs_pred_", year, ".rds"))
    expected_fold_cols <- paste0("Rs_pred_", names(fold_models))
    if (file.exists(out_file) && file.info(out_file)$size > 0) {
      existing_cols <- names(readRDS(out_file))
      if (all(expected_fold_cols %in% existing_cols)) {
        cat("### Skip existing fold-level output for year", year, "\n")
        return(out_file)
      }
      cat("### Existing output lacks fold predictions; recalculating year", year, "\n")
    }
### Grab grid data for the year
  grid_file <- file.path(grid_dir, paste0("Global_Grid_", year, ".rds"))
    if (!file.exists(grid_file)) {
      warning("Grid file not found for year: ", year)
      return(NULL)
      }
  input_data <- readRDS(grid_file)
    if ("x" %in% names(input_data) && "y" %in% names(input_data)) {
      input_data <- input_data %>% rename(Longitude=x, Latitude=y)
      }
### check for predictors
  filter_vars <- c(required_vars, "LC_type")
  missing_vars <- setdiff(filter_vars, names(input_data))
    if (length(missing_vars) > 0) {
      stop("Missing required variables in grid data for year ", year, ": ",
           paste(missing_vars, collapse=", "))
           }
### remove grids with NA in prediction variables and LC_type
  newdata <- input_data[complete.cases(input_data[, filter_vars]), ]
    cat("### Valid grid records:", nrow(newdata), "\n")
    if (nrow(newdata) == 0) return(NULL)
  model_input <- newdata[, required_vars]

### Prediction 
  pred_list <- foreach(rf_mod=fold_models, .packages="ranger",
                       .export=c("predict_one_model", "Threads_per_model")) %dopar% {
    predict_one_model(rf_mod, model_input)
  }
  model_pred_matrix <- do.call(cbind, lapply(pred_list, `[[`, "pred_mean"))
  colnames(model_pred_matrix) <- paste0("Rs_pred_", names(fold_models))
  tree_sd_matrix <- do.call(cbind, lapply(pred_list, `[[`, "tree_sd"))
  tree_cv_matrix <- do.call(cbind, lapply(pred_list, `[[`, "tree_cv"))
### Summarize predictions & uncertainty
  pred_mean <- rowMeans(model_pred_matrix, na.rm=TRUE)
  pred_sd_model <- apply(model_pred_matrix, 1, sd, na.rm=TRUE)
  pred_cv_model <- ifelse(is.na(pred_mean) | pred_mean == 0, NA_real_, pred_sd_model / pred_mean)

  cols_to_keep <- intersect(c("Longitude", "Latitude", "Biome"), names(newdata))
  output <- newdata %>%
    select(all_of(cols_to_keep)) %>%
    mutate(Rs_pred_mean = pred_mean, Rs_pred_sd_model = pred_sd_model,
           Rs_pred_cv_model = pred_cv_model, Rs_pred_tree_sd_mean = rowMeans(tree_sd_matrix, na.rm=TRUE),
           Rs_pred_tree_cv_mean = rowMeans(tree_cv_matrix, na.rm=TRUE), Year = year) %>%
    bind_cols(as.data.frame(model_pred_matrix, check.names=FALSE))

### Save output
  saveRDS(output, out_file)
  cat("### Output saved for year", year, "\n")
  cat("### Time used:", round(as.numeric(difftime(Sys.time(), start_time, units="secs")), 1), "seconds\n")
  cat("#####################################\n")
  out_file
}


# 5. Run predictions ====
## 5.1. Start parallel cluster ----
Nworkers <- max(1, min(floor(Nthreads / Threads_per_model), length(fold_models)))
cat("### Parallel plan:", Nworkers, "workers x", Threads_per_model, "threads/model =~", Nworkers * Threads_per_model, "threads\n")
cat("### Starting parallel cluster with", Nworkers, "cores\n")
cl <- makeCluster(Nworkers)
registerDoParallel(cl)

## 5.2. Formal prediction ----
output_files <- list()
tryCatch({
  for (yr in years_predict) {
    result <- predict_year(yr)
      if (!is.null(result)) output_files[[as.character(yr)]] <- result
      }

  output_files <- unlist(output_files, use.names=FALSE)
  output_files <- output_files[!is.na(output_files) & file.exists(output_files)]
  if (save_combined_output && length(output_files) > 0) {
    combined_output <- bind_rows(lapply(output_files, readRDS))
    saveRDS(combined_output, file.path(output_dir, "Rs_pred_all_years.rds"))
    cat("### Combined output saved\n")
  } else if (!save_combined_output) {
    cat("### Combined all-years output disabled; per-year files retained\n")
  }
}, error=function(e) {
  cat("### Error occurred:", e$message, "\n")
  print(e)
}, finally={
  cat("### Stopping cluster...\n")
  stopCluster(cl)
})

cat("### All annual predictions completed!\n")
