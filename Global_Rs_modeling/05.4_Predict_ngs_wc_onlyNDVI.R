library(dplyr)

annual_dir <- "./10-1_Global_Rs_Modeling_WC/04_Global_Predict/260715/Pred_annual_onlyNDVI/"
gs_dir <- "./10-1_Global_Rs_Modeling_WC/04_Global_Predict/260716/Pred_gsyr_onlyNDVI/"
output_dir <- "./10-1_Global_Rs_Modeling_WC/04_Global_Predict/260716/Pred_ngs_onlyNDVI/"
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

years_predict <- 2002:2020
overwrite <- FALSE
save_combined_output <- FALSE


# 2. Validation helpers ====
get_fold_columns <- function(x){
  fold_cols <- grep("^Rs_pred_Fold[0-9]+$", names(x), value = TRUE)
  fold_number <- as.integer(sub("^Rs_pred_Fold", "", fold_cols))
  fold_cols[order(fold_number)]
}

validate_input <- function(x, file, year){
  required <- c("Longitude", "Latitude", "Year")
  missing_cols <- setdiff(required, names(x))
  if(length(missing_cols) > 0){
    stop("Missing columns in ", file, ": ", paste(missing_cols, collapse = ", "))
  }

  fold_cols <- get_fold_columns(x)
  if(length(fold_cols) != 10L){
    stop("Expected 10 fold columns in ", file, ", but found ",
         length(fold_cols), ": ", paste(fold_cols, collapse = ", "))
  }
  if(any(x$Year != year, na.rm = TRUE)){
    stop("The Year column in ", file, " does not equal ", year, ".")
  }
  fold_cols
}

is_complete_output <- function(file, expected_fold_cols, year){
  if(!file.exists(file) || file.info(file)$size <= 0) return(FALSE)
  existing <- tryCatch(readRDS(file), error = function(e) NULL)
  if(is.null(existing)) return(FALSE)
  required <- c("Longitude", "Latitude", "Year", "Rs_pred_mean",
                "Rs_pred_sd_model", "Rs_pred_cv_model", expected_fold_cols)
  all(required %in% names(existing)) &&
    nrow(existing) > 0 &&
    all(existing$Year == year, na.rm = TRUE)
}


# 3. Calculate NGS prediction for one year ====
calculate_ngs_year <- function(year){
  cat("#####################################\n")
  cat("### Processing NGS year:", year, "\n")
  start_time <- Sys.time()

  annual_file <- file.path(annual_dir, paste0("Rs_pred_", year, ".rds"))
  gs_file <- file.path(gs_dir, paste0("Rs_pred_", year, ".rds"))
  out_file <- file.path(output_dir, paste0("Rs_pred_", year, ".rds"))
  expected_fold_cols <- paste0("Rs_pred_Fold", 1:10)

  if(!overwrite && is_complete_output(out_file, expected_fold_cols, year)){
    cat("### Skip existing complete NGS output for year", year, "\n")
    return(out_file)
  }
  if(!file.exists(annual_file)) stop("Annual prediction not found: ", annual_file)
  if(!file.exists(gs_file)) stop("Growing-season prediction not found: ", gs_file)

  annual <- readRDS(annual_file)
  annual_fold_cols <- validate_input(annual, annual_file, year)
  gs <- readRDS(gs_file)
  gs_fold_cols <- validate_input(gs, gs_file, year)

  if(!identical(annual_fold_cols, gs_fold_cols)){
    stop("Annual and growing-season fold names differ in year ", year, ".")
  }
  if(nrow(annual) != nrow(gs)){
    stop("Annual and growing-season row counts differ in year ", year, ": ",
         nrow(annual), " versus ", nrow(gs), ".")
  }
  if(!identical(annual[c("Longitude", "Latitude", "Year")],
                gs[c("Longitude", "Latitude", "Year")])){
    stop("Annual and growing-season grid coordinates/order differ in year ", year, ".")
  }

  fold_cols <- annual_fold_cols
  cols_to_keep <- intersect(c("Longitude", "Latitude", "Biome"), names(annual))
  output <- annual[, cols_to_keep, drop = FALSE]

  # Calculate NGS separately within each paired fold. This retains covariance
  # between annual and growing-season predictions when cross-fold SD is derived.
  ngs_folds <- vector("list", length(fold_cols))
  names(ngs_folds) <- fold_cols
  for(k in seq_along(fold_cols)){
    fold <- fold_cols[k]
    ngs_folds[[k]] <- annual[[fold]] - gs[[fold]]
  }
  rm(annual, gs)
  invisible(gc(FALSE))

  # Row-wise mean and sample SD without constructing another 4.8-million-row
  # matrix. This substantially reduces peak memory use.
  k_folds <- length(ngs_folds)
  pred_sum <- ngs_folds[[1]]
  pred_sum_sq <- ngs_folds[[1]]^2
  for(k in 2:k_folds){
    pred_sum <- pred_sum + ngs_folds[[k]]
    pred_sum_sq <- pred_sum_sq + ngs_folds[[k]]^2
  }
  pred_mean <- pred_sum / k_folds
  pred_variance <- pmax(
    0,
    (pred_sum_sq - k_folds * pred_mean^2) / (k_folds - 1L)
  )
  pred_sd_model <- sqrt(pred_variance)
  pred_cv_model <- ifelse(
    is.finite(pred_mean) & abs(pred_mean) > 1e-8,
    pred_sd_model / abs(pred_mean),
    NA_real_
  )

  output <- output %>%
    mutate(
      Rs_pred_mean = pred_mean,
      Rs_pred_sd_model = pred_sd_model,
      Rs_pred_cv_model = pred_cv_model,
      Year = year
    ) %>%
    bind_cols(as.data.frame(ngs_folds, check.names = FALSE))

  attr(output, "calculation") <-
    "NGS Rs = annual Rs - growing-season Rs, calculated within each fold"
  attr(output, "fold_columns") <- fold_cols
  attr(output, "source_annual") <- normalizePath(annual_file, mustWork = FALSE)
  attr(output, "source_growing_season") <- normalizePath(gs_file, mustWork = FALSE)

  # Write to a temporary file first so an interrupted run does not leave a
  # partially written output that could be mistaken for a completed year.
  tmp_file <- tempfile(
    pattern = paste0("Rs_pred_", year, "_"),
    tmpdir = output_dir,
    fileext = ".tmp.rds"
  )
  saveRDS(output, tmp_file)
  if(file.exists(out_file)) unlink(out_file)
  if(!file.rename(tmp_file, out_file)){
    stop("Could not move temporary output to: ", out_file)
  }

  cat("### Valid grid records:", nrow(output), "\n")
  cat("### NGS output saved:", out_file, "\n")
  cat("### Time used:",
      round(as.numeric(difftime(Sys.time(), start_time, units = "secs")), 1),
      "seconds\n")
  cat("#####################################\n")
  out_file
}


# 4. Run all years ====
annual_files_required <- file.path(annual_dir, paste0("Rs_pred_", years_predict, ".rds"))
gs_files_required <- file.path(gs_dir, paste0("Rs_pred_", years_predict, ".rds"))
output_files <- vapply(years_predict, calculate_ngs_year, character(1))

if(save_combined_output){
  combined_output <- bind_rows(lapply(output_files, readRDS))
  saveRDS(combined_output, file.path(output_dir, "Rs_pred_all_years.rds"))
  cat("### Combined all-years NGS output saved\n")
} else {
  cat("### Combined output disabled; retained 41 per-year fold-level files\n")
}

cat("### All NGS predictions completed!\n")
