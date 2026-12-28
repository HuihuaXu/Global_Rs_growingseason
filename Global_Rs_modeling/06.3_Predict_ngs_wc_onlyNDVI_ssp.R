# Global non-growing-season prediction from paired 10-fold SSP outputs ----
rm(list=ls())
library(dplyr)

# 1. Basic settings ====
annual_base_dir <- file.path("./10-1_Global_Rs_Modeling_WC/04_Global_Predict/260704_ssp")
gs_base_dir <- file.path("./10-1_Global_Rs_Modeling_WC/04_Global_Predict/260716_ssp")
output_base_dir <- file.path("./10-1_Global_Rs_Modeling_WC/04_Global_Predict/260716_ssp")
ssp_names <- c("ssp126", "ssp245", "ssp585")
esm_names <- c("ACCESS-ESM1-5", "CESM2", "MIROC-ES2L", "MPI-ESM1-2-LR", "UKESM1-0-LL")
years_predict <- 2015:2100
save_combined_output <- FALSE # Per-year fold-level files are very large.

# Run updated 06.1 and 06.2 first: summary-only outputs cannot recover NGS SD.
# Pair models by Fold name, following 05.4; retain negative differences.

# 3. Calculate NGS prediction for one year ====
calculate_ngs_year <- function(year, esm_name){
  cat("#####################################\n")
  cat("### Processing NGS SSP:", ssp_name, "ESM:", esm_name, "year:", year, "\n")
  start_time <- Sys.time()

  annual_file <- file.path(annual_dir, paste0("Rs_pred_", year, ".rds"))
  gs_file <- file.path(gs_dir, paste0("Rs_pred_", year, ".rds"))
  out_file <- file.path(output_dir, paste0("Rs_pred_", year, ".rds"))
  fold_cols <- paste0("Rs_pred_Fold", 1:10)

### Read annual and growing-season predictions
  annual <- readRDS(annual_file)
  gs <- readRDS(gs_file)

### Check paired folds and grids before subtraction
  stopifnot(all(fold_cols %in% names(annual)), all(fold_cols %in% names(gs)))
  grid_cols <- c("Longitude", "Latitude", "Year", "ESM")
  stopifnot(nrow(annual) > 0,
            !anyNA(annual[grid_cols]), !anyNA(gs[grid_cols]),
            identical(annual[grid_cols], gs[grid_cols]),
            all(annual$Year == year), all(annual$ESM == esm_name))

  cols_to_keep <- intersect(c("Longitude", "Latitude", "LC_type", "Biome"), names(annual))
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

### Summarize predictions & uncertainty without another full matrix
  k_folds <- length(ngs_folds)
  pred_sum <- ngs_folds[[1]]
  for(k in 2:k_folds){
    pred_sum <- pred_sum + ngs_folds[[k]]
  }
  pred_mean <- pred_sum / k_folds
  # Center before squaring to avoid cancellation for small model spread.
  pred_ss <- (ngs_folds[[1]] - pred_mean)^2
  for(k in 2:k_folds){
    pred_ss <- pred_ss + (ngs_folds[[k]] - pred_mean)^2
  }
  pred_variance <- pred_ss / (k_folds - 1L)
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
      SSP = ssp_name, ESM = esm_name, Year = year
    ) %>%
    bind_cols(as.data.frame(ngs_folds, check.names = FALSE))

### Save output
  saveRDS(output, out_file)

  cat("### Valid grid records:", nrow(output), "\n")
  cat("### NGS output saved:", out_file, "\n")
  cat("### Time used:",
      round(as.numeric(difftime(Sys.time(), start_time, units = "secs")), 1),
      "seconds\n")
  cat("#####################################\n")
  out_file
}


# 4. Run all SSPs, ESMs and years ====
output_files <- list()
for(ssp_name in ssp_names){
  cat("### Starting SSP:", ssp_name, "\n")
  output_files[[ssp_name]] <- list()
  for(esm_name in esm_names){
    annual_dir <- file.path(annual_base_dir, ssp_name, "Pred_annual_onlyNDVI", esm_name)
    gs_dir <- file.path(gs_base_dir, ssp_name, "Pred_gsyr_onlyNDVI", esm_name)
    output_dir <- file.path(output_base_dir, ssp_name, "Pred_ngs_onlyNDVI", esm_name)
    dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

    esm_files <- vapply(years_predict, calculate_ngs_year, character(1), esm_name=esm_name)
    output_files[[ssp_name]][[esm_name]] <- esm_files
    if(save_combined_output){
      combined_output <- bind_rows(lapply(esm_files, readRDS))
      saveRDS(combined_output, file.path(output_dir, "Rs_pred_all_years.rds"))
      rm(combined_output)
    }
    cat("### ESM completed:", esm_name, "\n")
    flush.console()
  }
  cat("### SSP completed:", ssp_name, "\n")
}

cat("### All NGS predictions completed!\n")
