library(terra)
library(ncdf4)
library(dplyr)
input_ndvi <- "./10-1_Global_Rs_Modeling_WC/01_Data_for_Modeling/Vegetation_Data/02_NDVI_GIMMS/monthly_0.08deg/"
input_lai <- "./10-1_Global_Rs_Modeling_WC/01_Data_for_Modeling/Vegetation_Data/01_LAI_GIMMS/monthly_0.08deg/"
output_path <- "./10-1_Global_Rs_Modeling_WC/01_Data_for_Modeling/Vegetation_Data/03_NDVI_LAI_relationship/"
dir.create(output_path, showWarnings = FALSE, recursive = TRUE)
# Basic settings
target_grid <- rast(nrows=360, ncols=720, 
                    xmin=-180, xmax=180, ymin=-90, ymax=90, 
                    resolution=0.5, crs="OGC:CRS84")
target_res <- res(target_grid)[1]


# 1. Input data ====
## NDVI
ndvi_files <- list.files(input_ndvi, pattern = "^NDVI_GIMMS\\d{4}-\\d{2}\\.tif$", full.names = TRUE)
ndvi_stack <- rast(ndvi_files)  # monthly NDVI 1982~2020, 0.08 degree resolution
## LAI
lai_files <- list.files(input_lai, pattern = "^LAI_\\d{4}-\\d{2}_0.08deg\\.tif$", full.names = TRUE)
lai_stack <- rast(lai_files)  # monthly LAI 1982~2020, 0.08 degree resolution


# 2. Resample to target grid ====
ndvi_resampled <- resample(ndvi_stack, target_grid, method = "average")
lai_resampled <- resample(lai_stack, target_grid, method = "average")

# 3. Define and run unified pixel-by-pixel modeling ====
n_layers <- nlyr(ndvi_resampled)
combined_stack <- c(lai_resampled, ndvi_resampled)

# Define the highly optimized regression function for `terra::app()`
# It returns 13 values per pixel: [M1_a, M1_b, M1_R2, M1_RMSE, M2_a, M2_b, M2_R2, M2_RMSE, M3_a, M3_b, M3_c, M3_R2, M3_RMSE]
trans_models_fun <- function(v) {
  # If any NA exists in the time series (e.g., oceans or barren land), return NAs
  if(any(is.na(v))) return(rep(NA, 13))
  
  N <- length(v) / 2
  lai <- v[1:N]
  ndvi <- v[(N+1):(2*N)]
  
  # Basic Stats
  sst <- sum((ndvi - mean(ndvi))^2)
  if(sst == 0) return(rep(NA, 13)) # Prevent division by zero if NDVI is constant
  
  ## Model 1: Linear (NDVI = a * LAI + b)
  X_m1 <- cbind(1, lai)
  m1 <- lm.fit(X_m1, ndvi)
  coef_b_m1 <- m1$coefficients[1]
  coef_a_m1 <- m1$coefficients[2]
  y_hat_m1 <- X_m1 %*% m1$coefficients
  sse_m1 <- sum((ndvi - y_hat_m1)^2)
  r2_m1 <- 1 - (sse_m1/sst)
  rmse_m1 <- sqrt(sse_m1/N)
  
  ## Model 2: Logarithmic (NDVI = a * ln(LAI + 1) + b)
  X_m2 <- cbind(1, log(lai + 1))
  m2 <- lm.fit(X_m2, ndvi)
  coef_b_m2 <- m2$coefficients[1]
  coef_a_m2 <- m2$coefficients[2]
  y_hat_m2 <- X_m2 %*% m2$coefficients
  sse_m2 <- sum((ndvi - y_hat_m2)^2)
  r2_m2 <- 1 - (sse_m2/sst)
  rmse_m2 <- sqrt(sse_m2/N)
  
  ## Model 3: Michaelis-Menten / Saturation Hyperbola (NDVI = c + (a * LAI) / (b + LAI))
  # c: baseline NDVI, a: max amplitude above baseline, b: half-saturation constant
  coef_a_m3 <- NA; coef_b_m3 <- NA; coef_c_m3 <- NA; r2_m3 <- NA; rmse_m3 <- NA
  tryCatch({
    # Use "port" algorithm for bounded nls to prevent wild diverging parameters
    # The asymptote (max possible NDVI) will be a + c
    m3 <- nls(ndvi ~ c + (a * lai) / (b + lai), 
              start = list(a = pmax(max(ndvi) - min(ndvi), 0.1), 
                           b = pmax(mean(lai), 0.5), 
                           c = pmax(min(ndvi), -0.2)), 
              lower = c(a = 0.01, b = 0.01, c = -0.3),
              upper = c(a = 1.5, b = 15, c = 0.8),
              algorithm = "port",
              control = nls.control(maxiter = 50)) 
    
    coef_a_m3 <- coef(m3)["a"]
    coef_b_m3 <- coef(m3)["b"]
    coef_c_m3 <- coef(m3)["c"]
    y_hat_m3 <- predict(m3)
    sse_m3 <- sum((ndvi - y_hat_m3)^2)
    r2_m3 <- 1 - (sse_m3/sst)
    rmse_m3 <- sqrt(sse_m3/N)
    
    # Safeguard against extreme diverging values dragging down the global mean
    if(is.infinite(r2_m3) || is.na(r2_m3) || r2_m3 < -2) r2_m3 <- NA
    if(is.infinite(rmse_m3) || is.na(rmse_m3) || rmse_m3 > 2) rmse_m3 <- NA
  }, error = function(e) {
    # If standard nls fails, keep them as NA
  })
  
  return(c(coef_a_m1, coef_b_m1, r2_m1, rmse_m1, 
           coef_a_m2, coef_b_m2, r2_m2, rmse_m2,
           coef_a_m3, coef_b_m3, coef_c_m3, r2_m3, rmse_m3))
}

# Run the parallel computation
# NOTE: cores = 8 is used here; adjust based on your machine's CPU cores and RAM.
# This step may take hours depending on your hardware.
cat("Starting pixel-by-pixel modeling (Linear, Log & Asymptotic). This will take time...\n")
results_stack <- app(combined_stack, fun = trans_models_fun, cores = 8)

# Name the output layers
names(results_stack) <- c("Linear_a", "Linear_b", "Linear_R2", "Linear_RMSE",
                          "Log_a", "Log_b", "Log_R2", "Log_RMSE",
                          "MM_a", "MM_b", "MM_c", "MM_R2", "MM_RMSE")


# 4. Model validation & Comparison ====
# We calculate the global mean R2 and RMSE to compare which model performs better overall.
cat("Comparing Models Globally:\n")
# Calculate global mean of R2 and RMSE (ignoring NAs)
global_stats <- global(results_stack[[c("Linear_R2", "Linear_RMSE", "Log_R2", "Log_RMSE", "MM_R2", "MM_RMSE")]], 
                       fun = "mean", na.rm = TRUE)

print("Global Mean Stats for Model 1 (Linear) vs Model 2 (Logarithmic) vs Model 3 (Michaelis-Menten):")
print(global_stats)  


# 5. Output gridded relationships ====
# We output Log base and MM models to check:
log_stack <- results_stack[[c("Log_a", "Log_b")]]
mm_stack <- results_stack[[c("MM_a", "MM_b", "MM_c")]]
log_eva_stack <- results_stack[[c("Log_R2", "Log_RMSE")]]
mm_eva_stack <- results_stack[[c("MM_R2", "MM_RMSE")]]

writeRaster(log_stack, paste0(output_path, "NDVI_LAI_log_trans_0.5deg.tif"), overwrite = TRUE)
writeRaster(mm_stack, paste0(output_path, "NDVI_LAI_MM_trans_0.5deg.tif"), overwrite = TRUE)
writeRaster(log_eva_stack, paste0(output_path, "Model_log_eva_0.5deg.tif"), overwrite = TRUE)
writeRaster(mm_eva_stack, paste0(output_path, "Model_mm_eva_0.5deg.tif"), overwrite = TRUE)
write.csv(global_stats, file.path(output_path, "Global_Model_Comparison_Stats.csv"), row.names = FALSE)
