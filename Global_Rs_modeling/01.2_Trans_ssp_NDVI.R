library(terra)
library(dplyr)
in_ssp_lai <- "./10_Global_Rs_Modeling/01_Data_for_Modeling/SSP/0_processed_simple/lai/"
in_relationship <- "./10-1_Global_Rs_Modeling_WC/01_Data_for_Modeling/Vegetation_Data/03_NDVI_LAI_relationship/NDVI_LAI_MM_trans_0.5deg.tif"
in_evaluation <- "./10-1_Global_Rs_Modeling_WC/01_Data_for_Modeling/Vegetation_Data/03_NDVI_LAI_relationship/Model_mm_eva_0.5deg.tif"
out_ssp_ndvi <- "./10-1_Global_Rs_Modeling_WC/01_Data_for_Modeling/SSP/0_processed_simple/ndvi/"
dir.create(out_ssp_ndvi, showWarnings = FALSE, recursive = TRUE)
SSPs <- c("ssp126", "ssp245", "ssp585")
ESMs <- c("ACCESS-ESM1-5", "CESM2", "MIROC-ES2L", "MPI-ESM1-2-LR", "UKESM1-0-LL")
years <- 2015:2100


# 1. Input data ====
## 1.1. SSP LAI ----
list_ssp_lai <- list()
for(ssp in SSPs) {
  cat("Loading LAI for ", ssp, "...\n")
  ssp_dir <- file.path(in_ssp_lai, ssp)
  ssp_esm_list <- list()
  for(esm in ESMs) {
    lai_file <- list.files(ssp_dir, pattern = paste0(esm, "_lai_annual_2015-2100\\.nc$"), full.names = TRUE)
    r <- rast(lai_file)  # annual LAI 2015~2100, 0.5 degree resolution
    names(r) <- years
    varnames(r) <- esm
    ssp_esm_list[[esm]] <- r
  }
  list_ssp_lai[[ssp]] <- ssp_esm_list
}

## 1.2. NDVI-LAI relationship ----
### Logarithmic model parameters (a, b), equation: NDVI = a * ln(LAI + 1) + b
relationship_rast <- rast(in_relationship)
eva_rast <- rast(in_evaluation)


# 2. Calculate SSP NDVI using the relationships ====
list_ssp_ndvi <- list()
for(ssp in SSPs) {
  cat("Calculating NDVI for ", ssp, "...\n")
  ssp_esm_list <- list_ssp_lai[[ssp]]
  ssp_ndvi_list <- list()
  
  for(esm in ESMs) {
    lai_rast <- ssp_esm_list[[esm]]
    
    # Apply the Michaelis-Menten model to calculate NDVI
    a <- relationship_rast[["MM_a"]]
    b <- relationship_rast[["MM_b"]]
    c <- relationship_rast[["MM_c"]]
    
    ndvi_rast <- c + ((a*lai_rast) / (b+lai_rast))
    names(ndvi_rast) <- years
    varnames(ndvi_rast) <- esm
    
    ssp_ndvi_list[[esm]] <- ndvi_rast
    cat("  - ", esm, " done.\n")
  }
  
  list_ssp_ndvi[[ssp]] <- ssp_ndvi_list
}


# 3. Output SSP NDVI rasters ====
for(ssp in SSPs) {
  ssp_ndvi_list <- list_ssp_ndvi[[ssp]]
  ssp_path <- file.path(out_ssp_ndvi, ssp)
  dir.create(ssp_path, showWarnings = FALSE, recursive = TRUE)
  for(esm in ESMs) {
    ndvi_rast <- ssp_ndvi_list[[esm]]
    out_file <- file.path(ssp_path, paste0(esm, "_ndvi_annual_2015-2100.nc"))
    writeCDF(ndvi_rast, out_file, overwrite = TRUE)
    cat("Saved NDVI for ", ssp, " - ", esm, "\n")
  }
}
