library(terra)
library(dplyr)
output.dir <- "./10-1_Global_Rs_Modeling_WC/03_Global_Mapping/260704_ssp/ssp585/"
dir.create(output.dir, recursive = TRUE)

# 1. Input grid files ====
## 1.1. SSP files ----
## Temperature ssp files
temp_esm1 <- rast("./10-1_Global_Rs_Modeling_WC/01_Data_for_Modeling/SSP/temperature/ssp585/ACCESS-ESM1-5_tas_annual_2015-2100.nc")
temp_esm2 <- rast("./10-1_Global_Rs_Modeling_WC/01_Data_for_Modeling/SSP/temperature/ssp585/CESM2_tas_annual_2015-2100.nc")
temp_esm3 <- rast("./10-1_Global_Rs_Modeling_WC/01_Data_for_Modeling/SSP/temperature/ssp585/MIROC-ES2L_tas_annual_2015-2100.nc")
temp_esm4 <- rast("./10-1_Global_Rs_Modeling_WC/01_Data_for_Modeling/SSP/temperature/ssp585/MPI-ESM1-2-LR_tas_annual_2015-2100.nc")
temp_esm5 <- rast("./10-1_Global_Rs_Modeling_WC/01_Data_for_Modeling/SSP/temperature/ssp585/UKESM1-0-LL_tas_annual_2015-2100.nc")
## Precipitation ssp files
precip_esm1 <- rast("./10-1_Global_Rs_Modeling_WC/01_Data_for_Modeling/SSP/precipitation/ssp585/ACCESS-ESM1-5_pr_annual_2015-2100.nc")
precip_esm2 <- rast("./10-1_Global_Rs_Modeling_WC/01_Data_for_Modeling/SSP/precipitation/ssp585/CESM2_pr_annual_2015-2100.nc")
precip_esm3 <- rast("./10-1_Global_Rs_Modeling_WC/01_Data_for_Modeling/SSP/precipitation/ssp585/MIROC-ES2L_pr_annual_2015-2100.nc")
precip_esm4 <- rast("./10-1_Global_Rs_Modeling_WC/01_Data_for_Modeling/SSP/precipitation/ssp585/MPI-ESM1-2-LR_pr_annual_2015-2100.nc")
precip_esm5 <- rast("./10-1_Global_Rs_Modeling_WC/01_Data_for_Modeling/SSP/precipitation/ssp585/UKESM1-0-LL_pr_annual_2015-2100.nc")
## NDVI ssp files
ndvi_esm1 <- rast("./10-1_Global_Rs_Modeling_WC/01_Data_for_Modeling/SSP/ndvi/ssp585/ACCESS-ESM1-5_ndvi_annual_2015-2100.nc")
ndvi_esm2 <- rast("./10-1_Global_Rs_Modeling_WC/01_Data_for_Modeling/SSP/ndvi/ssp585/CESM2_ndvi_annual_2015-2100.nc")
ndvi_esm3 <- rast("./10-1_Global_Rs_Modeling_WC/01_Data_for_Modeling/SSP/ndvi/ssp585/MIROC-ES2L_ndvi_annual_2015-2100.nc")
ndvi_esm4 <- rast("./10-1_Global_Rs_Modeling_WC/01_Data_for_Modeling/SSP/ndvi/ssp585/MPI-ESM1-2-LR_ndvi_annual_2015-2100.nc")
ndvi_esm5 <- rast("./10-1_Global_Rs_Modeling_WC/01_Data_for_Modeling/SSP/ndvi/ssp585/UKESM1-0-LL_ndvi_annual_2015-2100.nc")

## 1.2. Other static grids ----
### soil data
sbd_rast <- rast("./10-1_Global_Rs_Modeling_WC/01_Data_for_Modeling/Soil_Data/0_soilgrid_0.05deg_260623_avg_vrt/bdod_0-5cm_0.05deg.tif")
cec_rast <- rast("./10-1_Global_Rs_Modeling_WC/01_Data_for_Modeling/Soil_Data/0_soilgrid_0.05deg_260623_avg_vrt/cec_0-5cm_0.05deg.tif")
cfvo_rast <- rast("./10-1_Global_Rs_Modeling_WC/01_Data_for_Modeling/Soil_Data/0_soilgrid_0.05deg_260623_avg_vrt/cfvo_0-5cm_0.05deg.tif")
clay_rast <- rast("./10-1_Global_Rs_Modeling_WC/01_Data_for_Modeling/Soil_Data/0_soilgrid_0.05deg_260623_avg_vrt/clay_0-5cm_0.05deg.tif")
ocs_rast <- rast("./10-1_Global_Rs_Modeling_WC/01_Data_for_Modeling/Soil_Data/0_soilgrid_0.05deg_260623_avg_vrt/ocs_0-30cm_0.05deg.tif")
nitrogen_rast <- rast("./10-1_Global_Rs_Modeling_WC/01_Data_for_Modeling/Soil_Data/0_soilgrid_0.05deg_260623_avg_vrt/nitrogen_0-5cm_0.05deg.tif")
phh2o_rast <- rast("./10-1_Global_Rs_Modeling_WC/01_Data_for_Modeling/Soil_Data/0_soilgrid_0.05deg_260623_avg_vrt/phh2o_0-5cm_0.05deg.tif")

### land cover data
LC_rast <- rast("./10-1_Global_Rs_Modeling_WC/01_Data_for_Modeling/Biome_Data/LC/HYBMAP_IGBP_2020_LC_reclassed_0.05deg.tif")

# 2. SSP yearly grid preparation ====
years_ssp <- 2015:2100
esm_stacks <- list(
    "ACCESS-ESM1-5" = list(temp = temp_esm1, precip = precip_esm1, ndvi = ndvi_esm1),
    "CESM2" = list(temp = temp_esm2, precip = precip_esm2, ndvi = ndvi_esm2),
    "MIROC-ES2L" = list(temp = temp_esm3, precip = precip_esm3, ndvi = ndvi_esm3),
    "MPI-ESM1-2-LR" = list(temp = temp_esm4, precip = precip_esm4, ndvi = ndvi_esm4),
    "UKESM1-0-LL" = list(temp = temp_esm5, precip = precip_esm5, ndvi = ndvi_esm5))

for (esm_name in names(esm_stacks)) {
    cat(paste0("processing: ", esm_name, "\n"))
    esm_dir <- file.path(output.dir, esm_name)
    dir.create(esm_dir, showWarnings = FALSE, recursive = TRUE)
    temp_stack <- esm_stacks[[esm_name]]$temp
    precip_stack <- project(esm_stacks[[esm_name]]$precip, temp_stack[[1]], method = "average")
    
    # Check if NDVI data exists
    has_ndvi <- !is.null(esm_stacks[[esm_name]]$ndvi)
    if (has_ndvi) {
        ndvi_stack <- project(esm_stacks[[esm_name]]$ndvi, temp_stack[[1]], method = "average")
    } else {
        cat(paste0("  skipping NDVI processing for ", esm_name, " (No NDVI data)\n"))
    }

    if (nlyr(temp_stack) < length(years_ssp) || nlyr(precip_stack) < length(years_ssp)) {
        stop(paste0("layer count mismatch for ", esm_name))
    }
    if (has_ndvi && nlyr(ndvi_stack) < length(years_ssp)) {
        stop(paste0("layer count mismatch for ", esm_name, " (NDVI)"))
    }

    ref_grid <- temp_stack[[1]]
    static_proj <- list(
        SOC = project(ocs_rast, ref_grid, method = "average"),
        SBD = project(sbd_rast, ref_grid, method = "average"),
        CEC = project(cec_rast, ref_grid, method = "average"),
        CF = project(cfvo_rast, ref_grid, method = "average"),
        Clay = project(clay_rast, ref_grid, method = "average"),
        nitrogen = project(nitrogen_rast, ref_grid, method = "average"),
        phh2o = project(phh2o_rast, ref_grid, method = "average"),
        LC_type = project(LC_rast, ref_grid, method = "mode")
    )
    for (yr in years_ssp) {
        layer_idx <- yr - years_ssp[1] + 1
        mat_yr <- temp_stack[[layer_idx]]
        map_yr <- precip_stack[[layer_idx]]
        
        if (has_ndvi) {
            ndvi_yr <- ndvi_stack[[layer_idx]]
            stack_yr <- c(mat_yr, map_yr, ndvi_yr, static_proj$SOC, static_proj$SBD, static_proj$CEC, static_proj$CF, static_proj$Clay, static_proj$nitrogen, static_proj$phh2o, static_proj$LC_type)
            names(stack_yr) <- c("MAT", "MAP", "NDVI", "SOC", "SBD", "CEC", "CF", "Clay", "nitrogen", "phh2o", "LC_type")
            check_vars <- c("MAT", "MAP", "NDVI", "SOC", "SBD", "CEC", "CF", "Clay", "nitrogen", "phh2o")
        } else {
            stack_yr <- c(mat_yr, map_yr, static_proj$SOC, static_proj$SBD, static_proj$CEC, static_proj$CF, static_proj$Clay, static_proj$nitrogen, static_proj$phh2o, static_proj$LC_type)
            names(stack_yr) <- c("MAT", "MAP", "SOC", "SBD", "CEC", "CF", "Clay", "nitrogen", "phh2o", "LC_type")
            check_vars <- c("MAT", "MAP", "SOC", "SBD", "CEC", "CF", "Clay", "nitrogen", "phh2o")
        }

        df_yr <- as.data.frame(stack_yr, xy = TRUE, na.rm = FALSE)
        valid_lc <- !is.na(df_yr$LC_type)
        complete_vars <- complete.cases(df_yr[, check_vars])
        df_yr <- df_yr[valid_lc & complete_vars, ]
        if (nrow(df_yr) == 0) {
            next
        }
        df_yr$LC_type <- factor(df_yr$LC_type, levels = sort(unique(df_yr$LC_type)))
        df_yr$Year <- yr
        saveRDS(df_yr, file = file.path(esm_dir, paste0("Global_Grid_", yr, ".rds")))
    }
}
