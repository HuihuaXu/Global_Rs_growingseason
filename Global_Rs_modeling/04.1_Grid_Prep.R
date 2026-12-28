library(terra)
library(dplyr)
library(stringr)
library(parallel)

# 1. Data paths and settings ====
tmp_dir <- "01_Data_for_Modeling/Climate_Data/01_Temperature_avg/"
prec_dir <- "01_Data_for_Modeling/Climate_Data/02_Precipitation_avg/"

ndvi_dir <- "01_Data_for_Modeling/Vegetation_Data/02_NDVI_GIMMS/yearly_0.05deg/"
lai_dir <- "01_Data_for_Modeling/Vegetation_Data/0_GLASS_0.05deg_260513/LAI/yearly/"
fapar_dir <- "01_Data_for_Modeling/Vegetation_Data/0_GLASS_0.05deg_260513/FAPAR/yearly/"
gpp_dir <- "01_Data_for_Modeling/Vegetation_Data/0_GLASS_0.05deg_260513/GPP/yearly/"
fvc_dir <- "01_Data_for_Modeling/Vegetation_Data/0_GLASS_0.05deg_260513/FVC/yearly/"

bdod_path <- "01_Data_for_Modeling/Soil_Data/0_soilgrid_0.05deg_260623_avg_vrt/bdod_0-5cm_0.05deg.tif"
cec_path <- "01_Data_for_Modeling/Soil_Data/0_soilgrid_0.05deg_260623_avg_vrt/cec_0-5cm_0.05deg.tif"
cfvo_path <- "01_Data_for_Modeling/Soil_Data/0_soilgrid_0.05deg_260623_avg_vrt/cfvo_0-5cm_0.05deg.tif"
nitrogen_path <- "01_Data_for_Modeling/Soil_Data/0_soilgrid_0.05deg_260623_avg_vrt/nitrogen_0-5cm_0.05deg.tif"
ocs_path <- "01_Data_for_Modeling/Soil_Data/0_soilgrid_0.05deg_260623_avg_vrt/ocs_0-30cm_0.05deg.tif"
phh2o_path <- "01_Data_for_Modeling/Soil_Data/0_soilgrid_0.05deg_260623_avg_vrt/phh2o_0-5cm_0.05deg.tif"
sand_path <- "01_Data_for_Modeling/Soil_Data/0_soilgrid_0.05deg_260623_avg_vrt/sand_0-5cm_0.05deg.tif"
silt_path <- "01_Data_for_Modeling/Soil_Data/0_soilgrid_0.05deg_260623_avg_vrt/silt_0-5cm_0.05deg.tif"
clay_path <- "01_Data_for_Modeling/Soil_Data/0_soilgrid_0.05deg_260623_avg_vrt/clay_0-5cm_0.05deg.tif"

LC_path <- "01_Data_for_Modeling/Biome_Data/LC/HYBMAP_IGBP_2020_LC_reclassed_0.05deg.tif"
koppen_path <- "01_Data_for_Modeling/Biome_Data/Koppen/koppen_geiger_1991_2020_reclassed_0.05deg.tif"
dem_path <- "01_Data_for_Modeling/DEM/GMTED2010_mean_elevation_avg_0.05deg.tif"

output_dir <- "03_Global_Mapping/260701_full/"
dir.create(output_dir, showWarnings=FALSE, recursive=TRUE)

years_process <- 1980:1981
year_segment_count <- 2L
annual_workers <- if (.Platform$OS.type == "windows") 1L else min(year_segment_count, parallel::detectCores() - 1L)


# 2. Load climate data ====
cat("===== Load climate =====\n")
tmp_files <- list.files(tmp_dir, pattern="WC_tmean_\\d{4}-\\d{2}_0.05deg.tif", full.names=TRUE)
prec_files <- list.files(prec_dir, pattern="WC_prec_\\d{4}-\\d{2}_0.05deg.tif", full.names=TRUE)
mat_full <- rast(tmp_files)
map_full <- rast(prec_files)

date_wc <- seq(as.Date("1951-01-01"), by="month", length.out=nlyr(mat_full))
names(mat_full) <- format(date_wc,"%Y-%m")
names(map_full) <- format(date_wc,"%Y-%m")


# 3. Load vegetation data ====
cat("===== Load vegetation =====\n")
ndvi_files <- list.files(ndvi_dir, pattern="NDVI_\\d{4}_0.05deg.tif$", full.names=TRUE)
lai_files <- list.files(lai_dir, pattern="01_LAI_\\d{4}\\.tif$", full.names=TRUE)
fapar_files <- list.files(fapar_dir, pattern="02_FAPAR_\\d{4}\\.tif$", full.names=TRUE)
gpp_files <- list.files(gpp_dir, pattern="03_GPP_\\d{4}\\.tif$", full.names=TRUE)
fvc_files <- list.files(fvc_dir, pattern="04_FVC_\\d{4}\\.tif$", full.names=TRUE)
ndvi_years_all <- as.numeric(str_extract(basename(ndvi_files),"\\d{4}"))
lai_years_all <- as.numeric(str_extract(basename(lai_files),"\\d{4}"))
fvc_years_all <- as.numeric(str_extract(basename(fvc_files),"\\d{4}"))
gpp_years_all <- as.numeric(str_extract(basename(gpp_files),"\\d{4}"))
fapar_years_all <- as.numeric(str_extract(basename(fapar_files),"\\d{4}"))
ndvi_stack_all <- rast(ndvi_files)
lai_stack_all <- rast(lai_files)
fvc_stack_all <- rast(fvc_files)
gpp_stack_all <- rast(gpp_files)
fapar_stack_all <- rast(fapar_files)
names(ndvi_stack_all) <- ndvi_years_all
names(lai_stack_all) <- lai_years_all
names(fvc_stack_all) <- fvc_years_all
names(gpp_stack_all) <- gpp_years_all
names(fapar_stack_all) <- fapar_years_all


# 4. Load static layers ====
cat("===== Load static layers =====\n")
ocs_rast <- project(rast(ocs_path), mat_full); names(ocs_rast)<-"ocs"
bdod_rast <- project(rast(bdod_path), mat_full); names(bdod_rast)<-"bdod"
cec_rast <- project(rast(cec_path), mat_full); names(cec_rast)<-"cec"
cfvo_rast <- project(rast(cfvo_path), mat_full); names(cfvo_rast)<-"cfvo"
clay_rast <- project(rast(clay_path), mat_full); names(clay_rast)<-"clay"
nitrogen_rast <- project(rast(nitrogen_path), mat_full); names(nitrogen_rast)<-"nitrogen"
phh2o_rast <- project(rast(phh2o_path), mat_full); names(phh2o_rast)<-"phh2o"
sand_rast <- project(rast(sand_path), mat_full); names(sand_rast)<-"sand"
silt_rast <- project(rast(silt_path), mat_full); names(silt_rast)<-"silt"

LC_rast <- project(rast(LC_path), mat_full, method="near"); names(LC_rast)<-"LC_type"
koppen_rast <- project(rast(koppen_path), mat_full, method="near"); names(koppen_rast)<-"koppen_climate"
dem_rast <- project(rast(dem_path), mat_full); names(dem_rast)<-"elevation"


# 5. Generate annual grids ====
empty_like <- function(template, layer_name){
  out <- template
  out[] <- NA_real_
  names(out) <- layer_name
  out
}

get_year_layer <- function(stack_all, years_all, yr, template, layer_name){
  idx <- which(years_all == yr)
  if(length(idx) == 0){
    cat("Missing", layer_name, "for year:", yr, "- fill with NA.\n")
    return(empty_like(template, layer_name))
  }
  out <- project(stack_all[[idx[1]]], template)
  names(out) <- layer_name
  out
}

process_year <- function(yr){
  out_rds <- file.path(output_dir, paste0("Global_Grid_", yr, ".rds"))
  if(file.exists(out_rds) && file.info(out_rds)$size > 0){
    cat("Skip existing:", yr, "\n")
    return(out_rds)
  }
  cat("----- Processing year:", yr, "-----\n")
  ## Climate
  idx_clim <- ((yr-1951)*12+1):((yr-1951+1)*12)
  mat_yr <- mean(mat_full[[idx_clim]], na.rm=TRUE)
  map_yr <- mean(map_full[[idx_clim]], na.rm=TRUE)*12

  ## Vegetation
  ndvi_lookup_year <- ifelse(yr %in% 1980:1981, 1982, yr)
  ndvi_yr <- get_year_layer(ndvi_stack_all, ndvi_years_all, ndvi_lookup_year, mat_yr, "NDVI")
  lai_yr <- get_year_layer(lai_stack_all, lai_years_all, yr, mat_yr, "LAI")
  fvc_yr <- get_year_layer(fvc_stack_all, fvc_years_all, yr, mat_yr, "FVC")
  gpp_yr <- get_year_layer(gpp_stack_all, gpp_years_all, yr, mat_yr, "GPP")
  fapar_yr <- get_year_layer(fapar_stack_all, fapar_years_all, yr, mat_yr, "FAPAR")

  ## Stack all layers
  stack_yr <- c(mat_yr,map_yr,
                ndvi_yr, lai_yr,fvc_yr,gpp_yr,fapar_yr,
                ocs_rast,bdod_rast,cec_rast,cfvo_rast,clay_rast,
                nitrogen_rast,phh2o_rast,sand_rast,silt_rast,
                LC_rast,koppen_rast,dem_rast)
  names(stack_yr) <- c("MAT","MAP",
                       "NDVI", "LAI","FVC","GPP","FAPAR",
                       "ocs","bdod","cec","cfvo","clay", "nitrogen","phh2o","sand","silt",
                       "LC_type","koppen_climate","elevation")

  ## Convert to data frame
  df_yr <- as.data.frame(stack_yr, xy=TRUE, na.rm=FALSE)

  ## Add Geo info
  df_yr <- df_yr %>%
    rename(Longitude=x, Latitude=y) %>%
    mutate(Latitude_mod = abs(Latitude), Longitude_mod = abs(Longitude))

  ## Factorize categorical variables
  df_yr$LC_type <- factor(df_yr$LC_type)
  df_yr$koppen_climate <- factor(df_yr$koppen_climate)
  df_yr$Year <- yr
  cat("Rows:", nrow(df_yr), "\n")

  ## Save output
  saveRDS(df_yr, file=out_rds)
  cat("Saved:", yr, "\n")
  out_rds
}

year_segments <- split(years_process, cut(seq_along(years_process), breaks=min(year_segment_count, length(years_process)), labels=FALSE))
cat("Running", length(years_process), "years in", length(year_segments), "segments with", annual_workers, "worker(s).\n")
invisible(parallel::mclapply(year_segments, function(yrs) lapply(yrs, process_year), mc.cores=annual_workers))
