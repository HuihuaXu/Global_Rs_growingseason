# 1. Function for line type ====
get_line_type <- function(model_summary, variable_name) {
  coef_table <- model_summary$coefficients
  
  if (variable_name %in% rownames(coef_table)) {
    p_value <- coef_table[variable_name, "Pr(>|t|)"]
    
    return(ifelse(p_value < 0.05, 1, 2))
  } else {
    warning(paste("Variable", variable_name, "not found in model summary."))
    return(2)
  }
}


# 2. Function for stat label ====
get_stat_label <- function(model_summary, var_name) {
  coefs <- model_summary$coefficients
  
  if (var_name %in% rownames(coefs)) {
    slope <- round(coefs[var_name, "Estimate"], 3)
    p_val <- round(coefs[var_name, "Pr(>|t|)"], 3)
    r2_val <- round(model_summary$r.squared, 3)
    format_value <- function(value, digits) {
      formatted <- formatC(value, format = "f", digits = digits)
      sub("^-", "\u2212", formatted)
    }
    slope_str <- format_value(slope, digits = 3)
    r2_str <- format_value(r2_val, digits = 3)
    
    if (p_val >= 0.001) {
      p_num <- format_value(p_val, digits = 3)
    }
    
    if (p_val < 0.001) {
      p_text <- "italic(' P') < 0.001"
    } else {
      p_text <- paste0("italic(' P') == '", p_num, "'")
    }
    
    return(sprintf("'slope' == '%s' * ',' ~ %s", slope_str, p_text))
  } else {
    return("")
  }
}


# 3. Function to process and aggregate data ====
process_annual_data <- function(pred_dir, file_pattern, value_col, sd_col, grid_area_df) {
  files <- list.files(pred_dir, pattern = file_pattern, full.names = TRUE)
  
  if (length(files) == 0) {
    warning("No files found matching pattern: ", file_pattern, " in ", pred_dir)
    return(NULL)
  }

  all_years_summary <- list()
  
  for (f in files) {
    # Extract year from filename (e.g., Rs_pred_1982.csv)
    yr <- as.numeric(gsub("\\D", "", basename(f)))
    
    cat("Processing year:", yr, "\n")
    
    dt <- readRDS(f) %>%
      dplyr::rename(Longitude = 1, Latitude = 2) %>% # Ensure first two cols are coords
      dplyr::mutate(
        Longitude = round(Longitude, 3),
        Latitude = round(Latitude, 3))
    
    dt_joined <- dt %>%
      dplyr::inner_join(grid_area_df, by = c("Longitude", "Latitude"))
    
    # Global Mean = Sum(Value * Area) / Sum(Area)
    # Global SD = Sqrt(Sum(SD^2 * Area^2)) / Sum(Area) (Simplified error propagation)
    summary_yr <- dt_joined %>%
      dplyr::summarise(
        Year = yr,
        Pixel_Count = n(),
        Land_area_km2 = sum(Grid_area_km2, na.rm = TRUE),
        # Weighted mean for global average flux (g C m-2 yr-1)
        Global_Mean_Flux = sum(.data[[value_col]] * Grid_area_m2, na.rm = TRUE) / sum(Grid_area_m2, na.rm = TRUE),
        # Total Global Carbon (Pg C yr-1) = Sum(Flux * Area) * 1e-15
        Global_Total_PgC = sum(.data[[value_col]] * Grid_area_m2, na.rm = TRUE) * 1e-15,
        # Uncertainty propagation (Area-weighted Mean Uncertainty)
        Global_SD_Flux =  sum(.data[[sd_col]] * Grid_area_m2, na.rm = TRUE) / sum(Grid_area_m2, na.rm = TRUE),
        # For Total PgC uncertainty, assuming full correlation (conservative estimate)
        Global_SD_PgC = sum(.data[[sd_col]] * Grid_area_m2, na.rm = TRUE) * 1e-15)
    all_years_summary[[as.character(yr)]] <- summary_yr
  }
  
  return(dplyr::bind_rows(all_years_summary))
}


# 4. Function to get difference df for a specific period
get_grid_diff <- function(pred_dir, file_pattern, start_year, end_year, los_df = NULL, grid_area_df, type = "Annual") {
  # Helper to load and process one year
  load_year <- function(yr) {
    f <- list.files(pred_dir, pattern = gsub("YYYY", yr, file_pattern), full.names = TRUE)
    if(length(f) != 1) stop("File not found for year: ", yr)
    
    dt <- readRDS(f) %>%
      dplyr::rename(Longitude = 1, Latitude = 2) %>%
      dplyr::mutate(Longitude = round(Longitude, 3), Latitude = round(Latitude, 3)) %>%
      dplyr::inner_join(grid_area_df, by = c("Longitude", "Latitude"))
      
    if (!is.null(los_df)) {
      dt <- dt %>% dplyr::inner_join(los_df, by = c("Longitude", "Latitude"))
      # Convert gs rate to acumulated seasonal flux: umol/m2/s -> gC/m2/yr
      # Factor = LOS * 86400 * 12 * 1e-6
      dt$Value <- dt$Rs_pred_mean * dt$LOS * 86400 * 12 * 1e-6
    } else {
      dt$Value <- dt$Rs_pred_mean 
    }
    return(dt %>% dplyr::select(Longitude, Latitude, Value))
  }

  dt_start <- load_year(start_year) %>% dplyr::rename(Value_Start = Value)
  dt_end   <- load_year(end_year)   %>% dplyr::rename(Value_End = Value)
  
  dt_diff <- dt_start %>%
    dplyr::inner_join(dt_end, by = c("Longitude", "Latitude")) %>%
    dplyr::mutate(
      Diff = Value_End - Value_Start,
      Type = type
    )
  return(dt_diff)
}

