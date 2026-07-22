# ========================================
# WASTEWATER SURGE DETECTION PIPELINE
# ========================================
# This script expects the following to exist in the environment before sourcing:
#   - ww_input: dataframe with columns: region, floor_date, reg.intensity, sd
#   - All parameter variables (analysis_start_date, smoothing_window, etc.)
# It produces:
#   - ww_processed: full processed data with surge categories
#   - ww_cropped: trimmed to last non-Uncategorized week per region

# ========================================
# STEP 1: FILTER TO ANALYSIS PERIOD
# ========================================

ww_filtered <- ww_input %>%
  dplyr::filter(floor_date >= analysis_start_date & floor_date <= analysis_end_date)

# ========================================
# STEP 2: SMOOTH THE TIME SERIES
# ========================================

# Apply a right-aligned rolling mean to reduce noise in weekly wastewater intensity.
# Preserve the original values before smoothing for reference.
# Where the rolling mean can't be calculated (start of series), keep the original.
ww_smoothed <- ww_filtered %>%
  dplyr::group_by(region) %>%
  dplyr::arrange(floor_date) %>%
  dplyr::mutate(
    reg.intensity.original = reg.intensity,
    intensity_smoothed = zoo::rollmean(reg.intensity, k = smoothing_window,
                                       fill = NA, align = "right"),
    reg.intensity = dplyr::coalesce(intensity_smoothed, reg.intensity)
  ) %>%
  dplyr::ungroup()

# ========================================
# STEP 3: CALCULATE ROLLING SLOPE
# ========================================

# Fit a linear regression in a sliding window to estimate the local trend.
# The slope is scaled to represent change per rolling_window period.
# A positive slope means intensity is increasing; negative means decreasing.
ww_slope <- ww_smoothed %>%
  dplyr::group_by(region) %>%
  dplyr::arrange(floor_date) %>%
  dplyr::mutate(
    day_index = as.numeric(floor_date - min(floor_date)),
    rolling_slope = zoo::rollapply(
      1:dplyr::n(),
      width = rolling_window / 7,
      FUN = function(idx) {
        if(length(idx) < 3) return(NA)
        window_data <- data.frame(y = reg.intensity[idx], x = day_index[idx])
        if(sum(!is.na(window_data$y)) < 3) return(NA)
        coef(lm(y ~ x, data = window_data))[2] * 100 * (rolling_window / 7)
      },
      align = "right",
      fill = NA
    )
  ) %>%
  dplyr::ungroup()

# ========================================
# STEP 4: CALCULATE ECDF QUANTILES
# ========================================

# For each region, calculate two sets of ECDF quantiles:
#   1. "Global" ECDF: where does this week's value rank among ALL weeks in the region?
#   2. "Rolling" ECDF: where does this week rank within a recent window of ecdf_window weeks?
# The rolling version adapts to local context (e.g., seasonal baselines).
# Where the rolling ECDF can't be computed (not enough data), fall back to global.

# rolling_ecdf_quantile <- function(x) {
#   if(sum(!is.na(x)) < 10) return(NA)
#   ecdf(x[!is.na(x)])(x[length(x)])
# }
# 
# ww_ecdf <- ww_slope %>%
#   dplyr::group_by(region) %>%
#   dplyr::arrange(floor_date) %>%
#   dplyr::mutate(
#     # Global ECDFs — rank this week against the entire time series for this region
#     global_intensity_ecdf = ecdf(reg.intensity[!is.na(reg.intensity)])(reg.intensity),
#     global_slope_ecdf = ecdf(rolling_slope[!is.na(rolling_slope)])(rolling_slope),
#     
#     # Rolling ECDFs — rank this week against a recent window of ecdf_window weeks
#     intensity_quantile_rolling = zoo::rollapply(
#       reg.intensity, width = ecdf_window,
#       FUN = rolling_ecdf_quantile,
#       align = "right", fill = NA
#     ),
#     slope_quantile_rolling = zoo::rollapply(
#       rolling_slope, width = ecdf_window,
#       FUN = rolling_ecdf_quantile,
#       align = "right", fill = NA
#     ),
#     
#     # Use rolling ECDF where available, otherwise fall back to global
#     intensity_quantile = dplyr::coalesce(intensity_quantile_rolling, global_intensity_ecdf),
#     slope_quantile = dplyr::coalesce(slope_quantile_rolling, global_slope_ecdf)
#   ) %>%
#   dplyr::ungroup()



# ========================================
# STEP 4b: CALCULATE ECDF QUANTILES
# ========================================

# For each region, calculate two sets of ECDF quantiles:
#   1. "Global" ECDF: uses only the first year of data (causal fallback)
#   2. "Rolling" ECDF: trailing ecdf_window weeks
# The rolling version adapts to local context (e.g., seasonal baselines).
# Where the rolling ECDF can't be computed (not enough data), fall back to
# the first-year global ECDF.

rolling_ecdf_quantile <- function(x) {
  if(sum(!is.na(x)) < 10) return(NA)
  ecdf(x[!is.na(x)])(x[length(x)])
}

first_year_end <- analysis_start_date + 365

ww_ecdf <- ww_slope %>%
  dplyr::group_by(region) %>%
  dplyr::arrange(floor_date) %>%
  dplyr::mutate(
    # Global ECDFs — rank against FIRST YEAR ONLY (causal fallback)
    global_intensity_ecdf = {
      first_year_vals <- reg.intensity[floor_date <= first_year_end & !is.na(reg.intensity)]
      if(length(first_year_vals) > 0) ecdf(first_year_vals)(reg.intensity) else NA_real_
    },
    global_slope_ecdf = {
      first_year_vals <- rolling_slope[floor_date <= first_year_end & !is.na(rolling_slope)]
      if(length(first_year_vals) > 0) ecdf(first_year_vals)(rolling_slope) else NA_real_
    },
    
    # Rolling ECDFs — rank this week against a recent window of ecdf_window weeks
    intensity_quantile_rolling = zoo::rollapply(
      reg.intensity, width = ecdf_window,
      FUN = rolling_ecdf_quantile,
      align = "right", fill = NA
    ),
    slope_quantile_rolling = zoo::rollapply(
      rolling_slope, width = ecdf_window,
      FUN = rolling_ecdf_quantile,
      align = "right", fill = NA
    ),
    
    # Use rolling ECDF where available, otherwise fall back to first-year global
    intensity_quantile = dplyr::coalesce(intensity_quantile_rolling, global_intensity_ecdf),
    slope_quantile = dplyr::coalesce(slope_quantile_rolling, global_slope_ecdf)
  ) %>%
  dplyr::ungroup()



# ========================================
# STEP 5: CLASSIFY SURGE WEEKS
# ========================================

# A week is flagged as a surge if ALL of the following are true:
#   1. Intensity is at least at the 30th percentile (minimum intensity floor)
#   2. Intensity is increasing (positive slope)
#   3. Absolute intensity is >= 5 copies/mL (noise floor)
#   4. EITHER of these conditions is met:
#      Condition A: Intensity ECDF is above ecdf_surge_threshold
#      Condition B: Slope ECDF is above ecdf_surge_threshold
# The 30th percentile floor applies to both conditions, preventing
# low-intensity weeks from being flagged on slope alone.

ww_surges <- ww_ecdf %>%
  dplyr::mutate(
    is_surge = !is.na(intensity_quantile) & !is.na(rolling_slope) &
      intensity_quantile > 0.3 &
      rolling_slope > 0 &
      ((intensity_quantile > ecdf_surge_threshold) |
         (slope_quantile > ecdf_surge_threshold)) &
      reg.intensity >= 5
  )

# ========================================
# STEP 6: BRIDGE SMALL GAPS BETWEEN SURGES
# ========================================

# If two surge periods are separated by a short gap (≤ gap_bridge_days),
# fill in the gap so they become one continuous surge.
ww_bridged <- ww_surges %>%
  dplyr::group_by(region) %>%
  dplyr::arrange(floor_date) %>%
  dplyr::mutate(
    surge_group = cumsum(is_surge & !dplyr::lag(is_surge, default = FALSE))
  ) %>%
  dplyr::group_by(region, surge_group) %>%
  dplyr::mutate(
    surge_group_end = if(any(is_surge)) max(floor_date[is_surge]) else NA
  ) %>%
  dplyr::group_by(region) %>%
  dplyr::arrange(floor_date) %>%
  dplyr::mutate(
    last_surge_end = zoo::na.locf(dplyr::lag(surge_group_end), na.rm = FALSE),
    days_since_last_surge = as.numeric(floor_date - last_surge_end),
    is_surge = is_surge |
      (!is_surge & !is.na(days_since_last_surge) &
         days_since_last_surge <= gap_bridge_days &
         dplyr::lead(is_surge, default = FALSE))
  )%>%
  dplyr::select(-surge_group, -surge_group_end, -last_surge_end, -days_since_last_surge) %>%
  dplyr::ungroup()

# ========================================
# STEP 7: REMOVE SHORT SURGES
# ========================================

# After bridging, remove any surge that is still too short (≤ short_surge_days).
ww_cleaned <- ww_bridged %>%
  dplyr::group_by(region) %>%
  dplyr::arrange(floor_date) %>%
  dplyr::mutate(
    surge_id = cumsum(is_surge != dplyr::lag(is_surge, default = FALSE))
  ) %>%
  dplyr::group_by(region, surge_id) %>%
  dplyr::mutate(
    surge_duration_days = dplyr::n() * 7,
    is_surge = ifelse(is_surge & surge_duration_days <= short_surge_days, FALSE, is_surge)
  ) %>%
  dplyr::select(-surge_id, -surge_duration_days) %>%
  dplyr::ungroup()

# ========================================
# STEP 8: IDENTIFY PRE-SURGE AND POST-SURGE WINDOWS
# ========================================

# For each surge, mark the weeks before and after it:
#   - Pre-surge window 1: 4-8 weeks before the surge starts (early warning period)
#   - Pre-surge window 2: 0-4 weeks before the surge starts (immediate lead-up)
#   - Post-surge window: weeks after the surge ends
# These windows are mutually exclusive with each other and with surge periods.

ww_processed <- ww_cleaned %>%
  dplyr::distinct(region, floor_date, .keep_all = TRUE) %>%
  dplyr::group_by(region) %>%
  dplyr::arrange(floor_date) %>%
  dplyr::mutate(
    surge_start = is_surge & !dplyr::lag(is_surge, default = FALSE),
    surge_end = !is_surge & dplyr::lag(is_surge, default = FALSE),
    pre_surge_window1 = FALSE,
    pre_surge_window2 = FALSE,
    post_surge_window = FALSE
  ) %>%
  dplyr::ungroup()

for(r in unique(ww_processed$region)) {
  
  region_idx <- which(ww_processed$region == r)
  region_data <- ww_processed[region_idx, ]
  n <- nrow(region_data)
  
  # --- Mark pre-surge windows around each surge start ---
  for(ss in which(region_data$surge_start)) {
    
    # Window 2 (0-4 weeks before): closer to the surge
    w2_rows <- seq(max(1, ss - presurge_window2_end), ss - presurge_window2_start - 1)
    w2_rows <- w2_rows[w2_rows >= 1 & w2_rows <= n]
    
    for(row in w2_rows) {
      if(!region_data$is_surge[row]) {
        ww_processed$pre_surge_window2[region_idx[row]] <- TRUE
      }
    }
    
    # Window 1 (4-8 weeks before): earlier warning period
    w1_rows <- seq(max(1, ss - presurge_window1_end), ss - presurge_window1_start - 1)
    w1_rows <- w1_rows[w1_rows >= 1 & w1_rows <= n]
    
    for(row in w1_rows) {
      if(!region_data$is_surge[row] & !ww_processed$pre_surge_window2[region_idx[row]]) {
        ww_processed$pre_surge_window1[region_idx[row]] <- TRUE
      }
    }
  }
  
  # --- Mark post-surge windows after each surge end ---
  for(surge_end_row in which(region_data$surge_end)) {
    
    for(weeks_after in postsurge_window_start:(postsurge_window_end - 1)) {
      target_row <- surge_end_row + weeks_after
      if(target_row > n) break
      if(region_data$is_surge[target_row]) break
      
      global_row <- region_idx[target_row]
      if(!ww_processed$pre_surge_window1[global_row] & !ww_processed$pre_surge_window2[global_row]) {
        ww_processed$post_surge_window[global_row] <- TRUE
      }
    }
  }
}

# ========================================
# STEP 9: ENFORCE MUTUAL EXCLUSIVITY
# ========================================

ww_processed <- ww_processed %>%
  dplyr::mutate(
    pre_surge_window1 = ifelse(is_surge | pre_surge_window2, FALSE, pre_surge_window1),
    pre_surge_window2 = ifelse(is_surge, FALSE, pre_surge_window2),
    post_surge_window = ifelse(is_surge | pre_surge_window1 | pre_surge_window2, FALSE, post_surge_window)
  )

# ========================================
# STEP 10: CALCULATE CoV AND ASSIGN SURGE CATEGORIES
# ========================================

ww_processed <- ww_processed %>%
  dplyr::group_by(region) %>%
  dplyr::arrange(floor_date) %>%
  dplyr::mutate(
    cv = ifelse(reg.intensity > 0, sd / reg.intensity, NA),
    #cv = ifelse(reg.intensity.original > 0, sd / reg.intensity.original, NA),
   # cv_raw = ifelse(reg.intensity.original > 0, sd / reg.intensity.original, NA), #new line
    #cv = zoo::rollmean(cv_raw, k = cv_smoothing_window, fill = NA, align = "right"), #new line
    surge_category = factor(
      dplyr::case_when(
        is_surge ~ "Surge",
        pre_surge_window2 ~ "0-4 weeks pre-surge",
        pre_surge_window1 ~ "4-8 weeks pre-surge",
        post_surge_window ~ "Post-surge",
        TRUE ~ "Uncategorized"
      ),
      levels = c("4-8 weeks pre-surge", "0-4 weeks pre-surge",
                 "Surge", "Post-surge", "Uncategorized")
    )
  ) %>%
  dplyr::ungroup()



# ========================================
# STEP 11: CROP TRAILING UNCATEGORIZED WEEKS
# ========================================

ww_cropped <- ww_processed %>%
  dplyr::group_by(region) %>%
  dplyr::filter(floor_date <= max(floor_date[surge_category != "Uncategorized"])) %>%
  dplyr::ungroup()

print(paste("Original:", nrow(ww_processed), "| Cropped:", nrow(ww_cropped)))





# ========================================
# SURGE DETECTION METHOD PROGRESSION
# ========================================
# Reuses objects from the pipeline above to build a 5-method progression.
# Requires: ww_slope, ww_ecdf, ww_processed
#           All parameter objects, color objects
# ========================================
# INLINE WINDOW ASSIGNMENT FUNCTION
# ========================================
# Wraps Steps 8-9 from the pipeline so we can apply them to each method snapshot.
# 

assign_surge_windows <- function(data) {
  
  data <- data %>%
    dplyr::distinct(region, floor_date, .keep_all = TRUE) %>%
    dplyr::group_by(region) %>%
    dplyr::arrange(floor_date) %>%
    dplyr::mutate(
      surge_start = is_surge & !dplyr::lag(is_surge, default = FALSE),
      surge_end = !is_surge & dplyr::lag(is_surge, default = FALSE),
      pre_surge_window1 = FALSE,
      pre_surge_window2 = FALSE,
      post_surge_window = FALSE
    ) %>%
    dplyr::ungroup()
  
  for(r in unique(data$region)) {
    
    region_idx <- which(data$region == r)
    region_data <- data[region_idx, ]
    n <- nrow(region_data)
    
    for(ss in which(region_data$surge_start)) {
      
      w2_rows <- seq(max(1, ss - presurge_window2_end), ss - presurge_window2_start - 1)
      w2_rows <- w2_rows[w2_rows >= 1 & w2_rows <= n]
      
      for(row in w2_rows) {
        if(!region_data$is_surge[row]) {
          data$pre_surge_window2[region_idx[row]] <- TRUE
        }
      }
      
      w1_rows <- seq(max(1, ss - presurge_window1_end), ss - presurge_window1_start - 1)
      w1_rows <- w1_rows[w1_rows >= 1 & w1_rows <= n]
      
      for(row in w1_rows) {
        if(!region_data$is_surge[row] & !data$pre_surge_window2[region_idx[row]]) {
          data$pre_surge_window1[region_idx[row]] <- TRUE
        }
      }
    }
    
    for(surge_end_row in which(region_data$surge_end)) {
      
      for(weeks_after in postsurge_window_start:(postsurge_window_end - 1)) {
        target_row <- surge_end_row + weeks_after
        if(target_row > n) break
        if(region_data$is_surge[target_row]) break
        
        global_row <- region_idx[target_row]
        if(!data$pre_surge_window1[global_row] & !data$pre_surge_window2[global_row]) {
          data$post_surge_window[global_row] <- TRUE
        }
      }
    }
  }
  
  # Step 9: Enforce mutual exclusivity
  data <- data %>%
    dplyr::mutate(
      pre_surge_window1 = ifelse(is_surge | pre_surge_window2, FALSE, pre_surge_window1),
      pre_surge_window2 = ifelse(is_surge, FALSE, pre_surge_window2),
      post_surge_window = ifelse(is_surge | pre_surge_window1 | pre_surge_window2, FALSE, post_surge_window)
    )
  
  data
}

# ========================================
# METHOD 1: Global ECDF — Intensity Only
# ========================================

method1 <- ww_slope %>%
  dplyr::group_by(region) %>%
  dplyr::mutate(
    global_intensity_ecdf = ecdf(reg.intensity[!is.na(reg.intensity)])(reg.intensity),
    is_surge = replace_na(global_intensity_ecdf > ecdf_surge_threshold, FALSE)
  ) %>%
  dplyr::ungroup()

method1 <- assign_surge_windows(method1) %>%
  dplyr::mutate(method = "1. Global ECDF (Intensity Only)")

# ========================================
# METHOD 2: Global ECDF — Intensity OR Slope
# ========================================

method2 <- ww_slope %>%
  dplyr::group_by(region) %>%
  dplyr::mutate(
    global_intensity_ecdf = ecdf(reg.intensity[!is.na(reg.intensity)])(reg.intensity),
    global_slope_ecdf = ecdf(rolling_slope[!is.na(rolling_slope)])(rolling_slope),
    is_surge = replace_na(
      (global_intensity_ecdf > ecdf_surge_threshold & rolling_slope > 0) |
        (global_slope_ecdf > ecdf_surge_threshold & rolling_slope > 0),
      FALSE
    )
  ) %>%
  dplyr::ungroup()

method2 <- assign_surge_windows(method2) %>%
  dplyr::mutate(method = "2. Global ECDF (Intensity OR Slope)")

# ========================================
# METHOD 3: Rolling ECDF (without intensity floor)
# ========================================

method3 <- ww_ecdf %>%
  dplyr::mutate(
    is_surge = !is.na(intensity_quantile) & !is.na(rolling_slope) &
      intensity_quantile > 0.3 &
      rolling_slope > 0 &
      ((intensity_quantile > ecdf_surge_threshold) |
         (slope_quantile > ecdf_surge_threshold))
  )

method3 <- assign_surge_windows(method3) %>%
  dplyr::mutate(method = "3. Rolling ECDF (26-week window)")

# ========================================
# METHOD 4: Add Intensity Floor (>= 5)
# ========================================

method4 <- ww_ecdf %>%
  dplyr::mutate(
    is_surge = !is.na(intensity_quantile) & !is.na(rolling_slope) &
      intensity_quantile > 0.3 &
      rolling_slope > 0 &
      ((intensity_quantile > ecdf_surge_threshold) |
         (slope_quantile > ecdf_surge_threshold)) &
      reg.intensity >= 5
  )

method4 <- assign_surge_windows(method4) %>%
  dplyr::mutate(method = "4. Add Intensity Floor (>= 5)")

# ========================================
# METHOD 5: Bridge Gaps & Remove Short Surges — from pipeline final output
# ========================================

method5 <- ww_processed %>%
  dplyr::mutate(method = "5. Bridge Gaps & Filter Short Surges")

# ========================================
# COMBINE ALL METHODS
# ========================================

method_levels <- c(
  "1. Global ECDF (Intensity Only)",
  "2. Global ECDF (Intensity OR Slope)",
  "3. Rolling ECDF (26-week window)",
  "4. Add Intensity Floor (>= 5)",
  "5. Bridge Gaps & Filter Short Surges"
)

all_methods <- dplyr::bind_rows(method1, method2, method3, method4, method5) %>%
  dplyr::mutate(
    method = factor(method, levels = method_levels),
    surge_category = dplyr::case_when(
      is_surge ~ "Surge",
      pre_surge_window2 ~ "0-4 weeks pre-surge",
      pre_surge_window1 ~ "4-8 weeks pre-surge",
      post_surge_window ~ "Post-surge",
      TRUE ~ "Uncategorized"
    )
  )

crop_dates <- all_methods %>%
  dplyr::filter(surge_category != "Uncategorized" & method == method_levels[5]) %>%
  dplyr::group_by(region) %>%
  dplyr::summarise(last_categorized_date = max(floor_date), .groups = "drop")

all_methods_cropped <- all_methods %>%
  dplyr::left_join(crop_dates, by = "region") %>%
  dplyr::filter(floor_date >= analysis_start_date &
                  floor_date <= pmin(last_categorized_date, analysis_end_date)) %>%
  dplyr::select(-last_categorized_date)

