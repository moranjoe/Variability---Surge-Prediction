# ========================================
# CLINICAL CASES SURGE DETECTION PIPELINE
# ========================================
# This script expects the following to exist in the environment before sourcing:
#   - case: dataframe with columns: region, floor_date, region.average, sd
#   - All parameter variables (analysis_start_date, smoothing_window, etc.)
# It produces:
#   - cases_processed: full processed data with surge categories
#   - cases_cropped: trimmed to last non-Uncategorized week per region
#   - all_methods_cropped: 5-method progression for figures

# ========================================
# STEP 1: FILTER TO ANALYSIS PERIOD
# ========================================

cases_filtered <- case %>%
  dplyr::filter(floor_date >= analysis_start_date & floor_date <= analysis_end_date)

# ========================================
# STEP 2: SMOOTH THE TIME SERIES
# ========================================

cases_smoothed <- cases_filtered %>%
  dplyr::group_by(region) %>%
  dplyr::arrange(floor_date) %>%
  dplyr::mutate(
    region.average.original = region.average,
    cases_smoothed = zoo::rollmean(region.average, k = smoothing_window,
                                   fill = NA, align = "right"),
    region.average = dplyr::coalesce(cases_smoothed, region.average)
  ) %>%
  dplyr::ungroup()
cases_smoothed$cases_smoothed <- ifelse(is.na(cases_smoothed$cases_smoothed),
                                        cases_smoothed$region.average,
                                        cases_smoothed$cases_smoothed)

# ========================================
# STEP 3: CALCULATE ROLLING SLOPE
# ========================================

calculate_window_slope <- function(idx, y_vec, x_vec) {
  if (length(idx) < 3) return(NA)
  window_data <- data.frame(y = y_vec[idx], x = x_vec[idx])
  if (sum(!is.na(window_data$y)) < 3) return(NA)
  coef(lm(y ~ x, data = window_data))[2] * 100 * (rolling_window / 7)
}

cases_slope <- cases_smoothed %>%
  dplyr::group_by(region) %>%
  dplyr::arrange(floor_date) %>%
  dplyr::mutate(
    day_index = as.numeric(floor_date - min(floor_date)),
    rolling_slope = {
      .y <- region.average
      .x <- day_index
      zoo::rollapply(
        1:dplyr::n(),
        width = rolling_window / 7,
        FUN = \(idx) calculate_window_slope(idx, .y, .x),
        align = "right",
        fill = NA
      )
    }
  ) %>%
  dplyr::ungroup()

# ========================================
# STEP 4: CALCULATE ECDF QUANTILES (ERA-SPLIT)
# ========================================

rolling_ecdf_quantile <- function(x) {
  if(sum(!is.na(x)) < 10) return(NA)
  ecdf(x[!is.na(x)])(x[length(x)])
}

# Structural break: NYS COVID state of emergency ended May 11, 2023
era_break <- as.Date("2023-05-11")

era1_ecdf_end <- min(era_break - 1, analysis_start_date + 182)
era2_ecdf_end <- era_break + 182

cases_ecdf <- cases_slope %>%
  dplyr::group_by(region) %>%
  dplyr::arrange(floor_date) %>%
  dplyr::mutate(
    era = ifelse(floor_date < era_break, 1L, 2L),
    
    global_cases_ecdf = dplyr::case_when(
      era == 1L ~ {
        train_vals <- region.average[floor_date <= era1_ecdf_end & !is.na(region.average)]
        if(length(train_vals) > 0) ecdf(train_vals)(region.average) else NA_real_
      },
      era == 2L ~ {
        train_vals <- region.average[floor_date >= era_break & floor_date <= era2_ecdf_end & !is.na(region.average)]
        if(length(train_vals) > 0) ecdf(train_vals)(region.average) else NA_real_
      }
    ),
    global_slope_ecdf = dplyr::case_when(
      era == 1L ~ {
        train_vals <- rolling_slope[floor_date <= era1_ecdf_end & !is.na(rolling_slope)]
        if(length(train_vals) > 0) ecdf(train_vals)(rolling_slope) else NA_real_
      },
      era == 2L ~ {
        train_vals <- rolling_slope[floor_date >= era_break & floor_date <= era2_ecdf_end & !is.na(rolling_slope)]
        if(length(train_vals) > 0) ecdf(train_vals)(rolling_slope) else NA_real_
      }
    ),
    
    cases_quantile_rolling = zoo::rollapply(
      region.average, width = ecdf_window,
      FUN = rolling_ecdf_quantile,
      align = "right", fill = NA
    ),
    slope_quantile_rolling = zoo::rollapply(
      rolling_slope, width = ecdf_window,
      FUN = rolling_ecdf_quantile,
      align = "right", fill = NA
    ),
    
    cases_quantile = dplyr::coalesce(cases_quantile_rolling, global_cases_ecdf),
    slope_quantile = dplyr::coalesce(slope_quantile_rolling, global_slope_ecdf)
  ) %>%
  dplyr::select(-era) %>%
  dplyr::ungroup()

# ========================================
# STEP 5: CLASSIFY SURGE WEEKS
# ========================================

cases_surges <- cases_ecdf %>%
  dplyr::mutate(
    is_surge = !is.na(cases_quantile) & !is.na(rolling_slope) &
      cases_quantile > 0.25 &
      rolling_slope > 0 &
      ((cases_quantile > ecdf_surge_threshold) |
         (slope_quantile > ecdf_surge_threshold)) &
      region.average >= 1
  )

# ========================================
# STEP 6: BRIDGE SMALL GAPS BETWEEN SURGES
# ========================================

cases_bridged <- cases_surges %>%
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
  ) %>%
  dplyr::select(-surge_group, -surge_group_end, -last_surge_end, -days_since_last_surge) %>%
  dplyr::ungroup()

# ========================================
# STEP 7: REMOVE SHORT SURGES
# ========================================

cases_cleaned <- cases_bridged %>%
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

cases_processed <- cases_cleaned %>%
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

for(r in unique(cases_processed$region)) {
  
  region_idx <- which(cases_processed$region == r)
  region_data <- cases_processed[region_idx, ]
  n <- nrow(region_data)
  
  for(ss in which(region_data$surge_start)) {
    
    w2_rows <- seq(max(1, ss - presurge_window2_end), ss - presurge_window2_start - 1)
    w2_rows <- w2_rows[w2_rows >= 1 & w2_rows <= n]
    
    for(row in w2_rows) {
      if(!region_data$is_surge[row]) {
        cases_processed$pre_surge_window2[region_idx[row]] <- TRUE
      }
    }
    
    w1_rows <- seq(max(1, ss - presurge_window1_end), ss - presurge_window1_start - 1)
    w1_rows <- w1_rows[w1_rows >= 1 & w1_rows <= n]
    
    for(row in w1_rows) {
      if(!region_data$is_surge[row] & !cases_processed$pre_surge_window2[region_idx[row]]) {
        cases_processed$pre_surge_window1[region_idx[row]] <- TRUE
      }
    }
  }
  
  for(surge_end_row in which(region_data$surge_end)) {
    
    for(weeks_after in postsurge_window_start:(postsurge_window_end - 1)) {
      target_row <- surge_end_row + weeks_after
      if(target_row > n) break
      if(region_data$is_surge[target_row]) break
      
      global_row <- region_idx[target_row]
      if(!cases_processed$pre_surge_window1[global_row] & !cases_processed$pre_surge_window2[global_row]) {
        cases_processed$post_surge_window[global_row] <- TRUE
      }
    }
  }
}

# ========================================
# STEP 9: ENFORCE MUTUAL EXCLUSIVITY
# ========================================

cases_processed <- cases_processed %>%
  dplyr::mutate(
    pre_surge_window1 = ifelse(is_surge | pre_surge_window2, FALSE, pre_surge_window1),
    pre_surge_window2 = ifelse(is_surge, FALSE, pre_surge_window2),
    post_surge_window = ifelse(is_surge | pre_surge_window1 | pre_surge_window2, FALSE, post_surge_window)
  )

# ========================================
# STEP 10: CALCULATE CoV AND ASSIGN SURGE CATEGORIES
# ========================================

cases_processed <- cases_processed %>%
  dplyr::group_by(region) %>%
  dplyr::arrange(floor_date) %>%
  dplyr::mutate(
    cv = ifelse(region.average > 0, sd / region.average, NA),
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

cases_cropped <- cases_processed %>%
  dplyr::group_by(region) %>%
  dplyr::filter(floor_date <= max(floor_date[surge_category != "Uncategorized"])) %>%
  dplyr::ungroup()

print(paste("Original:", nrow(cases_processed), "| Cropped:", nrow(cases_cropped)))

# ========================================
# SURGE DETECTION METHOD PROGRESSION
# ========================================
# Reuses objects from the pipeline above to build a 5-method progression.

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
  
  data <- data %>%
    dplyr::mutate(
      pre_surge_window1 = ifelse(is_surge | pre_surge_window2, FALSE, pre_surge_window1),
      pre_surge_window2 = ifelse(is_surge, FALSE, pre_surge_window2),
      post_surge_window = ifelse(is_surge | pre_surge_window1 | pre_surge_window2, FALSE, post_surge_window)
    )
  
  data
}

# ========================================
# METHOD 1: Global ECDF — Case Rate Only
# ========================================
method1 <- cases_slope %>%
  dplyr::group_by(region) %>%
  dplyr::mutate(
    global_cases_ecdf = ecdf(region.average[!is.na(region.average)])(region.average),
    is_surge = replace_na(global_cases_ecdf > ecdf_surge_threshold, FALSE)
  ) %>%
  dplyr::ungroup()
method1 <- assign_surge_windows(method1) %>%
  dplyr::mutate(method = "1. Global ECDF (Case Rate Only)")

# ========================================
# METHOD 2: Global ECDF — Case Rate OR Slope
# ========================================
method2 <- cases_slope %>%
  dplyr::group_by(region) %>%
  dplyr::mutate(
    global_cases_ecdf = ecdf(region.average[!is.na(region.average)])(region.average),
    global_slope_ecdf = ecdf(rolling_slope[!is.na(rolling_slope)])(rolling_slope),
    is_surge = replace_na(
      (global_cases_ecdf > ecdf_surge_threshold & rolling_slope > 0) |
        (global_slope_ecdf > ecdf_surge_threshold & rolling_slope > 0),
      FALSE
    )
  ) %>%
  dplyr::ungroup()
method2 <- assign_surge_windows(method2) %>%
  dplyr::mutate(method = "2. Global ECDF (Case Rate OR Slope)")

# ========================================
# METHOD 3: Rolling ECDF (without 25th percentile filter)
# ========================================
method3 <- cases_ecdf %>%
  dplyr::mutate(
    is_surge = !is.na(cases_quantile) & !is.na(rolling_slope) &
      rolling_slope > 0 &
      ((cases_quantile > ecdf_surge_threshold) |
         (slope_quantile > ecdf_surge_threshold))
  )
method3 <- assign_surge_windows(method3) %>%
  dplyr::mutate(method = "3. Rolling ECDF (26-week window)")

# ========================================
# METHOD 4: Add 25th Percentile Minimum
# ========================================
method4 <- cases_ecdf %>%
  dplyr::mutate(
    is_surge = !is.na(cases_quantile) & !is.na(rolling_slope) &
      cases_quantile > 0.25 &
      rolling_slope > 0 &
      ((cases_quantile > ecdf_surge_threshold) |
         (slope_quantile > ecdf_surge_threshold)) &
      region.average >= 1
  )
method4 <- assign_surge_windows(method4) %>%
  dplyr::mutate(method = "4. Add 25th Percentile Minimum")

# ========================================
# METHOD 5: Bridge Gaps & Remove Short Surges — from pipeline final output
# ========================================
method5 <- cases_processed %>%
  dplyr::mutate(method = "5. Bridge Gaps & Filter Short Surges")


# ========================================
# COMBINE ALL METHODS
# ========================================

method_levels <- c(
  "1. Global ECDF (Case Rate Only)",
  "2. Global ECDF (Case Rate OR Slope)",
  "3. Rolling ECDF (26-week window)",
  "4. Add 25th Percentile Minimum",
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

