library(tidyverse)
library(zoo)
library(patchwork)
library(lubridate)
library(gt)
library(gtExtras)
library(purrr)
library(rstatix)

# Helper: save gt table as PNG
   save_gt_as_png <- function(gt_table, filename, width = 10, height = 4) {
   ggsave(filename = filename, plot = gt::as_gtable(gt_table),
         width = width, height = height, dpi = 300, bg = "white")
   }

# ========================================
# ANALYSIS OF REGIONAL SURGE DETECTION (WASTEWATER)
# ========================================

setwd("~/SU/R")
   
output_dir <- "C:/Users/ejmoran/OneDrive - Syracuse University/Documents/SU/R/variance/paper_scripts/v2_scripts/ww_figs"

ww_input <- read.csv("ts2_v2.csv")
ww_input$floor_date <- as.Date(ww_input$floor_date)

# Remove Upstate/Downstate from CSV to avoid duplicates
ww_input <- ww_input %>%
  dplyr::filter(!region %in% c("Upstate", "Downstate"))

downstate_regions <- c("Mid-Hudson", "Long Island", "New York City")

ww_upstate <- ww_input %>%
  dplyr::filter(!region %in% downstate_regions) %>%
  dplyr::group_by(floor_date) %>%
  dplyr::summarise(
    reg.intensity = mean(reg.intensity, na.rm = TRUE),
    sd            = mean(sd, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  dplyr::mutate(region = "Upstate")

ww_downstate <- ww_input %>%
  dplyr::filter(region %in% downstate_regions) %>%
  dplyr::group_by(floor_date) %>%
  dplyr::summarise(
    reg.intensity = mean(reg.intensity, na.rm = TRUE),
    sd            = mean(sd, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  dplyr::mutate(region = "Downstate")

ww_input <- dplyr::bind_rows(ww_input, ww_upstate, ww_downstate)

ww_input$cv <- ww_input$sd / ww_input$reg.intensity

# ========================================
# PARAMETERS
# ========================================

analysis_start_date <- as.Date("2022-04-01")
analysis_end_date <- as.Date("2024-12-31")

smoothing_window <- 4
rolling_window <- 30
ecdf_window <- 26
ecdf_surge_threshold <- 0.75

presurge_window1_start <- 4
presurge_window1_end <- 8
presurge_window2_start <- 0
presurge_window2_end <- 4

postsurge_window_start <- 0
postsurge_window_end <- 8

gap_bridge_days <- 21
short_surge_days <- 15

cv_percentile_threshold <- 0.25
slope_decline_threshold <- -3
slope_window <- 4

surge_end_window_start <- 0
surge_end_window_end   <- 4

color_surge <- "#660d20"
color_presurge_0_4 <- "#e59a52"
color_presurge_4_8 <- "#edce79"
color_postsurge <- "#094568"
color_Uncategorized <- "#FFFFFF"

category_colors <- c(
  "4-8 weeks pre-surge" = color_presurge_4_8,
  "0-4 weeks pre-surge" = color_presurge_0_4,
  "Surge" = color_surge,
  "Post-surge" = color_postsurge,
  "Uncategorized" = color_Uncategorized
)

# ========================================
# RUN SURGE DETECTION (ALL 12 REGIONS IN ONE PASS)
# ========================================

source("C:/Users/ejmoran/OneDrive - Syracuse University/Documents/SU/R/variance/Paper_scripts/v2_scripts/ww_surge_detection.R")
# Produces ww_cropped with 10 NYS regions + Upstate + Downstate
ww_cropped <- subset(ww_cropped, region != "Western New York")

# Split for separate analysis
ts_cropped <- ww_cropped %>% dplyr::filter(!region %in% c("Upstate", "Downstate"))
ts_cropped_r2 <- ww_cropped %>% dplyr::filter(region %in% c("Upstate", "Downstate"))

# ========================================
# STATIC THRESHOLDS (0-4 week pre-surge CV)
# ========================================

regional_thresholds <- ts_cropped %>%
  dplyr::filter(surge_category == "0-4 weeks pre-surge" & !is.na(cv)) %>%
  dplyr::group_by(region) %>%
  dplyr::summarise(
    threshold_value = quantile(cv, cv_percentile_threshold, na.rm = TRUE),
    n_presurge_weeks = n(),
    mean_cv_presurge = mean(cv, na.rm = TRUE),
    .groups = "drop"
  )

regional_thresholds_r2 <- ts_cropped_r2 %>%
  dplyr::filter(surge_category == "0-4 weeks pre-surge" & !is.na(cv)) %>%
  dplyr::group_by(region) %>%
  dplyr::summarise(
    threshold_value = quantile(cv, cv_percentile_threshold, na.rm = TRUE),
    n_presurge_weeks = n(),
    mean_cv_presurge = mean(cv, na.rm = TRUE),
    .groups = "drop"
  )

all_thresholds <- dplyr::bind_rows(regional_thresholds, regional_thresholds_r2)

# ========================================
# ADD THRESHOLD + SLOPE TO ts_cropped / ts_cropped_r2
# ========================================
# Join threshold_value and compute 4-week slope once, so all
# downstream diagnostics can reference these columns directly.

ts_cropped <- ts_cropped %>%
  dplyr::left_join(regional_thresholds %>% dplyr::select(region, threshold_value), by = "region") %>%
  dplyr::group_by(region) %>%
  dplyr::arrange(floor_date) %>%
  dplyr::mutate(
    cv_slope_4wk = zoo::rollapply(
      reg.intensity,
      width = slope_window,
      FUN = function(x) {
        if(sum(!is.na(x)) < 3) return(NA)
        coef(lm(x ~ seq_along(x)))[2]
      },
      align = "right",
      fill = NA
    )
  ) %>%
  dplyr::ungroup()

ts_cropped_r2 <- ts_cropped_r2 %>%
  dplyr::left_join(regional_thresholds_r2 %>% dplyr::select(region, threshold_value), by = "region") %>%
  dplyr::group_by(region) %>%
  dplyr::arrange(floor_date) %>%
  dplyr::mutate(
    cv_slope_4wk = zoo::rollapply(
      reg.intensity,
      width = slope_window,
      FUN = function(x) {
        if(sum(!is.na(x)) < 3) return(NA)
        coef(lm(x ~ seq_along(x)))[2]
      },
      align = "right",
      fill = NA
    )
  ) %>%
  dplyr::ungroup()

# ========================================
# DIAGNOSTIC 1: CV THRESHOLD (0-4 weeks pre-surge) — REGION
# ========================================

regional_diagnostics <- ts_cropped %>%
  dplyr::filter(!is.na(cv)) %>%
  dplyr::mutate(
    is_surge_or_postsurge = surge_category %in% c("Surge", "Post-surge"),
    test_positive = cv >= threshold_value & !is_surge_or_postsurge,
    actual_presurge = (surge_category == "0-4 weeks pre-surge")
  ) %>%
  dplyr::group_by(region) %>%
  dplyr::summarise(
    TP = sum(test_positive & actual_presurge, na.rm = TRUE),
    FP = sum(test_positive & !actual_presurge, na.rm = TRUE),
    TN = sum(!test_positive & !actual_presurge, na.rm = TRUE),
    FN = sum(!test_positive & actual_presurge, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  dplyr::mutate(
    sensitivity = ifelse((TP + FN) > 0, TP / (TP + FN), NA),
    specificity = ifelse((TN + FP) > 0, TN / (TN + FP), NA),
    ppv = ifelse((TP + FP) > 0, TP / (TP + FP), NA),
    npv = ifelse((TN + FN) > 0, TN / (TN + FN), NA)
  )

# ========================================
# DIAGNOSTIC 1: CV THRESHOLD (0-4 weeks pre-surge) — REGION2
# ========================================

regional_diagnostics_r2 <- ts_cropped_r2 %>%
  dplyr::filter(!is.na(cv)) %>%
  dplyr::mutate(
    is_surge_or_postsurge = surge_category %in% c("Surge", "Post-surge"),
    test_positive = cv >= threshold_value & !is_surge_or_postsurge,
    actual_presurge = (surge_category == "0-4 weeks pre-surge")
  ) %>%
  dplyr::group_by(region) %>%
  dplyr::summarise(
    TP = sum(test_positive & actual_presurge, na.rm = TRUE),
    FP = sum(test_positive & !actual_presurge, na.rm = TRUE),
    TN = sum(!test_positive & !actual_presurge, na.rm = TRUE),
    FN = sum(!test_positive & actual_presurge, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  dplyr::mutate(
    sensitivity = ifelse((TP + FN) > 0, TP / (TP + FN), NA),
    specificity = ifelse((TN + FP) > 0, TN / (TN + FP), NA),
    ppv = ifelse((TP + FP) > 0, TP / (TP + FP), NA),
    npv = ifelse((TN + FN) > 0, TN / (TN + FN), NA)
  )

# ========================================
# SUMMARY TABLE — DIAGNOSTIC 1
# ========================================

summary_data <- regional_diagnostics %>%
  dplyr::summarise(
    criteria = paste0("CV >= ", round(cv_percentile_threshold * 100),
                      "th percentile + Exclude surge/post-surge"),
    avg_sens = mean(sensitivity, na.rm = TRUE),
    avg_spec = mean(specificity, na.rm = TRUE),
    avg_ppv = mean(ppv, na.rm = TRUE),
    avg_npv = mean(npv, na.rm = TRUE)
  )

diagnostic_table <- summary_data %>%
  gt::gt() %>%
  gt::fmt_percent(columns = c(avg_sens, avg_spec, avg_ppv, avg_npv), decimals = 1) %>%
  gt::cols_label(criteria = "Criteria", avg_sens = "Sensitivity",
                 avg_spec = "Specificity", avg_ppv = "PPV", avg_npv = "NPV") %>%
  gt::tab_header(
    title = md("**Pre-Surge Detection Diagnostic Performance (Wastewater)**"),
    subtitle = "Values are the average of regional analysis"
  ) %>%
  gt::tab_options(table.font.size = px(12), heading.title.font.size = px(14),
                  heading.subtitle.font.size = px(12))

print(diagnostic_table)

# ========================================
# DIAGNOSTIC 2: CV + SLOPE FILTER — REGION
# ========================================

regional_diagnostics_slope <- ts_cropped %>%
  dplyr::filter(!is.na(cv) & !is.na(cv_slope_4wk)) %>%
  dplyr::mutate(
    is_surge_or_postsurge = surge_category %in% c("Surge", "Post-surge"),
    cv_above_threshold = cv >= threshold_value & !is_surge_or_postsurge,
    slope_declining = cv_slope_4wk < slope_decline_threshold,
    test_positive = cv_above_threshold & !slope_declining,
    actual_presurge = (surge_category == "0-4 weeks pre-surge")
  ) %>%
  dplyr::group_by(region) %>%
  dplyr::summarise(
    TP = sum(test_positive & actual_presurge, na.rm = TRUE),
    FP = sum(test_positive & !actual_presurge, na.rm = TRUE),
    TN = sum(!test_positive & !actual_presurge, na.rm = TRUE),
    FN = sum(!test_positive & actual_presurge, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  dplyr::mutate(
    sensitivity = ifelse((TP + FN) > 0, TP / (TP + FN), NA),
    specificity = ifelse((TN + FP) > 0, TN / (TN + FP), NA),
    ppv = ifelse((TP + FP) > 0, TP / (TP + FP), NA),
    npv = ifelse((TN + FN) > 0, TN / (TN + FN), NA)
  )

summary_data_slope <- regional_diagnostics_slope %>%
  dplyr::summarise(
    criteria = paste0("CV >= threshold + slope >= ",
                      slope_decline_threshold, " + Exclude surge/post-surge"),
    avg_sens = mean(sensitivity, na.rm = TRUE),
    avg_spec = mean(specificity, na.rm = TRUE),
    avg_ppv = mean(ppv, na.rm = TRUE),
    avg_npv = mean(npv, na.rm = TRUE)
  )

diagnostic_table_slope <- summary_data_slope %>%
  gt::gt() %>%
  gt::fmt_percent(columns = c(avg_sens, avg_spec, avg_ppv, avg_npv), decimals = 1) %>%
  gt::cols_label(criteria = "Criteria", avg_sens = "Sensitivity",
                 avg_spec = "Specificity", avg_ppv = "PPV", avg_npv = "NPV") %>%
  gt::tab_header(
    title = md("**Pre-Surge Detection: CV + Slope Filter (Wastewater)**"),
    subtitle = "Suppress alerts when smoothed intensity slope is declining"
  ) %>%
  gt::tab_options(table.font.size = px(12), heading.title.font.size = px(14),
                  heading.subtitle.font.size = px(12))

print(diagnostic_table_slope)

# ========================================
# DIAGNOSTIC 3: EITHER PRE-SURGE WINDOW (0-8 weeks) — REGION
# ========================================
# Uses a separate threshold derived from CV in BOTH pre-surge windows pooled.
# This threshold is only used within this diagnostic block.

regional_thresholds_both <- ts_cropped %>%
  dplyr::filter(surge_category %in% c("0-4 weeks pre-surge", "4-8 weeks pre-surge") & !is.na(cv)) %>%
  dplyr::group_by(region) %>%
  dplyr::summarise(
    threshold_value_both = quantile(cv, cv_percentile_threshold, na.rm = TRUE),
    n_presurge_weeks = n(),
    mean_cv_presurge = mean(cv, na.rm = TRUE),
    .groups = "drop"
  )

regional_diagnostics_both <- ts_cropped %>%
  dplyr::filter(!is.na(cv)) %>%
  dplyr::left_join(regional_thresholds_both %>% dplyr::select(region, threshold_value_both), by = "region") %>%
  dplyr::mutate(
    is_surge_or_postsurge = surge_category %in% c("Surge", "Post-surge"),
    test_positive = cv >= threshold_value_both & !is_surge_or_postsurge,
    actual_presurge = surge_category %in% c("0-4 weeks pre-surge", "4-8 weeks pre-surge")
  ) %>%
  dplyr::group_by(region) %>%
  dplyr::summarise(
    TP = sum(test_positive & actual_presurge, na.rm = TRUE),
    FP = sum(test_positive & !actual_presurge, na.rm = TRUE),
    TN = sum(!test_positive & !actual_presurge, na.rm = TRUE),
    FN = sum(!test_positive & actual_presurge, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  dplyr::mutate(
    sensitivity = ifelse((TP + FN) > 0, TP / (TP + FN), NA),
    specificity = ifelse((TN + FP) > 0, TN / (TN + FP), NA),
    ppv = ifelse((TP + FP) > 0, TP / (TP + FP), NA),
    npv = ifelse((TN + FN) > 0, TN / (TN + FN), NA)
  )

summary_data_both <- regional_diagnostics_both %>%
  dplyr::summarise(
    criteria = paste0("CV >= ", round(cv_percentile_threshold * 100),
                      "th percentile + Exclude surge/post-surge (0-8 wk pre-surge)"),
    avg_sens = mean(sensitivity, na.rm = TRUE),
    avg_spec = mean(specificity, na.rm = TRUE),
    avg_ppv = mean(ppv, na.rm = TRUE),
    avg_npv = mean(npv, na.rm = TRUE)
  )

diagnostic_table_both <- summary_data_both %>%
  gt::gt() %>%
  gt::fmt_percent(columns = c(avg_sens, avg_spec, avg_ppv, avg_npv), decimals = 1) %>%
  gt::cols_label(criteria = "Criteria", avg_sens = "Sensitivity",
                 avg_spec = "Specificity", avg_ppv = "PPV", avg_npv = "NPV") %>%
  gt::tab_header(
    title = md("**Pre-Surge Detection Diagnostic Performance (Wastewater)**"),
    subtitle = "Either pre-surge window (0-8 weeks) - average of regional analysis"
  ) %>%
  gt::tab_options(table.font.size = px(12), heading.title.font.size = px(14),
                  heading.subtitle.font.size = px(12))

print(diagnostic_table_both)

# ========================================
# DIAGNOSTIC 4: BY YEAR — REGION
# ========================================
# Uses threshold_value already on ts_cropped (no extra join needed)

regional_diagnostics_yr <- ts_cropped %>%
  dplyr::filter(!is.na(cv)) %>%
  dplyr::mutate(
    year = year(floor_date),
    is_surge_or_postsurge = surge_category %in% c("Surge", "Post-surge"),
    test_positive = cv >= threshold_value & !is_surge_or_postsurge,
    actual_presurge = (surge_category == "0-4 weeks pre-surge")
  ) %>%
  dplyr::group_by(region, year) %>%
  dplyr::summarise(
    TP = sum(test_positive & actual_presurge, na.rm = TRUE),
    FP = sum(test_positive & !actual_presurge, na.rm = TRUE),
    TN = sum(!test_positive & !actual_presurge, na.rm = TRUE),
    FN = sum(!test_positive & actual_presurge, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  dplyr::mutate(
    sensitivity = ifelse((TP + FN) > 0, TP / (TP + FN), NA),
    specificity = ifelse((TN + FP) > 0, TN / (TN + FP), NA),
    ppv = ifelse((TP + FP) > 0, TP / (TP + FP), NA),
    npv = ifelse((TN + FN) > 0, TN / (TN + FN), NA)
  )

summary_data_yr <- regional_diagnostics_yr %>%
  dplyr::group_by(year) %>%
  dplyr::summarise(
    avg_sens = mean(sensitivity, na.rm = TRUE),
    avg_spec = mean(specificity, na.rm = TRUE),
    avg_ppv = mean(ppv, na.rm = TRUE),
    avg_npv = mean(npv, na.rm = TRUE),
    .groups = "drop"
  )

diagnostic_table_yr <- summary_data_yr %>%
  gt::gt() %>%
  gt::fmt_percent(columns = c(avg_sens, avg_spec, avg_ppv, avg_npv), decimals = 1) %>%
  gt::cols_label(year = "Year", avg_sens = "Sensitivity",
                 avg_spec = "Specificity", avg_ppv = "PPV", avg_npv = "NPV") %>%
  gt::tab_header(
    title = md("**Pre-Surge Detection Diagnostic Performance by Year (Wastewater)**"),
    subtitle = "Average of regional analysis per year"
  ) %>%
  gt::tab_options(table.font.size = px(12), heading.title.font.size = px(14),
                  heading.subtitle.font.size = px(12))

print(diagnostic_table_yr)


# ========================================
# WW SURGE-END DIAGNOSTICS 
# ========================================

# ========================================
# SURGE-END THRESHOLD: 50th PERCENTILE OF SURGE CV
# ========================================

surge_upper_thresh <- ts_cropped %>%
  dplyr::filter(surge_category == "Surge" & !is.na(cv)) %>%
  dplyr::group_by(region) %>%
  dplyr::summarise(
    surge_end_threshold = quantile(cv, 0.50, na.rm = TRUE),
    n_surge_weeks       = n(),
    mean_cv_surge       = mean(cv, na.rm = TRUE),
    .groups = "drop"
  )

surge_upper_thresh_r2 <- ts_cropped_r2 %>%
  dplyr::filter(surge_category == "Surge" & !is.na(cv)) %>%
  dplyr::group_by(region) %>%
  dplyr::summarise(
    surge_end_threshold = quantile(cv, 0.50, na.rm = TRUE),
    n_surge_weeks       = n(),
    mean_cv_surge       = mean(cv, na.rm = TRUE),
    .groups = "drop"
  )

# ========================================
# FLAG SURGE END DATES + "SURGE ENDING NEARBY" FOR EVERY ROW
# ========================================

flag_surge_ending <- function(df) {
  df %>%
    dplyr::group_by(region) %>%
    dplyr::arrange(floor_date) %>%
    dplyr::mutate(
      is_surge_flag  = (surge_category == "Surge"),
      next_not_surge = dplyr::lead(is_surge_flag, default = FALSE) == FALSE,
      surge_end_date = dplyr::if_else(is_surge_flag & next_not_surge, floor_date, as.Date(NA))
    ) %>%
    dplyr::ungroup()
}

ts_cropped    <- flag_surge_ending(ts_cropped)
ts_cropped_r2 <- flag_surge_ending(ts_cropped_r2)

check_surge_ending_nearby <- function(df) {
  df %>%
    dplyr::group_by(region) %>%
    dplyr::arrange(floor_date) %>%
    dplyr::mutate(
      surge_ending_nearby = purrr::map_lgl(floor_date, function(fd) {
        end_dates <- surge_end_date[!is.na(surge_end_date)]
        any(end_dates >= fd + (surge_end_window_start * 7) &
              end_dates <= fd + (surge_end_window_end * 7))
      })
    ) %>%
    dplyr::ungroup()
}

ts_cropped    <- check_surge_ending_nearby(ts_cropped)
ts_cropped_r2 <- check_surge_ending_nearby(ts_cropped_r2)

# ========================================
# DIAGNOSTIC 5: WEEK-LEVEL SURGE-END DETECTION (EXCLUDES POST-SURGE)
# ========================================

regional_diagnostics_surge_end <- ts_cropped %>%
  dplyr::left_join(surge_upper_thresh %>% dplyr::select(region, surge_end_threshold), by = "region") %>%
  dplyr::filter(!is.na(cv) & surge_category != "Post-surge") %>%
  dplyr::mutate(
    test_positive   = cv < surge_end_threshold,
    actual_positive = surge_ending_nearby
  ) %>%
  dplyr::group_by(region) %>%
  dplyr::summarise(
    TP = sum(test_positive & actual_positive, na.rm = TRUE),
    FP = sum(test_positive & !actual_positive, na.rm = TRUE),
    TN = sum(!test_positive & !actual_positive, na.rm = TRUE),
    FN = sum(!test_positive & actual_positive, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  dplyr::mutate(
    sensitivity = ifelse((TP + FN) > 0, TP / (TP + FN), NA),
    specificity = ifelse((TN + FP) > 0, TN / (TN + FP), NA),
    ppv         = ifelse((TP + FP) > 0, TP / (TP + FP), NA),
    npv         = ifelse((TN + FN) > 0, TN / (TN + FN), NA)
  )

regional_diagnostics_surge_end_r2 <- ts_cropped_r2 %>%
  dplyr::left_join(surge_upper_thresh_r2 %>% dplyr::select(region, surge_end_threshold), by = "region") %>%
  dplyr::filter(!is.na(cv) & surge_category != "Post-surge") %>%
  dplyr::mutate(
    test_positive   = cv < surge_end_threshold,
    actual_positive = surge_ending_nearby
  ) %>%
  dplyr::group_by(region) %>%
  dplyr::summarise(
    TP = sum(test_positive & actual_positive, na.rm = TRUE),
    FP = sum(test_positive & !actual_positive, na.rm = TRUE),
    TN = sum(!test_positive & !actual_positive, na.rm = TRUE),
    FN = sum(!test_positive & actual_positive, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  dplyr::mutate(
    sensitivity = ifelse((TP + FN) > 0, TP / (TP + FN), NA),
    specificity = ifelse((TN + FP) > 0, TN / (TN + FP), NA),
    ppv         = ifelse((TP + FP) > 0, TP / (TP + FP), NA),
    npv         = ifelse((TN + FN) > 0, TN / (TN + FN), NA)
  )

summary_surge_end <- regional_diagnostics_surge_end %>%
  dplyr::summarise(
    criteria = "CV < 50th pctl of surge CV (excl. post-surge)",
    avg_sens = mean(sensitivity, na.rm = TRUE),
    avg_spec = mean(specificity, na.rm = TRUE),
    avg_ppv  = mean(ppv, na.rm = TRUE),
    avg_npv  = mean(npv, na.rm = TRUE)
  )

diagnostic_table_surge_end <- summary_surge_end %>%
  gt::gt() %>%
  gt::fmt_percent(columns = c(avg_sens, avg_spec, avg_ppv, avg_npv), decimals = 1) %>%
  gt::cols_label(criteria = "Criteria", avg_sens = "Sensitivity",
                 avg_spec = "Specificity", avg_ppv = "PPV", avg_npv = "NPV") %>%
  gt::tab_header(
    title = md("**Surge-End Detection Diagnostic Performance (Wastewater)**"),
    subtitle = "CV below 50th percentile of surge-category CV — excludes post-surge weeks"
  ) %>%
  gt::tab_options(table.font.size = px(12), heading.title.font.size = px(14),
                  heading.subtitle.font.size = px(12))

print(diagnostic_table_surge_end)

# ========================================
# DIAGNOSTIC 6: EVENT-LEVEL SURGE-END DETECTION
# ========================================

identify_surge_events <- function(df, thresh_df) {
  
  df <- df %>%
    dplyr::left_join(thresh_df %>% dplyr::select(region, surge_end_threshold), by = "region")
  
  df <- df %>%
    dplyr::group_by(region) %>%
    dplyr::arrange(floor_date) %>%
    dplyr::mutate(
      is_surge_flag = (surge_category == "Surge"),
      surge_block   = cumsum(!is_surge_flag & dplyr::lag(is_surge_flag, default = FALSE)) +
        is_surge_flag * cumsum(is_surge_flag & !dplyr::lag(is_surge_flag, default = FALSE))
    ) %>%
    dplyr::ungroup()
  
  surge_events <- df %>%
    dplyr::filter(is_surge_flag) %>%
    dplyr::group_by(region, surge_block) %>%
    dplyr::arrange(floor_date) %>%
    dplyr::mutate(
      weeks_from_end = as.numeric(dplyr::n() - dplyr::row_number()),
      in_final_window = (weeks_from_end >= surge_end_window_start &
                           weeks_from_end <= surge_end_window_end),
      signal_fired = cv < surge_end_threshold
    ) %>%
    dplyr::ungroup()
  
  event_summary <- surge_events %>%
    dplyr::filter(in_final_window & !is.na(cv)) %>%
    dplyr::group_by(region, surge_block) %>%
    dplyr::summarise(
      surge_start      = min(floor_date),
      surge_end        = max(floor_date),
      surge_duration   = dplyr::n(),
      signal_fired     = any(signal_fired, na.rm = TRUE),
      n_weeks_fired    = sum(signal_fired, na.rm = TRUE),
      n_final_weeks    = dplyr::n(),
      .groups = "drop"
    )
  
  event_summary
}

surge_events_region <- identify_surge_events(ts_cropped, surge_upper_thresh)
surge_events_r2     <- identify_surge_events(ts_cropped_r2, surge_upper_thresh_r2)

event_diagnostics <- surge_events_region %>%
  dplyr::group_by(region) %>%
  dplyr::summarise(
    n_surges       = dplyr::n(),
    n_detected     = sum(signal_fired),
    n_missed       = sum(!signal_fired),
    detection_rate = n_detected / n_surges,
    .groups = "drop"
  )

event_diagnostics_r2 <- surge_events_r2 %>%
  dplyr::group_by(region) %>%
  dplyr::summarise(
    n_surges       = dplyr::n(),
    n_detected     = sum(signal_fired),
    n_missed       = sum(!signal_fired),
    detection_rate = n_detected / n_surges,
    .groups = "drop"
  )

summary_event <- event_diagnostics %>%
  dplyr::summarise(
    criteria           = "CV < 50th pctl surge CV fires in final 0-4 wks",
    total_surges       = sum(n_surges),
    total_detected     = sum(n_detected),
    total_missed       = sum(n_missed),
    avg_detection_rate = mean(detection_rate, na.rm = TRUE)
  )

diagnostic_table_event <- summary_event %>%
  gt::gt() %>%
  gt::fmt_percent(columns = avg_detection_rate, decimals = 1) %>%
  gt::cols_label(
    criteria           = "Criteria",
    total_surges       = "Total Surges",
    total_detected     = "Detected",
    total_missed       = "Missed",
    avg_detection_rate = "Avg Detection Rate"
  ) %>%
  gt::tab_header(
    title = md("**Event-Level Surge-End Detection (Wastewater)**"),
    subtitle = "Did CV signal fire at least once in the final 0-4 weeks of each surge?"
  ) %>%
  gt::tab_options(table.font.size = px(12), heading.title.font.size = px(14),
                  heading.subtitle.font.size = px(12))

print(diagnostic_table_event)

# ========================================
# DIAGNOSTIC 7: EVENT-LEVEL PRE-SURGE DETECTION (0-4 WEEKS)
# ========================================

identify_presurge_events <- function(df) {
  
  # Identify surge onsets
  df <- df %>%
    dplyr::group_by(region) %>%
    dplyr::arrange(floor_date) %>%
    dplyr::mutate(
      is_surge_flag = (surge_category == "Surge"),
      surge_onset   = is_surge_flag & !dplyr::lag(is_surge_flag, default = FALSE)
    ) %>%
    dplyr::ungroup()
  
  onset_rows <- df %>% dplyr::filter(surge_onset)
  
  event_list <- vector("list", nrow(onset_rows))
  
  for(i in seq_len(nrow(onset_rows))) {
    onset_date   <- onset_rows$floor_date[i]
    onset_region <- onset_rows$region[i]
    thresh_val   <- onset_rows$threshold_value[i]
    
    # 0-4 weeks before surge onset (up to 4 weekly rows before onset)
    pre_window <- df %>%
      dplyr::filter(
        region == onset_region &
          floor_date < onset_date &
          !surge_category %in% c("Surge", "Post-surge") &
          !is.na(cv)
      ) %>%
      dplyr::arrange(dplyr::desc(floor_date)) %>%
      dplyr::slice(1:presurge_window2_end)
    
    signal_fired <- any(pre_window$cv >= thresh_val, na.rm = TRUE)
    n_weeks      <- nrow(pre_window)
    n_fired      <- sum(pre_window$cv >= thresh_val, na.rm = TRUE)
    
    event_list[[i]] <- data.frame(
      region        = onset_region,
      surge_onset   = onset_date,
      n_pre_weeks   = n_weeks,
      n_weeks_fired = n_fired,
      signal_fired  = signal_fired,
      stringsAsFactors = FALSE
    )
  }
  
  dplyr::bind_rows(event_list)
}

presurge_events_region <- identify_presurge_events(ts_cropped)
presurge_events_r2     <- identify_presurge_events(ts_cropped_r2)
# --- Regional event diagnostics ---
presurge_event_diagnostics <- presurge_events_region %>%
  dplyr::group_by(region) %>%
  dplyr::summarise(
    n_surges       = dplyr::n(),
    n_detected     = sum(signal_fired),
    n_missed       = sum(!signal_fired),
    detection_rate = n_detected / n_surges,
    .groups = "drop"
  )

presurge_event_diagnostics_r2 <- presurge_events_r2 %>%
  dplyr::group_by(region) %>%
  dplyr::summarise(
    n_surges       = dplyr::n(),
    n_detected     = sum(signal_fired),
    n_missed       = sum(!signal_fired),
    detection_rate = n_detected / n_surges,
    .groups = "drop"
  )

# --- Summary ---
summary_presurge_event <- presurge_event_diagnostics %>%
  dplyr::summarise(
    criteria           = "CV >= threshold fires in 0-4 wks before surge onset",
    total_surges       = sum(n_surges),
    total_detected     = sum(n_detected),
    total_missed       = sum(n_missed),
    avg_detection_rate = mean(detection_rate, na.rm = TRUE)
  )

diagnostic_table_presurge_event <- summary_presurge_event %>%
  gt::gt() %>%
  gt::fmt_percent(columns = avg_detection_rate, decimals = 1) %>%
  gt::cols_label(
    criteria           = "Criteria",
    total_surges       = "Total Surges",
    total_detected     = "Detected",
    total_missed       = "Missed",
    avg_detection_rate = "Avg Detection Rate"
  ) %>%
  gt::tab_header(
    title = md("**Event-Level Pre-Surge Detection (Wastewater)**"),
    subtitle = "Did CV signal fire at least once in the 0-4 weeks before each surge?"
  ) %>%
  gt::tab_options(table.font.size = px(12), heading.title.font.size = px(14),
                  heading.subtitle.font.size = px(12))

print(diagnostic_table_presurge_event)





# ========================================
# COMBINED PERFORMANCE TABLE (WASTEWATER)
# ========================================
# --- Week-level table data ---
row_presurge_04 <- regional_diagnostics %>%
  dplyr::summarise(
    signal = "Pre-surge (0\u20134 wk)",
    sensitivity = mean(sensitivity, na.rm = TRUE),
    specificity = mean(specificity, na.rm = TRUE),
    ppv = mean(ppv, na.rm = TRUE),
    npv = mean(npv, na.rm = TRUE)
  )
row_presurge_04_yr <- regional_diagnostics_yr %>%
  dplyr::group_by(year) %>%
  dplyr::summarise(
    sensitivity = mean(sensitivity, na.rm = TRUE),
    specificity = mean(specificity, na.rm = TRUE),
    ppv = mean(ppv, na.rm = TRUE),
    npv = mean(npv, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  dplyr::mutate(signal = paste0("    ", year))
row_presurge_08 <- regional_diagnostics_both %>%
  dplyr::summarise(
    signal = "Pre-surge (0\u20138 wk)",
    sensitivity = mean(sensitivity, na.rm = TRUE),
    specificity = mean(specificity, na.rm = TRUE),
    ppv = mean(ppv, na.rm = TRUE),
    npv = mean(npv, na.rm = TRUE)
  )
row_surge_end <- regional_diagnostics_surge_end %>%
  dplyr::summarise(
    signal = "Surge-end (0\u20134 wk)",
    sensitivity = mean(sensitivity, na.rm = TRUE),
    specificity = mean(specificity, na.rm = TRUE),
    ppv = mean(ppv, na.rm = TRUE),
    npv = mean(npv, na.rm = TRUE)
  )
week_level_data <- dplyr::bind_rows(
  row_presurge_04,
  row_presurge_04_yr %>% dplyr::select(signal, sensitivity, specificity, ppv, npv),
  row_presurge_08,
  row_surge_end
)

# Add superscript to the pre-surge 0-4 wk row
week_level_data <- week_level_data %>%
  dplyr::mutate(signal = ifelse(signal == "Pre-surge (0\u20134 wk)",
                                "Pre-surge (0\u20134 wk)\u00B9",
                                signal))

# --- Event-level table data ---
event_level_data <- dplyr::bind_rows(
  summary_presurge_event %>%
    dplyr::mutate(signal = "Pre-surge (0\u20134 wk)") %>%
    dplyr::select(signal, detection_rate = avg_detection_rate,
                  total_surges, total_detected, total_missed),
  summary_event %>%
    dplyr::mutate(signal = "Surge-end (0\u20134 wk)") %>%
    dplyr::select(signal, detection_rate = avg_detection_rate,
                  total_surges, total_detected, total_missed)
)
# --- Week-level GT ---
ww_week_gt <- week_level_data %>%
  gt::gt() %>%
  gt::fmt_percent(columns = c(sensitivity, specificity, ppv, npv), decimals = 1) %>%
  gt::cols_label(
    signal      = "Signal",
    sensitivity = "Sens",
    specificity = "Spec",
    ppv         = "PPV",
    npv         = "NPV"
  ) %>%
  gt::tab_style(
    style = gt::cell_text(indent = gt::px(20)),
    locations = gt::cells_body(columns = signal, rows = grepl("^\\s+", signal))
  ) %>%
  gt::tab_options(
    table.font.size = gt::px(12),
    column_labels.font.weight = "bold",
    table.width = gt::pct(100),
    table.align = "left"
  )
# --- Event-level GT ---
ww_event_gt <- event_level_data %>%
  gt::gt() %>%
  gt::fmt_percent(columns = detection_rate, decimals = 1) %>%
  gt::cols_label(
    signal         = "Signal",
    detection_rate = "Detection Rate",
    total_surges   = "Total Surge Events",
    total_detected = "Detected",
    total_missed   = "Missed"
  ) %>%
  gt::tab_options(
    table.font.size = gt::px(12),
    column_labels.font.weight = "bold",
    table.width = gt::pct(100),
    table.align = "left"
  )

# --- For printing in console ---
ww_combined_gt <- gt::gt_group(
  ww_week_gt %>%
    gt::tab_header(title = md("**Wastewater CV \u2014 Week-Level Diagnostic Performance**")) %>%
    gt::tab_source_note(
      source_note = "\u00B9 Year rows are subsets of the 0\u20134 wk pre-surge signal."
    ),
  ww_event_gt %>%
    gt::tab_header(title = md("**Wastewater CV \u2014 Event-Level Detection\u00B2**")) %>%
    gt::tab_source_note(
      source_note = "\u00B2 Signal fired at least once in the relevant window."
    )
)
print(ww_combined_gt)

# --- For saving as PNG (grob approach) ---
library(gridExtra)

gt1_grob <- gt::as_gtable(
  ww_week_gt %>%
    gt::tab_header(title = md("**Wastewater CV \u2014 Week-Level Diagnostic Performance**")) %>%
    gt::tab_source_note(
      source_note = "\u00B9 Year rows are subsets of the 0\u20134 wk pre-surge signal."
    )
)

gt2_grob <- gt::as_gtable(
  ww_event_gt %>%
    gt::tab_header(title = md("**Wastewater CV \u2014 Event-Level Detection\u00B2**")) %>%
    gt::tab_source_note(
      source_note = "\u00B2 Signal fired at least once in the relevant window."
    )
)

combined_grob <- gridExtra::arrangeGrob(
  gt1_grob, gt2_grob, ncol = 1,
  heights = grid::unit(c(1, 0.6), "null")
)

ggsave(
  filename = file.path(output_dir, "ww_combined_diagnostic_table.png"),
  plot = combined_grob,
  width = 10, height = 4.25, dpi = 300, bg = "white"
)
# ========================================
# REGIONAL THREE-PANEL FIGURES
# ========================================


# --- Compute surge-end threshold (50th pctl of surge CV) per region ---
surge_end_thresh_all <- dplyr::bind_rows(ts_cropped, ts_cropped_r2) %>%
  dplyr::filter(surge_category == "Surge" & !is.na(cv)) %>%
  dplyr::group_by(region) %>%
  dplyr::summarise(surge_end_threshold = quantile(cv, 0.50, na.rm = TRUE), .groups = "drop")
#ww_cropped<-subset(ww_cropped, region=="Upstate") #for upstate figure
for(region_name in unique(ww_cropped$region)) {
  
  region_data <- ts_cropped %>%
    bind_rows(ts_cropped_r2) %>%
    dplyr::filter(region == region_name)
  cv_data <- region_data %>% dplyr::filter(!is.na(cv))
  threshold <- all_thresholds$threshold_value[all_thresholds$region == region_name]
  surge_thresh <- surge_end_thresh_all$surge_end_threshold[surge_end_thresh_all$region == region_name]
  
  # --- Category factor levels with line breaks for legend ---
  cat_levels <- c("4-8 weeks\npre-surge", "0-4 weeks\npre-surge",
                  "Surge", "Post-surge", "Uncategorized")
  
  cat_colors <- c(
    "4-8 weeks\npre-surge" = color_presurge_4_8,
    "0-4 weeks\npre-surge" = color_presurge_0_4,
    "Surge" = color_surge,
    "Post-surge" = color_postsurge,
    "Uncategorized" = color_Uncategorized
  )
  
  # --- Shared shading function ---
  add_shading <- function(p, data) {
    p +
      geom_rect(data = data %>% dplyr::filter(surge_category == "Post-surge") %>%
                  dplyr::mutate(category = factor("Post-surge", levels = cat_levels)),
                aes(xmin = floor_date - 3.5, xmax = floor_date + 3.5,
                    ymin = -Inf, ymax = Inf, fill = category), alpha = 0.4) +
      geom_rect(data = data %>% dplyr::filter(surge_category == "4-8 weeks pre-surge") %>%
                  dplyr::mutate(category = factor("4-8 weeks\npre-surge", levels = cat_levels)),
                aes(xmin = floor_date - 3.5, xmax = floor_date + 3.5,
                    ymin = -Inf, ymax = Inf, fill = category), alpha = 0.4) +
      geom_rect(data = data %>% dplyr::filter(surge_category == "0-4 weeks pre-surge") %>%
                  dplyr::mutate(category = factor("0-4 weeks\npre-surge", levels = cat_levels)),
                aes(xmin = floor_date - 3.5, xmax = floor_date + 3.5,
                    ymin = -Inf, ymax = Inf, fill = category), alpha = 0.4) +
      geom_rect(data = data %>% dplyr::filter(surge_category == "Surge") %>%
                  dplyr::mutate(category = factor("Surge", levels = cat_levels)),
                aes(xmin = floor_date - 3.5, xmax = floor_date + 3.5,
                    ymin = -Inf, ymax = Inf, fill = category), alpha = 0.4) +
      scale_fill_manual(name = "Surge Category", values = cat_colors, drop = FALSE)
  }
  
  # --- Panel A: Wastewater intensity ---
  p1 <- ggplot(region_data, aes(x = floor_date)) %>%
    add_shading(region_data) +
    geom_line(aes(y = reg.intensity.original), color = "gray70", size = 0.4) +
    geom_line(aes(y = reg.intensity), color = "black", size = 1) +
    scale_x_date(date_labels = "%Y-%m", date_breaks = "3 months",
                 limits = c(analysis_start_date, analysis_end_date), expand = c(0, 0)) +
    theme_minimal() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 8),
          axis.title.x = element_blank(),
          legend.position = "none",
          plot.tag = element_text(face = "bold"))+
    labs(y = "Wastewater Concentration", title = region_name, tag = "A)")
  
  # --- Panel B: CV time series with dual thresholds ---
  p2 <- ggplot(cv_data, aes(x = floor_date)) %>%
    add_shading(cv_data) +
    geom_line(aes(y = cv), color = "black", size = 1) +
    geom_hline(aes(yintercept = threshold, linetype = "Pre-surge\nthreshold"),
               color = "black", alpha = 0.7) +
    geom_hline(aes(yintercept = surge_thresh, linetype = "Surge-end\nthreshold"),
               color = "black", alpha = 0.7) +
    scale_linetype_manual(
      name = "Thresholds",
      values = c("Pre-surge\nthreshold" = "dashed",
                 "Surge-end\nthreshold" = "dotted")
    ) +
    scale_x_date(date_labels = "%Y-%m", date_breaks = "3 months",
                 limits = c(analysis_start_date, analysis_end_date), expand = c(0, 0)) +
    theme_minimal() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 8),
          axis.title.x = element_blank(),
          legend.position = "none",
          plot.tag = element_text(face = "bold"))+
    labs(y = "CV", tag = "B)")
  
  # --- Panel C: Boxplot with dual thresholds ---
  p3 <- cv_data %>%
    mutate(cat_lab = factor(surge_category,
                            levels = c("4-8 weeks pre-surge", "0-4 weeks pre-surge",
                                       "Surge", "Post-surge", "Uncategorized"),
                            labels = c("4-8w\npre", "0-4w\npre", "Surge", "Post", "Uncategorized"))) %>%
    ggplot(aes(x = cat_lab, y = cv, fill = surge_category)) +
    geom_hline(aes(yintercept = threshold, linetype = "Pre-surge\nthreshold"),
               color = "black", alpha = 0.7) +
    geom_hline(aes(yintercept = surge_thresh, linetype = "Surge-end\nthreshold"),
               color = "black", alpha = 0.7) +
    geom_boxplot(alpha = 0.7, outlier.shape = NA) +
    #geom_point(position = position_jitter(width = 0.2), alpha = 0.3, size = 1) +
    #stat_summary(fun = mean, geom = "point", shape = 23, size = 3, fill = "white") +
    scale_fill_manual(
      values = c(
        "4-8 weeks pre-surge" = color_presurge_4_8,
        "0-4 weeks pre-surge" = color_presurge_0_4,
        "Surge" = color_surge,
        "Post-surge" = color_postsurge,
        "Uncategorized" = color_Uncategorized
      ),
      guide = "none"
    ) +
    scale_linetype_manual(
      name = "Thresholds",
      values = c("Pre-surge\nthreshold" = "dashed",
                 "Surge-end\nthreshold" = "dotted")
    ) +
    theme_minimal() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 7),
          axis.title.x = element_blank(),
          plot.tag = element_text(face = "bold"))+
    labs(y = "CV", tag = "C)")+
    #ylim(.6, 2.25) #for upstate figure 
  
  # --- Combine with shared legend ---
  plot <- (p1 / p2 / p3) +
    plot_layout(heights = c(1, 1, 1), guides = "collect") &
    theme(legend.position = "right",
          legend.key = element_rect(color = "black", linewidth = 0.4))
  
  print(plot)
  
    # ggsave(filename = file.path(output_dir, paste0("wastewater_CV_", gsub(" ", "_", region_name), ".png")),
    #       plot = plot, width = 9, height = 12, dpi = 300)
}



# ========================================
# FIGURE: 5-PANEL PROGRESSION FOR EACH REGION
# ========================================

# Category levels & colors (matching 3-panel legend)
cat_levels_5p <- c("4-8 weeks\npre-surge", "0-4 weeks\npre-surge",
                   "Surge", "Post-surge", "Uncategorized")

cat_colors_5p <- c(
  "4-8 weeks\npre-surge" = color_presurge_4_8,
  "0-4 weeks\npre-surge" = color_presurge_0_4,
  "Surge"                = color_surge,
  "Post-surge"           = color_postsurge,
  "Uncategorized"        = color_Uncategorized
)

all_methods_cropped<-subset(all_methods_cropped, region== "Upstate" | region== "Downstate")
all_methods_cropped$method<-as.character(all_methods_cropped$method)
all_methods_cropped$method<-ifelse(all_methods_cropped$method=="1. Global ECDF (Intensity Only)", "a) Global ECDF (Intensity Only)", all_methods_cropped$method)
all_methods_cropped$method<-ifelse(all_methods_cropped$method=="2. Global ECDF (Intensity OR Slope)", "b) Global ECDF (Intensity OR Slope)", all_methods_cropped$method)
all_methods_cropped$method<-ifelse(all_methods_cropped$method=="3. Rolling ECDF (26-week window)", "c) Rolling ECDF (26-week window)", all_methods_cropped$method)
all_methods_cropped$method<-ifelse(all_methods_cropped$method=="4. Add Intensity Floor (>= 5)", "d) Add Intensity Floor (>= 5)", all_methods_cropped$method)
all_methods_cropped$method<-ifelse(all_methods_cropped$method=="5. Bridge Gaps & Filter Short Surges", "e) Bridge Gaps & Filter Short Surges", all_methods_cropped$method)
all_methods_cropped$method<-as.factor(all_methods_cropped$method)
for(region_name in unique(all_methods_cropped$region)) {
  
  region_data <- all_methods_cropped %>% dplyr::filter(region == region_name)
  # region_data$method<-ifelse(region_data$method=="1. Global ECDF (Intensity Only)", "a) Global ECDF (Intensity Only)", region_data$method)
  # region_data$method<-ifelse(region_data$method=="2. Global ECDF (Intensity OR Slope)", "b) Global ECDF (Intensity OR Slope)", region_data$method)
  # region_data$method<-ifelse(region_data$method=="3. Rolling ECDF (26-week window)", "c) Rolling ECDF (26-week window)", region_data$method)
  # region_data$method<-ifelse(region_data$method=="4. Add Intensity Floor (>= 5)", "d) Add Intensity Floor (>= 5)", region_data$method)
  # region_data$method<-ifelse(region_data$method=="5. Bridge Gaps & Filter Short Surges", "e) Bridge Gaps & Filter Short Surges", region_data$method)
  methods <- levels(region_data$method)
  y_range <- c(min(region_data$reg.intensity, na.rm = TRUE) * 0.9,
               max(region_data$reg.intensity, na.rm = TRUE) * 1.1)
  method_plots <- list()
  
  for(i in seq_along(methods)) {
    
    plot_data <- region_data %>%
      dplyr::filter(method == methods[i])
    
    p <- ggplot(plot_data, aes(x = floor_date)) +
      # --- Shading with fill aesthetic for legend ---
      geom_rect(data = plot_data %>% dplyr::filter(post_surge_window) %>%
                  mutate(category = factor("Post-surge", levels = cat_levels_5p)),
                aes(xmin = floor_date - 3.5, xmax = floor_date + 3.5,
                    ymin = -Inf, ymax = Inf, fill = category), alpha = 0.4) +
      geom_rect(data = plot_data %>% dplyr::filter(pre_surge_window1) %>%
                  mutate(category = factor("4-8 weeks\npre-surge", levels = cat_levels_5p)),
                aes(xmin = floor_date - 3.5, xmax = floor_date + 3.5,
                    ymin = -Inf, ymax = Inf, fill = category), alpha = 0.4) +
      geom_rect(data = plot_data %>% dplyr::filter(pre_surge_window2) %>%
                  mutate(category = factor("0-4 weeks\npre-surge", levels = cat_levels_5p)),
                aes(xmin = floor_date - 3.5, xmax = floor_date + 3.5,
                    ymin = -Inf, ymax = Inf, fill = category), alpha = 0.4) +
      geom_rect(data = plot_data %>% dplyr::filter(is_surge) %>%
                  mutate(category = factor("Surge", levels = cat_levels_5p)),
                aes(xmin = floor_date - 3.5, xmax = floor_date + 3.5,
                    ymin = -Inf, ymax = Inf, fill = category), alpha = 0.4) +
      scale_fill_manual(name = "Surge Category", values = cat_colors_5p, drop = FALSE) +
      geom_hline(yintercept = 5, linetype = "dashed", color = "blue", alpha = 0.5, size = 0.5) +
      geom_line(aes(y = reg.intensity.original), color = "gray70", size = 0.4) +
      geom_line(aes(y = reg.intensity), color = "black", size = 1) +
      theme_minimal() +
      labs(x = NULL, y = NULL, subtitle = methods[i]) +
      theme(
        plot.subtitle = element_text(size = 10, hjust = 0),
        axis.text = element_text(size = 9),
        panel.grid.minor = element_blank(),
        plot.margin = margin(5, 5, 5, 5),
        legend.position = "none"
      ) +
      ylim(y_range)
    
    if(i == 1) {
      p <- p + ggtitle(region_name) +
        theme(plot.title = element_text(face = "bold", size = 14, hjust = 0))
    }
    
    method_plots[[i]] <- p
  }
  
  # --- Extract legend from the first panel (horizontal, bottom) ---
  legend_plot <- method_plots[[1]] +
    theme(legend.position = "bottom",
          legend.key = element_rect(color = "black", linewidth = 0.4)) +
    guides(fill = guide_legend(nrow = 1))
  legend_grob <- cowplot::get_legend(legend_plot)
  
  # --- Stack panels ---
  panel <- plot_grid(plotlist = method_plots, ncol = 1, align = "v")
  
  y_label <- ggdraw() + draw_label("Wastewater viral concentration (gene copies/mL)",
                                   angle = 90, size = 11, vjust = 1)
  panel_with_yaxis <- plot_grid(y_label, panel, ncol = 2, rel_widths = c(0.05, 1))
  
  # --- Attach legend below ---
  final_figure <- plot_grid(panel_with_yaxis, legend_grob,
                            ncol = 1, rel_heights = c(1, 0.04))
  print(final_figure)
  
   ggsave(filename = file.path(output_dir, paste0("surge_progression_", gsub(" ", "_", region_name), ".png")),
          plot = final_figure, width = 10, height = 12, dpi = 300)
}



# # ========================================
# # GROUPED BOXPLOT: CV BY REGION AND SURGE CATEGORY
# # ========================================
# 
# library(MetBrewer)
# 
# region_order <- sort(unique(ts_cropped$region))
# region_colors <- setNames(met.brewer("Renoir", n = length(region_order), type = "continuous"), region_order)
# 
# overall_threshold <- median(regional_thresholds$threshold_value, na.rm = TRUE)
# 
# grouped_boxplot <- ts_cropped %>%
#   dplyr::filter(!is.na(cv)) %>%
#   mutate(region = factor(region, levels = region_order)) %>%
#   ggplot(aes(x = surge_category, y = cv, fill = region)) +
#   geom_vline(xintercept = c(1.5, 2.5, 3.5, 4.5), color = "gray70", linewidth = 0.5) +
#   geom_hline(yintercept = overall_threshold, linetype = "dashed",
#              color = "blue", alpha = 0.7) +
#   geom_boxplot(position = position_dodge(width = 0.8),
#                alpha = 0.8, outlier.size = 0.8, outlier.alpha = 0.5) +
#   scale_fill_manual(values = region_colors, name = "Region") +
#   scale_x_discrete(labels = c("4-8 weeks pre-surge" = "4-8w\npre-surge",
#                               "0-4 weeks pre-surge" = "0-4w\npre-surge",
#                               "Surge" = "Surge",
#                               "Post-surge" = "Post-\nsurge",
#                               "Uncategorized" = "Uncategorized")) +
#   theme_minimal(base_size = 12) +
#   theme(
#     legend.position = "right",
#     axis.text.x = element_text(size = 10, face = "bold"),
#     panel.grid.major.x = element_blank(),
#     panel.grid.minor = element_blank()
#   ) +
#   labs(x = NULL, y = "CV") +
#   coord_cartesian(ylim = c(0, 7.5))
# 
# grouped_boxplot
# ggsave(filename = file.path(output_dir, "wastewater_CV_boxplot_all_regions.png"),
#       plot = grouped_boxplot, width = 12, height = 10, dpi = 300)

# ========================================
# SAVE DATA
# ========================================

# # Time series data - for kappa tests
# ww_cv_timeseries <- ww_cropped %>%
#   dplyr::select(floor_date, region, surge_category, cv)
# 
# write.csv(ww_cv_timeseries, file.path(output_dir, "ww_cv_timeseries_regional.csv"), row.names = FALSE)
# 
# # Upstate CV data for dual criteria analysis
# upstate_cv_export <- ts_cropped_r2 %>%
#   dplyr::filter(region == "Upstate") %>%
#   dplyr::select(floor_date, cv, surge_category, reg.intensity, reg.intensity.original) %>%
#   dplyr::rename(
#     cv_surge_category = surge_category,
#     ww_intensity = reg.intensity,
#     ww_intensity_original = reg.intensity.original
#   )
# 
# write.csv(upstate_cv_export, file.path(output_dir, "upstate_cv_surge_data.csv"), row.names = FALSE)
# 
# # Performance results — region
# ww_exclusion_results <- regional_diagnostics %>%
#   summarise(
#     method = "Wastewater CV",
#     criteria = "Original + Exclude surge/post-surge",
#     avg_sens = mean(sensitivity, na.rm = TRUE),
#     avg_spec = mean(specificity, na.rm = TRUE),
#     avg_ppv = mean(ppv, na.rm = TRUE),
#     avg_npv = mean(npv, na.rm = TRUE)
#   )
# 
# write.csv(ww_exclusion_results, file.path(output_dir, "ww_sens_spec.csv"), row.names = FALSE)
# 
# # Performance results — region2
# ww_exclusion_results_r2 <- regional_diagnostics_r2 %>%
#   summarise(
#     method = "Wastewater CV (Upstate/Downstate)",
#     criteria = "Original + Exclude surge/post-surge",
#     avg_sens = mean(sensitivity, na.rm = TRUE),
#     avg_spec = mean(specificity, na.rm = TRUE),
#     avg_ppv = mean(ppv, na.rm = TRUE),
#     avg_npv = mean(npv, na.rm = TRUE)
#   )
# 
# write.csv(ww_exclusion_results_r2, file.path(output_dir, "ww_sens_spec_r2.csv"), row.names = FALSE)
# 

# ========================================
# CV BY WEEK RELATIVE TO SURGE ONSET
# ========================================

downstate_regions <- c("Mid-Hudson", "Long Island", "New York City")

# Build relative week data for all individual regions in ts_cropped
all_regions <- unique(ts_cropped$region)

rel_week_list <- vector("list", length(all_regions))

for(k in seq_along(all_regions)) {
  
  rname <- all_regions[k]
  
  rd <- ts_cropped %>%
    dplyr::filter(region == rname) %>%
    dplyr::arrange(floor_date)
  
  surge_onsets <- rd %>%
    dplyr::mutate(prev_surge = dplyr::lag(is_surge, default = FALSE)) %>%
    dplyr::filter(is_surge & !prev_surge) %>%
    dplyr::pull(floor_date)
  
  surge_ends <- rd %>%
    dplyr::mutate(next_surge = dplyr::lead(is_surge, default = FALSE)) %>%
    dplyr::filter(is_surge & !next_surge) %>%
    dplyr::pull(floor_date)
  
  if(length(surge_onsets) == 0) next
  
  event_list <- vector("list", length(surge_onsets))
  
  for(i in seq_along(surge_onsets)) {
    onset <- surge_onsets[i]
    end   <- surge_ends[min(i, length(surge_ends))]
    
    pre_rows <- rd %>%
      dplyr::filter(floor_date < onset) %>%
      dplyr::arrange(dplyr::desc(floor_date)) %>%
      dplyr::slice(1:8)
    if(nrow(pre_rows) > 0) pre_rows <- pre_rows %>%
      dplyr::mutate(rel_week = -seq_len(dplyr::n()), phase = "Pre-surge")
    
    surge_rows <- rd %>%
      dplyr::filter(is_surge & floor_date >= onset) %>%
      dplyr::arrange(floor_date) %>%
      dplyr::slice(1:8)
    if(nrow(surge_rows) > 0) surge_rows <- surge_rows %>%
      dplyr::mutate(rel_week = seq(0, dplyr::n() - 1), phase = "Surge")
    
    post_rows <- rd %>%
      dplyr::filter(!is_surge & floor_date > end) %>%
      dplyr::arrange(floor_date) %>%
      dplyr::slice(1:8)
    if(nrow(post_rows) > 0) post_rows <- post_rows %>%
      dplyr::mutate(rel_week = seq(0, dplyr::n() - 1), phase = "Post-surge")
    
    event_list[[i]] <- dplyr::bind_rows(pre_rows, surge_rows, post_rows) %>%
      dplyr::mutate(surge_event = i, region = rname) %>%
      dplyr::select(region, surge_event, phase, rel_week, floor_date, cv)
  }
  
  rel_week_list[[k]] <- dplyr::bind_rows(event_list)
}

rel_week_data <- dplyr::bind_rows(rel_week_list) %>%
  dplyr::mutate(
    region_group = ifelse(region %in% downstate_regions, "Downstate", "Upstate")
  )

# ========================================
# PLOTS — loop over groupings + individual regions
# ========================================

# Define plot targets: named list of region vectors
plot_targets <- c(
  list(
    "Upstate"   = unique(rel_week_data$region[rel_week_data$region_group == "Upstate"]),
    "Downstate" = unique(rel_week_data$region[rel_week_data$region_group == "Downstate"])
  ),
  setNames(
    as.list(all_regions),
    all_regions
  )
)
plot_targets <- plot_targets[c("Upstate", "Downstate")]
for(plot_name in names(plot_targets)) {
  
  regions_in_plot <- plot_targets[[plot_name]]
  
  pd <- rel_week_data %>%
    dplyr::filter(region %in% regions_in_plot & !is.na(cv))
  
  if(nrow(pd) == 0) next
  
  max_surge_obs <- pd %>% dplyr::filter(phase == "Surge") %>%
    dplyr::pull(rel_week) %>% max(na.rm = TRUE)
  
  pd <- pd %>%
    dplyr::mutate(
      x_pos = dplyr::case_when(
        phase == "Pre-surge"  ~ rel_week,
        phase == "Surge"      ~ rel_week,
        phase == "Post-surge" ~ rel_week + max_surge_obs + 1
      ),
      fill_col = dplyr::case_when(
        phase == "Pre-surge"  ~ color_presurge_0_4,
        phase == "Surge"      ~ color_surge,
        phase == "Post-surge" ~ color_postsurge
      )
    )
  
  x_levels <- sort(unique(pd$x_pos))
  x_labels <- setNames(as.character(x_levels), as.character(x_levels))
  # After computing x_levels and x_labels, relabel post-surge ticks
  post_surge_positions <- sort(unique(pd$x_pos[pd$phase == "Post-surge"]))
  for(j in seq_along(post_surge_positions)) {
    x_labels[as.character(post_surge_positions[j])] <- as.character(j)
  }
  
  n_per_pos <- pd %>%
    dplyr::group_by(x_pos) %>%
    dplyr::summarise(n = dplyr::n(), .groups = "drop")
  
  phase_labels <- data.frame(
    x_pos = c(mean(pd$x_pos[pd$phase == "Pre-surge"]),
              mean(pd$x_pos[pd$phase == "Surge"]),
              mean(pd$x_pos[pd$phase == "Post-surge"])),
    label = c("Pre-surge", "Surge", "Post-surge"),
    col   = c(color_presurge_0_4, color_surge, color_postsurge)
  )
  
  pre_boundary  <- which(x_levels == 0) - 0.5
  post_boundary <- which(x_levels == max_surge_obs + 1) - 0.5
  
  median_line <- pd %>%
    dplyr::group_by(x_pos) %>%
    dplyr::summarise(med_cv = median(cv, na.rm = TRUE), .groups = "drop") %>%
    dplyr::arrange(x_pos) %>%
    dplyr::mutate(x_num = as.numeric(factor(x_pos, levels = sort(unique(x_pos)))))
  
  loess_fit <- loess(med_cv ~ x_num, data = median_line, span = 0.25)
  median_line$smoothed <- predict(loess_fit)
  
  fig <- ggplot(pd, aes(x = factor(x_pos), y = cv, fill = fill_col)) +
    geom_vline(xintercept = c(pre_boundary, post_boundary),
               color = "gray50", linewidth = 0.6, linetype = "dashed") +
    geom_boxplot(alpha = 0.7, outlier.shape = NA, color = "gray30") +
    # stat_summary(fun = mean, geom = "point", shape = 23, size = 2.5, fill = "white") +
    # geom_smooth(aes(x = as.numeric(factor(x_pos)), y = cv),
    #             method = "loess", span = 0.2, se = FALSE,
    #             color = "black", fill = "gray80", alpha = 0.4,
    #             linewidth = 0.8, inherit.aes = FALSE) +
    #stat_summary(fun = median, geom = "point", shape = 23, size = 2.5, fill = "white") +
    geom_line(data = median_line,
              aes(x = factor(x_pos), y = smoothed, group = 1),
              color = "black", linewidth = 0.8, linetype= "dashed", inherit.aes = FALSE) +
    
     annotate("text",
             x = sapply(phase_labels$x_pos, function(p) which.min(abs(x_levels - p))),
             y = Inf, label = phase_labels$label,
             vjust = 1.5, fontface = "bold", size = 3.5, color = phase_labels$col) +
    scale_fill_identity() +
    scale_x_discrete(labels = x_labels) +
    theme_minimal(base_size = 11) +
    theme(
      axis.ticks.x = element_blank(),
      panel.grid.minor = element_blank(),
      panel.grid.major.x = element_blank(),
      plot.title = element_text(size = 13, face = "bold", hjust = 0.5)
    ) +
   labs(x = "Weekly distribution relative to surge", y = "CV",
              title = NULL)+
    
  coord_cartesian(ylim = c(0.5, 3)) 
  
  print(fig)
  
  ggsave(
    filename = file.path(output_dir, paste0("cv_by_rel_week_", gsub(" ", "_", plot_name), ".png")),
    plot = fig, width = 12, height = 6, dpi = 300
  )
}



#===============================================================================
# ========================================
# CV STATISTICAL ANALYSIS
# ========================================

# Prepare CV data from ww_processed (all 12 regions)
cv_data_all <- ww_processed %>%
  dplyr::mutate(analysis_category = as.character(surge_category)) %>%
  dplyr::filter(!is.na(analysis_category) & !is.na(cv))

# Adjacent category pairs to test
adjacent_comparisons <- list(
  c("Uncategorized", "4-8 weeks pre-surge"),
  c("4-8 weeks pre-surge", "0-4 weeks pre-surge"),
  c("0-4 weeks pre-surge", "Surge"),
  c("Surge", "Post-surge"),
  c("Post-surge", "Uncategorized")
)

# ========================================
# RUN CV TESTS
# ========================================

# Define the three groupings to test
test_groups <- list(
  list(label = "ALL REGIONS", suffix = "all_regions",
       data = cv_data_all %>% dplyr::filter(!region %in% c("Upstate", "Downstate"))),
  list(label = "UPSTATE", suffix = "upstate",
       data = cv_data_all %>% dplyr::filter(region == "Upstate")),
  list(label = "DOWNSTATE", suffix = "downstate",
       data = cv_data_all %>% dplyr::filter(region == "Downstate"))
)

for(grp in test_groups) {
  
  cat(paste0("\n=== STATISTICAL TESTS: ", grp$label, " ===\n"))
  
  # Kruskal-Wallis omnibus test
  kw <- kruskal.test(cv ~ analysis_category, data = grp$data)
  cat("\nKruskal-Wallis Test:\n")
  print(kw)
  
  if(kw$p.value >= 0.05) {
    cat("Not significant — skipping pairwise tests.\n")
    next
  }
  
  # Adjacent category comparisons
  adj_results <- data.frame()
  for(i in 1:length(adjacent_comparisons)) {
    cat1 <- adjacent_comparisons[[i]][1]
    cat2 <- adjacent_comparisons[[i]][2]
    
    d1 <- grp$data %>% dplyr::filter(analysis_category == cat1) %>% dplyr::pull(cv)
    d2 <- grp$data %>% dplyr::filter(analysis_category == cat2) %>% dplyr::pull(cv)
    
    if(length(d1) > 1 & length(d2) > 1) {
      wt <- wilcox.test(d1, d2)
      adj_results <- rbind(adj_results, data.frame(
        group1 = cat1, group2 = cat2,
        n1 = length(d1), n2 = length(d2),
        median1 = round(median(d1, na.rm = TRUE), 3),
        median2 = round(median(d2, na.rm = TRUE), 3),
        p.value = wt$p.value, stringsAsFactors = FALSE
      ))
    }
  }
  adj_results$p.adj <- p.adjust(adj_results$p.value, method = "bonferroni")
  
  adj_gt <- adj_results %>%
    dplyr::mutate(
      p.value.num = p.value, p.adj.num = p.adj,
      p.value = format.pval(p.value, digits = 3),
      p.adj = format.pval(p.adj, digits = 3)
    ) %>%
    gt() %>%
    tab_header(title = paste("Adjacent Category CV Comparisons -", grp$label),
               subtitle = "Sequential pairwise Wilcoxon tests") %>%
    cols_label(group1 = "Category 1", group2 = "Category 2",
               n1 = "n\u2081 (weeks)", n2 = "n\u2082 (weeks)",
               median1 = "Median\u2081", median2 = "Median\u2082",
               p.value = "p-value", p.adj = "Adjusted p") %>%
    tab_style(style = cell_fill(color = "#90EE90"),
              locations = cells_body(columns = p.adj, rows = p.adj.num < 0.05)) %>%
    tab_style(style = cell_fill(color = "#FFE4B5"),
              locations = cells_body(columns = p.adj, rows = p.adj.num >= 0.05 & p.adj.num < 0.1)) %>%
    cols_hide(columns = c(p.value.num, p.adj.num))
  
  print(adj_gt)
  save_gt_as_png(adj_gt, file.path(output_dir, paste0("CV_adjacent_comparisons_", grp$suffix, ".png")))
  
  # 0-4 weeks pre-surge vs all others
  ref_cat <- "0-4 weeks pre-surge"
  other_cats <- grp$data %>% 
    dplyr::filter(analysis_category != ref_cat) %>% 
    dplyr::pull(analysis_category) %>% 
    unique()
  ref_data <- grp$data %>% dplyr::filter(analysis_category == ref_cat) %>% dplyr::pull(cv)
  
  comp_results <- data.frame()
  for(i in 1:length(other_cats)) {
    comp_data <- grp$data %>% dplyr::filter(analysis_category == other_cats[i]) %>% dplyr::pull(cv)
    if(length(ref_data) > 1 & length(comp_data) > 1) {
      wt <- wilcox.test(ref_data, comp_data)
      comp_results <- rbind(comp_results, data.frame(
        comparison = other_cats[i], n_comp = length(comp_data),
        median_ref = round(median(ref_data, na.rm = TRUE), 3),
        median_comp = round(median(comp_data, na.rm = TRUE), 3),
        p.value = wt$p.value, stringsAsFactors = FALSE
      ))
    }
  }
  comp_results$p.adj <- p.adjust(comp_results$p.value, method = "bonferroni")
  
  comp_gt <- comp_results %>%
    dplyr::mutate(
      p.value.num = p.value, p.adj.num = p.adj,
      p.value = format.pval(p.value, digits = 3),
      p.adj = format.pval(p.adj, digits = 3)
    ) %>%
    gt() %>%
    tab_header(title = paste("CV Comparisons -", grp$label),
               subtitle = paste0("All groups vs '0-4 weeks pre-surge' (n=", length(ref_data), " weeks)")) %>%
    cols_label(comparison = "Comparison Group", n_comp = "n (weeks)",
               median_ref = "Median 0-4wk pre", median_comp = "Median comparison",
               p.value = "p-value", p.adj = "Adjusted p") %>%
    tab_style(style = cell_fill(color = "#90EE90"),
              locations = cells_body(columns = p.adj, rows = p.adj.num < 0.05)) %>%
    tab_style(style = cell_fill(color = "#FFE4B5"),
              locations = cells_body(columns = p.adj, rows = p.adj.num >= 0.05 & p.adj.num < 0.1)) %>%
    cols_hide(columns = c(p.value.num, p.adj.num))
  
  print(comp_gt)
  #save_gt_as_png(comp_gt, file.path(output_dir, paste0("CV_vs_presurge_", grp$suffix, ".png")))
}



# # ========================================
# # FIGURE: CV TIME SERIES WITH TP (GREEN) AND FP (RED)
# # ========================================
# 
# surge_end_plot_data <- dplyr::bind_rows(
#   ts_cropped %>%
#     dplyr::left_join(surge_upper_thresh %>% dplyr::select(region, surge_end_threshold), by = "region"),
#   ts_cropped_r2 %>%
#     dplyr::left_join(surge_upper_thresh_r2 %>% dplyr::select(region, surge_end_threshold), by = "region")
# ) %>%
#   dplyr::filter(!is.na(cv)) %>%
#   dplyr::mutate(
#     is_post_surge   = (surge_category == "Post-surge"),
#     test_positive   = cv < surge_end_threshold & !is_post_surge,
#     actual_positive = surge_ending_nearby,
#     is_TP = test_positive & actual_positive,
#     is_FP = test_positive & !actual_positive
#   )
# 
# for(region_name in unique(surge_end_plot_data$region)) {
#   
#   rd <- surge_end_plot_data %>% dplyr::filter(region == region_name)
#   threshold_val <- rd$surge_end_threshold[1]
#   
#   tp_points <- rd %>% dplyr::filter(is_TP)
#   fp_points <- rd %>% dplyr::filter(is_FP)
#   
#   p1 <- ggplot(rd, aes(x = floor_date)) +
#     geom_rect(data = rd %>% dplyr::filter(surge_category == "Post-surge"),
#               aes(xmin = floor_date - 3.5, xmax = floor_date + 3.5, ymin = -Inf, ymax = Inf),
#               fill = color_postsurge, alpha = 0.4) +
#     geom_rect(data = rd %>% dplyr::filter(surge_category == "4-8 weeks pre-surge"),
#               aes(xmin = floor_date - 3.5, xmax = floor_date + 3.5, ymin = -Inf, ymax = Inf),
#               fill = color_presurge_4_8, alpha = 0.4) +
#     geom_rect(data = rd %>% dplyr::filter(surge_category == "0-4 weeks pre-surge"),
#               aes(xmin = floor_date - 3.5, xmax = floor_date + 3.5, ymin = -Inf, ymax = Inf),
#               fill = color_presurge_0_4, alpha = 0.4) +
#     geom_rect(data = rd %>% dplyr::filter(surge_category == "Surge"),
#               aes(xmin = floor_date - 3.5, xmax = floor_date + 3.5, ymin = -Inf, ymax = Inf),
#               fill = color_surge, alpha = 0.4) +
#     geom_line(aes(y = reg.intensity.original), color = "gray70", size = 0.4) +
#     geom_line(aes(y = reg.intensity), color = "black", size = 1) +
#     scale_x_date(date_labels = "%Y-%m", date_breaks = "3 months",
#                  limits = c(analysis_start_date, analysis_end_date), expand = c(0, 0)) +
#     theme_minimal() +
#     theme(axis.text.x = element_blank(),
#           axis.title.x = element_blank()) +
#     labs(y = "Wastewater Concentration",
#          title = paste0(region_name, " — Surge-End Detection"),
#          subtitle = paste0("Threshold: 50th pctl surge CV = ", round(threshold_val, 3)))
#   
#   p2 <- ggplot(rd, aes(x = floor_date)) +
#     geom_rect(data = rd %>% dplyr::filter(surge_category == "Post-surge"),
#               aes(xmin = floor_date - 3.5, xmax = floor_date + 3.5, ymin = -Inf, ymax = Inf),
#               fill = color_postsurge, alpha = 0.4) +
#     geom_rect(data = rd %>% dplyr::filter(surge_category == "4-8 weeks pre-surge"),
#               aes(xmin = floor_date - 3.5, xmax = floor_date + 3.5, ymin = -Inf, ymax = Inf),
#               fill = color_presurge_4_8, alpha = 0.4) +
#     geom_rect(data = rd %>% dplyr::filter(surge_category == "0-4 weeks pre-surge"),
#               aes(xmin = floor_date - 3.5, xmax = floor_date + 3.5, ymin = -Inf, ymax = Inf),
#               fill = color_presurge_0_4, alpha = 0.4) +
#     geom_rect(data = rd %>% dplyr::filter(surge_category == "Surge"),
#               aes(xmin = floor_date - 3.5, xmax = floor_date + 3.5, ymin = -Inf, ymax = Inf),
#               fill = color_surge, alpha = 0.4) +
#     geom_hline(yintercept = threshold_val, linetype = "dashed", color = "darkgreen", alpha = 0.7) +
#     geom_line(aes(y = cv), color = "black", size = 1) +
#     geom_point(data = tp_points, aes(y = cv),
#                color = "green3", size = 3, shape = 16, alpha = 0.8) +
#     geom_point(data = fp_points, aes(y = cv),
#                color = "red", size = 3, shape = 16, alpha = 0.8) +
#     scale_x_date(date_labels = "%Y-%m", date_breaks = "3 months",
#                  limits = c(analysis_start_date, analysis_end_date), expand = c(0, 0)) +
#     theme_minimal() +
#     theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 8),
#           axis.title.x = element_blank()) +
#     labs(y = "CV (green = TP, red = FP)")
#   
#   plot <- p1 / p2 + plot_layout(heights = c(1, 1))
#   print(plot)
#   
#   # ggsave(filename = file.path(output_dir, paste0("surge_end_TP_FP_", gsub(" ", "_", region_name), ".png")),
#   #        plot = plot, width = 10, height = 8, dpi = 300)
# }
# 
