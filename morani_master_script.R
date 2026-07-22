library(tidyverse)
library(zoo)
library(patchwork)
library(lubridate)
library(gt)
library(spdep)
library(sf)
library(sp)

# ========================================
# ANALYSIS OF STATEWIDE MORAN'S I (CASES)
# ========================================

setwd("~/SU/R/variance/paper_scripts/v2_scripts")

# Helper: save gt table as PNG
save_gt_as_png <- function(gt_table, filename, width = 10, height = 4) {
  ggsave(filename = filename, plot = gt::as_gtable(gt_table),
         width = width, height = height, dpi = 300, bg = "white")
}

ts_morans <- read.csv("morans_i_statewide2.csv")
ts_morans$floor_date <- as.Date(ts_morans$floor_date)

# ========================================
# PARAMETERS
# ========================================

analysis_start_date <- as.Date("2022-04-01")
analysis_end_date <- as.Date("2024-12-31")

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

# Moran's I diagnostic parameters
morans_percentile_threshold <- 0.25
slope_window <- 3

# k value (must match data prep)
k_neighbors <- 4

surge_end_window_start <- 0
surge_end_window_end   <- 4

# Colors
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

output_dir <- "C:/Users/ejmoran/OneDrive - Syracuse University/Documents/SU/R/variance/Paper_scripts/v2_scripts/morani_figs"

# ========================================
# RUN SURGE DETECTION
# ========================================

source("C:/Users/ejmoran/OneDrive - Syracuse University/Documents/SU/R/variance/Paper_scripts/v2_scripts/morans_i_surge_detection.R")

# ========================================
# MORAN'S I THRESHOLD (0-4 week pre-surge)
# ========================================

morans_threshold <- ts_cropped %>%
  dplyr::filter(surge_category == "0-4 weeks pre-surge" & !is.na(I_smoothed)) %>%
  dplyr::summarise(
    threshold_value = quantile(I_smoothed, morans_percentile_threshold, na.rm = TRUE),
    .groups = "drop"
  )

thresh_val <- morans_threshold$threshold_value

print(paste("Moran's I threshold (", morans_percentile_threshold * 100,
            "th percentile of 0-4wk pre-surge):", round(thresh_val, 3)))

# ========================================
# ADD MORAN'S I SLOPE TO ts_cropped
# ========================================

ts_cropped <- ts_cropped %>%
  dplyr::arrange(floor_date) %>%
  dplyr::mutate(
    morans_slope = zoo::rollapply(
      I_smoothed,
      width = slope_window,
      FUN = function(y) {
        if(length(y) < 3 | sum(!is.na(y)) < 3) return(NA)
        coef(lm(y ~ seq_along(y)))[2]
      },
      align = "right",
      fill = NA
    ),
    is_surge_or_postsurge = surge_category %in% c("Surge", "Post-surge")
  )

# ========================================
# DIAGNOSTIC 1: MORAN'S I >= THRESHOLD
# ========================================

diag1 <- ts_cropped %>%
  dplyr::filter(!is.na(I_smoothed)) %>%
  dplyr::mutate(
    test_positive = I_smoothed >= thresh_val & !is_surge_or_postsurge,
    actual_presurge = (surge_category == "0-4 weeks pre-surge")
  ) %>%
  dplyr::summarise(
    TP = sum(test_positive & actual_presurge, na.rm = TRUE),
    FP = sum(test_positive & !actual_presurge, na.rm = TRUE),
    TN = sum(!test_positive & !actual_presurge, na.rm = TRUE),
    FN = sum(!test_positive & actual_presurge, na.rm = TRUE)
  ) %>%
  dplyr::mutate(
    sensitivity = ifelse((TP + FN) > 0, TP / (TP + FN), NA),
    specificity = ifelse((TN + FP) > 0, TN / (TN + FP), NA),
    ppv = ifelse((TP + FP) > 0, TP / (TP + FP), NA),
    npv = ifelse((TN + FN) > 0, TN / (TN + FN), NA)
  )

diag1_table <- diag1 %>%
  dplyr::summarise(
    criteria = paste0("Moran's I >= ", round(thresh_val, 3), " + Exclude surge/post-surge"),
    avg_sens = sensitivity, avg_spec = specificity,
    avg_ppv = ppv, avg_npv = npv
  ) %>%
  gt::gt() %>%
  gt::fmt_percent(columns = c(avg_sens, avg_spec, avg_ppv, avg_npv), decimals = 1) %>%
  gt::cols_label(criteria = "Criteria", avg_sens = "Sensitivity",
                 avg_spec = "Specificity", avg_ppv = "PPV", avg_npv = "NPV") %>%
  gt::tab_header(
    title = md(paste0("**Pre-Surge Detection: Moran's I (k=", k_neighbors, ")**")),
    subtitle = "Threshold + exclude surge/post-surge"
  ) %>%
  gt::tab_options(table.font.size = px(12), heading.title.font.size = px(14),
                  heading.subtitle.font.size = px(12))

print(diag1_table)

# ========================================
# DIAGNOSTIC 2: MORAN'S I + SLOPE FILTER
# ========================================

diag2 <- ts_cropped %>%
  dplyr::filter(!is.na(I_smoothed) & !is.na(morans_slope)) %>%
  dplyr::mutate(
    test_positive = I_smoothed >= thresh_val & morans_slope > 0 & !is_surge_or_postsurge,
    actual_presurge = (surge_category == "0-4 weeks pre-surge")
  ) %>%
  dplyr::summarise(
    TP = sum(test_positive & actual_presurge, na.rm = TRUE),
    FP = sum(test_positive & !actual_presurge, na.rm = TRUE),
    TN = sum(!test_positive & !actual_presurge, na.rm = TRUE),
    FN = sum(!test_positive & actual_presurge, na.rm = TRUE)
  ) %>%
  dplyr::mutate(
    sensitivity = ifelse((TP + FN) > 0, TP / (TP + FN), NA),
    specificity = ifelse((TN + FP) > 0, TN / (TN + FP), NA),
    ppv = ifelse((TP + FP) > 0, TP / (TP + FP), NA),
    npv = ifelse((TN + FN) > 0, TN / (TN + FN), NA)
  )

diag2_table <- diag2 %>%
  dplyr::summarise(
    criteria = paste0("Moran's I >= ", round(thresh_val, 3),
                      " + positive slope + Exclude surge/post-surge"),
    avg_sens = sensitivity, avg_spec = specificity,
    avg_ppv = ppv, avg_npv = npv
  ) %>%
  gt::gt() %>%
  gt::fmt_percent(columns = c(avg_sens, avg_spec, avg_ppv, avg_npv), decimals = 1) %>%
  gt::cols_label(criteria = "Criteria", avg_sens = "Sensitivity",
                 avg_spec = "Specificity", avg_ppv = "PPV", avg_npv = "NPV") %>%
  gt::tab_header(
    title = md(paste0("**Pre-Surge Detection: Moran's I + Slope (k=", k_neighbors, ")**")),
    subtitle = "Threshold + positive 3-week slope + exclude surge/post-surge"
  ) %>%
  gt::tab_options(table.font.size = px(12), heading.title.font.size = px(14),
                  heading.subtitle.font.size = px(12))

print(diag2_table)

# ========================================
# DIAGNOSTIC 3: EITHER PRE-SURGE WINDOW (0-8 weeks)
# ========================================

thresh_both <- ts_cropped %>%
  dplyr::filter(surge_category %in% c("0-4 weeks pre-surge", "4-8 weeks pre-surge") & !is.na(I_smoothed)) %>%
  dplyr::summarise(threshold_value_both = quantile(I_smoothed, morans_percentile_threshold, na.rm = TRUE))

diag3 <- ts_cropped %>%
  dplyr::filter(!is.na(I_smoothed)) %>%
  dplyr::mutate(
    test_positive = I_smoothed >= thresh_both$threshold_value_both & !is_surge_or_postsurge,
    actual_presurge = surge_category %in% c("0-4 weeks pre-surge", "4-8 weeks pre-surge")
  ) %>%
  dplyr::summarise(
    TP = sum(test_positive & actual_presurge, na.rm = TRUE),
    FP = sum(test_positive & !actual_presurge, na.rm = TRUE),
    TN = sum(!test_positive & !actual_presurge, na.rm = TRUE),
    FN = sum(!test_positive & actual_presurge, na.rm = TRUE)
  ) %>%
  dplyr::mutate(
    sensitivity = ifelse((TP + FN) > 0, TP / (TP + FN), NA),
    specificity = ifelse((TN + FP) > 0, TN / (TN + FP), NA),
    ppv = ifelse((TP + FP) > 0, TP / (TP + FP), NA),
    npv = ifelse((TN + FN) > 0, TN / (TN + FN), NA)
  )

diag3_table <- diag3 %>%
  dplyr::summarise(
    criteria = paste0("Moran's I >= ", round(thresh_both$threshold_value_both, 3),
                      " + Exclude surge/post-surge (0-8 wk pre-surge)"),
    avg_sens = sensitivity, avg_spec = specificity,
    avg_ppv = ppv, avg_npv = npv
  ) %>%
  gt::gt() %>%
  gt::fmt_percent(columns = c(avg_sens, avg_spec, avg_ppv, avg_npv), decimals = 1) %>%
  gt::cols_label(criteria = "Criteria", avg_sens = "Sensitivity",
                 avg_spec = "Specificity", avg_ppv = "PPV", avg_npv = "NPV") %>%
  gt::tab_header(
    title = md(paste0("**Pre-Surge Detection: Moran's I (k=", k_neighbors, ")**")),
    subtitle = "Either pre-surge window (0-8 weeks)"
  ) %>%
  gt::tab_options(table.font.size = px(12), heading.title.font.size = px(14),
                  heading.subtitle.font.size = px(12))

print(diag3_table)

# ========================================
# DIAGNOSTIC 4: BY YEAR
# ========================================

diag4 <- ts_cropped %>%
  dplyr::filter(!is.na(I_smoothed)) %>%
  dplyr::mutate(
    year = year(floor_date),
    test_positive = I_smoothed >= thresh_val & !is_surge_or_postsurge,
    actual_presurge = (surge_category == "0-4 weeks pre-surge")
  ) %>%
  dplyr::group_by(year) %>%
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

diag4_summary <- diag4 %>%
  dplyr::select(year, sensitivity, specificity, ppv, npv) %>%
  dplyr::rename(avg_sens = sensitivity, avg_spec = specificity,
                avg_ppv = ppv, avg_npv = npv)

diag4_table <- diag4_summary %>%
  gt::gt() %>%
  gt::fmt_percent(columns = c(avg_sens, avg_spec, avg_ppv, avg_npv), decimals = 1) %>%
  gt::cols_label(year = "Year", avg_sens = "Sensitivity",
                 avg_spec = "Specificity", avg_ppv = "PPV", avg_npv = "NPV") %>%
  gt::tab_header(
    title = md(paste0("**Pre-Surge Detection by Year: Moran's I (k=", k_neighbors, ")**")),
    subtitle = "Statewide analysis per year"
  ) %>%
  gt::tab_options(table.font.size = px(12), heading.title.font.size = px(14),
                  heading.subtitle.font.size = px(12))

print(diag4_table)

# ========================================
# MORAN'S I SURGE-END DIAGNOSTICS
# ========================================

# ========================================
# SURGE-END THRESHOLD: 50th PERCENTILE OF SURGE I_smoothed
# ========================================

surge_upper_thresh <- ts_cropped %>%
  dplyr::filter(surge_category == "Surge" & !is.na(I_smoothed)) %>%
  dplyr::summarise(
    surge_end_threshold = quantile(I_smoothed, 0.50, na.rm = TRUE),
    n_surge_weeks       = n(),
    mean_I_surge        = mean(I_smoothed, na.rm = TRUE)
  )

surge_end_thresh_val <- surge_upper_thresh$surge_end_threshold

# ========================================
# FLAG SURGE END DATES + "SURGE ENDING NEARBY"
# ========================================

ts_cropped <- ts_cropped %>%
  dplyr::arrange(floor_date) %>%
  dplyr::mutate(
    is_surge_flag  = (surge_category == "Surge"),
    next_not_surge = dplyr::lead(is_surge_flag, default = FALSE) == FALSE,
    surge_end_date = dplyr::if_else(is_surge_flag & next_not_surge, floor_date, as.Date(NA))
  )

ts_cropped <- ts_cropped %>%
  dplyr::arrange(floor_date) %>%
  dplyr::mutate(
    surge_ending_nearby = purrr::map_lgl(floor_date, function(fd) {
      end_dates <- surge_end_date[!is.na(surge_end_date)]
      any(end_dates >= fd + (surge_end_window_start * 7) &
            end_dates <= fd + (surge_end_window_end * 7))
    })
  )

# ========================================
# DIAGNOSTIC 5: WEEK-LEVEL SURGE-END DETECTION
# ========================================

diag5 <- ts_cropped %>%
  dplyr::filter(!is.na(I_smoothed) & surge_category != "Post-surge") %>%
  dplyr::mutate(
    test_positive   = I_smoothed < surge_end_thresh_val,
    actual_positive = surge_ending_nearby
  ) %>%
  dplyr::summarise(
    TP = sum(test_positive & actual_positive, na.rm = TRUE),
    FP = sum(test_positive & !actual_positive, na.rm = TRUE),
    TN = sum(!test_positive & !actual_positive, na.rm = TRUE),
    FN = sum(!test_positive & actual_positive, na.rm = TRUE)
  ) %>%
  dplyr::mutate(
    sensitivity = ifelse((TP + FN) > 0, TP / (TP + FN), NA),
    specificity = ifelse((TN + FP) > 0, TN / (TN + FP), NA),
    ppv         = ifelse((TP + FP) > 0, TP / (TP + FP), NA),
    npv         = ifelse((TN + FN) > 0, TN / (TN + FN), NA)
  )

diag5_table <- diag5 %>%
  dplyr::summarise(
    criteria = paste0("Moran's I < ", round(surge_end_thresh_val, 3), " (excl. post-surge)"),
    avg_sens = sensitivity, avg_spec = specificity,
    avg_ppv = ppv, avg_npv = npv
  ) %>%
  gt::gt() %>%
  gt::fmt_percent(columns = c(avg_sens, avg_spec, avg_ppv, avg_npv), decimals = 1) %>%
  gt::cols_label(criteria = "Criteria", avg_sens = "Sensitivity",
                 avg_spec = "Specificity", avg_ppv = "PPV", avg_npv = "NPV") %>%
  gt::tab_header(
    title = md(paste0("**Surge-End Detection: Moran's I (k=", k_neighbors, ")**")),
    subtitle = "I below 50th percentile of surge-category I \u2014 excludes post-surge weeks"
  ) %>%
  gt::tab_options(table.font.size = px(12), heading.title.font.size = px(14),
                  heading.subtitle.font.size = px(12))

print(diag5_table)

# ========================================
# DIAGNOSTIC 6: EVENT-LEVEL SURGE-END DETECTION
# ========================================

ts_surge_events <- ts_cropped %>%
  dplyr::arrange(floor_date) %>%
  dplyr::mutate(
    surge_block = cumsum(!is_surge_flag & dplyr::lag(is_surge_flag, default = FALSE)) +
      is_surge_flag * cumsum(is_surge_flag & !dplyr::lag(is_surge_flag, default = FALSE))
  )

surge_events <- ts_surge_events %>%
  dplyr::filter(is_surge_flag) %>%
  dplyr::group_by(surge_block) %>%
  dplyr::arrange(floor_date) %>%
  dplyr::mutate(
    weeks_from_end = as.numeric(dplyr::n() - dplyr::row_number()),
    in_final_window = (weeks_from_end >= surge_end_window_start &
                         weeks_from_end <= surge_end_window_end),
    signal_fired = I_smoothed < surge_end_thresh_val
  ) %>%
  dplyr::ungroup()

event_summary_surge_end <- surge_events %>%
  dplyr::filter(in_final_window & !is.na(I_smoothed)) %>%
  dplyr::group_by(surge_block) %>%
  dplyr::summarise(
    surge_start    = min(floor_date),
    surge_end      = max(floor_date),
    surge_duration = dplyr::n(),
    signal_fired   = any(signal_fired, na.rm = TRUE),
    n_weeks_fired  = sum(signal_fired, na.rm = TRUE),
    n_final_weeks  = dplyr::n(),
    .groups = "drop"
  )

summary_event_surge_end <- event_summary_surge_end %>%
  dplyr::summarise(
    criteria           = "I < 50th pctl surge I fires in final 0-4 wks",
    total_surges       = dplyr::n(),
    total_detected     = sum(signal_fired),
    total_missed       = sum(!signal_fired),
    avg_detection_rate = mean(signal_fired, na.rm = TRUE)
  )

diag6_table <- summary_event_surge_end %>%
  gt::gt() %>%
  gt::fmt_percent(columns = avg_detection_rate, decimals = 1) %>%
  gt::cols_label(
    criteria           = "Criteria",
    total_surges       = "Total Surges",
    total_detected     = "Detected",
    total_missed       = "Missed",
    avg_detection_rate = "Detection Rate"
  ) %>%
  gt::tab_header(
    title = md(paste0("**Event-Level Surge-End Detection: Moran's I (k=", k_neighbors, ")**")),
    subtitle = "Did I signal fire at least once in the final 0-4 weeks of each surge?"
  ) %>%
  gt::tab_options(table.font.size = px(12), heading.title.font.size = px(14),
                  heading.subtitle.font.size = px(12))

print(diag6_table)

# ========================================
# DIAGNOSTIC 7: EVENT-LEVEL PRE-SURGE DETECTION (0-4 WEEKS)
# ========================================

surge_onsets_d7 <- ts_cropped %>%
  dplyr::arrange(floor_date) %>%
  dplyr::mutate(
    surge_onset = is_surge_flag & !dplyr::lag(is_surge_flag, default = FALSE)
  ) %>%
  dplyr::filter(surge_onset)

event_list_presurge <- vector("list", nrow(surge_onsets_d7))

for(i in seq_len(nrow(surge_onsets_d7))) {
  onset_date <- surge_onsets_d7$floor_date[i]
  
  pre_window <- ts_cropped %>%
    dplyr::filter(
      floor_date < onset_date &
        !surge_category %in% c("Surge", "Post-surge") &
        !is.na(I_smoothed)
    ) %>%
    dplyr::arrange(dplyr::desc(floor_date)) %>%
    dplyr::slice(1:presurge_window2_end)
  
  signal_fired <- any(pre_window$I_smoothed >= thresh_val, na.rm = TRUE)
  n_weeks      <- nrow(pre_window)
  n_fired      <- sum(pre_window$I_smoothed >= thresh_val, na.rm = TRUE)
  
  event_list_presurge[[i]] <- data.frame(
    surge_onset   = onset_date,
    n_pre_weeks   = n_weeks,
    n_weeks_fired = n_fired,
    signal_fired  = signal_fired,
    stringsAsFactors = FALSE
  )
}

presurge_events <- dplyr::bind_rows(event_list_presurge)

summary_presurge_event <- presurge_events %>%
  dplyr::summarise(
    criteria           = "I >= threshold fires in 0-4 wks before surge onset",
    total_surges       = dplyr::n(),
    total_detected     = sum(signal_fired),
    total_missed       = sum(!signal_fired),
    avg_detection_rate = mean(signal_fired, na.rm = TRUE)
  )

diag7_table <- summary_presurge_event %>%
  gt::gt() %>%
  gt::fmt_percent(columns = avg_detection_rate, decimals = 1) %>%
  gt::cols_label(
    criteria           = "Criteria",
    total_surges       = "Total Surges",
    total_detected     = "Detected",
    total_missed       = "Missed",
    avg_detection_rate = "Detection Rate"
  ) %>%
  gt::tab_header(
    title = md(paste0("**Event-Level Pre-Surge Detection: Moran's I (k=", k_neighbors, ")**")),
    subtitle = "Did I signal fire at least once in the 0-4 weeks before each surge?"
  ) %>%
  gt::tab_options(table.font.size = px(12), heading.title.font.size = px(14),
                  heading.subtitle.font.size = px(12))

print(diag7_table)

# ========================================
# COMBINED PERFORMANCE TABLE (MORAN'S I)
# ========================================

row_presurge_04 <- data.frame(
  signal = "Pre-surge (0\u20134 wk)",
  sensitivity = diag1$sensitivity,
  specificity = diag1$specificity,
  ppv = diag1$ppv,
  npv = diag1$npv
)

row_presurge_04_yr <- diag4 %>%
  dplyr::select(year, sensitivity, specificity, ppv, npv) %>%
  dplyr::mutate(signal = paste0("    ", year))

row_presurge_08 <- data.frame(
  signal = "Pre-surge (0\u20138 wk)",
  sensitivity = diag3$sensitivity,
  specificity = diag3$specificity,
  ppv = diag3$ppv,
  npv = diag3$npv
)

row_surge_end <- data.frame(
  signal = "Surge-end (0\u20134 wk)",
  sensitivity = diag5$sensitivity,
  specificity = diag5$specificity,
  ppv = diag5$ppv,
  npv = diag5$npv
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

event_level_data <- dplyr::bind_rows(
  summary_presurge_event %>%
    dplyr::mutate(signal = "Pre-surge (0\u20134 wk)") %>%
    dplyr::select(signal, detection_rate = avg_detection_rate,
                  total_surges, total_detected, total_missed),
  summary_event_surge_end %>%
    dplyr::mutate(signal = "Surge-end (0\u20134 wk)") %>%
    dplyr::select(signal, detection_rate = avg_detection_rate,
                  total_surges, total_detected, total_missed)
)

morans_week_gt <- week_level_data %>%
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

morans_event_gt <- event_level_data %>%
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
morans_combined_gt <- gt::gt_group(
  morans_week_gt %>%
    gt::tab_header(title = md(paste0("**Moran's I (k=", k_neighbors, ") \u2014 Week-Level Diagnostic Performance**"))) %>%
    gt::tab_source_note(
      source_note = "\u00B9 Year rows are subsets of the 0\u20134 wk pre-surge signal."
    ),
  morans_event_gt %>%
    gt::tab_header(title = md(paste0("**Moran's I (k=", k_neighbors, ") \u2014 Event-Level Detection\u00B2**"))) %>%
    gt::tab_source_note(
      source_note = "\u00B2 Signal fired at least once in the relevant window."
    )
)
print(morans_combined_gt)

# --- For saving as PNG (grob approach) ---
library(gridExtra)

gt1_grob <- gt::as_gtable(
  morans_week_gt %>%
    gt::tab_header(title = md(paste0("**Moran's I (k=", k_neighbors, ") \u2014 Week-Level Diagnostic Performance**"))) %>%
    gt::tab_source_note(
      source_note = "\u00B9 Year rows are subsets of the 0\u20134 wk pre-surge signal."
    )
)

gt2_grob <- gt::as_gtable(
  morans_event_gt %>%
    gt::tab_header(title = md(paste0("**Moran's I (k=", k_neighbors, ") \u2014 Event-Level Detection\u00B2**"))) %>%
    gt::tab_source_note(
      source_note = "\u00B2 Signal fired at least once in the relevant window."
    )
)

combined_grob <- gridExtra::arrangeGrob(
  gt1_grob, gt2_grob, ncol = 1,
  heights = grid::unit(c(1, 0.6), "null")
)

# ggsave(
#   filename = file.path(output_dir, "morans_combined_diagnostic_table.png"),
#   plot = combined_grob,
#   width = 10, height = 4.25, dpi = 300, bg = "white"
# )

# ========================================
# THREE-PANEL FIGURE (with shared legend)
# ========================================

cat_levels <- c("4-8 weeks\npre-surge", "0-4 weeks\npre-surge",
                "Surge", "Post-surge", "Uncategorized")

cat_colors <- c(
  "4-8 weeks\npre-surge" = color_presurge_4_8,
  "0-4 weeks\npre-surge" = color_presurge_0_4,
  "Surge" = color_surge,
  "Post-surge" = color_postsurge,
  "Uncategorized" = color_Uncategorized
)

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

cv_data <- ts_cropped %>% dplyr::filter(!is.na(I_smoothed))

p1 <- ggplot(ts_cropped, aes(x = floor_date)) %>%
  add_shading(ts_cropped) +
  geom_line(aes(y = state_case_rate.original), color = "gray70", size = 0.4) +
  geom_line(aes(y = state_case_rate), color = "black", size = 1) +
  scale_x_date(date_labels = "%Y-%m", date_breaks = "3 months",
               limits = c(analysis_start_date, analysis_end_date), expand = c(0, 0)) +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 8),
        axis.title.x = element_blank(),
        legend.position = "none",
        plot.tag = element_text(face = "bold")) +
  labs(y = "Cases per 100k", tag = "A)")

p2 <- ggplot(cv_data, aes(x = floor_date)) %>%
  add_shading(cv_data) +
  geom_line(aes(y = I), alpha = 0.3, color = "gray70", size = 0.5) +
  geom_line(aes(y = I_smoothed), color = "black", size = 1) +
  geom_hline(aes(yintercept = thresh_val, linetype = "Pre-surge\nthreshold"),
             color = "black", alpha = 0.7) +
  geom_hline(aes(yintercept = surge_end_thresh_val, linetype = "Surge-end\nthreshold"),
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
        plot.tag = element_text(face = "bold")) +
  labs(y = "Moran's I", tag = "B)")

p3 <- cv_data %>%
  dplyr::mutate(
    cat_lab = factor(surge_category,
                     levels = c("4-8 weeks pre-surge", "0-4 weeks pre-surge",
                                "Surge", "Post-surge", "Uncategorized"),
                     labels = c("4-8w\npre", "0-4w\npre", "Surge", "Post", "Uncategorized"))
  ) %>%
  ggplot(aes(x = cat_lab, y = I_smoothed, fill = surge_category)) +
  geom_hline(aes(yintercept = thresh_val, linetype = "Pre-surge\nthreshold"),
             color = "black", alpha = 0.7) +
  geom_hline(aes(yintercept = surge_end_thresh_val, linetype = "Surge-end\nthreshold"),
             color = "black", alpha = 0.7) +
  geom_boxplot(alpha = 0.7, outlier.shape = NA) +
  scale_fill_manual(
    values = category_colors,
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
        plot.tag = element_text(face = "bold")) +
  labs(y = "Moran's I", tag = "C)")

main_plot <- (p1 / p2 / p3) +
  plot_layout(heights = c(1, 1, 1), guides = "collect") &
  theme(legend.position = "right",
        legend.key = element_rect(color = "black", linewidth = 0.4))

print(main_plot)

 # ggsave(filename = file.path(output_dir, "morans_i_cases_statewide.png"),
 #        plot = main_plot, width = 10, height = 12, dpi = 300)

# ========================================
# MORAN'S I BY WEEK RELATIVE TO SURGE ONSET
# ========================================

rd <- ts_cropped %>% dplyr::arrange(floor_date)

surge_onsets <- rd %>%
  dplyr::mutate(prev_surge = dplyr::lag(is_surge, default = FALSE)) %>%
  dplyr::filter(is_surge & !prev_surge) %>%
  dplyr::pull(floor_date)

surge_ends <- rd %>%
  dplyr::mutate(next_surge = dplyr::lead(is_surge, default = FALSE)) %>%
  dplyr::filter(is_surge & !next_surge) %>%
  dplyr::pull(floor_date)

if(length(surge_onsets) > 0) {
  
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
      dplyr::mutate(surge_event = i) %>%
      dplyr::select(surge_event, phase, rel_week, floor_date, I_smoothed)
  }
  
  rel_week_data <- dplyr::bind_rows(event_list) %>%
    dplyr::filter(!is.na(I_smoothed))
  
  max_surge_obs <- rel_week_data %>% dplyr::filter(phase == "Surge") %>%
    dplyr::pull(rel_week) %>% max(na.rm = TRUE)
  
  rel_week_data <- rel_week_data %>%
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
  
  x_levels <- sort(unique(rel_week_data$x_pos))
  x_labels <- setNames(as.character(x_levels), as.character(x_levels))
  post_surge_positions <- sort(unique(rel_week_data$x_pos[rel_week_data$phase == "Post-surge"]))
  for(j in seq_along(post_surge_positions)) {
    x_labels[as.character(post_surge_positions[j])] <- as.character(j)
  }
  
  phase_labels <- data.frame(
    x_pos = c(mean(rel_week_data$x_pos[rel_week_data$phase == "Pre-surge"]),
              mean(rel_week_data$x_pos[rel_week_data$phase == "Surge"]),
              mean(rel_week_data$x_pos[rel_week_data$phase == "Post-surge"])),
    label = c("Pre-surge", "Surge", "Post-surge"),
    col   = c(color_presurge_0_4, color_surge, color_postsurge)
  )
  
  pre_boundary  <- which(x_levels == 0) - 0.5
  post_boundary <- which(x_levels == max_surge_obs + 1) - 0.5
  
  median_line <- rel_week_data %>%
    dplyr::group_by(x_pos) %>%
    dplyr::summarise(med_I = median(I_smoothed, na.rm = TRUE), .groups = "drop") %>%
    dplyr::arrange(x_pos) %>%
    dplyr::mutate(x_num = as.numeric(factor(x_pos, levels = sort(unique(x_pos)))))
  
  loess_fit <- loess(med_I ~ x_num, data = median_line, span = 0.25)
  median_line$smoothed <- predict(loess_fit)
  
  fig_rel <- ggplot(rel_week_data, aes(x = factor(x_pos), y = I_smoothed, fill = fill_col)) +
    geom_vline(xintercept = c(pre_boundary, post_boundary),
               color = "gray50", linewidth = 0.6, linetype = "dashed") +
    geom_boxplot(alpha = 0.7, outlier.shape = NA, color = "gray30") +
    geom_line(data = median_line,
              aes(x = factor(x_pos), y = smoothed, group = 1),
              color = "black", linewidth = 0.8, linetype = "dashed", inherit.aes = FALSE) +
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
      plot.title = element_text(size = 13, face = "bold", hjust = 0)
    ) +
    labs(x = "Weekly distribution relative to surge", y = "Moran's I",
         title = "Statewide") +
    coord_cartesian(ylim = c(NA, NA))
  
  print(fig_rel)
  
  # ggsave(
  #   filename = file.path(output_dir, "morans_i_by_rel_week_statewide.png"),
  #   plot = fig_rel, width = 12, height = 6, dpi = 300
  # )
}

# ========================================
# FIGURE: MORAN'S I TIME SERIES WITH TP (GREEN) AND FP (RED) — SURGE END
# ========================================

# surge_end_plot_data <- ts_cropped %>%
#   dplyr::filter(!is.na(I_smoothed)) %>%
#   dplyr::mutate(
#     is_post_surge   = (surge_category == "Post-surge"),
#     test_positive   = I_smoothed < surge_end_thresh_val & !is_post_surge,
#     actual_positive = surge_ending_nearby,
#     is_TP = test_positive & actual_positive,
#     is_FP = test_positive & !actual_positive
#   )
# 
# tp_points <- surge_end_plot_data %>% dplyr::filter(is_TP)
# fp_points <- surge_end_plot_data %>% dplyr::filter(is_FP)
# 
# se_p1 <- ggplot(surge_end_plot_data, aes(x = floor_date)) %>%
#   add_shading(surge_end_plot_data) +
#   geom_line(aes(y = state_case_rate.original), color = "gray70", size = 0.4) +
#   geom_line(aes(y = state_case_rate), color = "black", size = 1) +
#   scale_x_date(date_labels = "%Y-%m", date_breaks = "3 months",
#                limits = c(analysis_start_date, analysis_end_date), expand = c(0, 0)) +
#   theme_minimal() +
#   theme(axis.text.x = element_blank(),
#         axis.title.x = element_blank(),
#         legend.position = "none") +
#   labs(y = "Cases per 100k",
#        title = paste0("Moran's I \u2014 Surge-End Detection (k=", k_neighbors, ")"),
#        subtitle = paste0("Threshold: 50th pctl surge I = ", round(surge_end_thresh_val, 3)))
# 
# se_p2 <- ggplot(surge_end_plot_data, aes(x = floor_date)) %>%
#   add_shading(surge_end_plot_data) +
#   geom_hline(yintercept = surge_end_thresh_val, linetype = "dashed", color = "darkgreen", alpha = 0.7) +
#   geom_line(aes(y = I), alpha = 0.3, color = "gray70", size = 0.5) +
#   geom_line(aes(y = I_smoothed), color = "black", size = 1) +
#   geom_point(data = tp_points, aes(y = I_smoothed),
#              color = "green3", size = 3, shape = 16, alpha = 0.8) +
#   geom_point(data = fp_points, aes(y = I_smoothed),
#              color = "red", size = 3, shape = 16, alpha = 0.8) +
#   scale_x_date(date_labels = "%Y-%m", date_breaks = "3 months",
#                limits = c(analysis_start_date, analysis_end_date), expand = c(0, 0)) +
#   theme_minimal() +
#   theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 8),
#         axis.title.x = element_blank(),
#         legend.position = "none") +
#   labs(y = "Moran's I (green = TP, red = FP)")
# 
# surge_end_plot <- se_p1 / se_p2 + plot_layout(heights = c(1, 1))
# print(surge_end_plot)

# ggsave(filename = file.path(output_dir, "surge_end_TP_FP_morans_i.png"),
#        plot = surge_end_plot, width = 10, height = 8, dpi = 300)

# ========================================
# STATISTICAL TESTS BY SURGE CATEGORY
# ========================================

category_order <- c(
  "4-8 weeks pre-surge", "0-4 weeks pre-surge", "Surge",
  "Post-surge", "Uncategorized"
)

ts_morans_analysis <- ts_cropped %>%
  dplyr::filter(!is.na(I_smoothed) & !is.na(surge_category)) %>%
  dplyr::mutate(analysis_category = as.character(surge_category))

cat("\n========================================\n")
cat("STATISTICAL TESTS FOR MORAN'S I BY SURGE CATEGORY\n")
cat(paste0("(k = ", k_neighbors, " nearest neighbors)\n"))
cat("========================================\n")

kruskal_test_morans <- kruskal.test(I_smoothed ~ analysis_category, data = ts_morans_analysis)
cat("\nKruskal-Wallis Test for Moran's I Differences:\n")
print(kruskal_test_morans)

adjacent_comparisons <- list(
  c("Uncategorized", "4-8 weeks pre-surge"),
  c("4-8 weeks pre-surge", "0-4 weeks pre-surge"),
  c("0-4 weeks pre-surge", "Surge"),
  c("Surge", "Post-surge"),
  c("Post-surge", "Uncategorized")
)

if(kruskal_test_morans$p.value < 0.05) {
  
  cat("\n=== Adjacent Category Moran's I Comparisons ===\n")
  
  adj_results_morans <- data.frame()
  for(i in 1:length(adjacent_comparisons)) {
    comp <- adjacent_comparisons[[i]]
    data1 <- ts_morans_analysis$I_smoothed[ts_morans_analysis$analysis_category == comp[1]]
    data2 <- ts_morans_analysis$I_smoothed[ts_morans_analysis$analysis_category == comp[2]]
    
    if(length(data1) > 1 && length(data2) > 1) {
      wilcox_result <- wilcox.test(data1, data2)
      adj_results_morans <- rbind(adj_results_morans, data.frame(
        group1 = comp[1], group2 = comp[2],
        n1 = length(data1), n2 = length(data2),
        median1 = median(data1, na.rm = TRUE),
        median2 = median(data2, na.rm = TRUE),
        p.value = wilcox_result$p.value,
        stringsAsFactors = FALSE
      ))
    }
  }
  adj_results_morans$p.adj <- p.adjust(adj_results_morans$p.value, method = "bonferroni")
  
  adj_results_morans_gt <- adj_results_morans %>%
    dplyr::mutate(
      median1 = round(median1, 4), median2 = round(median2, 4),
      p.value.num = p.value, p.adj.num = p.adj,
      p.value = format.pval(p.value, digits = 3),
      p.adj = format.pval(p.adj, digits = 3)
    ) %>%
    gt() %>%
    tab_header(
      title = md(paste0("**Adjacent Category Moran's I Comparisons (k=", k_neighbors, ")**")),
      subtitle = "Sequential pairwise Wilcoxon tests with Bonferroni correction"
    ) %>%
    cols_label(
      group1 = "Category 1", group2 = "Category 2",
      n1 = "n\u2081 (weeks)", n2 = "n\u2082 (weeks)",
      median1 = "Median\u2081", median2 = "Median\u2082",
      p.value = "p-value", p.adj = "Adjusted p"
    ) %>%
    tab_style(
      style = cell_fill(color = "#90EE90"),
      locations = cells_body(columns = p.adj, rows = p.adj.num < 0.05)
    ) %>%
    tab_style(
      style = cell_fill(color = "#FFE4B5"),
      locations = cells_body(columns = p.adj, rows = p.adj.num >= 0.05 & p.adj.num < 0.1)
    ) %>%
    cols_hide(columns = c(p.value.num, p.adj.num))
  
  print(adj_results_morans_gt)
   save_gt_as_png(adj_results_morans_gt, file.path(output_dir, "MoransI_adjacent_comparisons.png"))
  
  cat("\n=== Moran's I: 0-4 weeks pre-surge vs all others ===\n")
  
  reference_cat <- "0-4 weeks pre-surge"
  other_categories <- unique(ts_morans_analysis$analysis_category)
  other_categories <- other_categories[other_categories != reference_cat]
  
  morans_comp <- data.frame()
  for(cat_name in other_categories) {
    ref_data <- ts_morans_analysis$I_smoothed[ts_morans_analysis$analysis_category == reference_cat]
    comp_data <- ts_morans_analysis$I_smoothed[ts_morans_analysis$analysis_category == cat_name]
    
    if(length(ref_data) > 1 && length(comp_data) > 1) {
      wilcox_result <- wilcox.test(ref_data, comp_data)
      morans_comp <- rbind(morans_comp, data.frame(
        comparison = cat_name,
        n_ref = length(ref_data), n_comp = length(comp_data),
        median_ref = median(ref_data, na.rm = TRUE),
        median_comp = median(comp_data, na.rm = TRUE),
        p.value = wilcox_result$p.value,
        stringsAsFactors = FALSE
      ))
    }
  }
  morans_comp$p.adj <- p.adjust(morans_comp$p.value, method = "bonferroni")
  
  morans_comp_gt <- morans_comp %>%
    dplyr::select(comparison, n_comp, median_ref, median_comp, p.value, p.adj) %>%
    dplyr::rename(
      "Comparison Group" = comparison,
      "n (weeks)" = n_comp,
      "Median 0-4wk pre" = median_ref,
      "Median comparison" = median_comp
    ) %>%
    dplyr::mutate(
      p.value.num = p.value, p.adj.num = p.adj,
      `Median 0-4wk pre` = round(`Median 0-4wk pre`, 4),
      `Median comparison` = round(`Median comparison`, 4),
      p.value = format.pval(p.value, digits = 3),
      p.adj = format.pval(p.adj, digits = 3)
    ) %>%
    gt() %>%
    tab_header(
      title = md(paste0("**Moran's I Comparisons (k=", k_neighbors, ")**")),
      subtitle = paste0("All groups vs '0-4 weeks pre-surge' (n=", morans_comp$n_ref[1], " weeks)")
    ) %>%
    cols_label(p.value = "p-value", p.adj = "Adjusted p") %>%
    tab_style(
      style = cell_fill(color = "#90EE90"),
      locations = cells_body(columns = p.adj, rows = p.adj.num < 0.05)
    ) %>%
    tab_style(
      style = cell_fill(color = "#FFE4B5"),
      locations = cells_body(columns = p.adj, rows = p.adj.num >= 0.05 & p.adj.num < 0.1)
    ) %>%
    cols_hide(columns = c(p.value.num, p.adj.num))
  
  print(morans_comp_gt)
  #save_gt_as_png(morans_comp_gt, file.path(output_dir, "MoransI_vs_presurge.png"))
  
} else {
  cat("\nKruskal-Wallis test not significant (p >= 0.05). Skipping pairwise comparisons.\n")
}

# ========================================
# SUMMARY STATISTICS BY CATEGORY
# ========================================

cat("\n=== Summary Statistics by Surge Category ===\n")

summary_stats <- ts_morans_analysis %>%
  dplyr::group_by(analysis_category) %>%
  dplyr::summarise(
    n_weeks = dplyr::n(),
    mean_I = mean(I_smoothed, na.rm = TRUE),
    sd_I = sd(I_smoothed, na.rm = TRUE),
    median_I = median(I_smoothed, na.rm = TRUE),
    q25 = quantile(I_smoothed, 0.25, na.rm = TRUE),
    q75 = quantile(I_smoothed, 0.75, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  dplyr::mutate(
    analysis_category = factor(analysis_category, levels = category_order)
  ) %>%
  dplyr::arrange(analysis_category)

print(summary_stats)

write.csv(summary_stats,
          file.path(output_dir, "MoransI_summary_by_category.csv"),
          row.names = FALSE)

# ========================================
# SAVE DATA
# ========================================

morans_timeseries <- ts_cropped %>%
  dplyr::select(date = floor_date, morans_i = I_smoothed, surge_category)

write.csv(morans_timeseries, file.path(output_dir, "morans_i_cases_timeseries.csv"), row.names = FALSE)
print("Saved morans_i_cases_timeseries.csv")

morans_exclusion_results <- data.frame(
  method = "Moran's I (Cases)",
  criteria = "Original + Exclude surge/post-surge",
  avg_sens = diag1$sensitivity,
  avg_spec = diag1$specificity,
  avg_ppv = diag1$ppv,
  avg_npv = diag1$npv
)

write.csv(morans_exclusion_results, file.path(output_dir, "moransi_sens_spec.csv"), row.names = FALSE)
print("Saved moransi_sens_spec.csv")

cat("\n========================================\n")
cat("MORAN'S I ANALYSIS COMPLETE\n")
cat("========================================\n")
