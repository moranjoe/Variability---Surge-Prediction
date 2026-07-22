# =============================================================================
# Pairwise Kappa and Correlation Analysis for Surge Categories
# =============================================================================

library(tidyverse)
library(psych)
library(gt)

# -----------------------------------------------------------------------------
# 1. Load Data
# -----------------------------------------------------------------------------
hos <- read.csv("C:/Users/ejmoran/OneDrive - Syracuse University/Documents/SU/R/variance/paper_scripts/v2_scripts/hos_cv_timeseries_regional.csv")
case <- read.csv("C:/Users/ejmoran/OneDrive - Syracuse University/Documents/SU/R/variance/paper_scripts/v2_scripts/cases_cv_timeseries_regional.csv")
ww <- read.csv("C:/Users/ejmoran/OneDrive - Syracuse University/Documents/SU/R/variance/paper_scripts/v2_scripts/ww_cv_timeseries_regional.csv")

# Convert floor_date to Date
hos$floor_date <- as.Date(hos$floor_date)
hos$surge_category<-ifelse(hos$surge_category=="Baseline","Uncategorized", hos$surge_category)

case$floor_date <- as.Date(case$floor_date)
case$surge_category<-ifelse(case$surge_category=="Baseline","Uncategorized", case$surge_category)

ww$floor_date <- as.Date(ww$floor_date)-1
ww$surge_category<-ifelse(ww$surge_category=="Baseline","Uncategorized", ww$surge_category)

output_dir <- "C:/Users/ejmoran/OneDrive - Syracuse University/Documents/SU/R/variance/Paper_scripts/v2_scripts/kappa_stats"

save_gt_as_png <- function(gt_table, filename, width = 14, height = 3.5) {
  ggsave(filename = filename, plot = gt::as_gtable(gt_table),
         width = width, height = height, dpi = 300, bg = "white")
}

# -----------------------------------------------------------------------------
# 2. Define Category Order (cyclical progression)
# -----------------------------------------------------------------------------
category_levels <- c("Baseline", "4-8 weeks pre-surge", "0-4 weeks pre-surge", 
                     "Surge", "Post-surge")

# Convert to ordered factor
hos$surge_category <- factor(hos$surge_category, levels = category_levels, ordered = TRUE)
case$surge_category <- factor(case$surge_category, levels = category_levels, ordered = TRUE)
ww$surge_category <- factor(ww$surge_category, levels = category_levels, ordered = TRUE)

# -----------------------------------------------------------------------------
# 3. Create Custom Weight Matrix for Weighted Kappa
# -----------------------------------------------------------------------------
n_cat <- length(category_levels)
weight_matrix <- matrix(0, nrow = n_cat, ncol = n_cat)
rownames(weight_matrix) <- category_levels
colnames(weight_matrix) <- category_levels

for (i in 1:n_cat) {
  for (j in 1:n_cat) {
    if (i == j) {
      weight_matrix[i, j] <- 1
    } else {
      diff <- abs(i - j)
      if (diff == 1 || diff == (n_cat - 1)) {
        weight_matrix[i, j] <- 0.5
      }
    }
  }
}

cat("Custom Weight Matrix (Adjacent = 0.5):\n")
print(weight_matrix)

# -----------------------------------------------------------------------------
# 4. Function to Merge Datasets with Optional Lag
# -----------------------------------------------------------------------------
merge_with_lag <- function(df1, df2, lag_weeks = 0, 
                           name1 = "df1", name2 = "df2") {
  df1_temp <- df1 %>%
    dplyr::mutate(merge_date = floor_date + (lag_weeks * 7)) %>%
    dplyr::select(merge_date, region, 
                  cat1 = surge_category, 
                  cv1 = cv)
  
  df2_temp <- df2 %>%
    dplyr::select(merge_date = floor_date, region, 
                  cat2 = surge_category, 
                  cv2 = cv)
  
  merged <- dplyr::inner_join(df1_temp, df2_temp, by = c("merge_date", "region"))
  
  attr(merged, "comparison") <- paste0(name1, 
                                       ifelse(lag_weeks > 0, 
                                              paste0(" (lag ", lag_weeks, "wk)"), ""),
                                       " vs ", name2)
  return(merged)
}

# -----------------------------------------------------------------------------
# 5. Function to Calculate Standard and Weighted Kappa
# -----------------------------------------------------------------------------
calc_kappas <- function(merged_df) {
  comparison <- attr(merged_df, "comparison")
  
  merged_clean <- merged_df %>% dplyr::filter(!is.na(cat1) & !is.na(cat2))
  
  if (nrow(merged_clean) < 10) {
    return(tibble(
      comparison = comparison,
      n = nrow(merged_clean),
      kappa_standard = NA,
      kappa_weighted = NA
    ))
  }
  
  conf_mat <- table(factor(merged_clean$cat1, levels = category_levels),
                    factor(merged_clean$cat2, levels = category_levels))
  
  k_result <- cohen.kappa(conf_mat, w = weight_matrix)
  
  tibble(
    comparison = comparison,
    n = nrow(merged_clean),
    kappa_standard = k_result$kappa,
    kappa_weighted = k_result$weighted.kappa
  )
}

# -----------------------------------------------------------------------------
# 6. Function to Calculate Percentile CV
# -----------------------------------------------------------------------------
add_percentile_cv <- function(df) {
  df %>%
    dplyr::mutate(cv_percentile = percent_rank(cv) * 100)
}

hos <- add_percentile_cv(hos)
case <- add_percentile_cv(case)
ww <- add_percentile_cv(ww)

# -----------------------------------------------------------------------------
# 7. Function to Merge for Correlation (with percentiles)
# -----------------------------------------------------------------------------
merge_for_corr <- function(df1, df2, lag_weeks = 0, 
                           name1 = "df1", name2 = "df2") {
  df1_temp <- df1 %>%
    dplyr::mutate(merge_date = floor_date + (lag_weeks * 7)) %>%
    dplyr::select(merge_date, region, cv_pct1 = cv_percentile)
  
  df2_temp <- df2 %>%
    dplyr::select(merge_date = floor_date, region, cv_pct2 = cv_percentile)
  
  merged <- dplyr::inner_join(df1_temp, df2_temp, by = c("merge_date", "region"))
  attr(merged, "comparison") <- paste0(name1, 
                                       ifelse(lag_weeks > 0, 
                                              paste0(" (lag ", lag_weeks, "wk)"), ""),
                                       " vs ", name2)
  return(merged)
}

# -----------------------------------------------------------------------------
# 8. Function to Calculate Pearson Correlation
# -----------------------------------------------------------------------------
calc_correlation <- function(merged_df) {
  comparison <- attr(merged_df, "comparison")
  merged_clean <- merged_df %>% dplyr::filter(!is.na(cv_pct1) & !is.na(cv_pct2))
  
  if (nrow(merged_clean) < 10) {
    return(tibble(
      comparison = comparison,
      n = nrow(merged_clean),
      pearson_r = NA,
      p_value = NA,
      ci_lower = NA,
      ci_upper = NA
    ))
  }
  
  cor_test <- cor.test(merged_clean$cv_pct1, merged_clean$cv_pct2, 
                       method = "pearson")
  
  tibble(
    comparison = comparison,
    n = nrow(merged_clean),
    pearson_r = cor_test$estimate,
    p_value = cor_test$p.value,
    ci_lower = cor_test$conf.int[1],
    ci_upper = cor_test$conf.int[2]
  )
}

# =============================================================================
# 9. RUN ALL KAPPA ANALYSES
# =============================================================================

cat("\n", paste(rep("=", 70), collapse = ""), "\n")
cat("KAPPA ANALYSIS RESULTS\n")
cat(paste(rep("=", 70), collapse = ""), "\n\n")

kappa_results <- dplyr::bind_rows(
  calc_kappas(merge_with_lag(ww, case, lag_weeks = 0, "WW", "Cases")),
  calc_kappas(merge_with_lag(ww, hos, lag_weeks = 0, "WW", "Hosp")),
  calc_kappas(merge_with_lag(case, hos, lag_weeks = 0, "Cases", "Hosp")),
  calc_kappas(merge_with_lag(ww, case, lag_weeks = 1, "WW", "Cases")),
  calc_kappas(merge_with_lag(ww, hos, lag_weeks = 1, "WW", "Hosp")),
  calc_kappas(merge_with_lag(ww, hos, lag_weeks = 2, "WW", "Hosp")),
  calc_kappas(merge_with_lag(case, hos, lag_weeks = 1, "Cases", "Hosp"))
)

kappa_results_fmt <- kappa_results %>%
  dplyr::mutate(dplyr::across(dplyr::where(is.numeric) & !dplyr::matches("^n$"), ~round(., 3)))

print(kappa_results_fmt, n = Inf, width = Inf)

# =============================================================================
# 10. RUN ALL CORRELATION ANALYSES
# =============================================================================

cat("\n", paste(rep("=", 70), collapse = ""), "\n")
cat("PEARSON CORRELATION RESULTS (CV Percentiles)\n")
cat(paste(rep("=", 70), collapse = ""), "\n\n")

corr_results <- dplyr::bind_rows(
  calc_correlation(merge_for_corr(ww, case, lag_weeks = 0, "WW", "Cases")),
  calc_correlation(merge_for_corr(ww, hos, lag_weeks = 0, "WW", "Hosp")),
  calc_correlation(merge_for_corr(case, hos, lag_weeks = 0, "Cases", "Hosp")),
  calc_correlation(merge_for_corr(ww, case, lag_weeks = 1, "WW", "Cases")),
  calc_correlation(merge_for_corr(ww, hos, lag_weeks = 1, "WW", "Hosp")),
  calc_correlation(merge_for_corr(ww, hos, lag_weeks = 2, "WW", "Hosp")),
  calc_correlation(merge_for_corr(case, hos, lag_weeks = 1, "Cases", "Hosp"))
)

corr_results_fmt <- corr_results %>%
  dplyr::mutate(dplyr::across(dplyr::where(is.numeric) & !dplyr::matches("^n$"), ~round(., 3)))

print(corr_results_fmt, n = Inf, width = Inf)


# =============================================================================
# 12. REGIONAL ANALYSIS
# =============================================================================

regions <- Reduce(intersect, list(unique(ww$region), unique(case$region), unique(hos$region)))

cat("\n\nRegions analyzed:", paste(regions, collapse = ", "), "\n")

run_regional_analysis <- function(reg) {
  ww_r <- ww %>% dplyr::filter(region == reg)
  case_r <- case %>% dplyr::filter(region == reg)
  hos_r <- hos %>% dplyr::filter(region == reg)
  
  kappa_reg <- dplyr::bind_rows(
    calc_kappas(merge_with_lag(ww_r, case_r, 0, "WW", "Cases")),
    calc_kappas(merge_with_lag(ww_r, hos_r, 0, "WW", "Hosp")),
    calc_kappas(merge_with_lag(case_r, hos_r, 0, "Cases", "Hosp")),
    calc_kappas(merge_with_lag(ww_r, case_r, 1, "WW", "Cases")),
    calc_kappas(merge_with_lag(ww_r, hos_r, 1, "WW", "Hosp")),
    calc_kappas(merge_with_lag(ww_r, hos_r, 2, "WW", "Hosp")),
    calc_kappas(merge_with_lag(case_r, hos_r, 1, "Cases", "Hosp"))
  )
  
  corr_reg <- dplyr::bind_rows(
    calc_correlation(merge_for_corr(ww_r, case_r, 0, "WW", "Cases")),
    calc_correlation(merge_for_corr(ww_r, hos_r, 0, "WW", "Hosp")),
    calc_correlation(merge_for_corr(case_r, hos_r, 0, "Cases", "Hosp")),
    calc_correlation(merge_for_corr(ww_r, case_r, 1, "WW", "Cases")),
    calc_correlation(merge_for_corr(ww_r, hos_r, 1, "WW", "Hosp")),
    calc_correlation(merge_for_corr(ww_r, hos_r, 2, "WW", "Hosp")),
    calc_correlation(merge_for_corr(case_r, hos_r, 1, "Cases", "Hosp"))
  )
  
  combined_reg <- kappa_reg %>%
    dplyr::select(comparison, n, kappa_standard, kappa_weighted) %>%
    dplyr::left_join(corr_reg %>% dplyr::select(comparison, pearson_r), by = "comparison") %>%
    dplyr::mutate(region = reg)
  
  return(combined_reg)
}

regional_results <- purrr::map_dfr(regions, run_regional_analysis)


# =============================================================================
# 11. STATEWIDE MEANS FOR REGIONAL TABLES
# =============================================================================

# Calculate statewide means from regional results
statewide_means <- regional_results %>%
  dplyr::group_by(comparison) %>%
  dplyr::summarise(
    kappa_std_statewide = mean(kappa_standard, na.rm = TRUE),
    kappa_wt_statewide = mean(kappa_weighted, na.rm = TRUE),
    pearson_statewide = mean(pearson_r, na.rm = TRUE),
    .groups = "drop"
  )

# =============================================================================
# 13. CROSS-REGIONAL SUMMARY TABLES
# =============================================================================

# Standard Kappa by region (with statewide)
kappa_std_by_region <- regional_results %>%
  dplyr::select(comparison, region, kappa_standard) %>%
  tidyr::pivot_wider(names_from = region, values_from = kappa_standard) %>%
  dplyr::left_join(statewide_means %>% dplyr::select(comparison, Statewide = kappa_std_statewide), 
                   by = "comparison") %>%
  dplyr::relocate(Statewide, .after = comparison)

gt_kappa_std_regional <- kappa_std_by_region %>%
  gt() %>%
  tab_header(
    title = "Standard Cohen's Kappa by Region",
    subtitle = "Surge Category Agreement Across Data Streams"
  ) %>%
  fmt_number(columns = -comparison, decimals = 3) %>%
  cols_label(comparison = "Comparison") %>%
  data_color(
    columns = -comparison,
    palette = c("#fff5f0", "#a50f15"),
    domain = c(0, 1)
  ) %>%
  tab_style(
    style = cell_text(weight = "bold"),
    locations = cells_body(columns = Statewide)
  )

print(gt_kappa_std_regional)
save_gt_as_png(gt_kappa_std_regional, file.path(output_dir, paste0("gt_regional_kappa.png")))

# Weighted Kappa by region (with statewide)
kappa_by_region <- regional_results %>%
  dplyr::select(comparison, region, kappa_weighted) %>%
  tidyr::pivot_wider(names_from = region, values_from = kappa_weighted) %>%
  dplyr::left_join(statewide_means %>% dplyr::select(comparison, Statewide = kappa_wt_statewide), 
                   by = "comparison") %>%
  dplyr::relocate(Statewide, .after = comparison)

gt_kappa_regional <- kappa_by_region %>%
  gt() %>%
  tab_header(
    title = "Weighted Cohen's Kappa by Region",
    subtitle = "Surge Category Agreement Across Data Streams"
  ) %>%
  fmt_number(columns = -comparison, decimals = 3) %>%
  cols_label(comparison = "Comparison") %>%
  data_color(
    columns = -comparison,
    palette = c("#fff5f0", "#a50f15"),
    domain = c(0, 1)
  ) %>%
  tab_style(
    style = cell_text(weight = "bold"),
    locations = cells_body(columns = Statewide)
  )

print(gt_kappa_regional)

# Pearson correlation by region (with statewide)
corr_by_region <- regional_results %>%
  dplyr::select(comparison, region, pearson_r) %>%
  tidyr::pivot_wider(names_from = region, values_from = pearson_r) %>%
  dplyr::left_join(statewide_means %>% dplyr::select(comparison, Statewide = pearson_statewide), 
                   by = "comparison") %>%
  dplyr::relocate(Statewide, .after = comparison)

gt_corr_regional <- corr_by_region %>%
  gt() %>%
  tab_header(
    title = "Pearson Correlation (CV Percentiles) by Region",
    subtitle = "Continuous Agreement Across Data Streams"
  ) %>%
  fmt_number(columns = -comparison, decimals = 3) %>%
  cols_label(comparison = "Comparison") %>%
  data_color(
    columns = -comparison,
    palette = c("#fff5f0", "#a50f15"),
    domain = c(0, 1)
  ) %>%
  tab_style(
    style = cell_text(weight = "bold"),
    locations = cells_body(columns = Statewide)
  )

print(gt_corr_regional)

# =============================================================================
# 14. MORAN'S I vs REGIONAL CV ANALYSIS
# =============================================================================

morani <- read.csv("C:/Users/ejmoran/OneDrive - Syracuse University/Documents/SU/R/variance/Paper_scripts/morans_i_cases_timeseries.csv")
morani$date <- as.Date(morani$date)
morani$surge_category <- factor(morani$surge_category, levels = category_levels, ordered = TRUE)

morani <- morani %>% 
  dplyr::filter(!is.na(morans_i)) %>%
  dplyr::mutate(morani_percentile = percent_rank(morans_i) * 100)

merge_morani_regional <- function(regional_df, lag_weeks = 0) {
  morani_temp <- morani %>%
    dplyr::mutate(merge_date = date + (lag_weeks * 7)) %>%
    dplyr::select(merge_date, cat1 = surge_category, pct1 = morani_percentile)
  
  regional_temp <- regional_df %>%
    dplyr::select(merge_date = floor_date, region, cat2 = surge_category, pct2 = cv_percentile)
  
  dplyr::inner_join(morani_temp, regional_temp, by = "merge_date")
}

calc_corr <- function(merged_df, comparison_name) {
  merged_clean <- merged_df %>% dplyr::filter(!is.na(pct1) & !is.na(pct2))
  
  if (nrow(merged_clean) < 10) {
    return(tibble(comparison = comparison_name, n = nrow(merged_clean),
                  pearson_r = NA, p_value = NA))
  }
  
  ct <- cor.test(merged_clean$pct1, merged_clean$pct2, method = "pearson")
  
  tibble(comparison = comparison_name, n = nrow(merged_clean),
         pearson_r = ct$estimate, p_value = ct$p.value)
}

calc_kappas_named <- function(merged_df, comparison_name) {
  merged_clean <- merged_df %>% dplyr::filter(!is.na(cat1) & !is.na(cat2))
  
  if (nrow(merged_clean) < 10) {
    return(tibble(comparison = comparison_name, n = nrow(merged_clean),
                  kappa_standard = NA, kappa_weighted = NA))
  }
  
  conf_mat <- table(factor(merged_clean$cat1, levels = category_levels),
                    factor(merged_clean$cat2, levels = category_levels))
  
  k_result <- cohen.kappa(conf_mat, w = weight_matrix)
  
  tibble(comparison = comparison_name, n = nrow(merged_clean),
         kappa_standard = k_result$kappa, kappa_weighted = k_result$weighted.kappa)
}

# --- Moran's I vs Cases (no lag) ---
morani_case_merged <- merge_morani_regional(case, lag_weeks = 0)

kappa_by_region_case <- purrr::map_dfr(regions, function(reg) {
  merged_reg <- morani_case_merged %>% dplyr::filter(region == reg)
  calc_kappas_named(merged_reg, reg) %>%
    dplyr::rename(region = comparison)
}) %>% dplyr::mutate(comparison = "Moran's I vs Cases")

corr_by_region_case <- purrr::map_dfr(regions, function(reg) {
  merged_reg <- morani_case_merged %>% dplyr::filter(region == reg)
  calc_corr(merged_reg, reg) %>%
    dplyr::rename(region = comparison)
}) %>% dplyr::mutate(comparison = "Moran's I vs Cases")

# --- Moran's I vs Hospitalizations (lag 1 week) ---
morani_hos_merged <- merge_morani_regional(hos, lag_weeks = 1)

kappa_by_region_hos <- purrr::map_dfr(regions, function(reg) {
  merged_reg <- morani_hos_merged %>% dplyr::filter(region == reg)
  calc_kappas_named(merged_reg, reg) %>%
    dplyr::rename(region = comparison)
}) %>% dplyr::mutate(comparison = "Moran's I (lag 1wk) vs Hosp")

corr_by_region_hos <- purrr::map_dfr(regions, function(reg) {
  merged_reg <- morani_hos_merged %>% dplyr::filter(region == reg)
  calc_corr(merged_reg, reg) %>%
    dplyr::rename(region = comparison)
}) %>% dplyr::mutate(comparison = "Moran's I (lag 1wk) vs Hosp")

# Combine regional results
kappa_morani_regions <- dplyr::bind_rows(
  kappa_by_region_case,
  kappa_by_region_hos
)

corr_morani_regions <- dplyr::bind_rows(
  corr_by_region_case,
  corr_by_region_hos
)

# =============================================================================
# 15. MORAN'S I GT TABLES
# =============================================================================

# Calculate statewide means for each metric/comparison
statewide_kappa_std <- kappa_morani_regions %>%
  dplyr::group_by(comparison) %>%
  dplyr::summarise(Statewide = mean(kappa_standard, na.rm = TRUE), .groups = "drop") %>%
  dplyr::mutate(metric = "Standard Kappa")

statewide_kappa_wt <- kappa_morani_regions %>%
  dplyr::group_by(comparison) %>%
  dplyr::summarise(Statewide = mean(kappa_weighted, na.rm = TRUE), .groups = "drop") %>%
  dplyr::mutate(metric = "Weighted Kappa")

statewide_corr <- corr_morani_regions %>%
  dplyr::group_by(comparison) %>%
  dplyr::summarise(Statewide = mean(pearson_r, na.rm = TRUE), .groups = "drop") %>%
  dplyr::mutate(metric = "Pearson r")

statewide_all <- dplyr::bind_rows(statewide_kappa_std, statewide_kappa_wt, statewide_corr)

# Combine all three metrics into one long dataset
morani_combined <- dplyr::bind_rows(
  kappa_morani_regions %>%
    dplyr::select(comparison, region, value = kappa_standard) %>%
    dplyr::mutate(metric = "Standard Kappa"),
  kappa_morani_regions %>%
    dplyr::select(comparison, region, value = kappa_weighted) %>%
    dplyr::mutate(metric = "Weighted Kappa"),
  corr_morani_regions %>%
    dplyr::select(comparison, region, value = pearson_r) %>%
    dplyr::mutate(metric = "Pearson r")
)

# Pivot wider by region
morani_combined_wide <- morani_combined %>%
  tidyr::pivot_wider(names_from = region, values_from = value) %>%
  dplyr::left_join(statewide_all, by = c("comparison", "metric")) %>%
  dplyr::relocate(Statewide, .after = comparison) %>%
  dplyr::arrange(factor(metric, levels = c("Standard Kappa", "Weighted Kappa", "Pearson r")), comparison)

# Create combined GT table with row grouping by metric
gt_morani_combined <- morani_combined_wide %>%
  gt(groupname_col = "metric") %>%
  tab_header(
    title = "Moran's I vs Regional CV: Agreement Metrics",
    subtitle = "Spatial autocorrelation vs temporal overdispersion"
  ) %>%
  fmt_number(columns = -comparison, decimals = 3) %>%
  cols_label(comparison = "Comparison") %>%
  data_color(
    columns = -comparison,
    palette = c("#fff5f0", "#a50f15"),
    domain = c(0, 1)
  ) %>%
  tab_style(
    style = cell_text(weight = "bold"),
    locations = cells_row_groups()
  ) %>%
  tab_style(
    style = cell_text(weight = "bold"),
    locations = cells_body(columns = Statewide)
  )

print(gt_morani_combined)


# =============================================================================
# 16. CATEGORY-BY-CATEGORY BINARY KAPPA
# =============================================================================

# Function to calculate binary kappa for each category (one-vs-rest)
calc_binary_kappa_by_category <- function(df1, df2, lag_weeks = 0, 
                                          name1 = "df1", name2 = "df2") {
  
  # Merge with lag
  df1_temp <- df1 %>%
    dplyr::mutate(merge_date = floor_date + (lag_weeks * 7)) %>%
    dplyr::select(merge_date, region, cat1 = surge_category)
  
  df2_temp <- df2 %>%
    dplyr::select(merge_date = floor_date, region, cat2 = surge_category)
  
  merged <- dplyr::inner_join(df1_temp, df2_temp, by = c("merge_date", "region")) %>%
    dplyr::filter(!is.na(cat1) & !is.na(cat2))
  
  comparison_name <- paste0(name1, 
                            ifelse(lag_weeks > 0, paste0(" (lag ", lag_weeks, "wk)"), ""),
                            " vs ", name2)
  
  # Calculate binary kappa for each category
  category_kappas <- purrr::map_dfr(category_levels, function(cat) {
    
    # Binarize: this category vs not this category
    merged_binary <- merged %>%
      dplyr::mutate(
        bin1 = ifelse(cat1 == cat, cat, "Other"),
        bin2 = ifelse(cat2 == cat, cat, "Other")
      )
    
    # Create 2x2 confusion matrix
    conf_mat <- table(
      factor(merged_binary$bin1, levels = c(cat, "Other")),
      factor(merged_binary$bin2, levels = c(cat, "Other"))
    )
    
    # Calculate kappa
    k_result <- psych::cohen.kappa(conf_mat)
    
    # Also get counts for context
    n_both <- conf_mat[1, 1]  # Both say this category
    n_df1_only <- conf_mat[1, 2]  # df1 says it, df2 doesn't
    n_df2_only <- conf_mat[2, 1]  # df2 says it, df1 doesn't
    n_neither <- conf_mat[2, 2]  # Neither says it
    
    tibble(
      category = cat,
      kappa = k_result$kappa,
      n_both = n_both,
      n_df1_only = n_df1_only,
      n_df2_only = n_df2_only,
      n_total = nrow(merged_binary)
    )
  })
  
  category_kappas %>%
    dplyr::mutate(comparison = comparison_name)
}

# Run for all pairwise comparisons (statewide pooled)
binary_kappa_results <- dplyr::bind_rows(
  calc_binary_kappa_by_category(ww, case, 0, "WW", "Cases"),
  calc_binary_kappa_by_category(ww, case, 1, "WW", "Cases"),
  calc_binary_kappa_by_category(ww, hos, 0, "WW", "Hosp"),
  calc_binary_kappa_by_category(ww, hos, 2, "WW", "Hosp"),
  calc_binary_kappa_by_category(case, hos, 0, "Cases", "Hosp"),
  calc_binary_kappa_by_category(case, hos, 1, "Cases", "Hosp")
)
binary_kappa_results$kappa<-ifelse(is.na(binary_kappa_results$kappa), 0, binary_kappa_results$kappa)
# Pivot for GT table - kappa by category and comparison
binary_kappa_wide <- binary_kappa_results %>%
  dplyr::select(comparison, category, kappa) %>%
  tidyr::pivot_wider(names_from = category, values_from = kappa)
binary_kappa_wide<-binary_kappa_wide%>%
  dplyr::select(-Baseline)
gt_binary_kappa <- binary_kappa_wide %>%
  gt() %>%
  tab_header(
    title = "Binary Cohen's Kappa by Surge Category",
    subtitle = "One-vs-rest agreement: each category binarized against all others"
  ) %>%
  fmt_number(columns = -comparison, decimals = 3) %>%
  cols_label(comparison = "Comparison") %>%
  data_color(
    columns = -comparison,
    palette = c("#fff5f0", "#a50f15"),
    domain = c(0, 1)
  )

print(gt_binary_kappa)
save_gt_as_png(gt_binary_kappa, file.path(output_dir, paste0("gt_binary_kappa.png")))



# Also show sample sizes (how often each category appears in both)
binary_n_wide <- binary_kappa_results %>%
  dplyr::select(comparison, category, n_both) %>%
  tidyr::pivot_wider(names_from = category, values_from = n_both)

gt_binary_n <- binary_n_wide %>%
  gt() %>%
  tab_header(
    title = "Category Co-occurrence Counts",
    subtitle = "Number of observations where both streams agree on category"
  ) %>%
  cols_label(comparison = "Comparison")

print(gt_binary_n)
# =============================================================================
# 17. INTERPRETATION GUIDE
# =============================================================================

# Kappa Interpretation (Landis & Koch):
#  < 0.00  Poor
#  0.00-0.20  Slight
#  0.21-0.40  Fair
#  0.41-0.60  Moderate
#  0.61-0.80  Substantial
#  0.81-1.00  Almost Perfect

#Weighted Kappa: Adjacent category mismatches penalized at 0.5
#  (accounts for near-misses in surge timing)

#Pearson Correlation Interpretation:
#  r < 0.3   Weak
#  r 0.3-0.5 Moderate
#  r 0.5-0.7 Strong
#  r > 0.7   Very Strong

