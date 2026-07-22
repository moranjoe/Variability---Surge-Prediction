#1 or 0 for non detect
#investigate matching cov and reg.intenisty

#===============================================================================
# DATA PREP - WASTEWATER, CASES, HOSPITALIZATIONS
#===============================================================================

setwd("~/SU/R")
pacman::p_load(doParallel, foreach, tidyverse, lubridate, zoo)

# Load region mapping and define Upstate/Downstate
regions <- read.csv('County_Region.csv')

downstate_regions <- c("Mid-Hudson", "Long Island", "New York City")

regions <- regions %>%
  dplyr::mutate(
    region2 = ifelse(region %in% downstate_regions, "Downstate", "Upstate")
  )

range <- 30

#===============================================================================
# WASTEWATER DATA
#===============================================================================

# ========================================
# PULL DATA FROM GITHUB
# ========================================

folder_url <- paste0("https://raw.githubusercontent.com/cndunham", "/NYS-WWS-Data/main")

import_github_data <- function(folder, file_name) {
  httr::GET(
    url = paste0(folder, "/", file_name),
    config = httr::add_headers(
      Authorization = paste0("token ", Sys.getenv("GITHUB_PAT"))
    )) %>%
    httr::content(as = 'raw') %>%
    readr::read_delim(delim = ',', show_col_types = FALSE)
}

sewersheds <- import_github_data(folder_url, "nys-wws-sewersheds.csv")
sewersheds<-sewersheds%>%
  dplyr::filter(sample_location!="upstream")
ww.data <- import_github_data(folder_url, "concentration.csv")

# ========================================
# CLEAN WASTEWATER DATA
# ========================================

ww.data <- ww.data %>%
  left_join(sewersheds, by = "facility_id") %>%
  dplyr::mutate(date = as.Date(sample_collect_date)) %>%
  dplyr::filter(date < as.Date("2024-12-31"),
                !pcr_lab %in% c("genesee_orleans_health", "suny_buffalo"))%>%
  tidyr::drop_na(sample_location)
#unique(ww.data$sample_location)

# Handle non-detects and detections below LOQ
ww.data$sars2 <- ifelse(is.na(ww.data$sars2_copies_ml), 3, NA)
ww.data$sars2 <- ifelse(ww.data$sars_pos == 0, 1, ww.data$sars2)  
ww.data$sars2 <- ifelse(!is.na(ww.data$sars2_copies_ml), ww.data$sars2_copies_ml, ww.data$sars2)

# Keep 98th percentile and below, reduce columns
ww.data <- ww.data %>%
  dplyr::mutate(intensity = sars2) %>%
  dplyr::group_by(region) %>%
  dplyr::filter(intensity <= quantile(intensity, 0.97, na.rm = TRUE)) %>%
  dplyr::ungroup() %>%
  dplyr::select(sw_id, county, flow_rate, population_served, intensity, pcr_lab, date, region) %>%
  dplyr::mutate(floor_date = floor_date(date, unit = "week", week_start = 1))

# Add region2 mapping
ww.data <- ww.data %>%
  dplyr::mutate(region2 = ifelse(region %in% downstate_regions, "Downstate", "Upstate"))

# ========================================
# CALCULATE SD BY REGION (PARALLEL)
# ========================================

cl <- makeCluster(detectCores() - 1)
registerDoParallel(cl)

# SD for 10 regions
ww_sd_region <- foreach(j = na.omit(unique(ww.data$region)),
                        .combine = 'rbind',
                        .packages = c('tidyverse')) %dopar% {
                          
                          ww <- ww.data %>% dplyr::filter(region == j)
                          datalist1 <- list()
                          
                          for(i in unique(ww$floor_date)) {
                            date.upper <- as.Date(i)
                            date.lower <- as.Date(i-range)
                            ww_subset <- ww %>% dplyr::filter(between(floor_date, date.lower, date.upper))
                            
                            datalist1[[as.character(i)]] <- data.frame(
                              floor_date = i,
                              sd = sd(ww_subset$intensity, na.rm = TRUE),
                              date.lower=as.Date(i-range)
                            )
                          }
                          
                          sd_df <- do.call(rbind, datalist1)
                          sd_df$region <- j
                          sd_df
                        }

# SD for Upstate/Downstate
ww_sd_region2 <- foreach(j = c("Upstate", "Downstate"),
                         .combine = 'rbind',
                         .packages = c('tidyverse')) %dopar% {
                           
                           ww <- ww.data %>% dplyr::filter(region2 == j)
                           datalist1 <- list()
                           
                           for(i in unique(ww$floor_date)) {
                             date.upper <- as.Date(i)
                             date.lower <- as.Date(i-range)
                             ww_subset <- ww %>% dplyr::filter(between(floor_date, date.lower, date.upper))
                             
                             datalist1[[as.character(i)]] <- data.frame(
                               floor_date = i,
                               sd = sd(ww_subset$intensity, na.rm = TRUE),
                               date.lower= as.Date(i-range)
                             )
                           }
                           
                           sd_df <- do.call(rbind, datalist1)
                           sd_df$region <- j
                           sd_df
                         }

stopCluster(cl)

ww_sd_region$floor_date <- as.Date(ww_sd_region$floor_date)
ww_sd_region2$floor_date <- as.Date(ww_sd_region2$floor_date)

# ========================================
# BUILD WASTEWATER OUTPUT (POPULATION-WEIGHTED)
# ========================================

# 10-region: weighted mean across WWTPs using population_served as weight
ww_regional <- ww.data %>%
  dplyr::group_by(region, floor_date) %>%
  dplyr::summarise(
    reg.intensity = stats::weighted.mean(intensity, w = population_served, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  dplyr::left_join(ww_sd_region, by = c("floor_date", "region")) %>%
  dplyr::arrange(region, floor_date)

# Upstate/Downstate: weighted mean across WWTPs using population_served as weight
ww_region2 <- ww.data %>%
  dplyr::group_by(region2, floor_date) %>%
# dplyr::summarise(
#   reg.intensity = mean(intensity, na.rm = TRUE),
#   .groups = "drop"
# ) %>%
  
  dplyr::summarise(
    reg.intensity = mean(intensity, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  
  
  dplyr::rename(region = region2) %>%
  dplyr::left_join(ww_sd_region2, by = c("floor_date", "region")) %>%
  dplyr::arrange(region, floor_date)

# Stack both into a single input — "Upstate" and "Downstate" are just additional regions
ww_input <- dplyr::bind_rows(ww_regional, ww_region2)

write.csv(ww_input, "ts2_v2.csv", row.names = FALSE)

# ========================================
# WEIGHTED VS UNWEIGHTED INTENSITY COMPARISON
# ========================================

# ww_regional_check <- ww.data %>%
#   dplyr::group_by(region, floor_date) %>%
#   dplyr::summarise(
#     reg.intensity.weighted   = weighted.mean(intensity, w = population_served, na.rm = TRUE),
#     reg.intensity.unweighted = mean(intensity, na.rm = TRUE),
#     .groups = "drop"
#   ) %>%
#   tidyr::pivot_longer(
#     cols = c(reg.intensity.weighted, reg.intensity.unweighted),
#     names_to  = "method",
#     values_to = "intensity"
#   ) %>%
#   dplyr::mutate(
#     method = dplyr::recode(method,
#                            reg.intensity.weighted   = "Weighted",
#                            reg.intensity.unweighted = "Unweighted"
#     )
#   )
# 
# regions_list <- unique(ww_regional_check$region)
# n_per_page   <- 1
# 
# for(i in seq(1, length(regions_list), by = n_per_page)) {
#   
#   regions_subset <- regions_list[i:min(i + n_per_page - 1, length(regions_list))]
#   
#   p <- ww_regional_check %>%
#     dplyr::filter(region %in% regions_subset,
#                   floor_date >= as.Date("2022-04-01"),
#                   floor_date <= as.Date("2024-12-31")) %>%
#     ggplot2::ggplot(ggplot2::aes(x = floor_date, y = intensity, color = method)) +
#     ggplot2::geom_line(linewidth = 0.7, alpha = 0.8) +
#     ggplot2::facet_wrap(~ region, scales = "free_y", ncol = 2) +
#     ggplot2::scale_color_manual(values = c("Weighted" = "steelblue", "Unweighted" = "firebrick")) +
#     ggplot2::scale_x_date(date_labels = "%Y-%m", date_breaks = "6 months") +
#     ggplot2::labs(
#       title = "Weighted vs Unweighted Regional Intensity",
#       x     = NULL,
#       y     = "Intensity",
#       color = NULL
#     ) +
#     ggplot2::theme_minimal(base_size = 12) +
#     ggplot2::theme(
#       strip.text      = ggplot2::element_text(size = 10, face = "bold"),
#       axis.text.x     = ggplot2::element_text(angle = 45, hjust = 1, size = 8),
#       legend.position = "top"
#     )
#   
#   print(p)
# }



#===============================================================================
# CASE DATA
#===============================================================================

cases <- read.csv('nys_case_data.csv')

cases <- cases %>%
  dplyr::rename(cases.100k = Cases.Per.100k.PCR,
                county = Geography.Description) %>%
  dplyr::mutate(floor_date = floor_date(mdy(Test.Date), 'week')) %>%
  left_join(regions %>% dplyr::select(region, county), by = "county") %>%
  dplyr::filter(Geography.Level == 'COUNTY') %>%
  dplyr::group_by(region, floor_date) %>%
  dplyr::mutate(region.average = mean(cases.100k, na.rm = TRUE)) %>%
  dplyr::ungroup()

# Calculate SD by region (parallel)
cl <- makeCluster(detectCores() - 1)
registerDoParallel(cl)

case_sd <- foreach(j = na.omit(unique(cases$region)),
                   .combine = 'rbind',
                   .packages = c('tidyverse')) %dopar% {
                     
                     c <- cases %>% dplyr::filter(region == j)
                     datalist1 <- list()
                     
                     for(i in unique(c$floor_date)) {
                       date.upper <- as.Date(i)
                       date.lower <- as.Date(i-range)
                       c_subset <- c %>% dplyr::filter(between(floor_date, date.lower, date.upper))
                       
                       datalist1[[as.character(i)]] <- data.frame(
                         floor_date = i,
                         sd = sd(c_subset$cases.100k, na.rm = TRUE)
                       )
                     }
                     
                     sd_df <- do.call(rbind, datalist1)
                     sd_df$region <- j
                     sd_df
                   }

stopCluster(cl)

case_sd$floor_date <- as.Date(case_sd$floor_date)

case_sd$floor_date <- as.Date(case_sd$floor_date)

case <- cases %>%
  left_join(case_sd, by = c("floor_date", "region")) %>%
  arrange(region, floor_date) %>%
  distinct(region, floor_date, .keep_all = TRUE)

# Upstate/Downstate cases
cases <- cases %>%
  dplyr::mutate(region2 = ifelse(region %in% downstate_regions, "Downstate", "Upstate"))

# SD for Upstate/Downstate
cl <- makeCluster(detectCores() - 1)
registerDoParallel(cl)

case_sd_r2 <- foreach(j = c("Upstate", "Downstate"),
                      .combine = 'rbind',
                      .packages = c('tidyverse')) %dopar% {
                        
                        c <- cases %>% dplyr::filter(region2 == j)
                        datalist1 <- list()
                        
                        for(i in unique(c$floor_date)) {
                          date.upper <- as.Date(i)
                          date.lower <- as.Date(i-range)
                          c_subset <- c %>% dplyr::filter(between(floor_date, date.lower, date.upper))
                          
                          datalist1[[as.character(i)]] <- data.frame(
                            floor_date = i,
                            sd = sd(c_subset$cases.100k, na.rm = TRUE)
                          )
                        }
                        
                        sd_df <- do.call(rbind, datalist1)
                        sd_df$region <- j
                        sd_df
                      }

stopCluster(cl)

case_sd_r2$floor_date <- as.Date(case_sd_r2$floor_date)

# Regional averages for Upstate/Downstate
case_region2 <- cases %>%
  dplyr::group_by(region2, floor_date) %>%
  dplyr::summarise(region.average = mean(cases.100k, na.rm = TRUE), .groups = "drop") %>%
  dplyr::rename(region = region2) %>%
  dplyr::left_join(case_sd_r2, by = c("floor_date", "region")) %>%
  dplyr::arrange(region, floor_date)

# Stack 10 regions + Upstate/Downstate into one file
case <- dplyr::bind_rows(case, case_region2)

write.csv(case, 'cases_surge_v2.csv', row.names = FALSE)

#===============================================================================
# HOSPITALIZATION DATA
#===============================================================================

hos <- read.csv('hospitalizations.csv')
hos$county <- str_to_title(tolower(hos$county))
hos$date <- mdy(hos$date)

hos <- hos %>%
  dplyr::mutate(floor_date = floor_date(date, 'week')) %>%
  dplyr::left_join(regions %>% dplyr::select(region, county, county_pop), by = "county") %>%
  dplyr::group_by(county, date) %>%
  dplyr::mutate(
    county_total = sum(new_covid),
    coef = county_pop / 100000
  ) %>%
  dplyr::distinct(county, date, .keep_all = TRUE) %>%
  dplyr::mutate(hos.100k = county_total / coef) %>%
  dplyr::ungroup() %>%
  dplyr::group_by(region, floor_date) %>%
  dplyr::mutate(region.average = mean(hos.100k, na.rm = TRUE)) %>%
  dplyr::ungroup()

# Calculate SD by region (parallel)
cl <- makeCluster(detectCores() - 1)
registerDoParallel(cl)

hos_sd <- foreach(j = na.omit(unique(hos$region)),
                  .combine = 'rbind',
                  .packages = c('tidyverse')) %dopar% {
                    
                    h <- hos %>% dplyr::filter(region == j)
                    datalist1 <- list()
                    
                    for(i in unique(h$floor_date)) {
                      date.upper <- as.Date(i)
                      date.lower <- as.Date(i-range)
                      h_subset <- h %>% dplyr::filter(between(floor_date, date.lower, date.upper))
                      
                      datalist1[[as.character(i)]] <- data.frame(
                        floor_date = i,
                        sd = sd(h_subset$hos.100k, na.rm = TRUE)
                      )
                    }
                    
                    sd_df <- do.call(rbind, datalist1)
                    sd_df$region <- j
                    sd_df
                  }

stopCluster(cl)

hos_sd$floor_date <- as.Date(hos_sd$floor_date)

hos_data <- hos %>%
  dplyr::left_join(hos_sd, by = c("floor_date", "region")) %>%
  dplyr::arrange(region, floor_date) %>%
  dplyr::distinct(region, floor_date, .keep_all = TRUE)

# Upstate/Downstate hospitalizations
hos <- hos %>%
  dplyr::mutate(region2 = ifelse(region %in% downstate_regions, "Downstate", "Upstate"))

# SD for Upstate/Downstate
cl <- makeCluster(detectCores() - 1)
registerDoParallel(cl)

hos_sd_r2 <- foreach(j = c("Upstate", "Downstate"),
                     .combine = 'rbind',
                     .packages = c('tidyverse')) %dopar% {
                       
                       h <- hos %>% dplyr::filter(region2 == j)
                       datalist1 <- list()
                       
                       for(i in unique(h$floor_date)) {
                         date.upper <- as.Date(i)
                         date.lower <- as.Date(i-range)
                         h_subset <- h %>% dplyr::filter(between(floor_date, date.lower, date.upper))
                         
                         datalist1[[as.character(i)]] <- data.frame(
                           floor_date = i,
                           sd = sd(h_subset$hos.100k, na.rm = TRUE)
                         )
                       }
                       
                       sd_df <- do.call(rbind, datalist1)
                       sd_df$region <- j
                       sd_df
                     }

stopCluster(cl)

hos_sd_r2$floor_date <- as.Date(hos_sd_r2$floor_date)

# Regional averages for Upstate/Downstate
hos_region2 <- hos %>%
  dplyr::group_by(region2, floor_date) %>%
  dplyr::summarise(region.average = mean(hos.100k, na.rm = TRUE), .groups = "drop") %>%
  dplyr::rename(region = region2) %>%
  dplyr::left_join(hos_sd_r2, by = c("floor_date", "region")) %>%
  dplyr::arrange(region, floor_date)

# Stack 10 regions + Upstate/Downstate into one file
hos_data <- dplyr::bind_rows(hos_data, hos_region2)

write.csv(hos_data, "hos_data2.csv", row.names = FALSE)
