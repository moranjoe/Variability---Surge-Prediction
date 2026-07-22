library(sf)
library(tidyverse)
library(tigris)

#===============================================================================
# DATA PREP - WASTEWATER, CASES, HOSPITALIZATIONS
#===============================================================================

setwd("~/SU/R")
pacman::p_load(doParallel, foreach, tidyverse, lubridate, zoo)

#===============================================================================
# WASTEWATER DATA
# PULL DATA FROM GITHUB
# ==============================================================================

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
  distinct(sample_location_specify, .keep_all=TRUE)

# ======================================
# REGIONAL SPATIAL DATA
#=======================================
regions <- read.csv("County_Region.csv")
regions <- regions %>%
  dplyr::select(county, region, region_pop)

ny_counties <- counties(state = "NY", cb = TRUE, resolution = "5m", year = 2020)
ny_counties <- ny_counties %>%
  rename(county = NAME) %>%
  left_join(regions, by = "county")
ny_counties <- st_transform(ny_counties, crs = st_crs(ny_sf))

ny_regions <- ny_counties %>%
  group_by(region) %>%
  summarise(
    region_pop = first(region_pop),
    geometry = st_union(geometry)
  )

# Get centroids for label placement
region_labels <- ny_regions %>%
  mutate(
    centroid = st_centroid(geometry),
    x = st_coordinates(centroid)[, 1],
    y = st_coordinates(centroid)[, 2],
    label = paste0(region, "\n(", scales::comma(region_pop), ")")
  )

ggplot() +
  geom_sf(data = ny_counties, alpha = 0, color = "grey70") +
  geom_sf(data = ny_regions, alpha = 0, linewidth = 1) +
  geom_text(
    data = region_labels,
    aes(x = x, y = y, label = label),
    size = 3.5,
    fontface = "bold",
    lineheight = 0.9
  ) +
  theme_void()
