# Variability and Surge Prediction

R pipeline for detecting the onset and termination of epidemic surges across four surveillance data streams in New York State: SARS-CoV-2 wastewater signal, reported COVID-19 cases, COVID-19 hospitalizations, and spatial synchrony (Moran's I). The pipeline evaluates detection performance both week by week and at the event level, produces regional figures, generates sequential pairwise comparisons between streams, and measures agreement across the metrics.

## Overview

Each surveillance stream has a master script and a matching surge detection script. The master script sets the analysis parameters, sources the detection routine, runs performance testing, and produces the figures and comparisons. Data preparation for the wastewater, case, and hospitalization streams is handled by a single prep script that feeds all three master scripts. The Moran's I stream is self contained and runs its own preparation and detection within one script. Two additional scripts produce the surge detection optimization figure and the regional map, and one script measures agreement across the streams.

## Requirements

Developed under R version 4.4.1 (2024-06-14 ucrt). Install the packages below before running.

```r
# Core packages used across the pipeline
library(tidyverse)   # includes dplyr, ggplot2, purrr, lubridate
library(zoo)
library(patchwork)
library(gt)
library(gtExtras)
library(rstatix)
library(psych)

# Spatial packages, used by morani_master_script.R and regions_map.R
library(sf)
library(sp)
library(spdep)

# Parallel performance testing, loaded with pacman::p_load() in some scripts
library(doParallel)
library(foreach)
```

Each script loads the packages it needs at the top of the file.

## Data

The CSV files needed to run the pipeline are included in this repository. The underlying data are also available from the New York State Health Data portal at https://health.data.ny.gov, which hosts the statewide COVID-19 wastewater surveillance dataset along with the related COVID-19 case and hospitalization datasets.

## Workflow

Suggested order. The three master scripts do not depend on one another and can be run in any order among themselves.

1. `data_prep2.R` prepares the time series inputs. Run this first.
2. `ww_master_script.R`, `cases_master_script.R`, and `hos_master_script.R`. Each one sources its own detection script and writes the regional CV time series files used later.
3. `morani_master_script.R` runs standalone.
4. `Kappa_Pearson_tests.R` runs after the master scripts. It reads the regional CV time series they produce.
5. `upstate_downstate_surge_progression.R` produces the surge detection optimization figure.
6. `regions_map.R` reads `County_Region.csv`, `concentration.csv`, and `sewersheds.csv`. It can be run at any time, independent of the master scripts.

## Files

### Data preparation

`data_prep2.R` prepares the wastewater, case, and hospitalization time series and hands them to the master scripts. Run this before the master scripts.

### Wastewater

`ww_master_script.R` is the wastewater master script. It sets the analysis parameters, sources `ww_surge_detection.R`, runs week by week and event level detection performance testing, produces the regional figures, and generates the sequential pairwise comparisons.

`ww_surge_detection.R` holds the surge detection routine for the wastewater stream. It is sourced by `ww_master_script.R`.

### Cases

`cases_master_script.R` is the case master script. It sets the parameters, sources `case_surge_detection_new.R`, runs week by week and event level performance testing, produces the regional figures, and generates the sequential pairwise comparisons.

`case_surge_detection_new.R` holds the surge detection routine for reported cases. It is sourced by `cases_master_script.R`.

### Hospitalizations

`hos_master_script.R` is the hospitalization master script. It sets the parameters, sources `hos_surge_detection_new.R`, runs week by week and event level performance testing, produces the regional figures, and generates the sequential pairwise comparisons.

`hos_surge_detection_new.R` holds the surge detection routine for hospitalizations. It is sourced by `hos_master_script.R`.

### Spatial synchrony (Moran's I)

`morani_master_script.R` is self contained. It performs its own data preparation and surge detection within the single script.

### Cross stream agreement

`Kappa_Pearson_tests.R` measures agreement between the surveillance metrics (wastewater, cases, and hospitalizations) using Cohen's kappa and Pearson correlation. It reads the regional CV time series files for the three streams, which are produced by the master scripts.

### Figures

`upstate_downstate_surge_progression.R` produces the five panel figure showing the optimization of the surge detection algorithm.

`regions_map.R` produces the methods figure showing the ten New York State economic development regions and the wastewater treatment plant (WWTP) locations. It reads `County_Region.csv`, `concentration.csv`, and `sewersheds.csv`.

### Data files

`County_Region.csv` is a crosswalk that links New York counties to the NYS economic development regions.

`concentration.csv` holds the SARS-CoV-2 wastewater concentration time series.

`hospitalizations.csv` holds the COVID-19 hospitalization time series.

`nys_case_data.csv` holds the New York State reported COVID-19 case time series.

`sewersheds.csv` holds reference information for the wastewater sampling sewersheds.

## Contact

For questions, contact ejmoran@syr.edu.
