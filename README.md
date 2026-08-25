# Variability and Surge Prediction

R source code for detecting the onset and termination of epidemic surges across four surveillance data streams in New York State: SARS-CoV-2 wastewater signal, reported COVID-19 cases, COVID-19 hospitalizations, and spatial autocorrelation (Moran's I). The pipeline evaluates detection performance both week by week and at the event level, produces regional figures, generates sequential pairwise comparisons between streams, and measures agreement across the metrics.

This repository contains the source code and the New York State surveillance data that the scripts run on. The data are included as CSV files, so the pipeline runs without any additional downloads.

## System requirements

### Software dependencies and operating systems

The software is written in R.

- R version 4.4.1
- Operating system: developed and tested on Windows 11 x64. R is cross platform, so the code is expected to run on macOS and Linux with the same packages. On macOS and Linux the spatial packages (`sf`, `sp`, `spdep`) require the system libraries GDAL, GEOS, and PROJ to be installed first.
- No non-standard hardware is required. The performance testing uses parallel processing across CPU cores (`doParallel` and `foreach`), but it runs on a standard multi core desktop.

R package dependencies:

```r
library(tidyverse)    # includes dplyr, ggplot2, purrr, lubridate
library(zoo)
library(patchwork)
library(gridExtra)    # arranging multi panel figures
library(gt)
library(gtExtras)
library(rstatix)
library(psych)        # agreement statistics
library(sf)           # spatial analysis and maps
library(sp)           # spatial analysis and maps
library(spdep)        # Moran's I
library(spData)       # spatial data used with spdep
library(tigris)       # US census geographies for the maps
library(RColorBrewer) # color palettes
library(doParallel)   # parallel performance testing
library(foreach)      # parallel performance testing
```

Each script loads the packages it needs at the top of the file.

### Versions the software has been tested on

Tested under the following environment.

```
R version 4.4.1 (2024-06-14 ucrt)
Platform: x86_64-w64-mingw32/x64
Running under: Windows 11 x64 (build 26200)

Attached package versions:
  tidyverse    2.0.0    (ggplot2 4.0.0, dplyr 1.1.4, tidyr 1.3.1,
                         readr 2.1.5, purrr 1.1.0, tibble 3.3.0,
                         stringr 1.5.2, forcats 1.0.0, lubridate 1.9.4)
  zoo          1.8-14
  patchwork    1.3.2
  gridExtra    2.3
  gt           1.1.0
  gtExtras     0.6.0
  rstatix      0.7.3
  psych        2.5.6
  sf           1.0-21
  sp           2.2-0
  spdep        1.4-1
  spData       2.3.4
  tigris       2.2.1
  RColorBrewer 1.1-3
  doParallel   1.0.17
  foreach      1.5.2
  iterators    1.0.14
  pacman       0.5.1
```

## Installation guide

### Instructions

1. Install R version 4.4.1 (or a compatible release) from CRAN at https://cran.r-project.org.
2. Install the required packages:

```r
install.packages(c(
  "tidyverse", "zoo", "patchwork", "gridExtra", "gt", "gtExtras",
  "rstatix", "psych", "sf", "sp", "spdep", "spData", "tigris",
  "RColorBrewer", "pacman", "doParallel", "foreach", "iterators"
))
```

3. Download or clone this repository.
4. Open the scripts and update the file paths near the top of each one so they point to the repository location on your machine. The scripts currently read the CSV files using absolute local paths.

### Typical install time

Roughly 15 to 30 minutes on a normal desktop computer, most of it spent installing the tidyverse and the spatial packages (`sf`, `sp`, `spdep`, and `tigris`). This is an estimate and depends on the connection and the system.

## Demo

### Instructions to run on the data

The CSV files in this repository are the full input data, so no separate or simulated dataset is needed, although the data is also available on https://www.health.data.ny.gov/. To run the pipeline:

1. Run `data_prep2.R` to prepare the time series.
2. Run one master script, for example `ww_master_script.R`, to run the surge detection, the performance testing, and the figures.

Update the file paths in the scripts before running, as described in the installation guide.

### Expected output

- Regional surge detection figures.
- Performance tables for week by week and event level detection (sensitivity, specificity, PPV, and NPV), produced as `gt` tables.
- Sequential pairwise comparison figures.
- The regional CV time series files (`ww_cv_timeseries_regional.csv`, `cases_cv_timeseries_regional.csv`, and `hos_cv_timeseries_regional.csv`), which are read by `Kappa_Pearson_tests.R`.

### Expected run time

Run time is measured in minutes, not hours. Several of the for loops may take several minutes to complete on a normal desktop computer.

## Instructions for use

### How to run the software on your own data

Format your data to match the columns of the included CSV files (`concentration.csv`, `nys_case_data.csv`, `hospitalizations.csv`, `County_Region.csv`, and `sewersheds.csv`). Point the scripts at your files, run `data_prep2.R`, and then run the master scripts.

### Reproducing the manuscript results

To reproduce the figures and results in the manuscript, run the scripts in this order.

1. `data_prep2.R` prepares the time series inputs.
2. `ww_master_script.R`, `cases_master_script.R`, and `hos_master_script.R` produce the regional figures, the week by week and event level performance tables, the sequential pairwise comparisons, and the regional CV time series files. The three master scripts are independent of one another.
3. `morani_master_script.R` produces the Moran's I spatial autocorrelation results.
4. `Kappa_Pearson_tests.R` produces the agreement results across the streams, using Cohen's kappa and Pearson correlation. Run it after the master scripts, since it reads the regional CV time series files they produce.
5. `upstate_downstate_surge_progression.R` produces the five panel figure showing the optimization of the surge detection algorithm.
6. `regions_map.R` produces the methods figure showing the ten New York State economic development regions and the wastewater treatment plant (WWTP) locations. It can be run independent of the master scripts.

## Data

The CSV files needed to run the pipeline are included in this repository. The underlying data are also available from the New York State Health Data portal at https://health.data.ny.gov, which hosts the statewide COVID-19 wastewater surveillance dataset along with the related COVID-19 case and hospitalization datasets.

## Repository contents

### Data preparation

`data_prep2.R` prepares the wastewater, case, and hospitalization time series and hands them to the master scripts.

### Wastewater

`ww_master_script.R` sets the analysis parameters, sources `ww_surge_detection.R`, runs week by week and event level performance testing, produces the regional figures, and generates the sequential pairwise comparisons.

`ww_surge_detection.R` holds the surge detection algorithm for the wastewater data stream. It is sourced by `ww_master_script.R`.

### Cases

`cases_master_script.R` sets the parameters, sources `case_surge_detection_new.R`, runs week by week and event level performance testing, produces the regional figures, and generates the sequential pairwise comparisons.

`case_surge_detection_new.R` holds the surge detection algorithm for reported cases. It is sourced by `cases_master_script.R`.

### Hospitalizations

`hos_master_script.R` sets the parameters, sources `hos_surge_detection_new.R`, runs week by week and event level performance testing, produces the regional figures, and generates the sequential pairwise comparisons.

`hos_surge_detection_new.R` holds the surge detection algorithm for hospitalizations. It is sourced by `hos_master_script.R`.

### Spatial autocorrelation (Moran's I)

`morani_master_script.R` is self contained. It performs its own data preparation and surge detection within the single script.

### Cross stream agreement

`Kappa_Pearson_tests.R` measures agreement between the surveillance metrics (wastewater, cases, and hospitalizations) using Cohen's kappa and Pearson correlation. It reads the regional CV time series files for the three streams, which are produced by the master scripts.

### Figures

`upstate_downstate_surge_progression.R` produces the five panel figure showing the optimization of the surge detection algorithm.

`regions_map.R` produces the methods figure showing the ten New York State economic development regions and the WWTP locations. It reads `County_Region.csv`, `concentration.csv`, and `sewersheds.csv`.

### Data files

`County_Region.csv` is a crosswalk that links New York counties to the NYS economic development regions.

`concentration.csv` holds the SARS-CoV-2 wastewater concentration time series.

`hospitalizations.csv` holds the COVID-19 hospitalization time series.

`nys_case_data.csv` holds the New York State reported COVID-19 case time series.

`sewersheds.csv` holds reference information for the wastewater sampling sewersheds.

## Contact

For questions, contact ejmoran@syr.edu -or- dalarsen@syr.edu.
