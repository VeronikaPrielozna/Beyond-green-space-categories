
# Beyond green-space categories: Site attributes and cross-taxon community associations in Czech cities

## Overview

This repository contains R scripts supporting the statistical analyses and figure preparation for the manuscript *Beyond green-space categories: Site attributes and cross-taxon community associations in Czech cities*.

The study examines species richness and community composition of vascular plants, butterflies and birds across 36 urban green spaces in six Czech cities: Brno, Ostrava, Žďár nad Sázavou, České Budějovice, Plzeň and Hodonín.

The primary analyses include 35 sites, with Vítkovice Steel (Ostrava) excluded following influence diagnostics. The complete 36-site dataset is retained for supplementary sensitivity analyses.

## Data availability

The dataset supporting these analyses is deposited in Figshare:

https://doi.org/10.6084/m9.figshare.35173009

The dataset includes environmental characteristics and biological records of vascular plants, butterflies and birds.

## Repository contents

The repository contains 13 R scripts covering the primary statistical analyses, supplementary sensitivity analyses and preparation of manuscript figures.

| Script | Description |
|--------|-------------|
| `00_prepare_data.R` | Data import, validation and preparation of the primary 35-site dataset |
| `01_environment_ordination.R` | Factor analysis of mixed data (FAMD) and characterisation of environmental gradients |
| `02a_species_richness_environment.R` | Generalised linear models examining associations between species richness and environmental gradients |
| `02b_richness_diagnostics.R` | Species richness model diagnostics and leave-one-site-out sensitivity analysis |
| `03_species_composition_environment.R` | Associations between environmental gradients and community composition |
| `04_dbRDA.R` | Principal coordinates analysis (PCoA), differences among cities and cross-taxon community associations using distance-based redundancy analysis (dbRDA) |
| `05_ordination_sensitivity.R` | Sensitivity to the number of retained ordination axes |
| `06_cover_composition_sensitivity.R` | Sensitivity to alternative zero-replacement values in compositional vegetation-cover data |
| `07_plant_abundance_sensitivity.R` | Sensitivity to the use of semi-quantitative vascular plant scores instead of presence–absence data |
| `08_S4_Vitkovice_reanalysis.R` | Sensitivity to the inclusion of Vítkovice Steel and the industrial context variable |
| `09_FAMD_scree_plot.R` | FAMD scree plot and explained inertia |
| `10_study_area_maps.R` | Geographical distribution of study cities and sampling sites (Figure 1) |
| `11_site_photographs.R` | Assembly of representative field photographs into a multi-panel figure (Figure 2) |

The `osm_cache/` directory contains cached OpenStreetMap road network data for the six study cities, enabling the reproduction of Figure 1 without repeated downloads of road data.
Road network data © OpenStreetMap contributors, available under the Open Database License (ODbL).

## Reproducing the analyses

The statistical analyses were performed in R version 4.5.2.

1. Download the analytical dataset from Figshare.
2. Download the R scripts from this repository.
3. Install the R packages required by the individual scripts.
4. Run `00_prepare_data.R` and select the analytical Excel workbook when prompted.
5. Run the subsequent analytical scripts in numerical order, following the instructions provided in each script.

The primary analyses are based on 35 study sites. The complete dataset of 36 sites is used for the sensitivity analyses examining the influence of Vítkovice Steel.

The map generation script uses the cached OpenStreetMap road network data provided in the `osm_cache/` directory. The working directory should be set to the repository root to ensure that the cached files are detected.
The photograph preparation script requires the original site photographs.

## Software environment

Information on the R version, operating system and package versions used for the analyses is provided in `sessionInfo.txt`.

## Funding

This research was supported by the Technology Agency of the Czech Republic (TA CR) under project **SS07010206 (2024–2026)**, *Importance and management of marginal types of urban greenery for sustainable development of settlements in time of climate changes*.

## Citation

When using the data or analytical scripts, please cite the associated manuscript.

- **Manuscript DOI:** To be added.
- **[Dataset DOI](https://doi.org/10.6084/m9.figshare.35173009)**

## Licence

The R scripts are distributed under the licence specified in the `LICENSE` file.
