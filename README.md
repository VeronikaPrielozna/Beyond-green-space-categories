
# Beyond green-space categories: Site attributes and cross-taxon community associations in Czech cities

## Overview

This repository contains R scripts supporting the statistical analyses presented in the manuscript *Beyond green-space categories: Site attributes and cross-taxon community associations in Czech cities*.

The study examines species richness and community composition of vascular plants, butterflies and birds across 36 urban green spaces in six Czech cities: Brno, Ostrava, Žďár nad Sázavou, České Budějovice, Plzeň and Hodonín.

The primary analyses include 35 sites, with Vítkovice Steel excluded following influence diagnostics. The complete 36-site dataset is retained for supplementary sensitivity analyses.

## Repository contents

The repository contains 13 R scripts covering the primary statistical analyses, supplementary analyses and generation of manuscript figures.

| Script | Description |
|---|---|
| `00_prepare_data.R` | Data import, validation and preparation of the primary 35-site dataset |
| `01_environment_ordination.R` | Factor analysis of mixed data (FAMD) and characterisation of environmental gradients |
| `02a_species_richness_environment.R` | Generalised linear models of species richness |
| `02b_richness_diagnostics.R` | Richness model diagnostics and leave-one-site-out sensitivity analysis |
| `03_species_composition_environment.R` | Associations between environmental gradients and community composition |
| `04_dbRDA.R` | PCoA, city-level differences and community composition associations using dbRDA |
| `05_ordination_sensitivity.R` | Sensitivity to the number of retained ordination axes |
| `06_cover_composition_sensitivity.R` | Sensitivity to alternative zero-replacement values in compositional vegetation data |
| `07_plant_abundance_sensitivity.R` | Sensitivity to the representation of vascular plant data |
| `08_S4_Vitkovice_reanalysis.R` | Sensitivity to the inclusion of Vítkovice Steel and industrial context |
| `09_FAMD_scree_plot.R` | FAMD scree plot and explained inertia |
| `10_study_area_maps.R` | Generation of maps showing the geographical distribution of study cities and sampling sites |
| `11_site_photographs.R` | Assembly of representative field photographs into a multi-panel manuscript figure |

## Funding

This research was supported by the Technology Agency of the Czech Republic (TA CR) under project **SS07010206 (2024–2026)**, *Importance and management of marginal types of urban greenery for sustainable development of settlements in time of climate changes*.

## Citation

When using the data or analytical scripts, please cite the associated manuscript.

- **Manuscript DOI:** To be added.
- **[Dataset DOI](https://doi.org/10.6084/m9.figshare.35173009)**
