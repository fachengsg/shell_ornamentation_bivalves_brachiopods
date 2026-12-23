Shell ornamentation in bivalves and brachiopods
R workflow for comparing shell ornamentation–environment relationships in ecologically matched marine bivalves and brachiopods from the Mediterranean and eastern Atlantic. The analyses distinguish species-level environmental associations from patterns in recorded spatial assemblages, with seafloor temperature and water depth as the primary environmental predictors.
R scripts
Run the scripts in numerical order from the repository root.
Script	Purpose
`01_define_study_areas.R`	Defines the study regions and geographic exclusion.
`02_download_obis_occurrences.R`	Retrieves and caches OBIS occurrence records by region and clade.
`03_clean_obis_occurrences.R`	Cleans occurrence records and validates geographic coordinates.
`04_screen_species_and_match_ecology.R`	Applies K90 screening to bivalves, checks taxonomy against WoRMS, and selects epifaunal, non-mobile suspension feeders with validated ornamentation codes.
`05_prepare_matched_species_cells.R`	Constructs the species–0.01° grid-cell dataset and summarises the matched species pool.
`06_spatial_synthesis_all_occupied.R`	Summarises spatial coverage and ornamentation prevalence before environmental screening.
`07_extract_environment.R`	Prepares Bio-ORACLE environmental values, coastline distance and spatial coverage diagnostics.
`08_species_environment_models.R`	Fits species-level binomial GLMs and evaluates model sensitivity.
`09_assemblage_environment_patterns.R`	Describes ornamentation prevalence and environmental associations across H3 assemblages.
`10_assemblage_inference.R`	Evaluates associations using species-label permutations and spatial randomization, with spatial and species-influence diagnostics.
`11_environmental_contributions.R`	Compares environmental models and assesses held-out predictive performance using family and spatial cross-validation.
`12_cross_clade_scale_synthesis.R`	Synthesises cross-clade and cross-scale patterns, including paired spatial comparisons and occupancy effects.
`13_manuscript_figures_tables_aligned.R`	Generates manuscript results figures and tables, including supplementary materials, without refitting models. The conceptual Figure 1 is prepared separately.
Data sources
OBIS: marine occurrence records.
WoRMS: taxonomic name validation.
Bio-ORACLE: marine environmental layers, accessed via `sdmpredictors` (v2-series layer codes are specified in Script 07).
GSHHG: coastline data (v2.3.7).
`Ornamentation_species_master_K90_reviewed_20261027.xlsx`: compiled species-level taxonomy, ecology and shell ornamentation data. Place this workbook in `inputs/` or the repository root.
Reproducibility
Install the required R packages before running the workflow:
```r
install.packages(c(
  "data.table", "sf", "s2", "raster", "h3jsr", "readxl",
  "robis", "worrms", "sdmpredictors", "brglm2",
  "detectseparation", "ggplot2", "patchwork",
  "rnaturalearth", "scales"
))
```
For exact reproduction of the manuscript, use the original data snapshot, cached OBIS and WoRMS queries, archived environmental grid, corresponding Bio-ORACLE rasters and GSHHG archive, and matching R package versions. Retain the original relative paths (`outputs/cache/`, `cache/bio_oracle/`, `cache/gshhg/` and `outputs/`). Downloads and new environmental extractions are disabled by default to protect the archived dataset. Enabling them to rebuild missing inputs may produce a different dataset as external databases are updated.
Intermediate datasets and model objects are stored in `outputs/`, diagnostic figures and tables in `outputs/figures/` and `outputs/tables/`, and manuscript-ready results in `outputs/manuscript/`.
The code and associated study-generated data are intended for permanent archival with a DOI upon manuscript acceptance.
