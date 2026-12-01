
# A model-based approach for multiple-metric biodiversity impact assessment: Has voluntary conservation improved Finnish forest bird biodiversity? 

This repository stores code and functions to automate the construction of Joint Species Distribution Models (J-SDM). These functions utilize Hmsc as the modelling engine. The Hmsc model provides predictions at the species-community level. This enables the spatial representation of biodiversity to analyse and evaluate biodiversity metrics’ performance and variation through environmental and spatial gradients while counting for uncertainties.

## Background

Biodiversity is declining rapidly, largely due to economic activities, posing significant risks to both the environment and financial sectors. Initiatives like BIOPATH are working to integrate biodiversity considerations into decision-making, which hinges on effective measurement. However, choosing the right biodiversity metrics is challenging, as there's a tension between business needs for simplicity and scientific needs for ecological complexity. The metric selected can significantly impact how biodiversity change is understood and addressed. This project aims to quantitatively compare various metrics to assess their accuracy in reflecting biodiversity states and trends under different forestry management scenarios, using birds as a focal taxon. We'll explore how well these metrics detect changes and how their sensitivity varies with sampling effort or spatial scale.

## Prerequisites

### Dependencies and files

This project uses both R and Python. R is used for model definition, preparation and import, diagnostics, predictions, diversity metrics, and downstream analyses. Python is used by the climate-data downloader and by the Hmsc-HPC engine for GPU model fitting. Install only the dependencies for the stages you plan to run.

* [R](https://cran.r-project.org/mirrors.html) version 4.5.2 (the version recorded in `renv.lock`)
* [RStudio](https://www.rstudio.com/products/rstudio/download/#download) version 1.4 or upper
* [Python](https://www.python.org/downloads/) version 3.10 or upper (required for GPU acceleration)
* This repository (2025_I_comparative_metrics)

### Libraries

#### R Libraries

The root-level [`renv.lock`](renv.lock) records the R package versions used by the project scripts and Quarto documents, including their required dependencies. From the repository root, install `renv` if needed and restore the recorded environment:

```r
install.packages("renv")
renv::restore()
```

The lockfile was created with R 4.5.2. Use that R version to restore the closest match to the recorded environment. Packages used only by optional scripts are included in the lockfile too.

#### Python Dependencies

For GPU model fitting, create the Linux virtual environment described in [code/gpu_instructions.md](code/gpu_instructions.md). The package versions and GPU details recorded for the analysis environment are in [code/gpu-environment-linux.txt](code/gpu-environment-linux.txt). This records the environment used for the analysis; it does not install or recreate that environment.

The GPU Python environment is separate from the R environment; follow the Linux setup instructions to create it.

The separate [climate-data downloader](code/_utilities_download_covariates_climatic.py) uses `cdsapi`. See the [CDS API setup manual](https://cds.climate.copernicus.eu/en/how-to-api).

## Documentation

For a deep dive into the code architecture, function parameters, and detailed methodology, please visit the full documentation: 
[![Ask DeepWiki](https://deepwiki.com/badge.svg)](https://deepwiki.com/cmunozr/2025_I_comparative_metrics)


This README provides a quick-start guide. For detailed function references (e.g., how `mean_species_abundance` is calculated), refer to the Wiki.

## How to run

The workflow is organized into sequential scripts (prefixed S01, S02, etc.) located in the `code/` directory.

### Machine-specific paths

Project folders such as `data/`, `models/`, and `results/` are relative to the repository. Edit the `paths` and `server` sections in [code/config_model.R](code/config_model.R) when your machine stores large covariates or GPU outputs elsewhere. The `paths$covariate_search_roots` values tell the R covariate scripts where to find downloaded raster folders; `paths$covariate_output_roots` and `paths$dem_download_dir` tell the download scripts where to write them. The `paths$execution_profiles` section sets results and temporary directories by compute host or operating system. Add or edit a profile for your host if needed. GPU Python and log directories remain under `server`.

The S01 Quarto file also has a local `root.dir` setting used when running chunks interactively. Point it to your checkout if you run those chunks from another computer.

The forest raster downloader currently checks free disk space with Windows `wmic`. Run that downloader on Windows or provide the raster files under one of the configured search roots.

### 1. Data Preparation & Model Definition
* **S01_define_models_finland_route_year.qmd**:
  * Loads Finnish Bird Survey (FBS) data, harmonizes taxonomy (FinBIF, ITIS), and filters by biotope.
  * Prepares covariates (Forest inventory, climate) and traits/phylogeny.
  * Constructs the presence-absence (PA) and abundance conditional on presence (aCp) unfitted Hmsc models. These are saved separately in `models/unfitted_RData/`, adding `PA` or `aCp` to the model ID. For example, `fbs_M017` creates `unfitted_fbs_M017PA.RData` and `unfitted_fbs_M017aCp.RData`.

### 2. Model Fitting (GPU Accelerated)
Fitting is performed using Python/TensorFlow for speed.

The model ID and MCMC parameters are defined in `code/config_model.R`. Set `model_mode` to `"paired"` to run the PA and aCp models using their respective settings in `component_mcmc`. Set it to `"legacy"` to run a single model using the exact `model_id` and the settings in `mcmc`. For example, older abundance models may use an ID without the `aCp` suffix, such as `fbs_M016`. The settings in `cv$mcmc` are used separately for validation models.

* **S02a_fit_models_gpu.R**: Reads the unfitted model and generates the necessary Python scripts (`.sh` files) and JSON configurations for the HPC/GPU environment.
* **Execution**: Run the generated shell scripts on your GPU server (refer to `code/gpu_instructions.md` for specific commands like `nohup ... &`).
* **S02b_fit_models_gpu_import_posterior.R**: Once MCMC sampling is complete, this script imports the posterior samples back into the R Hmsc object.

The current workflow uses the paired model mode. In `code/config_model.R`, `model_mode` is set to `"paired"`, and `selected_models` identifies the PA and aCp runs used by downstream scripts. S03c compares the available model results across folders.

### 3. Diagnostics & Evaluation
* **S03 Series**: Visualizes MCMC convergence (trace plots, effective sample size).
* **S04 Series**: Prepares route-blocked CV and METSO holdout models for GPU fitting, then imports their posteriors and calculates model fit indices (WAIC, AUC, Tjur's R2) using partition or internal evaluation.
* **S05 Series**: Generates plots summarizing model explanatory power.

### 4. Ecological Inference
* **S06_show_parameter_estimates.R**: Visualizes Beta parameters (environmental responses) and Gamma parameters (traits).
* **S07_visualize_responses.R**: Plots gradient responses for specific species or community traits.

### 5. Scenario Analysis & Metric Comparison
* **S08A_calculate_alfa.R**: Calculates an intermediate matrix for scenario predictions.
* **S08B_predict_scenarios.R**: Generates posterior predictions using the presence-absence (PA) and abundance conditional on presence (aCp) models for specific forestry scenarios (e.g., METSO conservation vs. Business-As-Usual).
* **S09_run_diversity_metrics.R**:
  * Calculates taxonomic and functional diversity metrics on the predicted communities.
  * Uses parallel processing (batching) to handle large posterior arrays.
  * Runs both the full and in-domain comparisons, writing results to `results/metrics/` and `results/metrics_indomain_both/`. The in-domain comparison requires `results/mop/mop_diagnostics_mask.csv`, generated by `_utilities_metso_domains.R`.
* **S10 Series**: Analyzes and visualizes the distribution of these metrics across scenarios (including `S10a_difference_analysis.R`).

### Data Requirements
Before running the modeling scripts (S01+), you must ensure the covariate and metso data is available. 
* **Automatic Download:** You can use the provide download scripts (see next) to get the required datasets (Metsakeskus, Luke, etc.).
* **FBS input:** Place `Vakiolinjat_routes.geojson` and `vakiolinja1_20250626.csv` to `vakiolinja3_20250626.csv` in `data/fbs/vakiolinja/`. The FBS observations require access from the original data provider and are not redistributed here.
* **Other inputs:**
  * Covariate dictionary and mapping workbook (included in the repository).
  * METSO files in `data/metso/`, including `treatment_control_standid.csv` and `raw2/matched_units.parquet`.
  * `data/utm35_zones/TM35_karttalehtijako.gpkg` (not included): download the [TM35 map-sheet division](https://www.maanmittauslaitos.fi/en/maps-and-spatial-data/datasets-and-interfaces/product-descriptions/map-sheet-division) from the National Land Survey of Finland. 2025-08-01 ([CC BY 4.0](https://www.maanmittauslaitos.fi/en/opendata-licence-cc40)).
* **Traits and processed data:** S01 reads AVONET's `AVONET2_eBird.xlsx` from `data/traits/AVONET/TraitData/` and creates `data/traits/TrData_complete.rds`, which S09 reads. Download the workbook from [OpenTraits](https://opentraits.org/datasets/avonet). Other model and prediction inputs are generated or provided locally.
* **Note:** Ensure you have sufficient disk space as defined in the source files.

### Structure of folders

The following is the expected folder structure. The covariate dictionary and mapping workbook are included in the repository; other data files must be obtained or generated locally.

```text
2025_I_comparative_metrics/
|-- code/                              # Included in this repository
|   |-- config_model.R                 # Central settings for the selected model run
|   |-- gpu_instructions.md            # GPU/HPC setup instructions
|-- data/
|   |-- covariates/
|   |   |-- pre_processed/             # Generated by Phase A scripts
|   |   |-- mapping_covariate_functions.xlsx  # Included in the repository
|   |   `-- dictionary_covariates.csv  # Included in the repository
|   |-- fbs/
|   |   `-- vakiolinja/
|   |       |-- Vakiolinjat_routes.geojson
|   |       |-- vakiolinja1_20250626.csv
|   |       |-- vakiolinja2_20250626.csv
|   |       `-- vakiolinja3_20250626.csv
|   |-- metso/
|   |   |-- raw/                       # Schultz et al. (in prep.)
|   |   |-- raw2/
|   |   `-- treatment_control_standid.csv
|   |-- traits/
|   |   |-- AVONET/                    # Tobias et al. (2022)
|   |   `-- TrData_complete.rds        # Input to S09
|   |-- utm35_zones/
|   |   `-- TM35_karttalehtijako.gpkg
|   `-- ecs24559-sup-0001-appendixs1.xlsx  # Bakx et al. (2024)
|-- experiments_log/                   # Included in this repository
|-- models/                            # Model objects and posterior samples
|-- results/                           # Analysis outputs
|-- .Rprofile                          # Activates the renv project
|-- 2025_I_comparative_metrics.Rproj   # RStudio project file
|-- .gitignore
|-- LICENSE
|-- .zenodo.json                       # Metadata used when creating a Zenodo release
|-- renv/                              # renv project setup
|   |-- .gitignore
|   |-- activate.R
|   `-- settings.json
|-- renv.lock                          # Recorded R package environment
`-- README.md
```

**Data access:** Finnish Bird Survey (FBS) transect records and raw pair counts are restricted and are not redistributed in this repository. They may be requested for research purposes through the FinBIF data request portal or from the Luomus bird monitoring team (aleksi.lehikoinen@helsinki.fi). The covariate dictionary and mapping workbook are included in the repository. AVONET trait data (Tobias et al., 2022) can be found at [OpenTraits](https://opentraits.org/datasets/avonet).

## Utilities and Project Architecture

In addition to the main workflow scripts (`S01`–`S10`), this repository contains `_utilities` scripts. These serve two distinct purposes:

### 1. Function Libraries (Backend)
These files contain core mathematical functions, model definitions, and prediction logic.
* **Do not run these directly.** They are automatically `source()`'d by the main analysis scripts (e.g., `S02`, `S08`, `S09`) as needed.

* `_utilities_diversity_metrics_functions.R` (Calculates MSA, Rao's Q, etc.)
* `_utilities_hmsc_gpu.R` (HPC/GPU configurations)
* `_utilities_transform_covariates.R` (Covariate processing and Hmsc XData construction)
* `_utilities_prediction_retry.R`: provides `filter_failed_tasks()`, which `S08B_predict_scenarios.R` uses to select prediction batches whose Parquet output is missing or empty, or whose error log indicates that a retry is needed. The workflow script sources this utility; do not run it directly.

`config_model.R` is the central control point for model selection, run settings, and machine-specific paths. The numbered scripts act as workflow drivers; shared utility functions are sourced by the relevant drivers. GPU-specific paths are grouped in the `server` section of this configuration.

### 2. Data Preparation Tools (Run-Once)
These are standalone scripts used to fetch raw data, construct specific datasets (e.g., the "Metso" conservation areas), or prepare inputs for later analysis. Run them when their inputs need to be created or updated; some can overwrite existing files.

#### Phase A: Initial Setup (Run before S01)
* **Covariate Acquisition:**
    * `_utilities_download_covariates.R`: Downloads the forest and other spatial covariate datasets used for extraction.
    * `_utilities_download_covariates_climatic.py`: Downloads the Nordic climate data used for the climatic covariates. Set the destination to a folder under one of the configured covariate search roots, for example: `python code/_utilities_download_covariates_climatic.py --output-dir "D:/nordic_climate"`.
    * `_utilities_download_metsakeskus.R`: Downloads Metsäkeskus forest stand datasets.
* **Covariate Pre-processing:**
    * `_utilities_preprocess_climatic_covariates.R`: Prepares the downloaded climate data for covariate extraction.
* **Study Design & Treatment Units (Metso):**
    * `_utilities_metso_trt_control_setup.R`: Prepares the selected treatment and control stand-year records.
    * `_utilities_metso_merge_metsakeskus.R`: Joins the selected records with Metsäkeskus stand geometries.
    * `_utilities_metso_trt_control_labelbydist.R`: Labels control stands according to their distance from METSO stands.
    * `_utilities_metso_testset_distance_based.R`: Identifies FBS routes close to METSO stands and creates the route-level holdout input used by S04.
* **Extract covariate values:**
    * `_utilities_fetch_covariates.R`: Extracts and preprocesses covariates for FBS route buffers and METSO/control stands.

#### Phase B: Scenario Construction (Run before S08)
Before running the scenario predictions in `S08`, you must generate the predictive covariate matrices (`XData`) for the different management scenarios.

* `_utilities_metso_calc_XData.R`: Calculates METSO and control stand covariates and keeps the environmental variables used by the selected PA model. Run after selecting the fitted model and when stand covariates need to be generated or updated.
* `_utilities_metso_domains.R`: Compares the selected model's FBS environmental covariates with METSO/control stand covariates using MOP and writes extrapolation summaries and `results/mop/mop_diagnostics_mask.csv`. Run after the fitted model and stand covariate datasets are available and before using the MOP mask in S09 or the MOP distances in S10.

#### Phase C: Diagnostics & Benchmarking (Optional)
These scripts are useful for testing the prediction engine before committing to the full prediction in `S08`.

* `_utilities_predict_scenarios_benchmark.R`
  * *Purpose:* Benchmark processing time using different batch sizes to optimize performance.
* `_utilities_predict_scenarios_replicates.R`
  * *Purpose:* Ensure the replication and consistency of the prediction generation process.

These scripts use earlier model and stand-data assumptions and should be reviewed before using them with a new model pair.

#### Phase D: Manuscript tables, figures, and supplementary material

These scripts prepare materials for the manuscript. Run each script after its own inputs are available; they do not all depend on S10.

* `_utilities_paper_tables.R`: Creates an HTML table and a LaTeX table summarising covariates across the survey, METSO, and BAU groups. It needs the selected model's covariate keys and the survey and stand-level covariate datasets.
* `_utilities_paper_figs.R`: Creates publication figures for model variance partitioning, Beta estimates, biodiversity metric consistency, and W1 marginal estimates. It uses outputs from S05/S06, S10a, and the metric-consistency analysis.
* `_utilities_paper_supplements.R`: Creates `results/supplementary/Supplementary_Tables.xlsx` with species-level survey summaries and model-performance results. It needs the S05b metric table, fitted models, species information, and METSO holdout partitions.

## Software references

* Laliberté, E., Legendre, P., & Shipley, B. (2014). *FD: Measuring Functional Diversity from Multiple Traits, and Other Tools for Functional Ecology*. R package, version 1.0-12.3. [Package citation](https://mirror.linux.ncsu.edu/cran/web/packages/FD/citation.html).
* Dray, S., & Dufour, A.-B. (2007). The ade4 package: implementing the duality diagram for ecologists. *Journal of Statistical Software, 22*(4), 1–20. [https://doi.org/10.18637/jss.v022.i04](https://doi.org/10.18637/jss.v022.i04).
* Tikhonov, G., et al. (2020). Joint species distribution modelling with the R-package Hmsc. *Methods in Ecology and Evolution, 11*, 442–447. [https://doi.org/10.1111/2041-210X.13345](https://doi.org/10.1111/2041-210X.13345).

The package versions used are recorded in [`renv.lock`](renv.lock).

* Kangas, J., & Wunder, S. (2026). *Voluntary national conservation payments retain biodiversity-relevant forest structure* [preprint]. [Research Square](https://doi.org/10.21203/rs.3.rs-10814387/v1).

* Ovaskainen, O., Winter, S., Tikhonov, G., et al. (2026). A digital twin for real-time biodiversity forecasting with citizen science data. *Nature Ecology & Evolution, 10*, 481–495. [https://doi.org/10.1038/s41559-025-02966-3](https://doi.org/10.1038/s41559-025-02966-3).

## Authors and contact

## Main developers

* [Carlos Jair Muñoz Rodriguez](https://www.linkedin.com/in/carlos-jair-munoz/)
* [Ullrika Sahlin](https://www.cec.lu.se/ullrika-sahlin)

## Collaborators

* [Henrik Smith](https://www.cec.lu.se/henrik-smith)
* [Daniele Silvestro](https://bsse.ethz.ch/cevo/the-group/people/person-detail.dsilvestro.html)
* [Dario Shultz](https://www.ilr1.uni-bonn.de/en/about-us/staff/dario-schulz)
* [Aleksi Lehikoinen](https://researchportal.helsinki.fi/en/persons/aleksi-lehikoinen)

## Acknowledgment

This work has been carried out with support from the [Mistra BIOPATH project](https://www.mistrabiopath.se/) — Aligning the Financial System with the Needs of Biodiversity. Additional support comes from [Greenpole](https://greenpole.se/), an interdisciplinary research effort generating evidence‑based decision tools for the sustainable management of Nordic forests.

## License

This project is licensed under the MIT License - see [LICENSE](LICENSE) for details.

## Software citation and release

Zenodo object [![DOI](https://zenodo.org/badge/github/950767782.svg)](https://doi.org/10.5281/zenodo.24721859)
