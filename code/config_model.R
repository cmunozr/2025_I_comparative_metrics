# This is the central configuration file for a single experimental run.

run_config <- list(
  
  # A unique ID for the model's structure (data, formulas, random effects).
  # This should match an entry in experiments_log/model_definition_log.csv
  model_id = "fbs_M017",
  model_mode = "paired", # "paired" or "legacy"
  
  # MCMC sampling parameters
  mcmc = data.frame(
    samples = 1000,
    thin = 250,
    n_chains = 4,
    transient_proportion = 0.5, # following standard method on Hmsc course
    adapt_nf_proportion = 0.4 # following standard method on Hmsc course
  ),

  component_mcmc = list(
    PA = data.frame(
      samples = 1000,
      thin = 150,
      n_chains = 4,
      transient_proportion = 0.5,
      adapt_nf_proportion = 0.4
    ),
    aCp = data.frame(
      samples = 1000,
      thin = 250,
      n_chains = 4,
      transient_proportion = 0.5,
      adapt_nf_proportion = 0.4
    )
  ),
  
  # GPU parameters
  gpu = list(
    execution_mode = 3,
    n_gpus_available = 2
  ),

  # Paths for large spatial data, indexed by operating system.
  paths = list(
    # Roots searched for downloaded raster folders.
    covariate_search_roots = list(
      Windows = c("D:/", "E:/", "C:/"),
      Linux = "/media/pitm/My Passport/",
      Darwin = "/media/pitm/My Passport/"
    ),
    # Preferred locations for new downloads; Windows order is used for disk-space selection.
    covariate_output_roots = list(
      Windows = c("D:/", "E:/"),
      Linux = "/media/pitm/My Passport/",
      Darwin = "/media/pitm/My Passport/"
    ),
    dem_download_dir = list(
      Windows = "C:/DEM_Finland",
      Linux = "/media/pitm/My Passport/DEM_Finland",
      Darwin = "/media/pitm/My Passport/DEM_Finland"
    ),
    # Select results and temporary paths by host name, then operating system, then default.
    execution_profiles = list(
      gurnah = list(
        scenario_results_dir = "/export/scratch/tmp/munozcs/results",
        metric_results_dir = "/export/scratch/tmp/munozcs/results",
        analysis_results_dir = "/export/scratch/tmp/munozcs/results",
        worker_tmp_dir = "/export/scratch/tmp/munozcs/Rtmp"
      ),
      lema = list(
        scenario_results_dir = NULL,
        metric_results_dir = NULL,
        analysis_results_dir = "results",
        worker_tmp_dir = NULL
      ),
      Windows = list(
        scenario_results_dir = "results",
        metric_results_dir = "results",
        analysis_results_dir = "results",
        worker_tmp_dir = NULL
      ),
      default = list(
        scenario_results_dir = NULL,
        metric_results_dir = NULL,
        analysis_results_dir = "results",
        worker_tmp_dir = NULL
      )
    )
  ),
  
  # Server environment (for execution_mode = 3)
  server = list(
    # Remote Linux GPU-server paths; edit these centrally for your server.
    python_env = "/home/avesta/munozcs/Documents/hmsc-venv",
    nohup_dir = "/home/avesta/munozcs/Documents/nohup_chains",
    # Define the base server path for model files
    server_models_dir = "models" 
  ),
  
  # Cross-validation
  cv = list(
    k = 4,
    mcmc = data.frame(
      samples = 1000,
      thin = 150,
      n_chains = 4,
      transient_proportion = 0.5, # following standard method on Hmsc course
      adapt_nf_proportion = 0.4 # following standard method on Hmsc course
    )
  ),
  # test-set
  test = list(
    test_dir = file.path("data", "fbs", "route_distance_2km_metso_control.csv")
  ) 
)

# Fitted runs used by downstream scripts; update these when selecting different fits.
selected_models <- list(
  PA = "fbs_M017PA_thin_150_samples_1000_chains_4",
  aCp = "fbs_M017aCp_thin_250_samples_1000_chains_4"
)

# Function to create the run name
generate_run_name <- function(config) {
  paste0(
    config$model_id,
    "_thin_", config$mcmc$thin,
    "_samples_", config$mcmc$samples,
    "_chains_", config$mcmc$n_chains
  )
}

get_platform_path <- function(path_by_platform, platform = Sys.info()[["sysname"]]) {
  path <- path_by_platform[[platform]]
  if (is.null(path)) {
    stop("Set a path for this platform in run_config$paths: ", platform)
  }
  path
}

get_execution_paths <- function(
  config = run_config,
  host = Sys.info()[["nodename"]],
  platform = Sys.info()[["sysname"]]
) {
  profiles <- config$paths$execution_profiles
  if (host %in% names(profiles)) {
    profiles[[host]]
  } else if (platform %in% names(profiles)) {
    profiles[[platform]]
  } else {
    profiles$default
  }
}
