# config.R
# ------------------------------------------------------------------------------
# Central Configuration for Methylation Pipeline
# ------------------------------------------------------------------------------

library(yaml)
library(here)

# 1. Load Configuration from YAML
config_path <- here("config.yaml")
if (!file.exists(config_path)) {
  stop("Configuration file not found: ", config_path)
}

CONFIG <- read_yaml(config_path)

# 2. Type Conversion (YAML lists -> R vectors)
# The 'yaml' package reads lists by default; we need vectors for processing logic.
CONFIG$params$chromosomes   <- unlist(CONFIG$params$chromosomes)
CONFIG$cols$bedmethyl_names <- unlist(CONFIG$cols$bedmethyl_names)
CONFIG$cols$select_indices  <- unlist(CONFIG$cols$select_indices)
CONFIG$cols$select_names    <- unlist(CONFIG$cols$select_names)
CONFIG$cols$picked_names    <- unlist(CONFIG$cols$picked_names)

# 3. Directory Setup
# Create output directories if they don't exist
if(!dir.exists(CONFIG$paths$data_dir)) dir.create(CONFIG$paths$data_dir, recursive = TRUE)
if(!dir.exists(CONFIG$paths$res_dir))  dir.create(CONFIG$paths$res_dir, recursive = TRUE)
if(!dir.exists(CONFIG$paths$log_dir))  dir.create(CONFIG$paths$log_dir, recursive = TRUE)

message("Configuration loaded from: ", config_path)