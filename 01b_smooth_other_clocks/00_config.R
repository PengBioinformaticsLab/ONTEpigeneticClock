# 00_config.R
# ------------------------------------------------------------------------------
# CENTRAL CONFIGURATION
# Source this file at the start of every script: source("00_config.R")
# ------------------------------------------------------------------------------

# --- 1. Directories -----------------------------------------------------------

# Use Sys.getenv to allow overriding on different clusters/machines without code changes.
# Default falls back to your current hardcoded path.
DIR_RAW_DATA <- Sys.getenv(
  "METHYL_RAW_DATA",
  "/N/slate/stevbroo/memrobin_modkit_pileup/MODKIT_PILEUP_PROB0.75/OUTPUT"
)

run_suffix <- Sys.getenv("RUN_SUFFIX", "")

DIR_REF <- "../ref"
# Unifying data path to avoid the mismatch between 'data/' and 'data/other_clocks/'
DIR_DATA <- paste0("../data/old/smoothed", run_suffix)
DIR_RES  <- paste0("../res/other_clocks_smoothed", run_suffix)
DIR_TEMP <- paste0("temp_matrices", run_suffix)
DIR_LOGS <- "logs"

# --- 2. Input/Output Files ----------------------------------------------------

FILE_SAMPLE_MANIFEST <- file.path("samples_matrix_other_clocks.txt")

# Reference Manifests
FILES_MANIFEST <- list(
  hm27  = file.path(DIR_REF, "HM27.hg38.manifest.tsv.gz"),
  hm450 = file.path(DIR_REF, "HM450.hg38.manifest.tsv.gz"),
  epic  = file.path(DIR_REF, "EPIC.hg38.manifest.tsv.gz")
)

# --- 3. Clock Definitions -----------------------------------------------------

# Centralized logic for all clock parameters.
# - loci_file: Relative to DIR_REF
# - h5_*:      Relative to DIR_DATA
# - clock_fn:  The exact string name required by the dnaMethyAge package
CLOCKS <- list(
  hannum = list(
    loci_file = "hannum_loci.rds",
    h5_cov    = "cov_matrix_hannum.h5",
    h5_beta   = "beta_matrix_hannum.h5",
    clock_fn  = "HannumG2013"
  ),
  horvath = list(
    loci_file = "horvath_loci.rds",
    h5_cov    = "cov_matrix_horvath.h5",
    h5_beta   = "beta_matrix_horvath.h5",
    clock_fn  = "HorvathS2013"
  ),
  levine = list(
    loci_file = "levine_loci.rds",
    h5_cov    = "cov_matrix_levine.h5",
    h5_beta   = "beta_matrix_levine.h5",
    clock_fn  = "LevineM2018"
  ),
  shireby = list(
    loci_file = "shireby_loci.rds",
    h5_cov    = "cov_matrix_shireby.h5",
    h5_beta   = "beta_matrix_shireby.h5",
    clock_fn  = "ShirebyG2020"
  )
)

# --- 4. Helper Functions ------------------------------------------------------

#' Get Full Path for Clock Resources
#' usage: get_clock_path("horvath", "loci")
get_clock_path <- function(clock_name, type = c("loci", "cov", "beta")) {
  type <- match.arg(type)
  cfg <- CLOCKS[[clock_name]]

  if (is.null(cfg)) stop("Unknown clock: ", clock_name)

  if (type == "loci") {
    return(file.path(DIR_REF, cfg$loci_file))
  }
  if (type == "cov") {
    return(file.path(DIR_DATA, cfg$h5_cov))
  }
  if (type == "beta") {
    return(file.path(DIR_DATA, cfg$h5_beta))
  }
}

#' Initialize Directory Structure
#' Call this once to ensure your environment is ready
init_dirs <- function() {
  dirs <- c(DIR_DATA, DIR_RES, DIR_LOGS, DIR_TEMP)
  for (d in dirs) {
    if (!dir.exists(d)) {
      message("Creating directory: ", d)
      dir.create(d, recursive = TRUE)
    }
  }
}
