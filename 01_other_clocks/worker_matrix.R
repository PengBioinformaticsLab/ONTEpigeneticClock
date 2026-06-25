#!/usr/bin/env Rscript
# worker_matrix.R
source("00_config.R")
source("00_utils.R")

library(tidyverse)
library(data.table)

# --- 1. SETUP & ARGS ---
args <- commandArgs(trailingOnly = TRUE)
if (length(args) == 0) stop("Usage: Rscript worker_matrix.R <task_id>")

# Get the task ID from Slurm (1-based index)
task_id <- as.integer(args[1])

# Ensure temp directory exists (using Config path)
if (!dir.exists(DIR_TEMP)) dir.create(DIR_TEMP)

# --- 2. IDENTIFY FILE TO PROCESS ---
# Use DIR_RAW_DATA from config
bm_files <- list.files(DIR_RAW_DATA, pattern = "\\.gz$", recursive = TRUE, full.names = TRUE)

if (task_id > length(bm_files)) {
  message("Task ID ", task_id, " is greater than number of files. Exiting.")
  quit(save = "no")
}

f <- bm_files[task_id]
sname <- sub("\\..*$", "", basename(f))
message("Processing [", task_id, "]: ", sname)

# --- 3. HELPER FUNCTIONS ---
calc_clock_vectors <- function(bm_df, clock_loci) {
  # Join
  sample_data <- clock_loci |>
    left_join(bm_df, by = c("CpG_chrm" = "chrom", "start" = "start"))

  # Stats
  cov_vals <- rowSums(sample_data[c("Nmod", "Ncanonical", "Nother_mod")], na.rm = TRUE)
  beta_vals <- (sample_data$Nmod + sample_data$Nother_mod) / cov_vals

  # Cleanup
  beta_vals[!is.finite(beta_vals)] <- NA_real_
  beta_vals <- round(beta_vals, 3)

  list(cov = cov_vals, beta = beta_vals)
}

# --- 4. EXECUTION ---
# Load BedMethyl using Utility function
bm_now <- read_bedmethyl(f)

# Container for this sample's results
sample_results <- list(sample_name = sname)

# Loop through CLOCKS defined in 00_config.R
for (clock_name in names(CLOCKS)) {
  # Get loci path dynamically
  loci_path <- get_clock_path(clock_name, "loci")
  loci <- readRDS(loci_path)

  sample_results[[clock_name]] <- calc_clock_vectors(bm_now, loci)
}

# Save lightweight RDS to DIR_TEMP
save_path <- file.path(DIR_TEMP, paste0(sname, ".rds"))
saveRDS(sample_results, save_path)
message("Saved: ", save_path)
