#!/usr/bin/env Rscript
# worker_matrix.R
source("00_config.R")
source("00_utils.R")

library(tidyverse)
library(data.table)

# --- 1. SETUP & ARGS ---
args <- commandArgs(trailingOnly = TRUE)
if (length(args) == 0) stop("Usage: Rscript worker_matrix.R <task_id>")

task_id <- as.integer(args[1])
slurm_cpus <- as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", unset = "1"))

# --- 2. IDENTIFY FILE ---
bm_files <- sort(list.files(DIR_RAW_DATA, pattern = "\\.gz$", recursive = TRUE, full.names = TRUE))

if (task_id > length(bm_files)) {
  message("Task ID ", task_id, " exceeds file count. Exiting.")
  quit(save = "no")
}

f <- bm_files[task_id]
sname <- sub("\\..*$", "", basename(f))
message("Processing [", task_id, "]: ", sname)

# --- 3. CORE LOGIC FUNCTION ---
# This function handles the smoothing, clock extraction, and saving
process_methylation <- function(bm_df, target_loci, cov_thresh, out_dir, label) {
  
  if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)
  
  # A. Targeted Smoothing
  smoothed <- smooth_bedmethyl_targeted(
    bm_df = bm_df,
    loci_df = target_loci,
    cov_threshold = cov_thresh,
    n_cores = slurm_cpus
  )
  
  # B. Annotate (Join counts with smoothed values)
  bm_annotated <- bm_df |>
    left_join(smoothed, by = c("chrom" = "CpG_chrm", "start" = "start"))
  
  # C. Extract Clock Vectors
  sample_results <- list(sample_name = sname)
  
  for (clock_name in names(CLOCKS)) {
    loci <- readRDS(get_clock_path(clock_name, "loci"))
    
    # Calculate vectors
    sample_data <- loci |>
      left_join(bm_annotated, by = c("CpG_chrm" = "chrom", "start" = "start"))
    
    beta_vals <- sample_data$beta_smoothed
    
    sample_results[[clock_name]] <- list(
      is_missing = as.numeric(is.na(beta_vals)), 
      beta = round(as.numeric(beta_vals), 3)
    )
  }
  
  # D. Save
  save_path <- file.path(out_dir, paste0(sname, ".rds"))
  saveRDS(sample_results, save_path)
  message("Saved [", label, "]: ", save_path)
}

# --- 4. EXECUTION ---

# 1. Load Raw Data
bm_now <- read_bedmethyl(f)

# 2. Pre-calculate all target loci once
all_loci <- purrr::map_dfr(names(CLOCKS), function(clk) {
  readRDS(get_clock_path(clk, "loci"))
}) |> distinct(CpG_chrm, start)

# 3. Run Standard Pipeline
process_methylation(
  bm_df = bm_now, 
  cov_thresh = 1,
  target_loci = all_loci, 
  out_dir = DIR_TEMP, 
  label = "Standard"
)


process_methylation(
  bm_df = bm_now, 
  target_loci = all_loci, 
  cov_thresh = 5,
  out_dir = paste0(DIR_TEMP, "_5X"), 
  label = "5X-Filtered"
)

process_methylation(
  bm_df = bm_now, 
  target_loci = all_loci, 
  cov_thresh = 10,
  out_dir = paste0(DIR_TEMP, "_10X"), 
  label = "10X-Filtered"
)
