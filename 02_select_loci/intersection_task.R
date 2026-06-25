# 02_select_loci/intersection_task.R
# ------------------------------------------------------------------------------
# Purpose: Step 1 of Intersection - Process ONE sample
# ------------------------------------------------------------------------------

suppressPackageStartupMessages({
  library(data.table)
  library(tidyverse)
  library(here)
})


# ------------------------------------------------------------------------------
# 1. Parse Arguments (Snakemake vs Command Line)
# ------------------------------------------------------------------------------
if (exists("snakemake")) {
  # --- Running via Snakemake ---
  
  # Inputs/Outputs
  input_file  <- snakemake@input[["file"]]
  output_file <- snakemake@output[["rds"]]
  log_file    <- snakemake@log[[1]]
  
  # Parameters
  cov_min     <- as.numeric(snakemake@params[["coverage"]])
  chrom_list  <- snakemake@params[["chromosomes"]]
  filter_mode <- snakemake@params[["filter_mode"]] # New Parameter
  
  # Columns (.bedmethyl)
  col_select <- as.numeric(unlist(snakemake@config[["cols"]][["select_indices"]]))
  col_names <- unlist(snakemake@config[["cols"]][["select_names"]])
  
  # Setup Logging
  log_con <- file(log_file, open = "wt")
  sink(log_con, type = "message")
  sink(log_con, type = "output")
  
  sample_name <- snakemake@wildcards[["sample"]]
  message(sprintf("Processing Sample (Snakemake): %s | Mode: %s", sample_name, filter_mode))
  
} else {
  stop("This script must be run via Snakemake.")
}

# ------------------------------------------------------------------------------
# 2. Process File
# ------------------------------------------------------------------------------

message(paste("Reading file:", input_file))

if (!file.exists(input_file)) {
  stop(paste("Input file not found:", input_file))
}

DT <- fread(
  input_file,
  header = FALSE,
  select = col_select,
  col.names = col_names,
  sep = "\t",
  quote = "",
  showProgress = FALSE
)

# ------------------------------------------------------------------------------
# 3. Apply Filters
# ------------------------------------------------------------------------------

# Filter 1: 5mC only (mod_code_motif == 'm')
DT <- DT[mod_code_motif == "m"]

# Filter 2: Coverage
# Total coverage (Canonical + 5mC + 5hmC)
DT <- DT[(Ncanonical + Nmod + Nother_mod) >= cov_min]

# Filter 3: Chromosomes
DT <- DT[chrom %in% chrom_list]

# ------------------------------------------------------------------------------
# 4. Deduplicate & Save
# ------------------------------------------------------------------------------

unique_keys <- unique(DT[, .(chrom, start)])

message(sprintf("Loci retained: %s", format(nrow(unique_keys), big.mark=",")))

out_dir <- dirname(output_file)
if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)

saveRDS(unique_keys, output_file)

message(paste("Saved output to:", output_file))

if (exists("snakemake")) {
  sink(type = "message")
  sink(type = "output")
  close(log_con)
}