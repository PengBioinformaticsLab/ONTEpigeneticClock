# 02_select_loci/process_matrix_single.R

suppressPackageStartupMessages({
  library(tidyverse)
  library(data.table)
  library(here)
})

# ------------------------------------------------------------------------------
# 1. Setup & Inputs
# ------------------------------------------------------------------------------

if (exists("snakemake")) {
  # --- Execution via Snakemake ---
  current_file <- snakemake@input[["bed"]]
  sites_file   <- snakemake@input[["sites"]]
  output_file  <- snakemake@output[[1]]
  
  cov_input    <- snakemake@params[["coverage"]]
  mod_type     <- snakemake@wildcards[["mod"]]
  sample_name  <- snakemake@wildcards[["sample"]]
  
  # Columns (.bedmethyl)
  col_select <- as.numeric(unlist(snakemake@config[["cols"]][["select_indices"]]))
  col_names <- unlist(snakemake@config[["cols"]][["select_names"]])
  
  # For logging consistency
  task_id <- 0 
  
} else { stop() }
  

message(sprintf("Processing: %s | Mod Type: %s", sample_name, mod_type))

# ------------------------------------------------------------------------------
# 2. Load Sites 
# ------------------------------------------------------------------------------
# We load the sites file to ensure we only keep intersection loci
common_sites <- readRDS(sites_file)

# Filter common sites by loci detected by all samples:
if ("detected_by" %in% colnames(common_sites)) {
  max_detected <- max(common_sites$detected_by)
  common_sites <- common_sites[detected_by == max_detected]
}

common_sites$cpg_id <- 1:nrow(common_sites)
setkey(common_sites, chrom, start)

# ------------------------------------------------------------------------------
# 3. Process File
# ------------------------------------------------------------------------------
DT <- fread(current_file, select = col_select, col.names = col_names)

# This sets 5mC as Nmod and 5hmC as Nother_mod
DT <- DT[mod_code_motif == "m"]

setkey(DT, chrom, start)
DT_merged <- DT[common_sites, nomatch=NULL]

# STRICT SORTING: Sort by cpg_id to ensure every vector aligns perfectly
DT_merged <- DT_merged[order(cpg_id)]

# ------------------------------------------------------------------------------
# 4. Calculate Beta based on Mod Type
# ------------------------------------------------------------------------------

# Denominator is always the Total Valid Coverage
cov_vec <- rowSums(DT_merged[, .(Nmod, Ncanonical, Nother_mod)], na.rm = TRUE)

if (mod_type == "5mC_5hmC") {
  beta_vec <- (DT_merged$Nmod + DT_merged$Nother_mod) / cov_vec
  
} else if (mod_type == "5mC") {
  beta_vec <- (DT_merged$Nmod) / cov_vec
  
} else if (mod_type == "5hmC") {
  beta_vec <- (DT_merged$Nother_mod) / cov_vec
  
} else if (mod_type == "mflux") {
  beta_vec <- (DT_merged$Nmod) / (DT_merged$Nmod + DT_merged$Ncanonical)
  
} else if (mod_type == "hflux") {
  beta_vec <- (DT_merged$Nother_mod) / (DT_merged$Nmod + DT_merged$Nother_mod)
  
} else {
  stop(paste("Unknown mod_type:", mod_type))
}

# Replace division by zero artifacts with NA
beta_vec[is.nan(beta_vec) | is.infinite(beta_vec)] <- NA

# ------------------------------------------------------------------------------
# 5. Save Output
# ------------------------------------------------------------------------------
saveRDS(list(
  cov_vec = as.numeric(cov_vec),
  beta_vec = as.numeric(beta_vec),
  sample_name = sample_name,
  task_id = task_id,
  mod_type = mod_type
), output_file)

message("Saved part: ", output_file)