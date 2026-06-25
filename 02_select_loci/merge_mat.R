# 02_select_loci/merge_mat.R
# ------------------------------------------------------------------------------
# Purpose: Merge sample parts directly into RDS matrices (Beta & Coverage).
# ------------------------------------------------------------------------------

suppressPackageStartupMessages({
  library(tidyverse)
  library(data.table)
})

# 1. Setup & Snakemake Parsing --------------------------------------------

if (exists("snakemake")) {
  input_files <- unlist(snakemake@input[["parts"]])
  sites_file  <- snakemake@input[["sites"]]
  
  out_beta    <- snakemake@output[["beta"]]
  out_cov     <- snakemake@output[["cov"]]
  
  threads     <- snakemake@threads
} else {
  stop("This script is designed to be run via Snakemake.")
}

message(sprintf("Starting merge of %d files...", length(input_files)))

# 2. Load Sites for Column Naming -----------------------------------------
# We need the site list to name the columns (chr_start)
# We must apply the exact same filter as process_matrix_single.R

message("Loading site list...")
sites <- readRDS(sites_file)

# Filter: Keep only sites detected in ALL samples (Intersection)
if ("detected_by" %in% colnames(sites)) {
  max_detected <- max(sites$detected_by)
  sites <- sites[detected_by == max_detected]
}

# Generate site names "chr_start"
site_names <- paste(sites$chrom, sites$start, sep = "_")
message(sprintf("Aligned to %d sites.", length(site_names)))


# 3. Data Aggregation -----------------------------------------------------

# Function: Read single RDS part
read_part <- function(fpath) {
  tryCatch({
    # process_matrix_single.R saves: list(cov_vec, beta_vec, sample_name, ...)
    readRDS(fpath)
  }, error = function(e) {
    warning(paste("Failed to read:", fpath)); return(NULL) 
  })
}

# Read all parts
raw_list <- lapply(input_files, read_part)
raw_list <- Filter(Negate(is.null), raw_list)

if (length(raw_list) == 0) stop("No valid data could be read.")

# Extract Sample IDs
sample_ids <- sapply(raw_list, function(x) x$sample_name)

# 4. Construct Matrices ---------------------------------------------------

message("Constructing matrices...")

# Bind Beta Vectors
beta_matrix <- do.call(rbind, lapply(raw_list, function(x) x$beta_vec))
rownames(beta_matrix) <- sample_ids
colnames(beta_matrix) <- site_names

# Bind Coverage Vectors
cov_matrix  <- do.call(rbind, lapply(raw_list, function(x) x$cov_vec))
rownames(cov_matrix) <- sample_ids
colnames(cov_matrix) <- site_names

# 5. Save Output ----------------------------------------------------------

message(paste("Saving Beta Matrix to:", out_beta))
saveRDS(beta_matrix, out_beta)

message(paste("Saving Cov Matrix to:", out_cov))
saveRDS(cov_matrix, out_cov)

message("Merge complete.")