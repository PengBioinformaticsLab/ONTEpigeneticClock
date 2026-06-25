# 03_gather_matrices.R
source("00_config.R")
source("00_utils.R")
library(rhdf5)

# Setup
init_dirs()
rds_files <- sort(list.files(DIR_TEMP, pattern = "\\.rds$", full.names = TRUE))

# Initialize HDF5 Files (Overwrite existing to be safe)
message("Initializing HDF5 files...")
for (clock in names(CLOCKS)) {
  
  loci_path <- get_clock_path(clock, "loci")
  loci <- readRDS(loci_path)
  L <- nrow(loci)
  
  # Get paths from config helper
  h5_paths <- c(cov = get_clock_path(clock, "cov"), 
                beta = get_clock_path(clock, "beta"))
  
  for (type in names(h5_paths)) {
    fpath <- h5_paths[[type]]
    if(file.exists(fpath)) file.remove(fpath) # Clean start
    
    h5createFile(fpath)
    # Create extensible datasets
    h5createDataset(fpath, type, 
                    dims = c(0, L), maxdims = c(H5Sunlimited(), L), 
                    storage.mode = "double", chunk = c(1, L))
  }
}

# Reset manifest
if(file.exists(FILE_SAMPLE_MANIFEST)) file.remove(FILE_SAMPLE_MANIFEST)

message("Gathering ", length(rds_files), " samples...")

# Process all RDS files
pb <- txtProgressBar(min = 0, max = length(rds_files), style = 3)
for (i in seq_along(rds_files)) {
  
  # Load the pre-calculated data
  dat <- readRDS(rds_files[i])
  sname <- dat$sample_name
  
  # Update Manifest
  cat(sname, file = FILE_SAMPLE_MANIFEST, append = TRUE, sep = "\n")
  
  # Write to HDF5s
  for (clock in names(CLOCKS)) {
    
    # Get pre-calculated vectors
    cov_vec <- dat[[clock]]$is_missing
    beta_vec <- dat[[clock]]$beta
    L <- length(cov_vec)
    
    # Append Cov
    h5_cov <- get_clock_path(clock, "cov")
    .create_append_h5(h5_cov, "cov", cov_vec, L, init = FALSE)
    
    # Append Beta
    h5_beta <- get_clock_path(clock, "beta")
    .create_append_h5(h5_beta, "beta", beta_vec, L, init = FALSE)
  }
  setTxtProgressBar(pb, i)
}
close(pb)
message("\nDone! Intermediate files remain in ", DIR_TEMP)