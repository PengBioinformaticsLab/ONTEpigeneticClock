suppressPackageStartupMessages({
  library(data.table)
})

# 1. Catch variables from Snakemake
input_files <- snakemake@input[["rds_files"]]
out_file    <- snakemake@output[["matrix"]]
samples     <- snakemake@params[["samples"]]

message("Gathering ", length(input_files), " files into a matrix...")

# 2. Read the first file to determine the number of columns (tiles)
first_dt <- readRDS(input_files[1])
n_tiles <- nrow(first_dt)

# 3. Pre-allocate a numeric matrix for efficiency
# Rows = samples, Columns = tiles
mat <- matrix(NA_real_, nrow = length(samples), ncol = n_tiles)
rownames(mat) <- samples
colnames(mat) <- first_dt$tile_id

# 4. Loop through files and populate the matrix row-by-row
for (i in seq_along(input_files)) {
  dt <- readRDS(input_files[i])
  
  # Quick sanity check to ensure tile counts match perfectly
  if (nrow(dt) != n_tiles) {
    stop("Tile count mismatch in file: ", input_files[i])
  }
  
  # Insert the sample's data into its respective row
  mat[i, ] <- dt$mean_meth
}

# 5. Save the final matrix
message("Saving combined matrix to: ", out_file)
dir.create(dirname(out_file), showWarnings = FALSE, recursive = TRUE)
saveRDS(mat, file = out_file)
message("Done.")