# 01_make_input/subsample_matrix.R

seed_val <- as.numeric(snakemake@wildcards[["seed"]])

input_file <- snakemake@input[["matrix"]]
out_file <- snakemake@output[["matrix"]]

message("Loading original 10kb matrix from: ", input_file)
mat <- readRDS(input_file)

n_tiles <- ncol(mat)
n_sample <- floor(n_tiles * 0.10)

message("Total tiles: ", n_tiles)
message(sprintf("Sampling 10%% (%d tiles)...", n_sample))

# Randomly pick column indices
set.seed(seed_val)
sampled_idx <- sample(seq_len(n_tiles), size = n_sample)

# Subset the matrix (keeping all rows/samples, subsetting columns)
sampled_mat <- mat[, sampled_idx, drop = FALSE]

message("Saving downsampled matrix to: ", out_file)
saveRDS(sampled_mat, file = out_file)
message("Done.")
