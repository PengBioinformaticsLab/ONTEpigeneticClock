.libPaths(c(file.path(Sys.getenv("CONDA_PREFIX"), "lib/R/library")))

if (!requireNamespace("grpnet", quietly = TRUE)) {
  message("grpnet not found. Installing from CRAN into Conda environment...")
  install.packages("grpnet", repos = "https://cloud.r-project.org")
}

suppressPackageStartupMessages({
  library(grpnet)
  library(dplyr)
  library(readxl)
  library(here)
})

# --- Snakemake Inputs & Params ---
beta_file_5mC  <- snakemake@input[["beta_5mC"]]
beta_file_5hmC <- snakemake@input[["beta_5hmC"]]
sample_info    <- snakemake@input[["info"]]
out_file       <- snakemake@output[["rds"]]

# Wildcards
target_sample_id <- snakemake@wildcards[["sample"]]
alpha_val        <- as.numeric(snakemake@params[["alpha"]])
n_folds          <- as.numeric(snakemake@params[["n_folds"]])

# Setup logging
message("Processing Sample: ", target_sample_id, " via grpnet")

# --- 1. Load Data ---
message("Loading 5mC and 5hmC beta matrices...")
beta_5mC       <- readRDS(beta_file_5mC)
beta_5hmC      <- readRDS(beta_file_5hmC)
sample_info_df <- readRDS(sample_info)

# --- 2. Align Matrices ---
# Ensure both matrices have the exact same samples and sites
common_samples <- intersect(rownames(beta_5mC), rownames(beta_5hmC))
common_sites   <- intersect(colnames(beta_5mC), colnames(beta_5hmC))

beta_5mC  <- beta_5mC[common_samples, common_sites, drop = FALSE]
beta_5hmC <- beta_5hmC[common_samples, common_sites, drop = FALSE]

# Merge into a single wide matrix
# Columns 1 to P are 5mC, Columns (P+1) to 2P are 5hmC
X_combined <- cbind(beta_5mC, beta_5hmC)

# Create a group vector corresponding to the sites
# Both 5mC and 5hmC at 'chr1_1000' will share the same group ID ('chr1_1000')
groups <- rep(common_sites, 2)

# --- 3. Attach Clinical Data ---
row_map <- data.frame(Row_Name = common_samples, stringsAsFactors = FALSE)

full_data <- row_map %>%
  inner_join(sample_info_df, by = c("Row_Name" = "Sample"))

target_row <- full_data %>% filter(Row_Name == target_sample_id)
if (nrow(target_row) == 0) stop("Target sample not found in clinical data.")

X <- X_combined[full_data$Row_Name, , drop = FALSE]
Y <- full_data$Age

# --- 4. Filter NAs Across the Combined Matrix ---
# 1. Identify which individual columns are valid
valid_cols <- colSums(is.na(X)) == 0

# 2. Find any group (locus) that has at least one NA column
sites_with_na <- unique(groups[!valid_cols])

# 3. Create a mask to keep ONLY groups that are completely intact (no NAs in 5mC or 5hmC)
valid_groups_mask <- !(groups %in% sites_with_na)

# 4. Subset the matrix and the groups vector
X      <- X[, valid_groups_mask, drop = FALSE]
groups <- groups[valid_groups_mask]

message(sprintf(
  "Removed NA sites. %d features remaining across %d loci (All loci strictly paired).",
  ncol(X), length(unique(groups))
))

# --- 5. LOOCV Split ---
test_index <- which(full_data$Row_Name == target_sample_id)
x_test     <- X[test_index, , drop = FALSE]
y_test     <- Y[test_index]
x_train    <- X[-test_index, , drop = FALSE]
y_train    <- Y[-test_index]

# --- 6. Train Group Elastic Net ---
set.seed(123)

cv_fit <- cv.grpnet(
  x       = x_train,
  y       = y_train,
  group   = groups,
  family  = "gaussian",
  nfolds  = n_folds,
  alpha   = alpha_val
)

# --- 7. Prediction & Coefficient Extraction ---
# Default to lambda.min for grpnet
pred_val <- predict(cv_fit, newx = x_test, s = "lambda.min")

# Safely extract coefficients and drop the intercept (row 1)
coefs            <- coef(cv_fit, s = "lambda.min")
coefs_vector     <- as.matrix(coefs)[-1, 1] 
active_features_mask <- coefs_vector != 0

# Count unique genomic loci selected
n_features <- length(unique(groups[active_features_mask]))

# --- 8. Save Result ---
result <- data.frame(
  Sample_ID   = target_sample_id,
  True_Age    = y_test,
  Pred_Age    = as.numeric(pred_val),
  Model       = "grpnet_5mC_5hmC",
  n_features  = n_features,
  alpha       = alpha_val
)

saveRDS(result, out_file)

# --- 9. Save active features and coefficients as a dataframe ---
features_out_file <- file.path(dirname(out_file), paste0(target_sample_id, "_features.rds"))

if (sum(active_features_mask) > 0) {
  features_df <- data.frame(
    Sample_ID   = target_sample_id,
    Feature     = colnames(x_train)[active_features_mask],
    Coefficient = coefs_vector[active_features_mask],
    Group       = groups[active_features_mask],
    stringsAsFactors = FALSE
  )
} else {
  features_df <- data.frame(
    Sample_ID   = character(),
    Feature     = character(),
    Coefficient = numeric(),
    Group       = character(),  # Fixed to character to match genomic site IDs
    stringsAsFactors = FALSE
  )
}

saveRDS(features_df, features_out_file)
message("Saved active features dataframe to: ", features_out_file)