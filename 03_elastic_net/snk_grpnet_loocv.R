.libPaths(c(file.path(Sys.getenv("CONDA_PREFIX"), "lib/R/library")))

if (!requireNamespace("grpnet", quietly = TRUE)) {
  message("grpnet not found. Installing from CRAN into Conda environment...")
  install.packages("grpnet", repos = "https://cloud.r-project.org")
}

suppressPackageStartupMessages({
  library(grpnet)
  library(dplyr)
  library(tidyr) 
  library(tidyr)
  source("03_elastic_net/utils.R") # Leveraging the utility script
})

# --- Snakemake Inputs & Params ---
beta_file_5mC <- snakemake@input[["beta_5mC"]]
beta_file_5hmC <- snakemake@input[["beta_5hmC"]]
sample_info <- snakemake@input[["info"]]
out_file <- snakemake@output[["rds"]]

# Wildcards
target_sample_id <- snakemake@wildcards[["sample"]]
alpha_val <- as.numeric(snakemake@params[["alpha"]])
n_folds <- as.numeric(snakemake@params[["n_folds"]])

message("Processing Sample: ", target_sample_id, " via grpnet")

# --- 1. Load Data ---
message("Loading 5mC and 5hmC beta matrices...")
beta_5mC <- readRDS(beta_file_5mC)
beta_5hmC <- readRDS(beta_file_5hmC)
sample_info_df <- readRDS(sample_info)

# --- 2. Merge Modalities ---
# Ensure both matrices have the exact same samples and sites
common_samples <- intersect(rownames(beta_5mC), rownames(beta_5hmC))
common_sites <- intersect(colnames(beta_5mC), colnames(beta_5hmC))

beta_5mC <- beta_5mC[common_samples, common_sites, drop = FALSE]
beta_5hmC <- beta_5hmC[common_samples, common_sites, drop = FALSE]

# Rename columns to distinguish modalities
colnames(beta_5mC) <- paste0(colnames(beta_5mC), "_5mC")
colnames(beta_5hmC) <- paste0(colnames(beta_5hmC), "_5hmC")

# Merge into a single wide matrix
X_combined <- cbind(beta_5mC, beta_5hmC)
groups <- rep(common_sites, 2) # Corresponding group IDs for each column

# --- 3. Align with Clinical Data (Utility: load_and_align_data) ---
# This replaces the manual inner_join and subsetting logic
data_list <- load_and_align_data(X_combined, sample_info_df)
X <- data_list$X
full_data <- data_list$info
Y <- full_data$Age

# --- 4. Filter NAs (Utility: remove_na_sites) ---
# We must sync the 'groups' vector with the remaining columns in X
valid_cols_mask <- colSums(is.na(X)) == 0
X <- X[, valid_cols_mask, drop = FALSE]
groups <- groups[valid_cols_mask]

message(sprintf(
  "Post-filtering: %d features remaining across %d unique loci.",
  ncol(X), length(unique(groups))
))

# --- 5. LOOCV Split (Utility: get_test_index) ---
test_index <- get_test_index(full_data, target_sample_id)
if (is.null(test_index)) stop("Target sample not found in aligned data.")

x_test <- X[test_index, , drop = FALSE]
y_test <- Y[test_index]
x_train <- X[-test_index, , drop = FALSE]
y_train <- Y[-test_index]

# --- 6. Train Group Elastic Net ---
set.seed(123)
cv_fit <- cv.grpnet(
  x = x_train,
  y = y_train,
  group = groups,
  family = "gaussian",
  nfolds = n_folds,
  alpha = alpha_val
)

# --- 7. Prediction & Coefficient Extraction ---
pred_val <- predict(cv_fit, newx = x_test, s = "lambda.min")

# Extract coefficients
coef_matrix <- coef(cv_fit, s = "lambda.min")


coef_vals <- as.numeric(coef_matrix)
coef_names <- rownames(coef_matrix)

# Map features back to groups (excluding intercept)
non_int_idx <- coef_names != "(Intercept)"
coef_df <- data.frame(
  Feature = coef_names[non_int_idx],
  Group = groups,
  Coefficient = coef_vals[non_int_idx],
  stringsAsFactors = FALSE
)

# Identify active groups and filter pairs
active_groups <- coef_df %>%
  group_by(Group) %>%
  summarize(Max_Abs_Coef = max(abs(Coefficient)), .groups = "drop") %>%
  filter(Max_Abs_Coef >= 1e-8) %>%
  pull(Group)

features_df <- coef_df %>%
  filter(Group %in% active_groups) %>%
  mutate(Sample_ID = target_sample_id) %>%
  select(Sample_ID, Feature, Coefficient) %>%
  extract(Feature, into = c("Loci", "mod"), regex = "(.*)_(.*)")

n_features <- length(unique(features_df$Loci))

# --- 8. Save Result ---
result <- data.frame(
  Sample_ID  = target_sample_id,
  True_Age   = y_test,
  Pred_Age   = as.numeric(pred_val),
  Model      = "grpnet",
  n_features = n_features,
  alpha      = alpha_val
)

saveRDS(result, out_file)
features_out_file <- sub("\\.rds$", "_features.rds", out_file)
saveRDS(features_df, features_out_file)