.libPaths(c(file.path(Sys.getenv("CONDA_PREFIX"), "lib/R/library")))

suppressPackageStartupMessages({
  library(glmnet)
  library(dplyr)
  library(matrixStats)
  source("03_elastic_net/utils.R")
})

# --- Snakemake Inputs & Params ---
beta_file   <- snakemake@input[["beta"]]
sample_info <- snakemake@input[["info"]]
out_file    <- snakemake@output[["rds"]]

# Wildcards
target_sample_id <- snakemake@wildcards[["sample"]] 
lambda_sel       <- snakemake@wildcards[["lambda_sel"]]

# Params
alpha_val <- as.numeric(snakemake@params[["alpha"]])
n_folds   <- as.numeric(snakemake@params[["n_folds"]])

message(sprintf(
  "Processing Sample: %s | Lambda: %s",
  target_sample_id, lambda_sel
))

# Load Data
message("Loading beta matrix...")
beta_mat <- readRDS(beta_file)

message("Loading sample sheet...")
sample_info_df <- readRDS(sample_info)

data_list <- load_and_align_data(beta_mat, sample_info_df)
X <- remove_na_sites(data_list$X)

full_data <- data_list$info
Y <- full_data$Age

# --- LOOCV Split ---
# 1. Split Data FIRST (prevents data leakage)
test_index <- get_test_index(full_data, target_sample_id)
if (is.null(test_index)) stop("Target sample not found.")

# Safeguard: Convert logical or character indices to numeric to ensure '-' works correctly
if (is.logical(test_index)) {
  test_index <- which(test_index)
} else if (is.character(test_index)) {
  test_index <- which(rownames(X) %in% test_index)
}

x_test  <- as.matrix(X[test_index, , drop = FALSE])
y_test  <- Y[test_index]
x_train <- as.matrix(X[-test_index, , drop = FALSE])
y_train <- Y[-test_index]

message(sprintf("Training Set: %d samples | Test Set: 1 sample (%s)", nrow(x_train), target_sample_id))

# --- Model Training & Prediction ---
set.seed(123)

cv_fit <- cv.glmnet(
  x = x_train,
  y = y_train,
  family = "gaussian",
  nfolds = n_folds,
  alpha = alpha_val
)

# Select lambda (min vs 1se)
lambda_val <- if (lambda_sel == "min") cv_fit$lambda.min else cv_fit$lambda.1se

# Predict
pred_val <- predict(cv_fit, newx = x_test, s = lambda_val)

# Extract Features safely by converting sparse matrix to vector
coefs <- coef(cv_fit, s = lambda_val)
coef_vec <- as.vector(coefs)
coef_names <- rownames(coefs)

n_features <- sum(coef_vec != 0) - 1
non_int_idx <- which(coef_vec != 0 & coef_names != "(Intercept)")

coef_df <- data.frame(
  Feature = coef_names[non_int_idx],
  Coefficient = coef_vec[non_int_idx],
  stringsAsFactors = FALSE
) %>%
  mutate(Sample_ID = target_sample_id) %>%
  dplyr::select(Sample_ID, Feature, Coefficient) 

# --- Save Result ---
result <- data.frame(
  Sample_ID   = target_sample_id,
  True_Age    = y_test,
  Pred_Age    = as.numeric(pred_val),
  Lambda_Type = lambda_sel,
  n_features  = n_features,
  alpha       = alpha_val
)

saveRDS(result, out_file)
message("Saved results to: ", out_file)

# Save features
features_out_file <- sub("\\.rds$", "_elastic_net_features.rds", out_file)
saveRDS(coef_df, features_out_file)
message("Saved features to: ", features_out_file)