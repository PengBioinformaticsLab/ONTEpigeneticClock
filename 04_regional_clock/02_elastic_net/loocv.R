.libPaths(c(file.path(Sys.getenv("CONDA_PREFIX"), "lib/R/library")))

suppressPackageStartupMessages({
  library(glmnet)
  library(dplyr)
})

# --- Snakemake Inputs & Params ---
beta_file        <- snakemake@input[["beta"]]
out_file         <- snakemake@output[["rds"]]
target_sample_id <- snakemake@wildcards[["sample"]]

n_folds    <- 10
alpha_val  <- as.numeric(snakemake@params[["alpha_val"]])
gamma_val  <- as.numeric(snakemake@params[["gamma_val"]])
lambda_sel <- snakemake@params[["lambda_sel"]]

# Load Data
message("Loading beta matrix...")
beta_mat <- readRDS(beta_file)

message("Loading sample sheet...")
sample_info <- readRDS("../ref/sample_info.rds")

# Ensure sample_info has unique sample entries to prevent duplicate rowname errors
sample_info <- sample_info %>% distinct(Sample, .keep_all = TRUE)

# Create mapping table
row_map <- data.frame(Row_Name = rownames(beta_mat), stringsAsFactors = FALSE)

# Join clinical data
full_data <- row_map %>%
  inner_join(sample_info, by = c("Row_Name" = "Sample")) %>%
  as.data.frame()

rownames(full_data) <- full_data$Row_Name

# Validation
if (nrow(full_data) == 0) {
  stop("Resulting dataset is empty. Check matching between Matrix row names and Sample Sheet IDs.")
}

# Verify target sample exists
if (!target_sample_id %in% full_data$Row_Name) {
  stop(paste("Target wildcard sample", target_sample_id, "not found in the merged dataset."))
}

# Prepare Matrices
X <- as.matrix(beta_mat)
X <- X[full_data$Row_Name, , drop = FALSE]
Y <- full_data$Age

# Identify columns with zero missing values
complete_cols <- colSums(is.na(X)) == 0
X <- X[, complete_cols, drop = FALSE]

# LOOCV Split
test_index <- which(full_data$Row_Name == target_sample_id)


x_test <- X[test_index, , drop = FALSE]
y_test <- Y[test_index]
x_train <- X[-test_index, , drop = FALSE]
y_train <- Y[-test_index]


message(sprintf("Training Set: %d samples | Test Set: 1 sample (%s)", nrow(x_train), target_sample_id))

weights_vec <- rep(1, length(y_train))

# 6. Training (Relaxed Lasso)
set.seed(123)

cv_fit <- cv.glmnet(
  x = x_train,
  y = y_train,
  weights = weights_vec,
  family = "gaussian",
  nfolds = n_folds,
  alpha = alpha_val,
  relax = TRUE,
  gamma = gamma_val
)

# 7. Prediction
lambda_val <- if (lambda_sel == "min") cv_fit$lambda.min else cv_fit$lambda.1se

pred_val <- predict(cv_fit, newx = x_test, s = lambda_val, gamma = gamma_val)

# Count Features safely by dropping the intercept row explicitly
coefs <- coef(cv_fit, s = lambda_val, gamma = gamma_val)
n_features <- sum(coefs[-1, 1] != 0) 

# 8. Save Result
result <- data.frame(
  Sample_ID   = target_sample_id,
  True_Age    = y_test,
  Pred_Age    = as.numeric(pred_val),
  Gamma       = gamma_val,
  Lambda_Type = lambda_sel,
  n_features  = n_features,
  alpha       = alpha_val
)

saveRDS(result, out_file)
message("Saved results to: ", out_file)

# 9. Save n_features as a separate file
# 9. Save active features and coefficients as a dataframe
features_out_file <- file.path(dirname(out_file), paste0(target_sample_id, "_features.rds"))

coefs_mat <- as.matrix(coefs)
active_features_mask <- coefs_mat[-1, 1] != 0

if (any(active_features_mask)) {
  features_df <- data.frame(
    Sample_ID   = target_sample_id,
    Feature     = colnames(x_train)[active_features_mask],
    Coefficient = coefs_mat[-1, 1][active_features_mask],
    stringsAsFactors = FALSE
  )
} else {
  # Safe fallback if a fold retains absolutely zero features
  features_df <- data.frame(
    Sample_ID   = character(),
    Feature     = character(),
    Coefficient = numeric(),
    stringsAsFactors = FALSE
  )
}

saveRDS(features_df, features_out_file)
message("Saved active features dataframe to: ", features_out_file)