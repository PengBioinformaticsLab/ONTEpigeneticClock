.libPaths(c(file.path(Sys.getenv("CONDA_PREFIX"), "lib/R/library")))

suppressPackageStartupMessages({
  library(glmnet)
  library(dplyr)
  source("03_elastic_net/utils.R")
})

# --- Snakemake Inputs & Params ---
beta_file <- snakemake@input[["beta"]]
sample_info <- snakemake@input[["info"]]
out_file <- snakemake@output[["rds"]]

# Wildcards & Params
target_sample_id <- snakemake@wildcards[["sample"]]
lambda_sel <- snakemake@wildcards[["lambda_sel"]]
alpha_val <- as.numeric(snakemake@params[["alpha"]])
n_folds <- as.numeric(snakemake@params[["n_folds"]])


message(sprintf("Processing Sample: %s | Lambda: %s", target_sample_id, lambda_sel))


# --- Load Data ---
message("Loading data...")
beta_mat <- readRDS(beta_file)
sample_info_df <- readRDS(sample_info)

# --- Pre-filter Metadata ---
# Define the Age groups (Q1 vs Q4) before aligning with the matrix
filtered_info <- sample_info_df %>%
  mutate(
    Age_Factor = case_when(
      Age >= 24 & Age <= 49 ~ "Q1",
      Age >= 50 & Age <= 56 ~ "Q2",
      Age >= 57 & Age <= 62 ~ "Q3",
      Age >= 63 & Age <= 82 ~ "Q4"
    )
  ) %>%
  filter(Age_Factor %in% c("Q1", "Q4")) %>%
  # Ensure factor levels are restricted to the two comparison groups
  mutate(Age_Factor = factor(Age_Factor, levels = c("Q1", "Q4")))


# --- Align and Clean Data using utils.R ---
# 1. Align matrix rows with the filtered metadata
data_list <- load_and_align_data(beta_mat, filtered_info)
X <- data_list$X
full_data <- data_list$info

# 2. Remove sites with NAs
X <- remove_na_sites(X)

# --- Target Sample Validation ---
# 3. Get the index of the specific LOOCV sample using utils.R
test_index <- get_test_index(full_data, target_sample_id)

# exit if sample is not in the filtered groups (Q2/Q3)
if (is.null(test_index)) {
  message(sprintf("Sample %s is not in Q1 or Q4.", target_sample_id))
  saveRDS(NULL, file = out_file)
  quit(save = "no", status = 0)
}

# --- LOOCV Split ---
x_test <- X[test_index, , drop = FALSE]
y_test <- full_data$Age_Factor[test_index]

x_train <- X[-test_index, , drop = FALSE]
y_train <- full_data$Age_Factor[-test_index]



# --- Training (Binomial) ---
set.seed(123)
cv_fit <- cv.glmnet(
  x = x_train,
  y = y_train,
  family = "binomial", 
  nfolds = n_folds,
  alpha = alpha_val
)

# --- Prediction ---
lambda_val <- if (lambda_sel == "min") cv_fit$lambda.min else cv_fit$lambda.1se
pred_prob <- predict(cv_fit, newx = x_test, s = lambda_val, type = "response")

# Count Features (excluding intercept)
coefs <- coef(cv_fit, s = lambda_val)
n_features <- sum(coefs != 0) - 1

# Convert sparse matrix to a standard matrix
coef_mat <- as.matrix(coefs)

# Find indices (filtering out exactly 0 and the intercept)
non_int_idx <- which(coef_mat != 0 & rownames(coef_mat) != "(Intercept)")

coef_df <- data.frame(
  Feature = rownames(coef_mat)[non_int_idx],
  # Safely extract the numeric values
  Coefficient = as.numeric(coef_mat[non_int_idx, 1]), 
  stringsAsFactors = FALSE
) %>%
  mutate(Sample_ID = target_sample_id) %>%
  dplyr::select(Sample_ID, Feature, Coefficient)

# --- Save Result ---
result <- data.frame(
  Sample_ID   = target_sample_id,
  True_Class  = as.character(y_test),
  Pred_Prob_Q4 = as.numeric(pred_prob),
  Lambda_Type = lambda_sel,
  n_features  = n_features,
  alpha       = alpha_val
)

saveRDS(result, out_file)
message("Saved results to: ", out_file)

features_out_file <- sub("\\.rds$", "_logit_features.rds", out_file)
saveRDS(coef_df, features_out_file)