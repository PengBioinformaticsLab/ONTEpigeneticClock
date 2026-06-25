library(tidyverse)
library(data.table)
library(rhdf5)
library(glmnet)
library(pheatmap)
library(stringr)
library(dnaMethyAge)
library(broom)
library(here)
# setwd(here("01_other_clocks"))
source("00_config.R")
source("00_utils.R")
source("viz_clock.R")

# --- 1. Sample Names (Rownames) -----------------------------------------------
samples_matrix <- readLines(FILE_SAMPLE_MANIFEST)

# remove _analysis and normalize names
samples_matrix <- sub("_analysis", "", samples_matrix)
samples_matrix <- sub("Female", "F", samples_matrix)
samples_matrix <- sub("BTRC_164_BTRC_164", "BTRC_164", samples_matrix)
samples_matrix <- sub("BTRC_106_BTRC_106", "BTRC_106", samples_matrix)

# --- 2. Ground Truth Age ------------------------------------------------------
sample_path <- "/N/project/ICMH/CCBB/YunlongLiu/hap_specific_workflow/reference/Sample_information/BTRC_sample_information/ONT_000_COGA_DNA150_Dec2023_Extended_Sample_Information_N144_04_23_25.xlsx"
sample_info <- readxl::read_xlsx(sample_path) |>
  dplyr::select(Sample, Age, Sex, AUD)

sample_info <- dplyr::slice(sample_info, match(samples_matrix, Sample))


impute_cohort_mean <- function(beta_mat) {
  # 1. Calculate the mean for each CpG across the cohort (ignoring NAs)
  cpg_means <- colMeans(beta_mat, na.rm = TRUE)
  
  # 2. Iterate through columns to replace NAs with the calculated mean
  for (i in seq_len(ncol(beta_mat))) {
    # Only impute if the CpG is not completely missing (!is.nan checks for all-NA columns)
    if (!is.nan(cpg_means[i]) && !is.na(cpg_means[i])) {
      missing_idx <- is.na(beta_mat[, i])
      if (any(missing_idx)) {
        beta_mat[missing_idx, i] <- cpg_means[i]
      }
    }
  }
  
  return(beta_mat)
}


impute_knn <- function(beta_mat) {
  # Keep only columns with at least one non-NA
  valid_cols <- colSums(!is.na(beta_mat)) > 0
  beta_valid <- beta_mat[, valid_cols, drop = FALSE]
  
  # Run kNN
  res <- VIM::kNN(beta_valid, imp_var = FALSE)
  
  res_mat <- as.matrix(res)
  
  
  # Reconstruct full matrix
  beta_imputed <- beta_mat
  beta_imputed[, valid_cols] <- res_mat
  
  return(beta_imputed)
}

impute_by_group <- function(beta_mat, sample_info, method = c("mean", "knn")) {
  method <- match.arg(method)
  
  # Ensure sample_info matches the row order of beta_mat
  # This is crucial for correct grouping
  info_subset <- sample_info[match(rownames(beta_mat), sample_info$Sample), ]
  groups <- unique(info_subset$AUD)
  
  imputed_list <- list()
  
  for (g in groups) {
    # Identify rows belonging to the current group
    group_rows <- info_subset$Sample[info_subset$AUD == g]
    subset_mat <- beta_mat[group_rows, , drop = FALSE]
    
    # Apply the requested imputation method
    if (method == "mean") {
      imputed_list[[g]] <- impute_cohort_mean(subset_mat)
    } else {
      imputed_list[[g]] <- impute_knn(subset_mat)
    }
  }
  
  # Combine groups back together
  combined_mat <- do.call(rbind, imputed_list)
  
  # Reorder to match the original input beta_mat row order
  combined_mat <- combined_mat[rownames(beta_mat), , drop = FALSE]
  
  return(combined_mat)
}

# --- 3. Main Analysis Loop ----------------------------------------------------

all_clocks_data <- list()

# Iterate through all clocks defined in 00_config.R
for (clock_key in names(CLOCKS)) {
  message("----------------------------------------------------------------")
  message("Running Analysis for: ", clock_key)
  message("----------------------------------------------------------------")

  # A. Load Matrices
  h5_cov_path <- get_clock_path(clock_key, "cov")
  h5_beta_path <- get_clock_path(clock_key, "beta")
  loci_path <- get_clock_path(clock_key, "loci")

  cov_mat <- h5read(h5_cov_path, "/cov")
  beta_mat <- h5read(h5_beta_path, "/beta")

  # B. Load Column Names (CpG IDs)
  cpg_ids <- readRDS(loci_path)$Probe_ID

  # C. Validation
  stopifnot(length(cpg_ids) == ncol(cov_mat))
  stopifnot(length(samples_matrix) == nrow(cov_mat))
  stopifnot(length(cpg_ids) == ncol(beta_mat))
  stopifnot(length(samples_matrix) == nrow(beta_mat))

  # D. Assign Names
  rownames(cov_mat) <- samples_matrix
  colnames(cov_mat) <- cpg_ids
  rownames(beta_mat) <- samples_matrix
  colnames(beta_mat) <- cpg_ids

  assign(paste0("cov_mat_", clock_key), cov_mat, envir = .GlobalEnv)

  # E. Set variables for sourced scripts
  slug <- sub("\\.h5$", "", basename(h5_cov_path))
  clock_name <- clock_key

  # F. Run Sub-scripts

  # 1. Loop through 1X, 5X, and 10X thresholds
  for (thresh in c(1, 5, 10)) {
    thresh_label <- paste0(thresh, "X")


    # Apply the threshold constraint: set Beta to NA if Coverage is below threshold
    beta_mat_thresh <- beta_mat
    beta_mat_thresh[cov_mat < thresh] <- NA

    # 2. Imputation: Generate both Mean and KNN matrices using the masked beta matrix
    message("  Imputing Mean (Grouped)...")
    beta_mat_mean <- impute_by_group(beta_mat_thresh, sample_info, method = "mean")
    
    message("  Imputing KNN (Grouped)...")
    beta_mat_knn <- impute_by_group(beta_mat_thresh, sample_info, method = "knn")

    # 3. Calculate Age for both
    joined_mean <- calculate_clock_age(beta_mat_mean, clock_key, sample_info)
    joined_mean$Imputation <- "Mean"
    joined_mean$Threshold <- thresh_label # Add threshold column here!

    joined_knn <- calculate_clock_age(beta_mat_knn, clock_key, sample_info)
    joined_knn$Imputation <- "KNN"
    joined_knn$Threshold <- thresh_label # Add threshold column here!

    # Store both sets of data with a unique key
    all_clocks_data[[paste0(clock_key, "_mean_", thresh_label)]] <- joined_mean
    all_clocks_data[[paste0(clock_key, "_knn_", thresh_label)]] <- joined_knn

    # 4. Viz: Generate plots for both versions
    generate_clock_plots(
      df = joined_mean,
      clock_name = paste0(clock_name, "_Mean_", thresh_label),
      output_dir = DIR_RES
    )
    generate_clock_plots(
      df = joined_knn,
      clock_name = paste0(clock_name, "_KNN_", thresh_label),
      output_dir = DIR_RES
    )
  }
}

# Bind all results. You will now have both `Imputation` and `Threshold` columns to easily group/filter in ggplot!
combined_df <- dplyr::bind_rows(all_clocks_data, .id = "Model_Run")

# Optional: Add a clean Clock_Model column so it's easier to filter in your plotting script
# (Extracts just the clock name from the Model_Run string, e.g., "hannum_mean_1X" -> "hannum")
combined_df <- combined_df |>
  mutate(Clock_Model = str_extract(Model_Run, "^[^_]+"))
# 
# saveRDS(combined_df, "../res/other_clocks/combined_other_clocks_df.rds")
