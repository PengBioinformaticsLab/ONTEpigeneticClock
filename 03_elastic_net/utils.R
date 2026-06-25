# utils.R
library(dplyr)

#' Align Matrix with Sample Info
#' @description Joins matrix row names with sample sheet and subsets the matrix.
load_and_align_data <- function(beta_mat, info_df) {
  # Standardize naming: Matrix Row Names -> Sample Sheet 'Sample' column
  row_map <- data.frame(Row_Name = rownames(beta_mat), stringsAsFactors = FALSE)
  
  matched_metadata <- row_map %>%
    inner_join(info_df, by = c("Row_Name" = "Sample"))
  
  # Re-order and subset matrix to match the (potentially filtered) metadata
  X_aligned <- beta_mat[matched_metadata$Row_Name, , drop = FALSE]
  
  return(list(X = X_aligned, info = matched_metadata))
}

#' Filter Sites with Missing Values
#' @description Removes columns (sites) containing any NAs.
remove_na_sites <- function(X) {
  valid_cols <- colSums(is.na(X)) == 0
  n_removed <- sum(!valid_cols)
  X_clean <- X[, valid_cols, drop = FALSE]
  
  message(sprintf("Removed %d sites containing NAs. %d complete sites remaining.", 
                  n_removed, ncol(X_clean)))
  return(X_clean)
}

#' Handle LOOCV Indexing
#' @description Finds the specific index for the target sample.
get_test_index <- function(info_df, target_id) {
  idx <- which(info_df$Row_Name == target_id)
  if (length(idx) == 0) return(NULL)
  if (length(idx) > 1) {
    warning("Multiple matches found for sample ID. Using the first.")
    idx <- idx[1]
  }
  return(idx)
}