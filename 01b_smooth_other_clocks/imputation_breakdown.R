library(tidyverse)
library(rhdf5)


miss_1X <- list.files("../data/old/smoothed", pattern = "cov", full.names = TRUE)
miss_5X <- list.files("../data/old/smoothed_5X", pattern = "cov", full.names = TRUE)
miss_10X <- list.files("../data/old/smoothed_10X", pattern = "cov", full.names = TRUE)

miss_files <- c(miss_1X, miss_5X, miss_10X)

# Extract clock names (e.g., "hannum") from the file names
clock_names <- miss_files %>% 
  basename() %>% 
  str_extract("(?<=matrix_).*(?=\\.h5)")

clock_names_thresh <- paste0(clock_names, c(rep("_1X", 4), rep("_5X", 4), rep("_10X", 4)))

load_h5_data <- function(path) {
  # Get the structure of the file to find the dataset name
  contents <- h5ls(path)
  # We'll take the first 'H5I_DATASET' found
  target_dataset <- contents %>% 
    filter(otype == "H5I_DATASET") %>% 
    slice(1) %>% 
    pull(name)
  
  # Read the matrix
  mat <- h5read(path, target_dataset)
  
  # Optional: rhdf5 often returns arrays/matrices with swapped dimensions 
  # depending on how they were written. If your samples are columns 
  # but you need them as rows, you might need: t(mat)
  return(mat)
}

# 4. Create the named list
my_matrix_list <- map(miss_files, load_h5_data)
names(my_matrix_list) <- clock_names_thresh

# Clean up open handles just in case
h5closeAll()


# wip below ---------------------------------------------------------------


calculate_completeness_stats <- function(mat) {
  n_samples <- nrow(mat)
  n_cpgs <- ncol(mat)
  total_cells <- n_samples * n_cpgs

  # 1. Identify missingness per cell
  is_missing <- (mat == 1)

  # 2. Calculate missingness per CpG (column)
  prop_missing_per_cpg <- colMeans(is_missing)

  # 3. Calculate metrics
  n_complete <- sum(prop_missing_per_cpg == 0)
  n_dropped <- sum(prop_missing_per_cpg == 1)
  n_partial <- sum(prop_missing_per_cpg > 0 & prop_missing_per_cpg < 1)

  # 4. Matrix Level Stats (Global)
  total_missing_cells <- sum(is_missing)
  global_missingness_pct <- (total_missing_cells / total_cells) * 100
  matrix_density_pct <- 100 - global_missingness_pct

  # 5. Return Summary Tibble
  tibble(
    Total_Clock_CpGs = n_cpgs,
    Complete_CpGs = n_complete,
    Percent_Complete = (n_complete / n_cpgs) * 100,
    Partially_Missing = n_partial,
    Dropped_CpGs = n_dropped,
    Global_Missingness_Pct = global_missingness_pct,
    Matrix_Density_Pct = matrix_density_pct
  ) %>%
    mutate(across(where(is.numeric), ~ round(., 2)))
}

# --- Apply to your matrix list ---
completeness_report <- purrr::imap_dfr(my_matrix_list, function(mat, clock_name) {
  calculate_completeness_stats(mat) %>%
    mutate(Clock = clock_name) %>%
    select(Clock, everything())
})

print(completeness_report)

missing_table <- completeness_report |>
  separate(Clock, into = c("Clock", "Threshold"), sep = "_") |> 
  dplyr::select(Clock, Threshold, Total_Clock_CpGs, Complete_CpGs, Percent_Complete, Matrix_Density_Pct) |>
  dplyr::rename(Clock_Model = Clock) |> 
  arrange(Clock_Model)

missing_table

write.csv(missing_table, "../res/tables/missing_array_table_smoothed.csv", row.names = FALSE)
