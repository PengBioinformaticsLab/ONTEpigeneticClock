library(tidyverse)

source("04_analysis_main.R")

clock_names <- names(CLOCKS)
mat_names <- paste0("cov_mat_", clock_names)
my_matrix_list <- mget(mat_names, envir = .GlobalEnv, ifnotfound = list(NULL))

my_matrix_list <- compact(my_matrix_list)
names(my_matrix_list) <- clock_names

calculate_completeness_stats <- function(mat, threshold) {
  n_samples <- nrow(mat)
  n_cpgs <- ncol(mat)
  total_cells <- n_samples * n_cpgs

  # 1. Identify missingness per cell
  is_missing <- is.na(mat) | mat < threshold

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
    Threshold = paste0(threshold, "X"),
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
  map_dfr(c(1, 5, 10), ~ calculate_completeness_stats(mat, .x)) %>%
    mutate(Clock = clock_name) %>%
    select(Clock, everything())
})

print(completeness_report)

missing_table <- completeness_report |>
  dplyr::select(Clock, Threshold, Total_Clock_CpGs, Complete_CpGs, Percent_Complete, Matrix_Density_Pct) |>
  dplyr::rename(Clock_Model = Clock)

missing_table

write.csv(missing_table, "../res/other_clocks/missing_array_table.csv", row.names = FALSE)
