library(rhdf5)
library(tidyverse)
library(VIM)

read_bedmethyl <- function(f, chroms = c(paste0("chr", 1:22), "chrX")) {
  bedmethyl_names <- c(
    "chrom", "start", "end", "mod_code_motif", "score", "strand",
    "thickStart", "thickEnd", "itemRgb", "Nvalid_cov", "percent_modified",
    "Nmod", "Ncanonical", "Nother_mod", "Ndelete", "Nfail", "Ndiff", "Nnocall"
  )

  picked_names <- c("chrom", "start", "Ncanonical", "Nmod", "Nother_mod", "mod_code_motif")

  readr::read_tsv(
    f,
    col_names = bedmethyl_names, col_select = all_of(picked_names),
    progress = FALSE, show_col_types = FALSE
  ) |>
    filter(chrom %in% chroms, mod_code_motif == "m") |>
    select(-mod_code_motif)
}

#' Update Clock HDF5 Files
#'
#' Calculates Beta/Cov statistics for a specific clock and appends to HDF5.
#' Handles file creation if it doesn't exist.
#'
#' @param bm_df Dataframe: The loaded bedmethyl data for one sample.
#' @param clock_loci Dataframe: The reference loci for the specific clock (Probe_ID, CpG_chrm, start).
#' @param h5_cov Character: Path to the coverage HDF5 file.
#' @param h5_beta Character: Path to the beta HDF5 file.
#'
update_clock_h5 <- function(bm_df, clock_loci, h5_cov, h5_beta) {
  # 1. Join Logic (Matches probes to loci)
  # ---------------------------------------------------------
  sample_data <- clock_loci |>
    left_join(bm_df, by = c("CpG_chrm" = "chrom", "start" = "start"))

  # 2. Calculate Statistics
  # ---------------------------------------------------------
  # Sum coverage across canonical, mod, and other_mod
  cov_vals <- rowSums(sample_data[c("Nmod", "Ncanonical", "Nother_mod")], na.rm = TRUE)

  # Calculate Beta: (Mod + Other) / Total
  beta_vals <- (sample_data$Nmod + sample_data$Nother_mod) / cov_vals

  # Clean up: Handle 0/0 division and consistent rounding
  beta_vals[!is.finite(beta_vals)] <- NA_real_
  beta_vals <- round(beta_vals, 3)

  # 3. HDF5 Writing Logic
  # ---------------------------------------------------------
  L <- nrow(clock_loci)
  if (L == 0) stop("Clock loci file is empty or malformed.")

  # Check if files exist to determine mode (Create vs Append)
  need_init <- !file.exists(h5_cov) || !file.exists(h5_beta)

  if (need_init) {
    # --- INITIALIZE (Create new files) ---
    # Renamed function call below:
    .create_append_h5(h5_cov, "cov", cov_vals, L, init = TRUE)
    .create_append_h5(h5_beta, "beta", beta_vals, L, init = TRUE)
  } else {
    # --- APPEND (Add to existing files) ---
    # Renamed function call below:
    .create_append_h5(h5_cov, "cov", cov_vals, L, init = FALSE)
    .create_append_h5(h5_beta, "beta", beta_vals, L, init = FALSE)
  }
}

#' Internal Helper to handle the low-level HDF5 calls
#' (Renamed to start with a dot instead of underscore)
.create_append_h5 <- function(file_path, dataset_name, data_vec, L, init = FALSE) {
  if (init) {
    rhdf5::h5createFile(file_path)
    rhdf5::h5createDataset(
      file         = file_path,
      dataset      = dataset_name,
      dims         = c(1L, L),
      maxdims      = c(rhdf5::H5Sunlimited(), L),
      storage.mode = "double",
      chunk        = c(1L, max(1L, min(L, 1e6L))),
      level        = 7
    )
    rhdf5::h5write(as.numeric(data_vec), file_path, dataset_name, index = list(1L, 1L:L))
  } else {
    # Get current dimensions
    ls <- rhdf5::h5ls(file_path)
    dim_str <- ls$dim[ls$name == dataset_name]
    dims <- as.integer(strsplit(dim_str, " x ", fixed = TRUE)[[1L]])

    # Calculate new extent
    next_row <- dims[1] + 1L

    # Extend and Write
    rhdf5::h5set_extent(file_path, dataset_name, c(next_row, L))
    rhdf5::h5write(as.numeric(data_vec), file_path, dataset_name, index = list(next_row, 1L:L))
  }
}



#' Calculate DNA Methylation Age
#' @param beta_mat Matrix: Beta values (rows=samples, cols=probes)
#' @param clock_type Character: Internal clock name (e.g., "hannum", "horvath")
#' @param sample_info Dataframe: Ground truth metadata
#' @return Dataframe with predictions joined to metadata
calculate_clock_age <- function(beta_mat, clock_type, sample_info) {
  # Map config keys to library function names
  # (Consider moving this mapping to CLOCKS in 00_config.R)
  clock_map <- c(
    hannum  = "HannumG2013",
    horvath = "HorvathS2013",
    levine  = "LevineM2018",
    shireby = "ShirebyG2020"
  )

  lib_name <- clock_map[[clock_type]]
  if (is.null(lib_name)) stop("Unknown clock type: ", clock_type)


  # Prediction
  pred_age <- dnaMethyAge::methyAge(
    t(beta_mat),
    clock = lib_name,
    inputation = FALSE, # Note: Library uses 'inputation'
    simple_mode = TRUE # true = no normalization for horvath
  )

  # Joining
  # Use explicit character conversion to ensure safe joining
  joined <- sample_info |>
    mutate(Sample = str_trim(as.character(Sample))) |>
    left_join(
      pred_age |> mutate(Sample = str_trim(as.character(Sample))),
      by = "Sample"
    )

  model <- lm(joined$mAge ~ joined$Age, na.action = na.exclude)

  joined$EAA <- residuals(model)

  return(joined)
}



#' Impute Partial Missing CpGs with Cohort Mean
#'
#' Calculates the mean beta value for each CpG across the cohort and
#' replaces NA values with this mean. Completely missing CpGs are ignored.
#'
#' @param beta_mat Matrix: Beta values (rows=samples, cols=probes)
#' @return Matrix with partially missing CpGs imputed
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


#' Impute Partial Missing CpGs with Sample-Based KNN
#'
#' Uses K-nearest neighbors to impute missing beta values based on sample similarity.
#' Expects samples as rows and probes as columns.
#'
#' @param beta_mat Matrix: Beta values (rows=samples, cols=probes)
#' @return Matrix with partially missing CpGs imputed
impute_knn <- function(beta_mat) {
  res <- VIM::kNN(beta_mat, useImputedDist = FALSE)

  return(res$data)
}
