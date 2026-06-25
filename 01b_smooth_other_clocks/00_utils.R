library(rhdf5)
library(tidyverse)
library(bsseq)
library(GenomicRanges)
library(BiocParallel)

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
    imputation = FALSE, # Note: Library uses 'inputation'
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




#'
#' @param bm_df Dataframe: Loaded bedMethyl data for one sample.
#' @param loci_df Dataframe: Clock loci with at least CpG_chrm and start.
#' @param window Deprecated/ignored. Kept only for backward compatibility.
#' @param n_cores Integer: Number of cores for parallel processing.
#' @return loci_df with a new beta_smoothed column.
smooth_bedmethyl_targeted <- function(bm_df, loci_df, cov_threshold = 1 , window_size = 10000, n_cores = 1) {
  # 1. Create GRanges for targets
  target_gr <- GRanges(
    seqnames = loci_df$CpG_chrm,
    ranges = IRanges(start = loci_df$start, end = loci_df$start)
  )
  
  # Add buffer to targets to capture local context for smoothing
  target_windows <- resize(target_gr, width = window_size * 2, fix = "center")
  
  # Filter coverage
  bm_df <- bm_df[(bm_df$Nmod + bm_df$Ncanonical + bm_df$Nother_mod) > cov_threshold, ]
  
  bm_gr <- GRanges(
    seqnames = bm_df$chrom,
    ranges = IRanges(start = bm_df$start, end = bm_df$start),
    M = bm_df$Nmod + bm_df$Nother_mod,
    Cov = bm_df$Nmod + bm_df$Ncanonical + bm_df$Nother_mod
  )
  
  # Prepare output column with NAs by default
  loci_df$beta_smoothed <- NA_real_
  
  # 2. Iterate through target_windows to isolate the failure
  for (i in seq_along(target_windows)) {
    window <- target_windows[i]
    target <- target_gr[i]
    
    # Subset raw data for just this specific window
    overlaps <- findOverlaps(bm_gr, window)
    bm_subset_gr <- bm_gr[queryHits(overlaps)]
    
    # --- PRE-CHECK FOR SPARSITY ---
    # BSmooth needs at least 'ns' points to work. If there are fewer than 10, it will fail.
    if (length(bm_subset_gr) < 10) {
      message(sprintf("Skipping window %d (%s:%d-%d): Only %d data points found (needs >= 10)", 
                      i, seqnames(window), start(window), end(window), length(bm_subset_gr)))
      next # Skip to the next window without crashing
    }
    
    # 3. Build BSseq object from the subset only
    bs <- BSseq(
      chr = as.character(seqnames(bm_subset_gr)),
      pos = start(bm_subset_gr),
      M = as.matrix(as.numeric(mcols(bm_subset_gr)$M)),
      Cov = as.matrix(as.numeric(mcols(bm_subset_gr)$Cov)),
      sampleNames = "sample"
    )
    
    # 4. Use tryCatch to execute BSmooth safely
    tryCatch({
      # verbose = FALSE to prevent console flooding during the loop
      bs_smooth <- BSmooth(bs, ns = 10, h = 1000, verbose = FALSE) 
      
      # Extract results back to loci_df
      meth_list <- getMeth(bs_smooth, regions = target, type = "smooth", what = "perBase")
      
      beta_val <- if (is.null(meth_list[[1]]) || length(meth_list[[1]]) == 0) NA_real_ else meth_list[[1]][1]
      loci_df$beta_smoothed[i] <- beta_val
      
    }, error = function(e) {
      # If it still errors out, print the exact window coordinates and the R error message
      message(sprintf("ERROR in window %d (%s:%d-%d): %s", 
                      i, seqnames(window), start(window), end(window), e$message))
    })
  }
  
  return(loci_df)
}