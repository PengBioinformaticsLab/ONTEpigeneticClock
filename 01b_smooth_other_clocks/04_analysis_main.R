library(data.table)
library(rhdf5)
library(glmnet)
library(dnaMethyAge)
library(broom)
library(here)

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

# --- 3. Main Analysis Loop ----------------------------------------------------
all_clocks_data <- list()


for (clock_key in names(CLOCKS)) {
  message("----------------------------------------------------------------")
  message("Running Analysis for: ", clock_key)
  message("----------------------------------------------------------------")

  stop()
  clock_key <- "shireby"
  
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

  
  # E. Run clock directly on beta matrix
  joined <- calculate_clock_age(beta_mat, clock_key, sample_info)
  joined$Imputation <- "None"
  joined$Threshold <- "None"
  joined$Clock_Model <- clock_key

  if (clock_key == "shireby"){saveRDS(joined, file = "../res/other_clocks_smoothed/shireby_ypred_data.rds")}
  
  all_clocks_data[[clock_key]] <- joined

  # F. Generate plots
  generate_clock_plots(
    df = joined,
    clock_name = clock_key,
    output_dir = DIR_RES
  )
}

# Bind all results
combined_df <- dplyr::bind_rows(all_clocks_data, .id = "Model_Run")

saveRDS(combined_df, file.path(DIR_RES, "combined_other_clocks_df.rds"))
