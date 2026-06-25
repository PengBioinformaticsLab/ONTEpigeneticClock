library(tidyverse)
library(data.table)
library(rhdf5)
library(pheatmap)
library(stringr)
library(glue)

#' Plot Missingness Heatmap (Dynamic Threshold)
#'
#' Generates a heatmap showing missing data (< threshold) vs present data (>= threshold).
#' Parses row names to generate "Group" and "Sex" annotations specific to this project.
#'
#' @param cov_mat Matrix: The coverage matrix (rows=samples, cols=CpGs).
#' @param output_path Character: Full file path where the PNG should be saved.
#' @param title_label Character: Label to use in the plot title (e.g., "Horvath").
#' @param threshold Numeric: Minimum coverage required to be considered present.
#'
#' @return The pheatmap object (invisibly).
plot_missingness_heatmap_thresh <- function(cov_mat, output_path, title_label, threshold = 1) {
  mat <- as.matrix(cov_mat)

  # Treat coverage < threshold as NA for missingness check
  mat[mat < threshold] <- NA
  mat_na <- +is.na(mat)

  rn <- rownames(mat)

  ann_row <- data.frame(
    Group = factor(str_match(rn, ".*_(AUD|Control)_.*")[, 2], levels = c("Control", "AUD")),
    Sex = factor(str_match(rn, ".*_(M|F)$")[, 2], levels = c("M", "F")),
    row.names = rn
  )

  ann_cols <- list(
    Group = c(Control = "#4daf4a", AUD = "#e41a1c"),
    Sex   = c(M = "#1f77b4", F = "#ff7f0e")
  )

  ord <- order(ann_row$Group, ann_row$Sex)
  mat_na_ord <- mat_na[ord, , drop = FALSE]
  ann_row_ord <- ann_row[ord, , drop = FALSE]

  # Calculate missingness metrics per CpG
  missing_per_cpg <- colSums(is.na(mat))
  n_samples <- nrow(mat)

  # 1. Complete CpGs (missing in 0 samples)
  n_complete_cols <- sum(missing_per_cpg == 0)

  # 2. Partially missing CpGs (missing in >0% but <20% of samples)
  n_partial_cols <- sum(missing_per_cpg > 0 & (missing_per_cpg / n_samples) < 0.2)

  # Dynamic legend labeling
  present_lbl <- if (threshold == 1) "CpG locus\nPresent" else glue::glue("CpG locus\nPresent (>={threshold}x)")
  missing_lbl <- if (threshold == 1) "CpG locus\nMissing" else glue::glue("CpG locus\nMissing (<{threshold}x)")

  p_heat <- pheatmap(
    mat_na_ord,
    color             = c("#f0f0f0", "#de2d26"),
    breaks            = c(0, 0.5, 1),
    legend_breaks     = c(0, 1),
    legend_labels     = c(present_lbl, missing_lbl),
    cluster_rows      = FALSE,
    cluster_cols      = FALSE,
    show_rownames     = FALSE,
    show_colnames     = FALSE,
    annotation_row    = ann_row_ord,
    annotation_colors = ann_cols,
    border_color      = NA,
    fontsize_title    = 14,
    # Added the new partial missingness metric to the title
    main              = glue::glue("{title_label} Missingness | {threshold}X Coverage\n{n_complete_cols}/{ncol(mat)} complete CpGs\n{n_partial_cols} CpGs missing in <20% (but not 0%)")
  )

  if (!dir.exists(dirname(output_path))) dir.create(dirname(output_path), recursive = TRUE)

  ggsave(output_path, plot = p_heat$gtable, width = 8, height = 8, dpi = 300)

  message("Missingness plot saved to: ", output_path)

  # Optional: You can also print the metric to the console
  message(glue::glue("Found {n_partial_cols} CpGs missing in >0% but <20% of samples."))

  return(invisible(p_heat))
}
