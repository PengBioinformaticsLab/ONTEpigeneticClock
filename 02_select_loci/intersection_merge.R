# intersection_merge.R
# ------------------------------------------------------------------------------
# Purpose: Step 2 of Intersection - Aggregation
# ------------------------------------------------------------------------------

suppressPackageStartupMessages({
  library(tidyverse)
  library(data.table)
  library(here)
})

# ------------------------------------------------------------------------------
# 1. Parse Args (Snakemake vs Command Line)
# ------------------------------------------------------------------------------

if (exists("snakemake")) {
  # --- Running via Snakemake ---
  rds_files <- unlist(snakemake@input[["files"]])
  outfile <- snakemake@output[["sites"]]
  plot_file <- snakemake@output[["plot"]]

  # Construct coverage label from params (e.g., 20 -> "20X")
  cov_val <- snakemake@params[["coverage"]]
  cov_label <- paste0(cov_val, "X")

  # Setup Logging
  log_file <- snakemake@log[[1]]
  log_con <- file(log_file, open = "wt")
  sink(log_con, type = "message")
  sink(log_con, type = "output")

  message("Running Intersection MERGE step via Snakemake")
} else {
  stop()
}

# ------------------------------------------------------------------------------
# 2. Aggregation Logic (Memory Optimized)
# ------------------------------------------------------------------------------

N_expected <- length(rds_files)
message(sprintf("Aggregating %d intermediate files...", N_expected))

if (N_expected == 0) {
  stop("No input files found to merge!")
}

# Initialize an empty data.table for our running tally
counts_dt <- data.table(chrom = character(), start = integer(), detected_by = integer())

# Iteratively merge to keep memory footprint flat
for (file in rds_files) {
  # Read a single file and add a counter
  dt <- readRDS(file)
  dt[, detected_by := 1L]

  # Bind the current file to our running tally
  counts_dt <- rbindlist(list(counts_dt, dt))

  # Collapse and sum the occurrences to shrink it back down
  counts_dt <- counts_dt[, .(detected_by = sum(detected_by)), by = .(chrom, start)]
}

message(sprintf("Total unique sites found: %s", format(nrow(counts_dt), big.mark = ",")))

# ------------------------------------------------------------------------------
# 3. Visualization
# ------------------------------------------------------------------------------
message("Generating intersection plot...")

# Calculate cumulative counts (How many loci are present in at least X samples?)
cum_counts <- counts_dt[, .N, by = detected_by] %>%
  arrange(desc(detected_by)) %>%
  mutate(n_cum_ge = cumsum(N)) %>%
  arrange(detected_by)

detect_plot <- ggplot(cum_counts, aes(x = detected_by, y = n_cum_ge, group = 1)) +
  geom_line() +
  geom_point(size = 1) +
  labs(
    title = paste("CpG detection across samples |", cov_label),
    subtitle = paste("Total samples (N):", N_expected),
    x = "Minimum number of samples (t)",
    y = "Count of Loci"
  ) +
  theme_minimal()

# Save plot to the specific location defined by Snakemake
ggsave(plot_file, plot = detect_plot, width = 8, height = 6)
message(paste("Saved plot to:", plot_file))

# ------------------------------------------------------------------------------
# 4. Save Final Output
# ------------------------------------------------------------------------------
saveRDS(counts_dt, file = outfile)
message(paste("Saved final site list to:", outfile))

# Close logs if Snakemake
if (exists("snakemake")) {
  sink(type = "message")
  sink(type = "output")
  close(log_con)
}
