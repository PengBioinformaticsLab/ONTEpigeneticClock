suppressPackageStartupMessages({
  library(data.table)
  library(GenomicRanges)
})

# Input: {sample}.bedmethyl.gz
# Output: {sample}_{beta}_{cutoff}_{weighted}_{region}.rds

input_bed <- snakemake@input[["bed"]]
input_region <- snakemake@input[["region"]]

out_dir <- "data/region_scatter"
if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)

# Load the Reference Tile Data
message("Loading annotations...")
reg_dt <- fread(input_region,
  select = c(1, 2, 3),
  col.names = c("chr", "start", "end")
)

valid_chrs <- c(as.character(1:22), paste0("chr", 1:22))
reg_dt <- reg_dt[chr %in% valid_chrs]

reg_dt[, tile_id := .I]
gr_tiles <- GRanges(
  seqnames = reg_dt$chr,
  ranges = IRanges(start = reg_dt$start, end = reg_dt$end)
)

r_name <- gsub(".bed$", "", basename(input_region))
s_name <- gsub("_analysis.*$", "", basename(input_bed))
message("🚀 Processing: ", s_name)




# load bedmethyl
# Columns: 1=chr, 2=start, 3=end, 4=name, 10=cov, 11=pct, 12=n_mod, 13=n_canonical, 14=n_other
dt <- fread(input_bed, select = c(1, 2, 3, 4, 10, 12, 14))
colnames(dt) <- c("chrom", "start", "end", "name", "coverage", "n_mod", "n_other_mod")
dt <- dt[name == "m"]

# Pre-calculate individual beta values for all valid sites
message("Calculating raw beta values...")
dt[, `:=`(
  beta_5mC      = n_mod / coverage,
  beta_5hmC     = n_other_mod / coverage,
  beta_combined = (n_mod + n_other_mod) / coverage,
  beta_mflux    = fifelse(coverage - n_other_mod > 0, n_mod / (coverage - n_other_mod), NA_real_),
  beta_hflux    = fifelse(n_mod + n_other_mod > 0, n_other_mod / (n_mod + n_other_mod), NA_real_)
)]


# Overlap w/ region
message("Performing genomic overlaps...")
gr_meth <- GRanges(
  seqnames = dt$chrom,
  ranges = IRanges(start = dt$start, end = dt$end)
)

overlaps <- findOverlaps(gr_meth, gr_tiles)

# Create the master mapped data.table (expanding sites that hit multiple tiles)
dt_mapped <- dt[queryHits(overlaps)]
dt_mapped[, tile_id := subjectHits(overlaps)]

beta_cols <- grep("^beta", colnames(dt_mapped), value = TRUE)

# ---------------------------------------------------------------------------
# 1. UNWEIGHTED (10X)
# ---------------------------------------------------------------------------
message("Calculating UNWEIGHTED means (10X cutoff)...")
dt_10x <- dt_mapped[coverage >= 10]

# Calculate means for all beta columns simultaneously
unweighted_10x <- dt_10x[, lapply(.SD, mean, na.rm = TRUE), by = tile_id, .SDcols = beta_cols]

unweighted_10x <- unweighted_10x[.(tile_id = 1:nrow(reg_dt)), on = "tile_id"]

# Save outputs
for (bc in beta_cols) {
  bname <- gsub("^beta_", "", bc)
  out_dt <- unweighted_10x[, .(tile_id, mean_meth = get(bc))]
  out_dt[, `:=`(beta_def = bc, Method = "unweighted", Coverage = "10X")]

  out_dir_beta <- file.path(out_dir, bname)
  if (!dir.exists(out_dir_beta)) dir.create(out_dir_beta, recursive = TRUE)

  out_path <- file.path(out_dir_beta, paste0(s_name, "_", bname, "_10X_unweighted_", r_name, ".rds"))
  saveRDS(out_dt, file = out_path)
}

# ---------------------------------------------------------------------------
# HELPER: POOLED SAVING LOGIC
# ---------------------------------------------------------------------------
process_pooled <- function(mapped_data, cov_cutoff, cov_label, total_tiles) {
  message("Calculating POOLED means (", cov_label, " cutoff)...")

  # Filter by coverage
  dt_sub <- mapped_data[coverage >= cov_cutoff]

  # Sum raw counts first
  agg <- dt_sub[, .(
    sum_n_mod   = sum(n_mod, na.rm = TRUE),
    sum_n_other = sum(n_other_mod, na.rm = TRUE),
    sum_cov     = sum(coverage, na.rm = TRUE)
  ), by = tile_id]

  agg <- agg[.(tile_id = 1:total_tiles), on = "tile_id"]

  # Calculate pooled betas
  agg[, `:=`(
    beta_5mC      = sum_n_mod / sum_cov,
    beta_5hmC     = sum_n_other / sum_cov,
    beta_combined = (sum_n_mod + sum_n_other) / sum_cov,
    beta_mflux    = fifelse(sum_cov - sum_n_other > 0, sum_n_mod / (sum_cov - sum_n_other), NA_real_),
    beta_hflux    = fifelse(sum_n_mod + sum_n_other > 0, sum_n_other / (sum_n_mod + sum_n_other), NA_real_)
  )]

  # Save outputs
  for (bc in beta_cols) {
    bname <- gsub("^beta_", "", bc)
    out_dt <- agg[, .(tile_id, mean_meth = get(bc))]
    out_dt[, `:=`(beta_def = bc, Method = "pooled", Coverage = cov_label)]

    out_dir_beta <- file.path(out_dir, bname)
    if (!dir.exists(out_dir_beta)) dir.create(out_dir_beta, recursive = TRUE)

    out_path <- file.path(out_dir_beta, paste0(s_name, "_", bname, "_", cov_label, "_pooled_", r_name, ".rds"))
    saveRDS(out_dt, file = out_path)
  }
}

# ---------------------------------------------------------------------------
# POOLED (1X)
# ---------------------------------------------------------------------------
process_pooled(dt_mapped, cov_cutoff = 1, cov_label = "1X", total_tiles = nrow(reg_dt))

message("✅ All files processed and saved.")
