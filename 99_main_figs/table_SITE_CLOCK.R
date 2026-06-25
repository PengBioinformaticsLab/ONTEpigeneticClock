library(tidyverse)
library(patchwork)
library(openxlsx)

# 0. Helper Functions -----------------------------------------------------
format_modality <- function(data) {
  data |>
    mutate(
      modality = as.character(basename(modality)),
      modality = case_when(
        modality %in% c("combined", "5mC_5hmC") ~ "5modC",
        modality == "5mC" ~ "5mC Proportion",
        modality == "5hmC" ~ "5hmC Proportion",
        modality == "mflux" ~ "5mC Flux",
        modality == "hflux" ~ "5hmC Flux",
        TRUE ~ modality
      ),
      modality = factor(modality, levels = c(
        "5modC", "5mC Proportion",
        "5hmC Proportion", "5mC Flux",
        "5hmC Flux"
      ))
    )
}

# Helper function to read RDS files in a dir and return "Median (Q1-Q3)"
get_quantiles_str <- function(dir_path, pattern = "features") {
  feats_rds <- sort(list.files(dir_path, pattern = pattern, full.names = TRUE))
  
  if (length(feats_rds) == 0) return(NA_character_)
  
  all_features <- feats_rds %>%
    .[file.info(.)$size > 0] %>%
    map(readRDS) %>%
    keep(~ !is.null(.x) && nrow(.x) > 0) %>%
    list_rbind()
  
  if (nrow(all_features) == 0) return(NA_character_)
  
  sample_summary <- all_features %>%
    group_by(Sample_ID) %>%
    summarise(Feature_Count = n(), .groups = "drop")
  
  # Calculate 25th, 50th, and 75th percentiles
  qs <- quantile(sample_summary$Feature_Count, probs = c(0.25, 0.50, 0.75), na.rm = TRUE)
  
  # Format into a single string: "Median [Q1-Q3]"
  sprintf("%.0f [%.0f-%.0f]", qs[2], qs[1], qs[3])
}

# 1. Process Regional Data (Pearson's R) ----------------------------------
files_reg <- list.files("04_regional_clock/res/stats", pattern = "\\.csv$", full.names = TRUE)
files_reg_r <- str_subset(files_reg, "logit|grpnet", negate = TRUE)

df_reg <- read_csv(files_reg_r, id = "filename", show_col_types = FALSE) |>
  mutate(filename = basename(filename)) |>
  extract(
    filename,
    into = c("modality", "filter_type", "method", "region"),
    regex = "(.*)_(1X|10X)_(pooled|unweighted)_(tiles_.*_metrics)\\.csv",
    remove = TRUE
  ) |>
  drop_na(modality) |>
  dplyr::rename(r = R) |>
  mutate(
    r = round(r, digits = 3),
    size = paste0(str_remove_all(region, "^tiles_|_metrics$"), " tile"),
    median_features = Median_Features
  ) |>
  filter((filter_type == "1X" & method == "pooled") | method == "unweighted") |>
  filter(str_detect(size, "seed|sampled", negate = TRUE)) |> 
  select(modality, r, filter_type, size, median_features, method)

# 2. Process Clock 20X Data (Pearson's R & AUC) ---------------------------
files_20x <- list.files("res/stats", pattern = "\\.csv$", full.names = TRUE)

# --- Extract 20X Pearson's R Data ---
files_20x_r <- str_subset(files_20x, "logit|grpnet", negate = TRUE)

df_20x <- read_csv(files_20x_r, id = "filename", show_col_types = FALSE) |>
  mutate(filename = basename(filename)) |>
  extract(
    filename,
    into = c("threshold", "modality", "model_type"),
    regex = "clock_(10X|20X)_(.*)_(min)\\.csv",
    remove = TRUE
  ) |>
  drop_na() |>
  dplyr::rename(r = R) |>
  mutate(
    r = round(r, digits = 2),
    combo_id = paste0(threshold, " Clock"),
    median_features = Median_Features,
    method = "Site-level",
    filter_type = threshold,
    size = "CpG site"
  ) |>
  select(modality, r, median_features, MAE, method, filter_type, size)

# --- Grouped Data ---
files_grp <- c("res/stats/clock_grpnet_standard_10X.csv", "res/stats/clock_grpnet_standard_20X.csv")

df_grp <- read_csv(files_grp, id = "filename", show_col_types = FALSE) |>
  mutate(filename = basename(filename)) |>
  extract(
    filename,
    into = c("threshold"),
    regex = "clock_grpnet_(10X|20X)\\.csv",
    remove = TRUE
  ) |>
  drop_na() |>
  dplyr::rename(r = R) |>
  mutate(
    r = round(r, digits = 3),
    combo_id = paste0(threshold, " Clock"),
    modality = "Grouped 5mC 5hmC",
    median_features = Median_Features,
    method = "Site-level",
    filter_type = threshold,
    size = "CpG site"
  ) |>
  select(modality, r, median_features, MAE, method, filter_type, size)


# 3. Combine Pearson's R Data ---------------------------------------------
df_combined <- bind_rows(df_reg, df_20x, df_grp) |> 
  format_modality() |>
  drop_na() |> 
  filter(size %in% c("CpG site", "10kb tile", "100kb tile")) |> 
  mutate(
    r = round(r, 2),
    MAE = round(MAE, 2)
  ) |> 
  arrange(method, modality, filter_type, size) 

# ==============================================================================
# 4. Process features and calculate quantiles
# ==============================================================================
# NOTE: Update the directory path to point to your clock models feature output.
# You might need to merge multiple paths if site-level and regional features are separated.
feature_dirs <- list.dirs("data/loocv_temp", recursive = FALSE)

df_quantiles <- tibble(dir_path = feature_dirs) %>%
  mutate(
    dir_name = basename(dir_path),
    Median_features_q1_q3 = map_chr(dir_path, ~get_quantiles_str(.x, pattern = "features"))
  ) %>%
  extract(
    dir_name,
    into = c("filter_type", "modality"),
    regex = "([0-9]+X)_(.*)_min", 
    remove = TRUE
  ) %>%
  select(filter_type, modality, Median_features_q1_q3) |> 
  format_modality() # Format modality here so it joins correctly with df_combined

# Join quantiles into the main dataframe
df_combined <- df_combined %>%
  left_join(df_quantiles, by = c("filter_type", "modality"))


# ==============================================================================
# 5. Build Final Table
# ==============================================================================
df_table_ready <- df_combined |>
  mutate(
    `Clock Model` = method,
    `Modality` = modality,
    `Feature Type` = size,
    Threshold = if_else(
      grepl("Site-level", `Feature Type`, ignore.case = TRUE), 
      "10X", 
      filter_type
    )
  ) |>
  dplyr::select(
    `Coverage Threshold` = Threshold, 
    `Modality`,  
    `Selected Features (Median [IQR])` = Median_features_q1_q3, # Exchanged from `Median Number of CpGs`
    `Pearson's r` = r
  ) |>
  arrange(`Coverage Threshold`) 


# ==============================================================================
# 6. Create workbook and define styles
# ==============================================================================
wb <- createWorkbook()
addWorksheet(wb, "Table")

# Base structural styles
header_style <- createStyle(textDecoration = "bold", border = c("top", "bottom"), borderStyle = "thin", wrapText = TRUE)
left_style <- createStyle(halign = "left")
center_style <- createStyle(halign = "center")
group_style <- createStyle(textDecoration = "bold", halign = "center", valign = "center")
bottom_border_style <- createStyle(border = "bottom", borderStyle = "thin")
bold_row_style <- createStyle(textDecoration = "bold") 

# Number/Text formatting styles 
num_2_dec_style <- createStyle(halign = "right", numFmt = "0.00")
# New style specifically for aligning the Median [IQR] text values
align_right_style <- createStyle(halign = "right") 

# Write data with header styling included
writeData(wb, "Table", df_table_ready, startRow = 1, headerStyle = header_style)

# ==============================================================================
# 7. Apply general formatting & Top Pearson's R Bolding
# ==============================================================================
total_rows <- nrow(df_table_ready)

# Apply Alignments
# Center align: Coverage Threshold (Col 1)
addStyle(wb, "Table", center_style, rows = 2:(total_rows + 1), cols = 1, gridExpand = TRUE, stack = TRUE)

# Left align: Modality (Col 2)
addStyle(wb, "Table", left_style, rows = 2:(total_rows + 1), cols = 2, gridExpand = TRUE, stack = TRUE)

# Median [IQR] Features string (Col 3): Right-align
addStyle(wb, "Table", align_right_style, rows = 2:(total_rows + 1), cols = 3, gridExpand = TRUE, stack = TRUE)

# Pearson's r (Col 4): 2 decimals
addStyle(wb, "Table", num_2_dec_style, rows = 2:(total_rows + 1), cols = 4, gridExpand = TRUE, stack = TRUE)

# --- NEW: Bold the row with the highest Pearson's r ---
max_r_row_excel <- which.max(df_table_ready$`Pearson's r`) + 1
addStyle(wb, "Table", bold_row_style, rows = max_r_row_excel, cols = 1:ncol(df_table_ready), gridExpand = TRUE, stack = TRUE)


# ==============================================================================
# 8. Merge Cells by Group
# ==============================================================================

merge_grouped_cells <- function(workbook, sheet_name, data, col_name, col_idx) {
  runs <- rle(as.character(data[[col_name]]))
  start_row <- 2
  
  for (n in runs$lengths) {
    end_row <- start_row + n - 1
    
    if (n > 1) {
      mergeCells(workbook, sheet_name, cols = col_idx, rows = start_row:end_row)
    }
    
    # Apply bold/centered group styling to the merged block
    addStyle(workbook, sheet_name, group_style, rows = start_row:end_row, cols = col_idx, gridExpand = TRUE, stack = TRUE)
    
    start_row <- end_row + 1
  }
}

merge_grouped_cells(wb, "Table", df_table_ready, "Coverage Threshold", 1)

# ==============================================================================
# 9. Final Polish & Export
# ==============================================================================
# Apply final bottom border to the very last row
addStyle(wb, "Table", bottom_border_style,
         rows = total_rows + 1, cols = 1:ncol(df_table_ready), gridExpand = TRUE, stack = TRUE
)

# Auto-adjust column widths
setColWidths(wb, "Table", cols = 1:ncol(df_table_ready), widths = "auto")

# Export to specified directory
saveWorkbook(wb, "res/tables/ont_locus_clock_table.xlsx", overwrite = TRUE)