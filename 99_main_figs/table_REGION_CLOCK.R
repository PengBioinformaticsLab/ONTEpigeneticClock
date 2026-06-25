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

# Helper function to read RDS files in a dir and return "Median [Q1-Q3]"
get_quantiles_str <- function(dir_path, pattern = "features") {
  feats_rds <- sort(list.files(dir_path, pattern = pattern, full.names = TRUE))
  
  if (length(feats_rds) == 0) return(NA_character_)
  
  all_features <- feats_rds %>%
    .[file.info(.)$size > 0] %>%
    map(readRDS) %>%
    # STRICT CHECK: Must be a data.frame, and nrow > 0 must be explicitly TRUE
    keep(~ is.data.frame(.x) && isTRUE(nrow(.x) > 0)) %>%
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


# 2. Process features and calculate quantiles -----------------------------
# NOTE: Update the directory path/regex if your regional clock feature models are saved differently.
feature_dirs <- list.dirs("04_regional_clock/data/loocv_temp", recursive = FALSE)

df_quantiles <- tibble(dir_path = feature_dirs) %>%
  mutate(
    dir_name = basename(dir_path),
    Median_features_q1_q3 = map_chr(dir_path, ~get_quantiles_str(.x, pattern = "features"))
  ) %>%
  extract(
    dir_name,
    into = c("modality", "filter_type", "method", "region"),
    regex = "(.*)_(1X|10X)_(pooled|unweighted)_(tiles_.*)",
    remove = TRUE
  ) %>%
  mutate(
    size = paste0(str_remove_all(region, "^tiles_|_metrics$"), " tile"),
    method = recode(
      method,
      "unweighted" = "Site-averaged",
      "pooled" = "Coverage-weighted"
    )
  ) %>%
  select(modality, filter_type, method, size, Median_features_q1_q3) |> 
  format_modality()


# 3. Combine Pearson's R Data ---------------------------------------------
df_combined <- df_reg |>
  format_modality() |>
  drop_na() |> 
  filter(size %in% c("10kb tile", "100kb tile")) |> 
  mutate(
    r = round(r, 2),
    method = recode(
      method,
      "unweighted" = "Site-averaged",
      "pooled" = "Coverage-weighted"
    )
  ) |> 
  left_join(df_quantiles, by = c("modality", "filter_type", "method", "size")) |>
  dplyr::select(method, modality, filter_type, size, Median_features_q1_q3, r) |> 
  arrange(method, desc(size), modality, filter_type)  



# ==============================================================================
# 1. Prepare Data
# ==============================================================================
df_table_ready <- df_combined |>
  mutate(
    `Aggregation Strategy` = method,
    `Modality` = modality,
    `Coverage Threshold` = filter_type,
    `Genomic Resolution` = size,
    `Selected Features (Median [IQR])` = Median_features_q1_q3,
    `Pearson's r` = r
  ) |>
  dplyr::select(
    `Aggregation Strategy`,
    `Modality`,  
    `Coverage Threshold`, 
    `Genomic Resolution`, 
    `Selected Features (Median [IQR])`,
    `Pearson's r`
  ) 

# ==============================================================================
# 2. Create workbook and define styles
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
align_right_style <- createStyle(halign = "right") 

# Write data with header styling included
writeData(wb, "Table", df_table_ready, startRow = 1, headerStyle = header_style)

# ==============================================================================
# 3. Apply general formatting & Top Pearson's R Bolding
# ==============================================================================
total_rows <- nrow(df_table_ready)

# Apply Alignments
# Center align: Aggregation Strategy (Col 1), Coverage Threshold (Col 3), Genomic Resolution (Col 4)
addStyle(wb, "Table", center_style, rows = 2:(total_rows + 1), cols = c(1, 3, 4), gridExpand = TRUE, stack = TRUE)

# Left align: Modality (Col 2)
addStyle(wb, "Table", left_style, rows = 2:(total_rows + 1), cols = 2, gridExpand = TRUE, stack = TRUE)

# Median [IQR] Features string (Col 5): Right-align
addStyle(wb, "Table", align_right_style, rows = 2:(total_rows + 1), cols = 5, gridExpand = TRUE, stack = TRUE)

# Pearson's r (Col 6): 2 decimals
addStyle(wb, "Table", num_2_dec_style, rows = 2:(total_rows + 1), cols = 6, gridExpand = TRUE, stack = TRUE)

# --- NEW: Bold the row with the highest Pearson's r ---
max_r_row_excel <- which.max(df_table_ready$`Pearson's r`) + 1
addStyle(wb, "Table", bold_row_style, rows = max_r_row_excel, cols = 1:ncol(df_table_ready), gridExpand = TRUE, stack = TRUE)


# ==============================================================================
# 4. Merge Cells by Group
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

# Merge repetitive adjacent cells for the specified columns
merge_grouped_cells(wb, "Table", df_table_ready, "Aggregation Strategy", 1)
merge_grouped_cells(wb, "Table", df_table_ready, "Coverage Threshold", 3)
merge_grouped_cells(wb, "Table", df_table_ready, "Genomic Resolution", 4)

# ==============================================================================
# 5. Final Polish & Export
# ==============================================================================
# Apply final bottom border to the very last row
addStyle(wb, "Table", bottom_border_style,
         rows = total_rows + 1, cols = 1:ncol(df_table_ready), gridExpand = TRUE, stack = TRUE
)

# Auto-adjust column widths
setColWidths(wb, "Table", cols = 1:ncol(df_table_ready), widths = "auto")

# Export to specified directory
saveWorkbook(wb, "res/tables/ont_regional_clock_table.xlsx", overwrite = TRUE)