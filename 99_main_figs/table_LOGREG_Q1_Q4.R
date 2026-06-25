library(tidyverse)
library(openxlsx)

# 1. Process the main log files -------------------------------------------
log_files <- list.files("res/stats", pattern = "logit", full.names = TRUE)

df_reg <- read_csv(log_files, id = "filename", show_col_types = FALSE) |>
  mutate(filename = basename(filename)) |>
  extract(
    filename,
    into = c("coverage", "modality"),
    regex = "logit_stats_([0-9]+X)_(.*)_min\\.csv",
    remove = TRUE
  ) |> 
  dplyr::select(coverage, modality, AUC) |> 
  mutate(
    coverage = factor(coverage, levels = c("10X", "20X")),
    modality = factor(modality, levels = c(
      "5mC_5hmC", 
      "5mC", 
      "5hmC", 
      "mflux",    
      "hflux"     
    ))
  ) %>%
  arrange(coverage, modality)


# 2. Process features and calculate quantiles -----------------------------

# Helper function to read RDS files in a dir and return "Median (Q1-Q3)"
get_quantiles_str <- function(dir_path) {
  feats_rds <- sort(list.files(dir_path, pattern = "logit_features", full.names = TRUE))
  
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
  
  # Format into a single string: "Median (Q1-Q3)"
  sprintf("%.0f [%.0f-%.0f]", qs[2], qs[1], qs[3])
}

# Using recursive = FALSE safely gets just the subdirectories without needing [-1]
feature_dirs <- list.dirs("data/loocv_logit_temp", recursive = FALSE)

# Create a dataframe of the quantiles mapped to their directory names
df_quantiles <- tibble(dir_path = feature_dirs) %>%
  mutate(
    dir_name = basename(dir_path),
    Median_features_q1_q3 = map_chr(dir_path, get_quantiles_str)
  ) %>%
  # Extract coverage and modality from the directory name so we can join it.
  # Note: Adjust this regex if your directory names look different!
  # This assumes your directories are named like "10X_5mC_5hmC"
  extract(
    dir_name,
    into = c("coverage", "modality"),
    regex = "([0-9]+X)_(.*)_min", 
    remove = TRUE
  ) %>%
  select(coverage, modality, Median_features_q1_q3)


# 3. Join the quantiles to df_reg -----------------------------------------

df_reg <- df_reg %>%
  left_join(df_quantiles, by = c("coverage", "modality"))

format_modality <- function(data) {
  data |>
    mutate(
      modality = as.character(basename(modality)),
      modality = case_when(
        modality %in% c("combined", "5mC_5hmC") ~ "Total modC",
        modality == "5mC" ~ "5mC Proportion",
        modality == "5hmC" ~ "5hmC Proportion",
        modality == "mflux" ~ "5mC Flux",
        modality == "hflux" ~ "5hmC Flux",
        modality == "grpnet" ~ "Grouped 5mC 5hmC",
        TRUE ~ modality
      ),
      modality = factor(modality, levels = c(
        "Total modC", "5mC Proportion",
        "5hmC Proportion", "5mC Flux",
        "5hmC Flux", "Grouped 5mC 5hmC"
      ))
    )
}



log_table <- df_reg |> 
  format_modality() |> 
  dplyr::transmute(
    `Coverage Threshold` = coverage,
    `Modality` = modality,
    `Selected Features (Median [IQR])` = Median_features_q1_q3,
    `AUROC` = round(AUC,2)
  )


# ------------------------------------------------------------------------

# 2. Identify the row with the best AUROC
# Note: In Excel, row 1 is the header, so the data starts on row 2. 
# We add 1 to the index to match the Excel row number.
best_row_idx <- which.max(log_table$AUROC)
excel_best_row <- best_row_idx + 1 

# 3. Initialize the workbook and add the data
wb <- createWorkbook()
addWorksheet(wb, "Model Results")
writeData(wb, "Model Results", log_table)

# 4. Create Styles
# Header style: Top border (top of table) and Bottom border (bottom of header)
style_header <- createStyle(
  border = c("top", "bottom"), 
  borderStyle = "thin", 
  textDecoration = "bold"
)

# Bottom border style: For the very last row of the table
style_bottom <- createStyle(
  border = "bottom", 
  borderStyle = "thin"
)

# Bold style: For the row with the best AUROC
style_best_auroc <- createStyle(
  textDecoration = "bold"
)

# 5. Apply Styles
# Apply header borders
addStyle(wb, "Model Results", style = style_header, rows = 1, cols = 1:ncol(log_table), gridExpand = TRUE)

# Apply bottom table border (nrow(log_table) + 1 accounts for the header row)
addStyle(wb, "Model Results", style = style_bottom, rows = nrow(log_table) + 1, cols = 1:ncol(log_table), gridExpand = TRUE)

# Apply bolding to the best AUROC row
# We set stack = TRUE so it doesn't overwrite the bottom border if the best row happens to be the last row
addStyle(wb, "Model Results", style = style_best_auroc, rows = excel_best_row, cols = 1:ncol(log_table), gridExpand = TRUE, stack = TRUE)

# Optional: Auto-adjust column widths so the feature text isn't cut off
setColWidths(wb, "Model Results", cols = 1:ncol(log_table), widths = "auto")

# 6. Save the workbook
saveWorkbook(wb, "res/tables/table_LOGREG_Q1_Q4.xlsx", overwrite = TRUE)
