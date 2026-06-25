library(tidyverse)
library(patchwork)
library(openxlsx)

# 0. Helper Functions -----------------------------------------------------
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

# Helper function to read RDS files in a dir and return "Median [Q1-Q3]"
get_quantiles_str <- function(dir_path, pattern = "features", level = "region") {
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
    summarise(
      Feature_Count = if ("Group" %in% names(.)) n_distinct(Group) else n(), 
      .groups = "drop"
    )
  
  if (level == "site") {
    sample_summary <- sample_summary |> 
      mutate(Feature_Count = Feature_Count / 2)
  }
  
  # Calculate 25th, 50th, and 75th percentiles
  qs <- quantile(sample_summary$Feature_Count, probs = c(0.25, 0.50, 0.75), na.rm = TRUE)
  
  # Format into a single string: "Median [Q1-Q3]"
  sprintf("%.0f [%.0f-%.0f]", qs[2], qs[1], qs[3])
}


# lambda min --------------------------------------------------------------
#files_reg_min <- list.files("04_regional_clock/res/grpnet_lambda_min", pattern = "\\.csv$", full.names = TRUE)
files_reg_min <- list.files("04_regional_clock/res/stats", pattern = "\\.csv$", full.names = TRUE)
files_reg_r_min <- str_subset(files_reg_min, "grpnet", negate = FALSE)

df_reg_min <- read_csv(files_reg_r_min, id = "filename", show_col_types = FALSE) |>
  mutate(filename = basename(filename)) |>
  extract(
    filename,
    into = c("modality", "filter_type", "method", "region"),
    regex = "(.+?)_(1X|10X)_(pooled|unweighted)_(tiles_[^_]+_metrics)\\.csv",
    remove = TRUE
  ) |>
  drop_na(modality) |>
  dplyr::rename(r = R) |>
  mutate(
    r = round(r, digits = 2),
    size = paste0(str_remove_all(region, "^tiles_|_metrics$"), " tile"),
    median_features = Median_Features
  ) |>
  filter((filter_type == "1X" & method == "pooled") | method == "unweighted") |>
  filter(str_detect(size, "seed|sampled", negate = TRUE)) |> 
  select(modality, r, filter_type, size, median_features, method) |> 
  mutate(
    modality = recode(
      modality,
      "grpnet" = "Group Net"
    )
  )



# --- Extract 20X Pearson's R Data ---
files_20x_min <- list.files("res/stats", pattern = "\\.csv$", full.names = TRUE)
files_20x_r_min <- str_subset(files_20x_min, "grpnet", negate = FALSE)



df_grp_min <- read_csv(files_20x_r_min, id = "filename", show_col_types = FALSE) |>
  mutate(filename = basename(filename)) |>
  extract(
    filename,
    into = c("type", "threshold"),
    regex = "clock_grpnet_(.*)_(10X|20X)\\.csv",
    remove = TRUE
  ) |>
  drop_na() |>
  dplyr::rename(r = R) |>
  mutate(
    r = round(r, digits = 2),
    combo_id = paste0(threshold, " Clock"),
    modality = "Group Net",
    median_features = Median_Features,
    method = "Site-level",
    filter_type = threshold,
    size = "CpG site"
  ) |>
  select(modality, r, median_features, method, filter_type, size)




# 3. Combine Pearson's R Data ---------------------------------------------
df_combined <- bind_rows(df_reg_min, df_grp_min) |> 
  drop_na() |> 
  filter(size %in% c("CpG site", "10kb tile", "100kb tile")) |> 
  arrange(desc(modality), method, filter_type, size) 



# ==============================================================================
# 4. Process features and calculate quantiles
# ==============================================================================
site_group_feature_dirs <- list.dirs("data/loocv_grpnet_standard_temp", recursive = FALSE)

df_quantiles_site <- tibble(dir_path = site_group_feature_dirs) %>%
  mutate(
    dir_name = basename(dir_path),
    # Change pattern back to "features", but keep level = "site"
    Median_features_q1_q3 = map_chr(
      dir_path, 
      ~get_quantiles_str(.x, pattern = "features", level = "site")
    )
  ) %>%
  extract(
    dir_name,
    into = c("filter_type"),
    regex = "([0-9]+X)", 
    remove = FALSE
  ) %>%
  mutate(size = "CpG site", method = "Site-level") |> 
  select(filter_type, size, method, Median_features_q1_q3)

region_group_feature_dirs <- list.dirs(
  "04_regional_clock/data/loocv_temp",
  recursive = FALSE
) |>
  (\(x) x[grepl("grpnet", basename(x))])()


df_quantiles_region <- tibble(dir_path = region_group_feature_dirs) %>%
  mutate(
    dir_name = basename(dir_path),
    Median_features_q1_q3 = map_chr(dir_path, ~get_quantiles_str(.x, pattern = "features"))
  ) %>%
  extract(
    dir_name,
    into = c("filter_type",  "method", "size"),
    regex = "grpnet_([0-9]+X)_(unweighted|pooled)_tiles_(.*)",
    remove = FALSE
  ) %>%
  select(filter_type, size, method, Median_features_q1_q3)


# wip below ---------------------------------------------------------------

# 1. Align 'size' formatting in region quantiles to match df_combined ("10kb tile")
df_quantiles_region <- df_quantiles_region |> 
  mutate(size = paste0(size, " tile"))

# 2. Combine site and region quantiles
df_quantiles <- bind_rows(df_quantiles_site, df_quantiles_region)

# Join quantiles into the main dataframe
df_combined <- df_combined %>%
  left_join(df_quantiles, by = c("filter_type", "size", "method"))

# -------------------------------------------------------------------------

df_table_ready <- df_combined |>
  mutate(
    `Clock Model` = method,
    
    # Name the model based on modality
    `Modality` = modality,
    
    # Define Feature Type based on combo_id naming conventions
    `Feature Type` = size,
    
    # Extract the threshold, collapsing Site-level to "10X"
    Threshold = filter_type,
    # Map your metrics
    `Selected Features (Median [IQR])` = Median_features_q1_q3  
  ) |>
  # Select and order the columns
  dplyr::select(
    `Aggregation Strategy` = `Clock Model`,  
    `Coverage Threshold` = Threshold,  
    `Genomic Resolution` = `Feature Type`,  
    `Selected Features (Median [IQR])`,
    `Pearson's r` = r  
  ) |>
  mutate(`Genomic Resolution` = factor(`Genomic Resolution`, levels = c("CpG site", "10kb tile", "100kb tile"))) |> 
  arrange(`Aggregation Strategy`, `Genomic Resolution`, `Coverage Threshold`) |> 
  mutate(`Aggregation Strategy` = case_match(
    `Aggregation Strategy`,
    "pooled" ~ "Coverage-weighted",
    "unweighted" ~ "Site-averaged",
    .default = `Aggregation Strategy` # This ensures "Site-level" is kept exactly as it is
  ))


wb <- createWorkbook()
addWorksheet(wb, "Table")

header_style <- createStyle(textDecoration = "bold", border = c("top", "bottom"), borderStyle = "thin", wrapText = TRUE)
left_style <- createStyle(halign = "left")
center_style <- createStyle(halign = "center")
group_style <- createStyle(halign = "center", valign = "center")
bottom_border_style <- createStyle(border = "bottom", borderStyle = "thin")

num_2_dec_style <- createStyle(halign = "right", numFmt = "0.00;-0.00;.00")
align_right_style <- createStyle(halign = "right") # Added for character string right alignment

writeData(wb, "Table", df_table_ready, startRow = 1, headerStyle = header_style)

# ==============================================================================
# 5. Apply general formatting
# ==============================================================================
total_rows <- nrow(df_table_ready)

# Column mapping:
# 1: Aggregation Strategy
# 2: Coverage Threshold
# 3: Genomic Resolution
# 4: Selected Features (Median [IQR])
# 5: Pearson's r

# Left align: Aggregation Strategy (Col 1)
addStyle(wb, "Table", left_style, rows = 2:(total_rows + 1), cols = 1, gridExpand = TRUE, stack = TRUE)

# Center align: Threshold and Resolution (Cols 2 and 3)
addStyle(wb, "Table", center_style, rows = 2:(total_rows + 1), cols = 2:3, gridExpand = TRUE, stack = TRUE)

# Apply Number Formats
# Selected Features (Col 4): Right-aligned text format
addStyle(wb, "Table", align_right_style, rows = 2:(total_rows + 1), cols = 4, gridExpand = TRUE, stack = TRUE)

# Pearson's r (Col 5): 2 decimals
addStyle(wb, "Table", num_2_dec_style, rows = 2:(total_rows + 1), cols = 5, gridExpand = TRUE, stack = TRUE)

# ==============================================================================
# 6. Merge Cells by Group
# ==============================================================================

merge_grouped_cells <- function(workbook, sheet_name, data, col_name, col_idx) {
  runs <- rle(as.character(data[[col_name]]))
  start_row <- 2
  for (n in runs$lengths) {
    end_row <- start_row + n - 1
    if (n > 1) {
      mergeCells(workbook, sheet_name, cols = col_idx, rows = start_row:end_row)
    }
    addStyle(workbook, sheet_name, group_style, rows = start_row:end_row, cols = col_idx, gridExpand = TRUE, stack = TRUE)
    start_row <- end_row + 1
  }
}

# Apply merging to the grouping columns
merge_grouped_cells(wb, "Table", df_table_ready, "Aggregation Strategy", 1) 
merge_grouped_cells(wb, "Table", df_table_ready, "Coverage Threshold", 2) 
merge_grouped_cells(wb, "Table", df_table_ready, "Genomic Resolution", 3) 

# ==============================================================================
# 7. Final Polish
# ==============================================================================
addStyle(wb, "Table", bottom_border_style, rows = total_rows + 1, cols = 1:5, gridExpand = TRUE, stack = TRUE)
setColWidths(wb, "Table", cols = 1:5, widths = "auto")

saveWorkbook(wb, "res/tables/table_GROUP_CLOCK.xlsx", overwrite = TRUE)