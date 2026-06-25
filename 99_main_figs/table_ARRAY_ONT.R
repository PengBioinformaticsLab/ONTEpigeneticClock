# Load necessary libraries
library(tidyverse)
library(openxlsx)

# Impute

# Read in data
combined_df_impute <- readRDS("res/other_clocks/combined_other_clocks_df.rds")
missing_table_impute <- read.csv("res/other_clocks/missing_array_table.csv", row.names = NULL)

final_table_smoothed <- readRDS("res/other_clocks/smoothed_other_clocks_table.rds")

# 1. Calculate correlations
correlation_summary <- combined_df_impute %>%
  group_by(Threshold, Imputation, Clock_Model) %>%
  summarize(
    pearson_r = round(cor(mAge, Age, method = "pearson", use = "complete.obs"), 2),
    RMSE = round(sqrt(mean((mAge - Age)^2, na.rm = TRUE)), 2),
    .groups = "drop"
  ) |> 
  arrange(Clock_Model, parse_number(Threshold), desc(Imputation))


# 2. Join, format, and prepare final data frame
df_impute <- missing_table_impute %>%
  inner_join(correlation_summary, by = c("Clock_Model", "Threshold")) %>%
  mutate(
    N_Complete = paste0(Complete_CpGs, "/", Total_Clock_CpGs),
    # Added nsmall = 1 to guarantee a trailing zero is kept (e.g., "95.0")
    Percent_Complete = format(round((Complete_CpGs / Total_Clock_CpGs) * 100, 1), nsmall = 1, trim = TRUE),
    Matrix_Density_Pct = format(round(Matrix_Density_Pct, 1), nsmall = 1, trim = TRUE),
    Threshold = factor(Threshold, levels = c("1X", "5X", "10X")),
    Clock_Model = str_to_title(Clock_Model)
  ) %>%
  arrange(Clock_Model, Imputation, Threshold) %>%
  select(
    `Epigenetic Clock` = Clock_Model,
    `Coverage Threshold` = Threshold,
    `Missing Data Approach` = Imputation,
    `Fully Observed CpGs (n/N total)` = N_Complete,
    `Observed Methylation Values (%)` = Matrix_Density_Pct,
    `Pearson's r` = pearson_r
  ) |> 
  mutate(`Missing Data Approach` = case_when(
    `Missing Data Approach` == "KNN" ~ "KNN Imputation",
    `Missing Data Approach` == "Mean" ~ "Mean Imputation"
  ))

# Smoothed
df_smoothed <- final_table_smoothed |> 
  mutate(
    N_Complete = paste0(Complete_CpGs, "/", Total_Clock_CpGs),
    # Added nsmall = 1 to guarantee a trailing zero is kept (e.g., "95.0")
    Percent_Complete = format(round((Complete_CpGs / Total_Clock_CpGs) * 100, 1), nsmall = 1, trim = TRUE),
    Matrix_Density_Pct = format(round(Matrix_Density_Pct, 1), nsmall = 1, trim = TRUE),
    Threshold = factor(Threshold, levels = c("1X", "5X", "10X")),
    Clock_Model = str_to_title(Clock_Model)
  ) %>%
  arrange(Clock_Model, Imputation, Threshold) %>%
  select(
    `Epigenetic Clock` = Clock_Model,
    `Coverage Threshold` = Threshold,
    `Missing Data Approach` = Imputation,
    `Fully Observed CpGs (n/N total)` = N_Complete,
    `Observed Methylation Values (%)` = Matrix_Density_Pct,
    `Pearson's r` = pearson_r
  )

df <- bind_rows(df_impute, df_smoothed) |> 
  arrange(`Epigenetic Clock`, `Coverage Threshold`, `Missing Data Approach`) |> 
  mutate(
    `Epigenetic Clock` = paste0(
      `Epigenetic Clock`, 
      "\n(", 
      case_when(
        `Epigenetic Clock` == "Horvath" ~ "Pan-tissue",
        `Epigenetic Clock` == "Hannum" ~ "Whole Blood",
        `Epigenetic Clock` == "Levine" ~ "Whole Blood",
        `Epigenetic Clock` == "Shireby" ~ "Brain Cortex"
      ), 
      ")"
    )
  )


# Combine and Pivot
df_wide <- df %>%
  # Select only the columns needed for the comparison matrix
  select(
    `Epigenetic Clock`,
    `Missing Data Approach`,
    `Coverage Threshold`,
    `Pearson's r`
  ) %>%
  # Pivot the Coverage Thresholds into columns
  pivot_wider(
    names_from = `Coverage Threshold`,
    values_from = `Pearson's r`
  ) %>%
  # Ensure columns are in the correct order
  select(`Epigenetic Clock`, `Missing Data Approach`, `1X`, `5X`, `10X`) %>%
  arrange(`Epigenetic Clock`, `Missing Data Approach`)

# Ensure names are title case for the clock
df_wide$`Epigenetic Clock` <- str_to_title(df_wide$`Epigenetic Clock`)

# Create workbook and define styles
wb <- createWorkbook()
addWorksheet(wb, "Clock Comparison")

header_style <- createStyle(
  textDecoration = "bold",
  halign = "center",
  border = "bottom",
  borderStyle = "medium"
)

center_style  <- createStyle(halign = "center")
group_style   <- createStyle(textDecoration = "bold", halign = "center", valign = "center")
decimal_style <- createStyle(numFmt = "0.00", halign = "center")

# Write data
writeData(wb, "Clock Comparison", df_wide, startRow = 1, headerStyle = header_style)

# Format numeric columns
addStyle(
  wb, "Clock Comparison", decimal_style,
  rows = 2:(nrow(df_wide) + 1), cols = 4:6, gridExpand = TRUE
)

# Center text columns
addStyle(
  wb, "Clock Comparison", center_style,
  rows = 2:(nrow(df_wide) + 1), cols = 2:3, gridExpand = TRUE
)

# Helper to merge consecutive identical values in a given column
merge_runs <- function(values, col_index, wb, sheet, start_row = 2, style = group_style) {
  runs <- rle(as.character(values))
  row_start <- start_row
  
  for (n in runs$lengths) {
    row_end <- row_start + n - 1
    
    if (n > 1) {
      mergeCells(wb, sheet, cols = col_index, rows = row_start:row_end)
    }
    
    addStyle(wb, sheet, style, rows = row_start:row_end, cols = col_index, gridExpand = TRUE)
    
    row_start <- row_end + 1
  }
}

# Merge Clock and Tissue Specificity columns
merge_runs(df_wide$`Epigenetic Clock`, 1, wb, "Clock Comparison")

# Add subtle bottom border at the end of each clock block
clock_runs <- rle(as.character(df_wide$`Epigenetic Clock`))
start_row <- 2

for (n in clock_runs$lengths) {
  end_row <- start_row + n - 1
  
  addStyle(
    wb, "Clock Comparison",
    createStyle(border = "bottom", borderStyle = "thin"),
    rows = end_row, cols = 1:ncol(df_wide), stack = TRUE
  )
  
  start_row <- end_row + 1
}

setColWidths(wb, "Clock Comparison", cols = 1:ncol(df_wide), widths = "auto")

# Export
saveWorkbook(wb, "res/tables/array_clock_performance.xlsx", overwrite = TRUE)
