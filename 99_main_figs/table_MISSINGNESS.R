# Load necessary libraries
library(tidyverse)
library(openxlsx)

# --- 1. Load Data ---
missing_table_impute <- read.csv("res/other_clocks/missing_array_table.csv")
final_table_smoothed <- readRDS("res/other_clocks/smoothed_other_clocks_table.rds")

# --- 2. Helper Function for Formatting ---
# Added 'strategy_label' argument to fix the smoothing vs imputation bug
prepare_missingness_df <- function(df, strategy_label) {
  df %>%
    mutate(
      N_Complete = paste0(Complete_CpGs, "/", Total_Clock_CpGs),
      # Density of the total matrix (Observed / (Sites * Samples))
      Matrix_Density_Pct = format(round(Matrix_Density_Pct, 1), nsmall = 1, trim = TRUE),
      Threshold = factor(Threshold, levels = c("1X", "5X", "10X")),
      Clock_Model = str_to_title(Clock_Model),
      `Missing Data Approach` = strategy_label  # Fixed the hardcoded "Imputation" bug
    ) %>%
    arrange(Clock_Model, Threshold)
}

# Process both datasets with correct labeling
df_impute_clean <- prepare_missingness_df(missing_table_impute, "Imputation")
df_smoothed_clean <- prepare_missingness_df(final_table_smoothed, "Smoothing")

# Combine datasets into a single long-form master table
df_long <- bind_rows(df_impute_clean, df_smoothed_clean) %>%
  mutate(
    # Combine the n/N total and percentage into one string. 
    # Note: If Percent_Complete already has a "%" symbol in your data, 
    # remove the "%" from the paste0 string below.
    Combined_CpGs = paste0(N_Complete, " (", Percent_Complete, "%)")
  ) %>%
  select(
    `Epigenetic Clock` = Clock_Model,
    `Missing Data Approach` = `Missing Data Approach`,
    `Coverage Threshold` = Threshold,
    `Observed Methylation Values (%)*` = Matrix_Density_Pct
  ) |> 
  arrange(`Epigenetic Clock`, `Coverage Threshold`, desc(`Missing Data Approach`))

df_long

# --- 2. Create Excel Output (Long-Form) ---
wb <- createWorkbook()
addWorksheet(wb, "Missingness Stats")

header_style <- createStyle(
  textDecoration = "bold", 
  border = c("top", "bottom"), 
  borderStyle = "thin", 
  wrapText = TRUE, 
  halign = "center"
)
center_style <- createStyle(halign = "center")
group_style  <- createStyle(textDecoration = "bold", halign = "center", valign = "center")
bottom_border_style <- createStyle(border = "bottom", borderStyle = "thin")

writeData(wb, "Missingness Stats", df_long, startRow = 1, headerStyle = header_style)

# Apply general formatting
addStyle(wb, "Missingness Stats", center_style, rows = 2:(nrow(df_long) + 1), cols = 3:ncol(df_long), gridExpand = TRUE)

# Merge Clock cells and Strategy cells
clock_runs <- rle(as.character(df_long$`Epigenetic Clock`))
start_row <- 2
for (n in clock_runs$lengths) {
  end_row <- start_row + n - 1
  
  # Merge Clock Name
  if (n > 1) mergeCells(wb, "Missingness Stats", cols = 1, rows = start_row:end_row)
  addStyle(wb, "Missingness Stats", group_style, rows = start_row:end_row, cols = 1, gridExpand = TRUE)
  
  # Add a bottom border to separate clock groups
  addStyle(wb, "Missingness Stats", bottom_border_style, rows = end_row, cols = 1:ncol(df_long), stack = TRUE)
  
  start_row <- end_row + 1
}

# --- 3. Add the Footnote ---
# The table occupies rows 1 through (nrow(df_long) + 1). The footnote goes on the next row.
footnote_row <- nrow(df_long) + 2
footnote_text <- "* At 1× coverage, smoothing generated fewer methylation estimates than imputation because sparse loci lacked sufficient neighboring reads for reliable local smoothing."

writeData(wb, "Missingness Stats", footnote_text, startRow = footnote_row, startCol = 1)

# Optional: Make the footnote italic and merge the bottom cells so the text flows freely
footnote_style <- createStyle(textDecoration = "italic")
addStyle(wb, "Missingness Stats", footnote_style, rows = footnote_row, cols = 1)
mergeCells(wb, "Missingness Stats", cols = 1:ncol(df_long), rows = footnote_row)

# Auto-fit columns for the final tidy table
setColWidths(wb, "Missingness Stats", cols = 1:ncol(df_long), widths = "auto")
saveWorkbook(wb, "res/tables/missingness_statistics_full.xlsx", overwrite = TRUE)