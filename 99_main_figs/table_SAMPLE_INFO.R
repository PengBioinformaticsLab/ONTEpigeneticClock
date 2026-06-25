library(tidyverse)
library(openxlsx)

sample_info_ref <- read_rds("ref/sample_info.rds") |> 
  select(Sample, AUD, Sex, Age) 

# Preview the data
sample_info_ref |> head()

# 1. Summary statistics for Age (continuous) grouped by AUD
age_summary <- sample_info_ref |> 
  group_by(AUD) |> 
  summarise(
    n = n(),
    mean_age = mean(Age, na.rm = TRUE),
    sd_age = sd(Age, na.rm = TRUE),
    .groups = "drop"
  ) |> 
  # Optional: Format as a clean string like "Mean ± SD"
  mutate(age_formatted = str_glue("{round(mean_age, 1)} ± {round(sd_age, 1)}"))

# 2. Counts and percentages for Sex (categorical) grouped by AUD
sex_summary <- sample_info_ref |> 
  count(AUD, Sex) |> 
  group_by(AUD) |> 
  mutate(
    percentage = (n / sum(n)) * 100,
    # Optional: Format as a clean string like "n (%)"
    sex_formatted = str_glue("{n} ({round(percentage, 1)}%)")
  ) |> 
  ungroup()


# 1. Reshape and combine into a single "Table 1" data frame
age_clean <- age_summary |> 
  # Keep only the grouping variable and the formatted string
  transmute(
    AUD = as.character(AUD), 
    Variable = "Age (Mean ± SD)",
    Value = age_formatted
  )

sex_clean <- sex_summary |> 
  # Combine 'Sex' into the Variable name so it reads cleanly
  transmute(
    AUD = as.character(AUD),
    Variable = str_glue("Sex: {Sex} (n, %)"),
    Value = sex_formatted
  )

# Bind them together and pivot so AUD groups become the columns
table1_combined <- bind_rows(age_clean, sex_clean) |> 
  pivot_wider(names_from = AUD, values_from = Value)

# Print to console to verify the shape
print(table1_combined)


# 2. Output as a single publication-ready Excel table

# Create a new workbook and add a worksheet
wb <- createWorkbook()
addWorksheet(wb, "Demographics")

# Define styles for a minimal, clean "publication" look
title_style  <- createStyle(textDecoration = "bold", fontSize = 12)
header_style <- createStyle(textDecoration = "bold", border = "TopBottom", borderColour = "black")
table_bottom <- createStyle(border = "bottom", borderColour = "black")


# Write the combined data frame
writeData(wb, "Demographics", table1_combined, startRow = 1, startCol = 1, headerStyle = header_style)

# Add a bottom border to the final row of the combined table
addStyle(wb, "Demographics", table_bottom, 
         rows = 1 + nrow(table1_combined), cols = 1:ncol(table1_combined), 
         gridExpand = TRUE, stack = TRUE)

# Automatically adjust column widths so the formatted strings are completely visible
setColWidths(wb, "Demographics", cols = 1:ncol(table1_combined), widths = "auto")

# Save the workbook
saveWorkbook(wb, "res/tables/table_SAMPLE_INFO.xlsx", overwrite = TRUE)