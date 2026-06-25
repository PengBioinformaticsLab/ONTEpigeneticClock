library(jsonlite)
library(openxlsx)
library(purrr)
library(dplyr)

# directory of directory of .json files:
json_files <- list.files("/N/project/yunliu-general/SCA_incoming/ONT_000_COGA_DNA150_Dec2023_wf_human_variation",
                         recursive = TRUE, 
                         full.names = TRUE, 
                         pattern = "\\.json$")

# remove:
remove_files <- c("/N/project/yunliu-general/SCA_incoming/ONT_000_COGA_DNA150_Dec2023_wf_human_variation/Su792_BTRC_273_AUD_M_analysis/Su792_BTRC_273_AUD_M_old/Su792_BTRC_273_AUD_M.stats.json",
"/N/project/yunliu-general/SCA_incoming/ONT_000_COGA_DNA150_Dec2023_wf_human_variation/Su702_BTRC_211_Control_M_analysis/Su702_BTRC_211_Control_M.stats.json"
)

json_files <- setdiff(json_files, remove_files)


# 1. Create a function to parse a single JSON file into a 1-row data frame
parse_qc_json <- function(file_path) {
  # Read JSON
  data <- fromJSON(file_path)
  
  # Extract the sample name from the nested 'meta' list
  sample_name <- data$meta$sample_sheet$alias
  if (is.null(sample_name)) sample_name <- basename(file_path) # Fallback if alias is missing
  
  # Extract basic top-level metrics
  basic_metrics <- data.frame(
    Sample_ID = sample_name,
    Contaminated = data$Contaminated,
    N50 = data$N50,
    Yield = data$Yield,
    Read_number = data$`Read number`,
    Reads_mapped = data$`Reads mapped`,
    Reads_mapped_percent = data$`Reads mapped (%)`,
    Primary_mappings = data$`Primary mappings`,
    Secondary_mappings = data$`Secondary mappings`,
    Supplementary_mappings = data$`Supplementary mappings`,
    Unmapped_reads = data$`Unmapped reads`,
    Median_read_quality = data$`Median read quality`,
    Median_read_length = data$`Median read length`,
    Chromosomal_depth_mean = data$`Chromosomal depth (mean)`,
    Total_depth_mean = data$`Total depth (mean)`,
    SNVs = data$SNVs,
    Indels = data$Indels,
    Ts_Tv_rate = data$`Transition/Transversion rate`,
    SV_insertions = data$`SV insertions`,
    SV_deletions = data$`SV deletions`,
    Other_SVs = data$`Other SVs`,
    Predicted_karyotype = data$`Predicted sex chromosome karyotype`,
    stringsAsFactors = FALSE
  )
  
  # Extract and flatten the 'Yield (reads >=Nbp)' nested list
  # This dynamically creates columns like "Yield_ge_5000bp"
  yield_data <- as.data.frame(data$`Yield (reads >=Nbp)`)
  colnames(yield_data) <- paste0("Yield_ge_", colnames(yield_data), "bp")
  
  # Extract and flatten the 'Bases with >=N-fold coverage' nested list
  # This dynamically creates columns like "Bases_ge_10x_cov"
  coverage_data <- as.data.frame(data$`Bases with >=N-fold coverage`)
  colnames(coverage_data) <- paste0("Bases_ge_", colnames(coverage_data), "x_cov")
  
  # Combine everything into a single row
  bind_cols(basic_metrics, yield_data, coverage_data)
}

# 2. Apply the function to all JSON files and bind them row-by-row
# map_dfr automatically handles missing columns by filling them with NA
qc_table <- map_dfr(json_files, parse_qc_json)

# 3. View the table
head(qc_table)

qc_table$Sample_ID <- sprintf("%03d", seq_len(nrow(qc_table)))


publication_qc_table <- qc_table %>%
  select(
    Sample_ID,
    Yield,
    Read_number,
    Median_read_length,
    N50,
    Median_read_quality,
    Total_depth_mean
  ) %>%
  rename(
    `Sample ID` = Sample_ID,
    `Total Yield (bp)` = Yield,
    `Total Reads` = Read_number,
    `Median Read Length (bp)` = Median_read_length,
    `N50 (bp)` = N50,
    `Median Quality (Phred)` = Median_read_quality,
    `Mean Coverage (X)` = Total_depth_mean
  )



# 1. First, create a new workbook and add a worksheet
wb <- createWorkbook()
addWorksheet(wb, "QC Data")

# 2. Write the formatted data to the worksheet
writeData(wb, sheet = "QC Data", x = publication_qc_table, rowNames = FALSE)

# 3. Define the styles
# Header style: Bold text with medium thickness top and bottom borders
header_style <- createStyle(
  textDecoration = "bold",
  border = c("top", "bottom"),
  borderStyle = "medium" 
)

# Bottom border style: Medium thickness bottom border for the final row
bottom_border_style <- createStyle(
  border = "bottom",
  borderStyle = "medium"
)

# 4. Apply the styles
# Apply the header style to the first row (the column names)
addStyle(wb, sheet = "QC Data", style = header_style, 
         rows = 1, cols = 1:ncol(publication_qc_table), 
         gridExpand = TRUE)

# Apply the bottom border style to the very last row of your data
last_row <- nrow(publication_qc_table) + 1 # +1 accounts for the header row
addStyle(wb, sheet = "QC Data", style = bottom_border_style, 
         rows = last_row, cols = 1:ncol(publication_qc_table), 
         gridExpand = TRUE)

# 5. Automatically adjust the column widths to fit the data sizes
setColWidths(wb, sheet = "QC Data", 
             cols = 1:ncol(publication_qc_table), 
             widths = "auto")

# 6. Save the workbook to your working directory
saveWorkbook(wb, "res/tables/table_READ_QC.xlsx", overwrite = TRUE)


