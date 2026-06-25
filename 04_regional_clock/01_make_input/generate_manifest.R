# src/02_generate_q1_q4_manifest.R
library(tidyverse)
library(readxl)

# 1. Load and process age quartile data
sample_path <- "ref/ONT_000_COGA_DNA150_Dec2023_Extended_Sample_Information_with_neuronal_fraction_and_PMI_N144_12_18_25.xlsx"

# Bin each sample into Q1 .. Q4 age groups
sample_info_q <- read_xlsx(sample_path) |> 
  mutate(
    Age_Factor = case_when(
      Age >= 24 & Age < 50 ~ "Q1",
      Age >= 50 & Age < 57 ~ "Q2",
      Age >= 57 & Age < 63 ~ "Q3",
      Age >= 63 & Age < 83 ~ "Q4",
      TRUE ~ NA_character_
    ),
    Age_Factor = factor(Age_Factor, levels = c("Q1", "Q2", "Q3", "Q4"))
  ) 


write_csv(sample_info_q, "manifest_q.csv")

