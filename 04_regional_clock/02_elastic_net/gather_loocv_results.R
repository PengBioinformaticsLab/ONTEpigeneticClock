suppressPackageStartupMessages({
  library(tidyverse)
  library(Metrics)
  library(ggpubr) # Required for stat_cor and stat_compare_means
  library(data.table)
})

# --- Inputs & Outputs ---
# 1. LOOCV Result Files
input_files <- snakemake@input[["files"]]

# 2. Sample Info (Path from config)
sample_info_path <- snakemake@input[["sample_info"]]

# 3. Outputs
out_plot  <- snakemake@output[["plot"]]      # Pred vs True Scatter
out_stats <- snakemake@output[["stats"]]     # Metrics CSV
out_eaa   <- snakemake@output[["eaa_plots"]] # Sex/AUD Analysis Plots

plot_title <- snakemake@params[["title_suffix"]]

# Ensure output directories exist
dir.create(dirname(out_plot), showWarnings = FALSE, recursive = TRUE)
dir.create(dirname(out_stats), showWarnings = FALSE, recursive = TRUE)

# --- 1. Load and Combine Data ---
message("Reading ", length(input_files), " LOOCV result files...")

# A. Read Predictions
# Columns expected: Sample_ID, True_Age, Pred_Age, n_features, ...
res_df <- map_dfr(input_files, readRDS)

# B. Read Sample Info (Phenotypes)
message("Loading Sample Info from: ", sample_info_path)
if (file.exists(sample_info_path)) {
  pheno_df <- readRDS(sample_info_path)
  
  # Ensure we have the necessary columns: Sample_ID, Sex, AUD
  if (!all(c("Sex", "AUD") %in% colnames(pheno_df))) {
    stop("Sample Info RDS is missing required columns: 'Sex' or 'AUD'.")
  }
  
  # Select only needed columns to keep join clean
  pheno_df <- pheno_df %>% dplyr::select(Sample, Sex, AUD)
  
  # Join: Predictions + Phenotypes
  res_df <- res_df %>% inner_join(pheno_df, by = c("Sample_ID" = "Sample"))
  
  # Ensure factors for plotting
  res_df$Sex <- as.factor(res_df$Sex)
  res_df$AUD <- as.factor(res_df$AUD)
  
} else {
  stop("Sample Info file not found at: ", sample_info_path)
}

# --- 2. Calculate Statistics & EAA ---

# A. Basic Metrics
r_val   <- cor(res_df$True_Age, res_df$Pred_Age, method = "pearson")
med_ae  <- median(abs(res_df$True_Age - res_df$Pred_Age))
mae_val <- mean(abs(res_df$True_Age - res_df$Pred_Age))
med_feats <- median(res_df$n_features, na.rm = TRUE)

# B. Epigenetic Age Acceleration (EAA) - "Relaxed" Method
# Logic: EAA = Residuals of (Predicted ~ Chronological)
lm_relaxed <- lm(Pred_Age ~ True_Age, data = res_df)
res_df$EAA <- residuals(lm_relaxed)

# Save Stats
stats_df <- data.frame(
  R = r_val,
  MAE = mae_val,
  MedAE = med_ae,
  Median_Features = med_feats,
  n_samples = nrow(res_df)
)
write_csv(stats_df, out_stats)
message("Saved metrics to: ", out_stats)

# --- 3. Plotting: Chronological vs Predicted ---
message("Generating Scatter plot...")

stats_label <- sprintf("r = %.2f, MAE = %.2f", r_val, mae_val)

p1 <- ggplot(res_df, aes(x = True_Age, y = Pred_Age)) +
  geom_abline(intercept = 0, slope = 1, linetype = "dashed", color = "gray50") +
  geom_point(alpha = 0.6, color = "steelblue") +
  geom_smooth(method = "lm", color = "darkred", se = FALSE, linewidth = 0.8) +
  scale_x_continuous(limits = c(0, 100)) +
  scale_y_continuous(limits = c(0, 100)) +
  labs(
    title = paste("Epigenetic Clock:", plot_title),
    subtitle = stats_label,
    x = "Chronological Age",
    y = "Predicted Age"
  ) +
  theme_bw() +
  theme(plot.subtitle = element_text(size = 10, face = "italic"))

ggsave(out_plot, plot = p1, width = 6, height = 6)
message("Saved scatter plot to: ", out_plot)

# --- 4. Plotting: EAA Analysis (Sex & AUD) ---
message("Generating EAA boxplots...")

# Plot A: EAA by Sex
p_sex <- ggplot(res_df, aes(x = Sex, y = EAA, fill = Sex)) + 
  geom_boxplot(alpha = 0.7, outlier.colour = "red", outlier.shape = 1) +
  scale_fill_brewer(palette = "Set2") +  
  stat_compare_means(method = "t.test", label = "p.signif", label.y.npc = "top") +
  labs(title = "EAA by Sex", x = "Sex", y = "EAA (Residuals)") +
  theme_minimal() +
  theme(legend.position = "none", plot.title = element_text(face = "bold"))

# Plot B: EAA by AUD
p_aud <- ggplot(res_df, aes(x = AUD, y = EAA, fill = AUD)) + 
  geom_boxplot(alpha = 0.7, outlier.colour = "red", outlier.shape = 1) +
  scale_fill_brewer(palette = "Set3") +  
  stat_compare_means(method = "t.test", label = "p.signif", label.y.npc = "top") +
  labs(title = "EAA by AUD Status", x = "AUD", y = "EAA (Residuals)") +
  theme_minimal() +
  theme(legend.position = "none", plot.title = element_text(face = "bold"))

# Plot C: AUD Effect by Sex (Interaction)
p_inter <- ggplot(res_df, aes(x = Sex, y = EAA, fill = AUD)) + 
  geom_boxplot(alpha = 0.7, outlier.colour = "red", outlier.shape = 1) +
  scale_fill_brewer(palette = "Set3") + 
  stat_compare_means(aes(group = AUD), method = "t.test", label = "p.signif") +
  labs(
    title = "AUD Effect on EAA by Sex",
    x = "Sex",
    y = "EAA (Residuals)"
  ) +
  theme_minimal() +
  theme(plot.title = element_text(face = "bold"), legend.position = "bottom")

# Combine plots using ggpubr
final_eaa_plot <- ggarrange(
  ggarrange(p_sex, p_aud, ncol = 2, labels = c("A", "B")),
  p_inter,
  nrow = 2,
  labels = "C"
)

ggsave(out_eaa, plot = final_eaa_plot, width = 8, height = 10)
message("Saved EAA plots to: ", out_eaa)
message("Done.")