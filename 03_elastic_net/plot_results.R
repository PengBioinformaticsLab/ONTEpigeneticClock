suppressPackageStartupMessages({
  library(tidyverse)
  library(Metrics)
  library(ggpubr)
  library(pROC)
})

mode <- snakemake@params[["mode"]]  # "clock", "grpnet", "logit"

input_files <- snakemake@input[["files"]]
plot_title  <- snakemake@params[["title_suffix"]]

message("Mode: ", mode)
message("Reading ", length(input_files), " files...")

res_df <- map_dfr(input_files, readRDS)

# ---------------------------
# LOGIT MODE (separate branch)
# ---------------------------
if (mode == "logit") {
  
  out_roc_plot <- snakemake@output[["roc_plot"]]
  out_dist_plot <- snakemake@output[["dist_plot"]]
  out_stats <- snakemake@output[["stats"]]
  
  res_df <- res_df %>% filter(!is.na(True_Class))
  res_df$True_Class <- factor(res_df$True_Class, levels = c("Q1", "Q4"))
  
  roc_obj <- roc(
    response = res_df$True_Class,
    predictor = res_df$Pred_Prob_Q4,
    levels = c("Q1", "Q4"),
    direction = "<",
    quiet = TRUE
  )
  
  auc_val <- as.numeric(auc(roc_obj))
  coords_best <- coords(roc_obj, "best",
                        ret=c("threshold","specificity","sensitivity","accuracy"),
                        transpose = FALSE)
  
  acc_val  <- coords_best$accuracy[1]
  sens_val <- coords_best$sensitivity[1]
  spec_val <- coords_best$specificity[1]
  med_feats <- median(res_df$n_features, na.rm = TRUE)
  
  write_csv(data.frame(
    AUC = auc_val,
    Accuracy = acc_val,
    Sensitivity = sens_val,
    Specificity = spec_val,
    Median_Features = med_feats
  ), out_stats)
  
  # ROC
  p_roc <- ggroc(roc_obj, colour = "darkred", linewidth = 1) +
    geom_abline(intercept = 0, slope = 1, linetype = "dashed") +
    labs(title = paste("ROC:", plot_title)) +
    theme_bw()
  
  ggsave(out_roc_plot, p_roc, width = 6, height = 6)
  
  # Density
  p_dist <- ggplot(res_df, aes(Pred_Prob_Q4, fill = True_Class)) +
    geom_density(alpha = 0.6) +
    geom_vline(xintercept = coords_best$threshold[1], linetype="dashed") +
    theme_minimal()
  
  ggsave(out_dist_plot, p_dist, width = 7, height = 5)
  
  quit(save = "no")
}

# ---------------------------
# CLOCK / GRPNET MODE
# ---------------------------

sample_info_path <- snakemake@input[["sample_info"]]

pheno_df <- readRDS(sample_info_path) %>%
  select(Sample, Sex, AUD)

res_df <- res_df %>%
  inner_join(pheno_df, by = c("Sample_ID" = "Sample"))

res_df$Sex <- as.factor(res_df$Sex)
res_df$AUD <- as.factor(res_df$AUD)

# Metrics
r_val   <- cor(res_df$True_Age, res_df$Pred_Age)
mae_val <- mean(abs(res_df$True_Age - res_df$Pred_Age))
med_ae  <- median(abs(res_df$True_Age - res_df$Pred_Age))
med_feats <- median(res_df$n_features, na.rm = TRUE)

# EAA
res_df$EAA <- residuals(lm(Pred_Age ~ True_Age, data = res_df))

# Outputs
out_plot  <- snakemake@output[["plot"]]
out_stats <- snakemake@output[["stats"]]
out_eaa   <- snakemake@output[["eaa_plots"]]

write_csv(data.frame(
  R = r_val,
  MAE = mae_val,
  MedAE = med_ae,
  Median_Features = med_feats
), out_stats)

# Scatter
p1 <- ggplot(res_df, aes(True_Age, Pred_Age)) +
  geom_point(alpha = 0.6) +
  geom_smooth(method="lm", se=FALSE) +
  geom_abline(slope=1, intercept=0, linetype="dashed") +
  labs(title = plot_title) +
  theme_bw()

ggsave(out_plot, p1, width = 6, height = 6)

# EAA plots
p_sex <- ggplot(res_df, aes(Sex, EAA, fill=Sex)) +
  geom_boxplot() +
  theme_minimal()

p_aud <- ggplot(res_df, aes(AUD, EAA, fill=AUD)) +
  geom_boxplot() +
  theme_minimal()

final <- ggarrange(p_sex, p_aud, ncol=2)

ggsave(out_eaa, final, width = 8, height = 5)