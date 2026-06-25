library(tidyverse)
library(ggpubr) # Required for stat_cor and stat_compare_means

#' Generate Clock Validation Plots
#'
#' Creates and saves validation plots based on styles from other_script.R:
#' 1. Chronological vs Predicted Age (Scatter with identity line & Pearson cor)
#' 2. EAA Boxplots by Sex (if column exists)
#' 3. EAA Boxplots by AUD (if column exists)
#' 4. Grouped EAA Boxplot (Sex x AUD) with t-test (if columns exist)
#'
#' @param df Dataframe: Must contain 'Age', 'mAge', 'EAA'. Optional: 'Sex', 'AUD'.
#' @param clock_name Character: Name of the clock (used for titles).
#' @param output_dir Character: Directory to save the PNG files.
#'
#' @return NULL
generate_clock_plots <- function(df, clock_name, output_dir) {
  
  if (!dir.exists(output_dir)) dir.create(output_dir, recursive = TRUE)
  
  # --- Plot 1: Chronological vs. Predicted Age ---
  # Visuals: theme_minimal, blue smooth, red dashed identity line, stat_cor
  p_pred_act <- ggplot(df, aes(x = Age, y = mAge)) +
    geom_point(alpha = 0.5) +
    geom_smooth(method = "lm", color = "blue", fill = "lightblue") +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "red") +
    
    stat_cor(
      aes(label = gsub("R", "r", ..r.label..)), 
      method = "pearson", 
      label.x.npc = "left", 
      label.y.npc = "top", 
      size = 5
    ) +
    scale_x_continuous(limits=c(0,100)) + 
    scale_y_continuous(limits=c(0,100)) + 
    
    labs(
      title = paste0(clock_name, ": Chronological vs. Predicted Age"),
      subtitle = "Pearson Correlation & Linear Fit",
      x = "Chronological Age", 
      y = "Predicted Age (mAge)"
    ) +
    theme_minimal()
  
  ggsave(filename = file.path(output_dir, paste0(clock_name, "_predicted_vs_actual.png")), 
         plot = p_pred_act, width = 6, height = 5)
  
  # --- EAA Analysis (Boxplots) ---
  # We assume df$EAA contains the residuals/acceleration
  
  # Check for optional columns 'Sex' and 'AUD' to generate the boxplots
  has_sex <- "Sex" %in% names(df)
  has_aud <- "AUD" %in% names(df)
  
  # 1. Boxplot by Sex
  if (has_sex) {
    df$Sex <- as.factor(df$Sex) # Ensure factor
    
    p_sex <- ggplot(df, aes(x = Sex, y = EAA, fill = Sex)) + 
      geom_boxplot(alpha = 0.7, outlier.colour = "red", outlier.shape = 1) +
      scale_fill_brewer(palette = "Set2") +  
      labs(
        title = paste0(clock_name, ": EAA by Sex"),
        x = "Sex",
        y = "EAA"
      ) +
      theme_minimal() +
      theme(
        legend.position = "none",
        plot.title = element_text(face = "bold", size = 14)
      )
    
    ggsave(filename = file.path(output_dir, paste0(clock_name, "_EAA_by_Sex.png")), 
           plot = p_sex, width = 6, height = 5)
  }
  
  # 2. Boxplot by AUD
  if (has_aud) {
    df$AUD <- as.factor(df$AUD) # Ensure factor
    
    p_aud <- ggplot(df, aes(x = AUD, y = EAA, fill = AUD)) + 
      geom_boxplot(alpha = 0.7, outlier.colour = "red", outlier.shape = 1) +
      scale_fill_brewer(palette = "Set3") + 
      labs(
        title = paste0(clock_name, ": EAA by AUD"),
        x = "AUD",
        y = "EAA"
      ) +
      theme_minimal() +
      theme(
        legend.position = "none",
        plot.title = element_text(face = "bold", size = 14)
      )
    
    ggsave(filename = file.path(output_dir, paste0(clock_name, "_EAA_by_AUD.png")), 
           plot = p_aud, width = 6, height = 5)
  }
  
  # 3. Grouped Boxplot (Sex vs AUD) with T-test
  if (has_sex && has_aud) {
    p_grouped <- ggplot(df, aes(x = Sex, y = EAA, fill = AUD)) + 
      geom_boxplot(alpha = 0.7, outlier.colour = "red", outlier.shape = 1) +
      scale_fill_brewer(palette = "Set3") + 
      
      # T-test comparison
      stat_compare_means(method = "t.test", 
                         aes(label = ..p.signif..), 
                         label.y.npc = "top") +       
      labs(
        title = "AUD Effect on EAA by Sex",
        x = "Sex",
        y = "EAA (Residuals)"
      ) +
      theme_minimal() +
      theme(plot.title = element_text(face = "bold", size = 14),
            legend.position = "bottom")
    
    ggsave(filename = file.path(output_dir, paste0(clock_name, "_EAA_Grouped_Boxplot.png")), 
           plot = p_grouped, width = 6, height = 5)
  }
  
  message("Clock plots saved for ", clock_name, " in ", output_dir)
}