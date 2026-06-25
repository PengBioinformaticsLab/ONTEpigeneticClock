library(tidyverse)
library(ggpubr) 
library(patchwork)

combined_df <- readRDS("res/other_clocks_smoothed/combined_other_clocks_df.rds")

correlation_summary <- combined_df %>%
  group_by(Threshold, Imputation, Clock_Model) %>%
  summarize(
    pearson_r = round(cor(mAge, Age, method = "pearson", use = "complete.obs"), 2),
    .groups = "drop" 
  )

# 1. Theme with Large Fonts
pub_theme <- theme_classic(base_size = 14) + 
  theme(
    text = element_text(color = "black"),
    axis.text = element_text(color = "black", size = 14),
    plot.title = element_text(face = "bold", hjust = 0.5, size = 16),
    panel.border = element_rect(color = "black", fill = NA, linewidth = 1.2),
    axis.line = element_blank()
  )


# 2. Plotting Function
plot_clock <- function(data, plot_title, show_x = FALSE, show_y = FALSE) {
  if (nrow(data) == 0) return(ggplot() + theme_void())
  
  yfloor <- floor(min(data$mAge, na.rm = TRUE)) - 2
  yceiling <- ceiling(max(data$mAge, na.rm = TRUE)) + 2
  
  xfloor <- floor(min(data$Age, na.rm = TRUE)) - 2
  xceiling <- ceiling(max(data$Age, na.rm = TRUE)) + 2
  
  p <- ggplot(data, aes(x = Age, y = mAge)) +
    geom_point(alpha = 0.5, color = "#4D4D4D", size = 1) +
    geom_smooth(method = "lm", color = "#0072B2", fill = "#56B4E9", alpha = 0.3) +
    stat_cor(
      aes(label = paste0("italic(r) == '", sub("^(-?)0\\.", "\\1.", sprintf("%.2f", after_stat(r))), "'")),
      method = "pearson",
      label.x = 25, label.y = (max(data$mAge)) * 0.95, 
      size = 5, parse = TRUE
    ) +
    scale_x_continuous(expand = expansion(mult = c(0.05, 0.05))) +
    scale_y_continuous(expand = expansion(mult = c(0.05, 0.05))) +
    coord_cartesian(xlim = c(xfloor, xceiling), ylim = c(yfloor, yceiling)) +
    labs(title = plot_title) +
    pub_theme
  
  # Only show "Chronological Age" on the bottom row of plots
  if(show_x) {
    p <- p + labs(x = "Chronological Age") + 
      theme(axis.title.x = element_text(size = 14, face = "bold", vjust = -1))
  } else {
    p <- p + labs(x = NULL)
  }
  
  # Only show "Epigenetic Age" on the left column of plots
  if(show_y) {
    p <- p + labs(y = "Epigenetic Age") + 
      theme(axis.title.y = element_text(size = 14, face = "bold", vjust = 2))
  } else {
    p <- p + labs(y = NULL)
  }
  
  return(p)
}


# Generate the individual plots
hannum <- plot_clock(combined_df |> filter(Model_Run == "hannum"),
                     "Hannum Clock", show_x = FALSE, show_y = TRUE)
horvath <- plot_clock(combined_df |> filter(Model_Run == "horvath"), "Horvath Clock",
                      show_x = FALSE, show_y = FALSE)
levine <- plot_clock(combined_df |> filter(Model_Run == "levine"), "Levine Clock",
                     show_x = TRUE, show_y = TRUE)
shireby <- plot_clock(combined_df |> filter(Model_Run == "shireby"), "Shireby Clock",
                      show_x = TRUE, show_y = FALSE)

# Combine and format the layout with patchwork
final_plot <- (hannum + horvath) / (levine + shireby) + 
  plot_layout(guides = "collect") + 
  plot_annotation(tag_levels = 'A') & 
  theme(
    plot.tag = element_text(size = 18, face = "bold"),
    # Add a bit of margin so axis labels don't get cut off
    plot.margin = margin(10, 10, 10, 10)
  )

final_plot

ggsave("res/Figure_Array_panel.png",
       plot = final_plot,
       width = 9,
       height = 9)

