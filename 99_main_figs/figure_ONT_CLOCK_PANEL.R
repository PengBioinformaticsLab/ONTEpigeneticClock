library(tidyverse)
library(ggpubr) 
library(patchwork)

# y-pred (mAge) -----------------------------------------------------------

# 5mC only locus 20X
input_files_5mC_20X <- sort(list.files("data/loocv_temp/20X_5mC_min", full.names = TRUE))
input_files_5mC_20X <- input_files_5mC_20X[!grepl("features", input_files_5mC_20X)]
res_5mC_20X <- map_dfr(input_files_5mC_20X, readRDS)

# 5hmC Flux 100kb tile
input_files_5hmC_100kb <- sort(list.files("04_regional_clock/data/loocv_temp/hflux_1X_pooled_tiles_100kb", 
                                          pattern = "(F|M)\\.rds$",
                                          full.names = TRUE))
input_files_5hmC_100kb <- input_files_5hmC_100kb[!grepl("features", input_files_5hmC_100kb)]
res_5hmC_100kb <- map_dfr(input_files_5hmC_100kb, readRDS)

# # # Group Elastic Net 10kb tile
input_files_grpnet_10kb <- sort(list.files("04_regional_clock/data/loocv_temp/grpnet_1X_pooled_tiles_10kb",
                                           pattern = "(F|M)\\.rds$",
                                           full.names = TRUE))

input_files_grpnet_10kb  <- input_files_grpnet_10kb [!grepl("features", input_files_grpnet_10kb )]
res_grpnet_10kb <- map_dfr(input_files_grpnet_10kb , readRDS)

# 5mC_5hmC locus 20X
input_files_5mC_5hmC_20X <- sort(list.files("data/loocv_temp/20X_5mC_5hmC_min", full.names = TRUE))
input_files_5mC_5hmC_20X <- input_files_5mC_5hmC_20X[!grepl("features", input_files_5mC_5hmC_20X)]
res_5mC_5hmC_20X <- map_dfr(input_files_5mC_5hmC_20X, readRDS)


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
plot_clock <- function(data, plot_title, show_x = FALSE, show_y = FALSE, r = 5) {
  if (nrow(data) == 0) return(ggplot() + theme_void())
  
  yfloor <- floor(min(data$Pred_Age, na.rm = TRUE)) - 2
  yceiling <- ceiling(max(data$Pred_Age, na.rm = TRUE)) + 2
  
  xfloor <- floor(min(data$True_Age, na.rm = TRUE)) - 2
  xceiling <- ceiling(max(data$True_Age, na.rm = TRUE)) + 2
  
  
  
  p <- ggplot(data, aes(x = True_Age, y = Pred_Age)) +
    geom_point(alpha = 0.5, color = "#4D4D4D", size = 1) +
    geom_smooth(method = "lm", color = "#0072B2", fill = "#56B4E9", alpha = 0.3) +
    stat_cor(
      aes(label = paste0("italic(r) == '", sub("^(-?)0\\.", "\\1.", sprintf("%.2f", after_stat(r))), "'")),
      method = "pearson", 
      label.x = 25, label.y = (max(data$Pred_Age)) * 0.95, 
      size = r, parse = TRUE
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

# 3. Generate individual plots 
# (show_y = TRUE for left plots, show_x = TRUE for bottom plots)
p1 <- plot_clock(res_5mC_5hmC_20X, "Site-level 5modC (20X)", show_x = FALSE, show_y = TRUE)
p2 <- plot_clock(res_5mC_20X, "Site-level 5mC (20X)", show_x = FALSE, show_y = FALSE)
p3 <- plot_clock(res_5hmC_100kb, "5hmC Flux (100kb)", show_x = TRUE, show_y = TRUE)
p4 <- plot_clock(res_grpnet_10kb, "Group Elastic Net (10kb)", show_x = TRUE, show_y = FALSE)

# 4. Combine into 2x2 grid (No extra wrapping needed!)
final_plot <- (p1 + p2) / (p3 + p4) + 
  plot_layout(guides = "collect") + 
  plot_annotation(tag_levels = 'A') & 
  theme(
    plot.tag = element_text(size = 18, face = "bold"),
    # Add a bit of margin so axis labels don't get cut off
    plot.margin = margin(10, 10, 10, 10)
  )


ggsave("res/Figure_ONT_best_panel.png",
       plot = final_plot,
       width = 9,
       height = 9)

p_svg <- plot_clock(res_5mC_20X, "", show_x = TRUE, show_y = TRUE, r = 3)

p_svg

ggsave("res/site_level_5mC.svg", plot = p_svg, width = 3, height = 3, units = "in", dpi = 300)
