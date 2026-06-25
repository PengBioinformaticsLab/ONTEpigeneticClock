# Load required libraries
library(ggplot2)
library(dplyr)
library(patchwork) # Ensure you have installed this: install.packages("patchwork")

# ==========================================
# 1. Process 'hflux' Data
# ==========================================

# Load and format hflux datasets
unweighted_hflux <- readRDS("04_regional_clock/data/region_scatter/hflux/Su232_BTRC_2_Control_M_hflux_10X_unweighted_tiles_100kb.rds") %>%
  dplyr::rename(unweighted_beta = mean_meth) %>%
  dplyr::select(tile_id, unweighted_beta)

pooled_hflux <- readRDS("04_regional_clock/data/region_scatter/hflux/Su232_BTRC_2_Control_M_hflux_1X_pooled_tiles_100kb.rds") %>%
  dplyr::rename(pooled_beta = mean_meth) %>%
  dplyr::select(tile_id, pooled_beta)

# Merge hflux datasets
hflux_df <- inner_join(pooled_hflux, unweighted_hflux, by = "tile_id")

# Build hflux plot
plot_hflux <- ggplot(hflux_df, aes(x = pooled_beta, y = unweighted_beta)) +
  geom_point(alpha = 0.4, color = "#2c7fb8", size = 1.5) +
  geom_abline(slope = 1, intercept = 0, color = "#e34a33", linetype = "dashed", linewidth = 1) +
  theme_bw(base_size = 14) +
  labs(
    title = "5hmC Flux",
    subtitle = "Comparing 1X Pooled to 10X Unweighted",
    x = "Pooled Beta (1X)",
    y = "Unweighted Beta (10X)"
  ) +
  coord_fixed(xlim = c(-0.01, 1.01), ylim = c(-0.01, 1.01))


# ==========================================
# 2. Process 'combined' Data
# ==========================================

# Load and format combined datasets
unweighted_combined <- readRDS("04_regional_clock/data/region_scatter/combined/Su232_BTRC_2_Control_M_combined_10X_unweighted_tiles_100kb.rds") %>%
  dplyr::rename(unweighted_beta = mean_meth) %>%
  dplyr::select(tile_id, unweighted_beta)

pooled_combined <- readRDS("04_regional_clock/data/region_scatter/combined/Su232_BTRC_2_Control_M_combined_1X_pooled_tiles_100kb.rds") %>%
  dplyr::rename(pooled_beta = mean_meth) %>%
  dplyr::select(tile_id, pooled_beta)

# Merge combined datasets
combined_df <- inner_join(pooled_combined, unweighted_combined, by = "tile_id")

# Build combined plot
plot_combined <- ggplot(combined_df, aes(x = pooled_beta, y = unweighted_beta)) +
  geom_point(alpha = 0.4, color = "#2c7fb8", size = 1.5) +
  geom_abline(slope = 1, intercept = 0, color = "#e34a33", linetype = "dashed", linewidth = 1) +
  theme_bw(base_size = 14) +
  labs(
    title = "Combined (5mC+5hmC)",
    subtitle = "Comparing 1X Pooled to 10X Unweighted",
    x = "Pooled Beta (1X)",
    y = "Unweighted Beta (10X)"
  ) +
  coord_fixed(xlim = c(-0.01, 1.01), ylim = c(-0.01, 1.01))


# ==========================================
# 3. Combine with Patchwork
# ==========================================

# Stitch the plots together side-by-side using the '+' operator
final_plot <- plot_combined + plot_hflux +
  # Add an overarching title for the entire figure
  plot_annotation(
    title = "Pooled vs. Unweighted Regional Methylation",
    subtitle = "One Sample: BTRC_2 | 100kb | ~27,000 tiles",
    theme = theme(plot.title = element_text(size = 18, face = "bold", hjust = 0.5))
  )

# Display the combined plot
print(final_plot)
