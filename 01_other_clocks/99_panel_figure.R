# Load necessary libraries
library(tidyverse)
library(patchwork)
library(ggpubr) # Required for stat_cor()

# Read in your data
# Note: Ensure combined_df has columns `Imputation` (e.g., "Mean", "KNN")
# and `Threshold` (e.g., "1X", "5X", "10X")
combined_df <- readRDS("../res/other_clocks/combined_other_clocks_df.rds")

correlation_summary <- combined_df %>%
  group_by(Threshold, Imputation, Clock_Model) %>%
  summarize(
    pearson_r = round(cor(mAge, Age, method = "pearson", use = "complete.obs"), 2),
    .groups = "drop" # Drops the grouping structure after summarizing
  )

wide_summary <- correlation_summary |>
  # Optional: Capitalize the clock names before pivoting so the columns look nice
  mutate(Clock_Model = str_to_title(Clock_Model)) |>
  # The magic function:
  pivot_wider(
    names_from = Clock_Model, # What will become the new column names
    values_from = pearson_r # What will fill the cells of those new columns
  ) |>
  arrange(parse_number(Threshold))


print(wide_summary)

if (!dir.exists("../res/tables")) dir.create("../res/tables")
write.csv(wide_summary, "../res/tables/other_clocks_pearson.csv", row.names = FALSE)



# 1. Define a consistent, publication-ready theme
pub_theme <- theme_classic(base_size = 12) +
  theme(
    text = element_text(color = "black"),
    axis.text = element_text(color = "black"),
    axis.title = element_text(face = "bold"),
    plot.title = element_text(face = "bold", hjust = 0.5), # Center the titles
    panel.border = element_rect(color = "black", fill = NA, linewidth = 1), # Enclose the plot
    axis.line = element_blank() # Remove classic axes lines since we have a border
  )

# 2. Create a plotting function to avoid code repetition
plot_clock <- function(data, clock_filter, thresh_filter, imp_filter, plot_title) {
  df_plot <- data |>
    filter(
      Clock_Model == clock_filter,
      Threshold == thresh_filter,
      Imputation == imp_filter
    )

  # Skip if no data exists for this combination
  if (nrow(df_plot) == 0) {
    warning(paste("No data found for", plot_title))
    return(ggplot() +
      theme_void() +
      ggtitle(paste("No data for", plot_title)))
  }

  mAge_clock <- df_plot |> pull(mAge)

  yfloor <- min(0, floor(min(mAge_clock, na.rm = TRUE)))
  yceiling <- max(150, ceiling(max(mAge_clock, na.rm = TRUE)))

  ggplot(df_plot, aes(x = Age, y = mAge)) +
    # Slightly darker points with better opacity
    geom_point(alpha = 0.4, color = "#4D4D4D", size = 1.5) +
    # Colorblind-friendly blue for the regression line
    geom_smooth(method = "lm", color = "#0072B2", fill = "#56B4E9", alpha = 0.3) +
    # Updated stat_cor syntax
    stat_cor(
      aes(label = gsub("R", "r", after_stat(r.label))),
      method = "pearson",
      label.x = 5,
      label.y = yceiling * 0.95, # dynamically place r-value near the top
      size = 4.5
    ) +
    scale_x_continuous(expand = expansion(mult = c(0.05, 0.05))) +
    scale_y_continuous(expand = expansion(mult = c(0.05, 0.05))) +
    coord_cartesian(xlim = c(0, 100), ylim = c(yfloor, yceiling)) +
    labs(
      title = plot_title,
      x = "Chronological Age",
      y = "Epigenetic Age"
    ) +
    pub_theme
}

# 3. Define the parameters for the 6 figures
imputations <- c("Mean", "KNN")
thresholds <- c("1X", "5X", "10X")

# 4. Loop through the combinations, generate, and save the plots
for (imp in imputations) {
  for (thresh in thresholds) {
    # Filter the global dataframe for the specific Imputation and Threshold
    sub_df <- combined_df |>
      filter(Imputation == imp, Threshold == thresh)

    # Skip if the user hasn't generated data for this combination yet
    if (nrow(sub_df) == 0) {
      message(paste("Skipping", imp, thresh, "- No data found."))
      next
    }

    message(paste("Generating figure for:", imp, "Imputation |", thresh, "Coverage"))

    # Generate the individual plots
    shireby <- plot_clock(sub_df, "shireby", thresh, imp, "Shireby Clock")
    horvath <- plot_clock(sub_df, "horvath", thresh, imp, "Horvath Clock")
    levine <- plot_clock(sub_df, "levine", thresh, imp, "Levine Clock")
    hannum <- plot_clock(sub_df, "hannum", thresh, imp, "Hannum Clock")

    # Combine and format the layout with patchwork
    panel <- (shireby + horvath) / (levine + hannum) +
      plot_annotation(
        title = paste("Epigenetic Clocks -", imp, "Imputation (", thresh, ")"),
        tag_levels = "A"
      ) &
      theme(
        plot.tag = element_text(face = "bold", size = 16),
        plot.title = element_text(face = "bold", size = 18, hjust = 0.5)
      )

    # Construct a dynamic filename
    file_name <- paste0("../res/other_clocks/epigenetic_clocks_panel_", imp, "_", thresh, ".png")

    # Save the figure
    ggsave(file_name, plot = panel, width = 10, height = 10, dpi = 300)
  }
}

message("All 6 figures generated successfully!")
