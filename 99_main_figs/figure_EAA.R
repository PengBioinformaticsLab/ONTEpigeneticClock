library(tidyverse)
library(grid) # Required for textGrob
library(patchwork)
library(ggpubr) # Essential for publication themes and p-values

# Load best model
# 20X locus 5mC only
files <- sort(list.files("data/loocv_temp/20X_5mC_min",
                    full.names = TRUE, pattern = "\\.rds$"))

# 5mC only locus 20X
input_files_5mC_20X <- sort(list.files("data/loocv_temp/20X_5mC_min", full.names = TRUE))
res_5mC_20X <- map_dfr(input_files_5mC_20X, readRDS)

res_5mC_20X <- res_5mC_20X %>%
  mutate(
    Sex = str_extract(Sample_ID, "[MF]$"),
    Status = str_extract(Sample_ID, "Control|AUD"),
    Sex = recode(Sex, M = "Male", F = "Female"),
    Sex = factor(Sex, levels = c("Male", "Female")),
    Status = fct_relevel(Status, "Control")
  )

res_5mC_20X$EAA <- residuals(lm(Pred_Age ~ True_Age, data = res_5mC_20X))

# 5hmC Flux 100kb tile
input_files_5hmC_100kb <- sort(list.files("04_regional_clock/data/loocv_temp/hflux_1X_pooled_tiles_100kb", 
                                          pattern = "(F|M)\\.rds$",
                                          full.names = TRUE))
res_5hmC_100kb <- map_dfr(input_files_5hmC_100kb, readRDS)

res_5hmC_100kb <- res_5hmC_100kb  %>%
  mutate(
    Sex = str_extract(Sample_ID, "[MF]$"),
    Status = str_extract(Sample_ID, "Control|AUD"),
    Sex = recode(Sex, M = "Male", F = "Female"),
    Sex = factor(Sex, levels = c("Male", "Female")),
    Status = fct_relevel(Status, "Control")
  )


res_5hmC_100kb$EAA <- residuals(lm(Pred_Age ~ True_Age, data = res_5hmC_100kb))

# Group Elastic Net 10kb tile
input_files_grpnet_10kb <- sort(list.files("04_regional_clock/data/loocv_temp/grpnet_1X_pooled_tiles_10kb",
                                           pattern = "(F|M)\\.rds$",
                                           full.names = TRUE))

res_grpnet_10kb <- map_dfr(input_files_grpnet_10kb , readRDS)

res_grpnet_10kb <- res_grpnet_10kb  %>%
  mutate(
    Sex = str_extract(Sample_ID, "[MF]$"),
    Status = str_extract(Sample_ID, "Control|AUD"),
    Sex = recode(Sex, M = "Male", F = "Female"),
    Sex = factor(Sex, levels = c("Male", "Female")),
    Status = fct_relevel(Status, "Control")
  )

res_grpnet_10kb$EAA <- residuals(lm(Pred_Age ~ True_Age, data = res_grpnet_10kb))

# Shireby preds 
res_shireby <- readRDS("res/other_clocks_smoothed/shireby_ypred_data.rds")
res_shireby <- res_shireby |> 
  mutate(
    Status = factor(AUD, levels = c("Control", "AUD")),
    Sex = recode(Sex, M = "Male", F = "Female"),
    Sex = factor(Sex, levels = c("Male", "Female"))
  )

# -------------------------------------------------------------------------
# Load necessary libraries
# -------------------------------------------------------------------------

# -------------------------------------------------------------------------
# Regression Models: EAA ~ Status 
# -------------------------------------------------------------------------
model_5mC_20X_status <- lm(EAA ~ Status, data = res_5mC_20X)
summary(model_5mC_20X_status)

model_tile_status <- lm(EAA ~ Status, data = res_5hmC_100kb)
summary(model_tile_status)

model_shireby_status <- lm(EAA ~ Status, data = res_shireby)
summary(model_shireby_status)

model_group_status <- lm(EAA ~ Status, data = res_grpnet_10kb)
summary(model_group_status)


# -------------------------------------------------------------------------
# Regression Models: EAA ~ Status * Sex
# -------------------------------------------------------------------------
model_5mC_20X <- lm(EAA ~ Status * Sex, data = res_5mC_20X)
summary(model_5mC_20X)

model_tile <- lm(EAA ~ Status * Sex, data = res_5hmC_100kb)
summary(model_tile)

model_shireby <- lm(EAA ~ Status * Sex, data = res_shireby)
summary(model_shireby)

model_group <- lm(EAA ~ Status * Sex, data = res_grpnet_10kb)
summary(model_group)

# -------------------------------------------------------------------------
# Plotting Function 
# -------------------------------------------------------------------------
# 1. Update the function to use "EAA" and remove the individual y-axis label
create_eaa_plot <- function(data, title) {
  ggplot(data, aes(x = Sex, y = EAA, fill = Status)) +
    geom_boxplot(outlier.shape = NA, alpha = 0.8, color = "black", linewidth = 0.6) +
    geom_point(position = position_jitterdodge(jitter.width = 0.2, dodge.width = 0.75), 
               alpha = 0.4, size = 1.2, color = "black") +
    theme_classic(base_size = 14) +
    labs(title = title,
         y = NULL,            # Remove individual y-axis titles
         x = "Status",
         fill = "") +
    scale_fill_manual(values = c("AUD" = "#E69F00", "Control" = "#56B4E9")) +
    theme(
      plot.title = element_text(size = 14, face = "bold", hjust = 0.5),
      axis.text = element_text(color = "black", size = 12),
      axis.title.x = element_blank(), 
      axis.line = element_line(color = "black", linewidth = 0.6),
      axis.ticks = element_line(color = "black", linewidth = 0.6)
    )
}

set.seed(123) # jitter is random
# 2. Generate plots (same as before)
p1_shireby <- create_eaa_plot(res_shireby, "Shireby Transfer (Smoothed)")
p2_locus   <- create_eaa_plot(res_5mC_20X, "Site-level 5mC (20X)")
p3_tile    <- create_eaa_plot(res_5hmC_100kb, "5hmC Flux (100kb)")
p4_group   <- create_eaa_plot(res_grpnet_10kb, "Group Elastic Net (10kb)")

# 3. Use patchwork to add a global y-axis label

panel_plot <- (p1_shireby + p2_locus) / (p3_tile + p4_group) +
  plot_layout(
    guides = "collect",
    axes = "collect"
  ) +
  plot_annotation(
    tag_levels = "A"
  ) &
  theme(
    legend.position = "bottom",
    legend.title = element_text(face = "bold", size = 14),
    legend.text = element_text(size = 12),
    plot.tag = element_text(size = 18, face = "bold")
  )

# Wrap the combined plot to add the shared Y-axis label on the left
final_plot <- wrap_elements(panel = panel_plot) +
  labs(tag = "Epigenetic Age Acceleration") +
  theme(
    plot.tag = element_text(size = 16, face = "bold", angle = 90),
    plot.tag.position = "left"
  )

final_plot

ggsave("res/Figure_EAA.png", plot = final_plot, width = 9)
