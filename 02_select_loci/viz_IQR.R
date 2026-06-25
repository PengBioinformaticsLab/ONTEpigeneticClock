library(tidyverse)
library(here)


mat <- readRDS(here("data/beta_matrix_20X_5mC_5hmC.rds"))
iqr_vals <- apply(mat, 2, IQR, na.rm = TRUE)

mat_h <- readRDS(here("data/beta_matrix_20X_5hmC.rds"))
iqr_vals_h <- apply(mat_h, 2, IQR, na.rm = TRUE)

mat_m <- readRDS(here("data/beta_matrix_20X_5mC.rds"))
iqr_vals_m <- apply(mat_m, 2, IQR, na.rm = TRUE)

cutoff <- 0.02

df_plot <- data.frame(iqr = iqr_vals,
                      iqr_h = iqr_vals_h,
                      iqr_m = iqr_vals_m)

df_long <- df_plot %>%
  pivot_longer(
    cols = c(iqr, iqr_h, iqr_m),      
    names_to = "matrix_type",       
    values_to = "iqr_value"          
  ) %>%
  mutate(matrix_type = recode(matrix_type,
                              "iqr"   = "5mC + 5hmC",
                              "iqr_m" = "5mC",
                              "iqr_h" = "5hmC"
  )) %>%
  mutate(matrix_type = forcats::fct_relevel(
    matrix_type,
    "5mC", "5hmC", "5mC + 5hmC"
  ))





# filter ------------------------------------------------------------------

mean_iqr_filter <- function(mat, iqr_vals, cutoff) {
  
  # Sanity check
  stopifnot(
    is.matrix(mat) || is.data.frame(mat),
    length(iqr_vals) == ncol(mat)
  )
  
  # Mean before filtering
  mean_before <- mean(mat, na.rm = TRUE)
  
  # Filter sites
  keep_sites <- names(iqr_vals)[iqr_vals > cutoff]
  
  message(sprintf(
    "Retained %d out of %d sites (Cutoff: %.3f)",
    length(keep_sites), length(iqr_vals), cutoff
  ))
  
  mat_filt <- mat[, keep_sites, drop = FALSE]
  
  # Mean after filtering
  mean_after <- mean(mat_filt, na.rm = TRUE)
  
  # Summary
  tibble(
    mean_type = c("Before filtering", "After IQR filtering"),
    mean_beta = c(mean_before, mean_after),
    n_sites   = c(ncol(mat), ncol(mat_filt))
  )
}


# Combined (5mC + 5hmC)
summary_combined <- mean_iqr_filter(mat, iqr_vals, cutoff)

# 5hmC
summary_5hmC <- mean_iqr_filter(mat_h, iqr_vals_h, cutoff)

# 5mC
summary_5mC <- mean_iqr_filter(mat_m, iqr_vals_m, cutoff)

summary_all <- bind_rows(
  summary_combined %>% mutate(matrix_type = "5mC + 5hmC"),
  summary_5mC      %>% mutate(matrix_type = "5mC"),
  summary_5hmC     %>% mutate(matrix_type = "5hmC")
)



summary_labels <- summary_all %>%
  pivot_wider(
    names_from  = mean_type,
    values_from = c(mean_beta, n_sites)
  ) %>%
  mutate(
    label = paste0(
      "Mean beta before: ", round(`mean_beta_Before filtering`, 3), "\n",
      "Mean beta after:  ", round(`mean_beta_After IQR filtering`, 3), "\n",
      "Sites before: ", `n_sites_Before filtering`, "\n",
      "Sites after:  ", `n_sites_After IQR filtering`
    )
  )



# viz ---------------------------------------------------------------------

p <- ggplot(df_long, aes(x = iqr_value)) +
  geom_histogram(binwidth = 0.005, fill = "steelblue", alpha = 0.7) +
  geom_vline(xintercept = cutoff, color = "red", linetype = "dashed") +
  facet_grid(matrix_type ~ ., scales = "free_y", as.table = FALSE) +
  geom_label(
    data = summary_labels,
    aes(x = Inf, y = Inf, label = label),
    hjust = 1.1,
    vjust = 1.1,
    size = 3.5,
    fill = "white",
    alpha = 0.8,
    inherit.aes = FALSE
  )+
  theme_minimal() +
  scale_x_continuous(limits = c(0,0.3)) +
  labs(
    x = "IQR",
    y = "Count",
    title = "IQR Distribution by Modification Type",
    subtitle = paste0("Cutoff: IQR > ", cutoff)
  )

print(p)

ggsave(here("res/IQR_dist_by_mod_20X.png"), plot = p)


