# 37_v2_interim_variability_summary.R
# Interim summary of V2 subject-level variability findings
# Goal: summarize the current 3-subject mechanistic pattern

library(ggplot2)

# -----------------------------
# 1. Manually define current best subject-level parameter summaries
# Based on results from scripts 34, 35, and 36
# -----------------------------
subject_summary <- data.frame(
  id = c(29, 24, 4),
  subject_label = c("ID_29", "ID_24", "ID_04"),
  subject_type = c("standard_case", "standard_case", "extreme_case"),
  baseline_pca = c(100, 100, 100),
  min_pca_ratio = c(0.14, 0.15, 0.09),
  best_model = c(
    "H_slower_recovery_plus_deeper",
    "B_ID29_direction",
    "E_even_deeper_extreme"
  ),
  kout = c(0.055, 0.055, 0.055),
  Imax = c(0.995, 0.995, 0.999),
  IC50 = c(0.9, 0.9, 0.7),
  interpretation = c(
    "stronger inhibition + slightly slower recovery",
    "stronger inhibition + slightly slower recovery",
    "even deeper inhibition + slightly slower recovery"
  )
)

# -----------------------------
# 2. Add comparison to population-like benchmark
# -----------------------------
pop_benchmark <- data.frame(
  kout_pop = 0.05,
  Imax_pop = 0.98,
  IC50_pop = 1.5
)

subject_summary$delta_kout <- subject_summary$kout - pop_benchmark$kout_pop
subject_summary$delta_Imax <- subject_summary$Imax - pop_benchmark$Imax_pop
subject_summary$delta_IC50 <- subject_summary$IC50 - pop_benchmark$IC50_pop

# -----------------------------
# 3. Create a long-format table for plotting parameter comparisons
# -----------------------------
param_plot_df <- rbind(
  data.frame(subject_label = subject_summary$subject_label,
             parameter = "kout",
             value = subject_summary$kout),
  data.frame(subject_label = subject_summary$subject_label,
             parameter = "Imax",
             value = subject_summary$Imax),
  data.frame(subject_label = subject_summary$subject_label,
             parameter = "IC50",
             value = subject_summary$IC50)
)

# -----------------------------
# 4. Build a short narrative summary table
# -----------------------------
narrative_summary <- data.frame(
  summary_point = c(
    "Population-like benchmark was not best for any of the three checked subjects",
    "ID_29 and ID_24 shared the same preferred parameter direction",
    "ID_04 followed the same overall direction but required stronger inhibition",
    "The common trend was stronger inhibition relative to the population-like benchmark",
    "A modestly slower recovery direction also appeared helpful in multiple subjects"
  )
)

# -----------------------------
# 5. Print key outputs
# -----------------------------
cat("V2 interim variability summary\n\n")

cat("Subject-level best parameter summary:\n")
print(subject_summary)

cat("\nNarrative summary points:\n")
print(narrative_summary)

# -----------------------------
# 6. Plot subject-level parameter comparison
# -----------------------------
p_params <- ggplot(param_plot_df, aes(x = subject_label, y = value, group = parameter, color = parameter)) +
  geom_point(size = 3) +
  geom_line(linewidth = 1.0) +
  facet_wrap(~ parameter, scales = "free_y", ncol = 1) +
  labs(
    title = "V2 Interim Subject-Level Parameter Comparison",
    x = "Subject",
    y = "Parameter value",
    color = "Parameter"
  ) +
  theme_minimal()

# -----------------------------
# 7. Plot suppression depth vs IC50
# -----------------------------
p_depth <- ggplot(subject_summary, aes(x = IC50, y = min_pca_ratio, label = subject_label)) +
  geom_point(size = 3) +
  geom_text(nudge_y = 0.01) +
  labs(
    title = "Observed Suppression Depth vs Selected IC50",
    x = "Selected IC50",
    y = "Observed minimum PCA / baseline PCA"
  ) +
  theme_minimal()

# -----------------------------
# 8. Save outputs
# -----------------------------
write.csv(
  subject_summary,
  "results/v2_interim_subject_parameter_summary.csv",
  row.names = FALSE
)

write.csv(
  narrative_summary,
  "results/v2_interim_narrative_summary_points.csv",
  row.names = FALSE
)

write.csv(
  param_plot_df,
  "results/v2_interim_parameter_plot_data.csv",
  row.names = FALSE
)

ggsave(
  "results/v2_interim_subject_parameter_comparison.png",
  plot = p_params, width = 8, height = 9
)

ggsave(
  "results/v2_interim_suppression_depth_vs_ic50.png",
  plot = p_depth, width = 7, height = 5
)

print(p_params)
print(p_depth)

cat("\nSaved subject-level parameter summary to results/v2_interim_subject_parameter_summary.csv\n")
cat("Saved narrative summary points to results/v2_interim_narrative_summary_points.csv\n")
cat("Saved parameter plot data to results/v2_interim_parameter_plot_data.csv\n")
cat("Saved parameter comparison plot to results/v2_interim_subject_parameter_comparison.png\n")
cat("Saved suppression-depth vs IC50 plot to results/v2_interim_suppression_depth_vs_ic50.png\n")