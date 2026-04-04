# 33_single_subject_fine_grid_indirect_response.R
# Fine-grid indirect-response simulation for one subject
# Goal: test whether finer simulation resolution improves early-phase PD capture

library(ggplot2)

# -----------------------------
# 1. Load subject-level V2 input data
# -----------------------------
input_df <- read.csv("data/derived/warfarin_subject_level_indirect_response_inputs.csv")
input_df <- input_df[order(input_df$id, input_df$time), ]

# -----------------------------
# 2. Choose one demo subject
# -----------------------------
demo_id <- 29
sub_df <- subset(input_df, id == demo_id)
sub_df <- sub_df[order(sub_df$time), ]

# only use rows supported by PK
sub_df <- subset(sub_df, supported_by_pk == TRUE)
sub_df <- sub_df[order(sub_df$time), ]

baseline_pca <- sub_df$baseline_pca[1]
subject_label <- unique(sub_df$subject_label)

# -----------------------------
# 3. Choose current best individual exploratory parameter set
# from script 32 tuning result
# -----------------------------
R0   <- baseline_pca
kout <- 0.06
Imax <- 0.99
IC50 <- 1.0

# -----------------------------
# 4. Build fine time grid
# -----------------------------
fine_time <- seq(min(sub_df$time), max(sub_df$time), by = 1)

# -----------------------------
# 5. Interpolate PK driver onto fine grid
# -----------------------------
# rule = 2 means use constant extension at boundaries if needed
fine_conc <- approx(
  x = sub_df$time,
  y = sub_df$pk_conc_matched,
  xout = fine_time,
  method = "linear",
  rule = 2
)$y

fine_driver_df <- data.frame(
  time = fine_time,
  conc = fine_conc
)

# -----------------------------
# 6. Fine-grid indirect-response simulation function
# -----------------------------
simulate_indirect_response_fine <- function(time, conc, R0, kout, Imax, IC50) {
  R <- numeric(length(time))
  R[1] <- R0

  kin <- R0 * kout

  for (i in 2:length(time)) {
    dt <- time[i] - time[i - 1]

    inhibition <- Imax * conc[i - 1] / (IC50 + conc[i - 1])
    dR <- kin * (1 - inhibition) - kout * R[i - 1]

    R[i] <- R[i - 1] + dR * dt
  }

  R[R < 0] <- 0
  return(R)
}

# -----------------------------
# 7. Run fine-grid simulation
# -----------------------------
fine_driver_df$R_sim <- simulate_indirect_response_fine(
  time = fine_driver_df$time,
  conc = fine_driver_df$conc,
  R0   = R0,
  kout = kout,
  Imax = Imax,
  IC50 = IC50
)

fine_driver_df$R_sim_ratio <- fine_driver_df$R_sim / R0

# -----------------------------
# 8. Extract simulation values back at observed times
# -----------------------------
obs_match_idx <- match(sub_df$time, fine_driver_df$time)

obs_compare_df <- sub_df
obs_compare_df$R_sim <- fine_driver_df$R_sim[obs_match_idx]
obs_compare_df$R_sim_ratio <- fine_driver_df$R_sim_ratio[obs_match_idx]

obs_compare_df$residual_abs <- obs_compare_df$dv - obs_compare_df$R_sim
obs_compare_df$residual_ratio <- obs_compare_df$pca_ratio - obs_compare_df$R_sim_ratio

obs_compare_df$abs_error_abs <- abs(obs_compare_df$residual_abs)
obs_compare_df$abs_error_ratio <- abs(obs_compare_df$residual_ratio)

# -----------------------------
# 9. Summarize fit quality
# -----------------------------
summary_table <- data.frame(
  id = demo_id,
  subject_label = subject_label,
  R0 = R0,
  kout = kout,
  Imax = Imax,
  IC50 = IC50,
  MAE_abs = mean(obs_compare_df$abs_error_abs, na.rm = TRUE),
  RMSE_abs = sqrt(mean(obs_compare_df$residual_abs^2, na.rm = TRUE)),
  MAE_ratio = mean(obs_compare_df$abs_error_ratio, na.rm = TRUE),
  RMSE_ratio = sqrt(mean(obs_compare_df$residual_ratio^2, na.rm = TRUE))
)

# -----------------------------
# 10. Print results
# -----------------------------
cat("Demo subject:", demo_id, "\n")
cat("Subject label:", subject_label, "\n")
cat("Using fine-grid indirect-response simulation\n\n")

cat("Observed subject-level data:\n")
print(sub_df[, c("id", "time", "dv", "pca_ratio", "pk_conc_matched")])

cat("\nFine-grid fit summary:\n")
print(summary_table)

cat("\nObserved-time comparison table:\n")
print(obs_compare_df[, c("id", "time", "dv", "pca_ratio", "pk_conc_matched",
                         "R_sim", "R_sim_ratio", "residual_abs", "residual_ratio")])

# -----------------------------
# 11. Plot interpolated PK driver
# -----------------------------
p_driver <- ggplot() +
  geom_line(
    data = fine_driver_df,
    aes(x = time, y = conc),
    linewidth = 1.2,
    color = "steelblue"
  ) +
  geom_point(
    data = sub_df,
    aes(x = time, y = pk_conc_matched),
    size = 2.5,
    color = "black"
  ) +
  labs(
    title = paste("Fine-Grid PK Driver for", subject_label),
    x = "Time",
    y = "Interpolated matched PK concentration"
  ) +
  theme_minimal()

# -----------------------------
# 12. Plot absolute-scale PD comparison
# -----------------------------
p_abs <- ggplot() +
  geom_line(
    data = fine_driver_df,
    aes(x = time, y = R_sim, color = "Fine-grid simulated PD"),
    linewidth = 1.2
  ) +
  geom_point(
    data = obs_compare_df,
    aes(x = time, y = dv, color = "Observed PD"),
    size = 2.8
  ) +
  geom_line(
    data = obs_compare_df,
    aes(x = time, y = dv, color = "Observed PD"),
    linewidth = 1.0,
    linetype = "dashed"
  ) +
  labs(
    title = paste("Fine-Grid Indirect-Response Simulation (Absolute Scale):", subject_label),
    x = "Time",
    y = "PCA response",
    color = "Curve"
  ) +
  theme_minimal()

# -----------------------------
# 13. Plot normalized-scale PD comparison
# -----------------------------
p_ratio <- ggplot() +
  geom_line(
    data = fine_driver_df,
    aes(x = time, y = R_sim_ratio, color = "Fine-grid simulated normalized PD"),
    linewidth = 1.2
  ) +
  geom_point(
    data = obs_compare_df,
    aes(x = time, y = pca_ratio, color = "Observed normalized PD"),
    size = 2.8
  ) +
  geom_line(
    data = obs_compare_df,
    aes(x = time, y = pca_ratio, color = "Observed normalized PD"),
    linewidth = 1.0,
    linetype = "dashed"
  ) +
  labs(
    title = paste("Fine-Grid Indirect-Response Simulation (Normalized Scale):", subject_label),
    x = "Time",
    y = "PCA / Baseline PCA",
    color = "Curve"
  ) +
  theme_minimal()

# -----------------------------
# 14. Save outputs
# -----------------------------
write.csv(
  fine_driver_df,
  sprintf("results/single_subject_ID_%02d_fine_grid_driver_and_simulation.csv", demo_id),
  row.names = FALSE
)

write.csv(
  obs_compare_df,
  sprintf("results/single_subject_ID_%02d_fine_grid_observed_time_comparison.csv", demo_id),
  row.names = FALSE
)

write.csv(
  summary_table,
  sprintf("results/single_subject_ID_%02d_fine_grid_fit_summary.csv", demo_id),
  row.names = FALSE
)

ggsave(
  sprintf("results/single_subject_ID_%02d_fine_grid_driver.png", demo_id),
  plot = p_driver, width = 8, height = 5
)

ggsave(
  sprintf("results/single_subject_ID_%02d_fine_grid_absolute.png", demo_id),
  plot = p_abs, width = 9, height = 5.5
)

ggsave(
  sprintf("results/single_subject_ID_%02d_fine_grid_normalized.png", demo_id),
  plot = p_ratio, width = 9, height = 5.5
)

print(p_driver)
print(p_abs)
print(p_ratio)

cat("\nSaved fine-grid driver and simulation table to:",
    sprintf("results/single_subject_ID_%02d_fine_grid_driver_and_simulation.csv", demo_id), "\n")
cat("Saved observed-time comparison table to:",
    sprintf("results/single_subject_ID_%02d_fine_grid_observed_time_comparison.csv", demo_id), "\n")
cat("Saved fine-grid fit summary to:",
    sprintf("results/single_subject_ID_%02d_fine_grid_fit_summary.csv", demo_id), "\n")
cat("Saved fine-grid driver plot to:",
    sprintf("results/single_subject_ID_%02d_fine_grid_driver.png", demo_id), "\n")
cat("Saved fine-grid absolute plot to:",
    sprintf("results/single_subject_ID_%02d_fine_grid_absolute.png", demo_id), "\n")
cat("Saved fine-grid normalized plot to:",
    sprintf("results/single_subject_ID_%02d_fine_grid_normalized.png", demo_id), "\n")