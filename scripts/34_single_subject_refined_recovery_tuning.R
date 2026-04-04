# 34_single_subject_refined_recovery_tuning.R
# Refined late-phase tuning for one subject under fine-grid simulation
# Goal: improve recovery-phase fit after early-phase mismatch has been fixed

library(ggplot2)

# -----------------------------
# 1. Load subject-level V2 input data
# -----------------------------
input_df <- read.csv("data/derived/warfarin_subject_level_indirect_response_inputs.csv")
input_df <- input_df[order(input_df$id, input_df$time), ]

# -----------------------------
# 2. Choose demo subject
# -----------------------------
demo_id <- 29
sub_df <- subset(input_df, id == demo_id)
sub_df <- sub_df[order(sub_df$time), ]

# only keep rows with PK support
sub_df <- subset(sub_df, supported_by_pk == TRUE)
sub_df <- sub_df[order(sub_df$time), ]

baseline_pca <- sub_df$baseline_pca[1]
subject_label <- unique(sub_df$subject_label)

# -----------------------------
# 3. Build fine time grid and interpolated PK driver
# -----------------------------
fine_time <- seq(min(sub_df$time), max(sub_df$time), by = 1)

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
# 4. Fine-grid indirect-response simulation function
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
# 5. Refined candidate parameter sets
# Focus: late recovery behavior
# -----------------------------
param_sets <- data.frame(
  model = c(
    "E_current_best",
    "F_slightly_slower_recovery",
    "G_deeper_suppression",
    "H_slower_recovery_plus_deeper"
  ),
  R0   = c(baseline_pca, baseline_pca, baseline_pca, baseline_pca),
  kout = c(0.06, 0.055, 0.06, 0.055),
  Imax = c(0.99, 0.99, 0.995, 0.995),
  IC50 = c(1.0, 1.0, 0.9, 0.9)
)

# -----------------------------
# 6. Run fine-grid simulation for each parameter set
# -----------------------------
sim_list <- vector("list", nrow(param_sets))
summary_list <- vector("list", nrow(param_sets))

obs_match_idx <- match(sub_df$time, fine_driver_df$time)

for (j in seq_len(nrow(param_sets))) {
  this_model <- param_sets$model[j]
  this_R0    <- param_sets$R0[j]
  this_kout  <- param_sets$kout[j]
  this_Imax  <- param_sets$Imax[j]
  this_IC50  <- param_sets$IC50[j]

  R_sim_fine <- simulate_indirect_response_fine(
    time = fine_driver_df$time,
    conc = fine_driver_df$conc,
    R0   = this_R0,
    kout = this_kout,
    Imax = this_Imax,
    IC50 = this_IC50
  )

  tmp_fine <- fine_driver_df
  tmp_fine$model <- this_model
  tmp_fine$R_sim <- R_sim_fine
  tmp_fine$R_sim_ratio <- R_sim_fine / this_R0

  tmp_obs <- sub_df
  tmp_obs$model <- this_model
  tmp_obs$R_sim <- tmp_fine$R_sim[obs_match_idx]
  tmp_obs$R_sim_ratio <- tmp_fine$R_sim_ratio[obs_match_idx]

  tmp_obs$residual_abs <- tmp_obs$dv - tmp_obs$R_sim
  tmp_obs$residual_ratio <- tmp_obs$pca_ratio - tmp_obs$R_sim_ratio

  tmp_obs$abs_error_abs <- abs(tmp_obs$residual_abs)
  tmp_obs$abs_error_ratio <- abs(tmp_obs$residual_ratio)

  # late-phase focused errors: 72h and beyond
  late_df <- subset(tmp_obs, time >= 72)

  summary_list[[j]] <- data.frame(
    model = this_model,
    R0 = this_R0,
    kout = this_kout,
    Imax = this_Imax,
    IC50 = this_IC50,
    MAE_abs = mean(tmp_obs$abs_error_abs, na.rm = TRUE),
    RMSE_abs = sqrt(mean(tmp_obs$residual_abs^2, na.rm = TRUE)),
    MAE_ratio = mean(tmp_obs$abs_error_ratio, na.rm = TRUE),
    RMSE_ratio = sqrt(mean(tmp_obs$residual_ratio^2, na.rm = TRUE)),
    MAE_abs_late = mean(late_df$abs_error_abs, na.rm = TRUE),
    RMSE_abs_late = sqrt(mean(late_df$residual_abs^2, na.rm = TRUE)),
    MAE_ratio_late = mean(late_df$abs_error_ratio, na.rm = TRUE),
    RMSE_ratio_late = sqrt(mean(late_df$residual_ratio^2, na.rm = TRUE))
  )

  sim_list[[j]] <- tmp_obs
}

sim_compare_df <- do.call(rbind, sim_list)
summary_table <- do.call(rbind, summary_list)
row.names(summary_table) <- NULL

summary_table <- summary_table[order(summary_table$RMSE_ratio_late), ]

# -----------------------------
# 7. Print results
# -----------------------------
cat("Demo subject:", demo_id, "\n")
cat("Subject label:", subject_label, "\n")
cat("Refined fine-grid recovery-focused tuning\n\n")

cat("Candidate refined parameter sets:\n")
print(param_sets)

cat("\nRefined tuning summary (sorted by RMSE_ratio_late):\n")
print(summary_table)

# -----------------------------
# 8. Absolute-scale comparison plot
# -----------------------------
p_abs <- ggplot() +
  geom_point(
    data = sub_df,
    aes(x = time, y = dv),
    size = 2.8,
    color = "black"
  ) +
  geom_line(
    data = sub_df,
    aes(x = time, y = dv),
    linewidth = 1.0,
    linetype = "dashed",
    color = "black"
  ) +
  geom_line(
    data = sim_compare_df,
    aes(x = time, y = R_sim, color = model),
    linewidth = 1.1
  ) +
  geom_point(
    data = sim_compare_df,
    aes(x = time, y = R_sim, color = model),
    size = 2.0
  ) +
  labs(
    title = paste("Refined Fine-Grid Tuning (Absolute Scale):", subject_label),
    x = "Time",
    y = "PCA response",
    color = "Parameter set"
  ) +
  theme_minimal()

# -----------------------------
# 9. Normalized-scale comparison plot
# -----------------------------
p_ratio <- ggplot() +
  geom_point(
    data = sub_df,
    aes(x = time, y = pca_ratio),
    size = 2.8,
    color = "black"
  ) +
  geom_line(
    data = sub_df,
    aes(x = time, y = pca_ratio),
    linewidth = 1.0,
    linetype = "dashed",
    color = "black"
  ) +
  geom_line(
    data = sim_compare_df,
    aes(x = time, y = R_sim_ratio, color = model),
    linewidth = 1.1
  ) +
  geom_point(
    data = sim_compare_df,
    aes(x = time, y = R_sim_ratio, color = model),
    size = 2.0
  ) +
  labs(
    title = paste("Refined Fine-Grid Tuning (Normalized Scale):", subject_label),
    x = "Time",
    y = "PCA / Baseline PCA",
    color = "Parameter set"
  ) +
  theme_minimal()

# -----------------------------
# 10. Save outputs
# -----------------------------
write.csv(
  sim_compare_df,
  sprintf("results/single_subject_ID_%02d_refined_recovery_tuning_curves.csv", demo_id),
  row.names = FALSE
)

write.csv(
  summary_table,
  sprintf("results/single_subject_ID_%02d_refined_recovery_tuning_summary.csv", demo_id),
  row.names = FALSE
)

ggsave(
  sprintf("results/single_subject_ID_%02d_refined_recovery_tuning_absolute.png", demo_id),
  plot = p_abs, width = 9, height = 5.5
)

ggsave(
  sprintf("results/single_subject_ID_%02d_refined_recovery_tuning_normalized.png", demo_id),
  plot = p_ratio, width = 9, height = 5.5
)

print(p_abs)
print(p_ratio)

cat("\nSaved refined tuning curves to:",
    sprintf("results/single_subject_ID_%02d_refined_recovery_tuning_curves.csv", demo_id), "\n")
cat("Saved refined tuning summary to:",
    sprintf("results/single_subject_ID_%02d_refined_recovery_tuning_summary.csv", demo_id), "\n")
cat("Saved refined absolute plot to:",
    sprintf("results/single_subject_ID_%02d_refined_recovery_tuning_absolute.png", demo_id), "\n")
cat("Saved refined normalized plot to:",
    sprintf("results/single_subject_ID_%02d_refined_recovery_tuning_normalized.png", demo_id), "\n")