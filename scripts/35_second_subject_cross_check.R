# 35_second_subject_cross_check.R
# Cross-subject fine-grid check using a second subject
# Goal: test whether the parameter direction found in ID_29 also helps another subject

library(ggplot2)

# -----------------------------
# 1. Load V2 subject-level input data
# -----------------------------
input_df <- read.csv("data/derived/warfarin_subject_level_indirect_response_inputs.csv")
input_df <- input_df[order(input_df$id, input_df$time), ]

# -----------------------------
# 2. Choose second subject for cross-check
# -----------------------------
demo_id <- 24
sub_df <- subset(input_df, id == demo_id)
sub_df <- sub_df[order(sub_df$time), ]

# keep only rows with matched PK support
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
# 5. Candidate parameter sets for cross-subject comparison
# -----------------------------
param_sets <- data.frame(
  model = c(
    "A_population_like",
    "B_ID29_direction",
    "C_stronger_only",
    "D_slower_only"
  ),
  R0   = c(baseline_pca, baseline_pca, baseline_pca, baseline_pca),
  kout = c(0.05, 0.055, 0.05, 0.055),
  Imax = c(0.98, 0.995, 0.995, 0.98),
  IC50 = c(1.5, 0.9, 0.9, 1.5)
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

  summary_list[[j]] <- data.frame(
    model = this_model,
    R0 = this_R0,
    kout = this_kout,
    Imax = this_Imax,
    IC50 = this_IC50,
    MAE_abs = mean(tmp_obs$abs_error_abs, na.rm = TRUE),
    RMSE_abs = sqrt(mean(tmp_obs$residual_abs^2, na.rm = TRUE)),
    MAE_ratio = mean(tmp_obs$abs_error_ratio, na.rm = TRUE),
    RMSE_ratio = sqrt(mean(tmp_obs$residual_ratio^2, na.rm = TRUE))
  )

  sim_list[[j]] <- tmp_obs
}

sim_compare_df <- do.call(rbind, sim_list)
summary_table <- do.call(rbind, summary_list)
row.names(summary_table) <- NULL

summary_table <- summary_table[order(summary_table$RMSE_ratio), ]

# -----------------------------
# 7. Print results
# -----------------------------
cat("Demo subject:", demo_id, "\n")
cat("Subject label:", subject_label, "\n")
cat("Cross-subject fine-grid check\n\n")

cat("Observed subject-level data:\n")
print(sub_df[, c("id", "time", "dv", "pca_ratio", "pk_conc_matched")])

cat("\nCandidate parameter sets:\n")
print(param_sets)

cat("\nCross-subject comparison summary (sorted by RMSE_ratio):\n")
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
    title = paste("Cross-Subject Fine-Grid Check (Absolute Scale):", subject_label),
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
    title = paste("Cross-Subject Fine-Grid Check (Normalized Scale):", subject_label),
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
  sprintf("results/single_subject_ID_%02d_cross_check_curves.csv", demo_id),
  row.names = FALSE
)

write.csv(
  summary_table,
  sprintf("results/single_subject_ID_%02d_cross_check_summary.csv", demo_id),
  row.names = FALSE
)

ggsave(
  sprintf("results/single_subject_ID_%02d_cross_check_absolute.png", demo_id),
  plot = p_abs, width = 9, height = 5.5
)

ggsave(
  sprintf("results/single_subject_ID_%02d_cross_check_normalized.png", demo_id),
  plot = p_ratio, width = 9, height = 5.5
)

print(p_abs)
print(p_ratio)

cat("\nSaved cross-check curves to:",
    sprintf("results/single_subject_ID_%02d_cross_check_curves.csv", demo_id), "\n")
cat("Saved cross-check summary to:",
    sprintf("results/single_subject_ID_%02d_cross_check_summary.csv", demo_id), "\n")
cat("Saved cross-check absolute plot to:",
    sprintf("results/single_subject_ID_%02d_cross_check_absolute.png", demo_id), "\n")
cat("Saved cross-check normalized plot to:",
    sprintf("results/single_subject_ID_%02d_cross_check_normalized.png", demo_id), "\n")