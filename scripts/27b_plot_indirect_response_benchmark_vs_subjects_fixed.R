# 27b_plot_indirect_response_benchmark_vs_subjects_fixed.R
# Corrected subject-level overlay:
# simulate finalized indirect-response benchmark on full PK time grid,
# then interpolate benchmark to PD times for comparison.

library(ggplot2)

# -----------------------------
# 1. Load datasets
# -----------------------------
pk_df <- read.csv("data/derived/warfarin_pk.csv")
fit_df <- read.csv("data/derived/warfarin_indirect_response_fit_data_benchmark.csv")
benchmark_params <- read.csv("results/warfarin_final_indirect_response_benchmark_params.csv")

pk_df <- pk_df[order(pk_df$id, pk_df$time), ]
fit_df <- fit_df[order(fit_df$id, fit_df$time), ]

R0_sel   <- benchmark_params$R0[1]
kout_sel <- benchmark_params$kout[1]
Imax_sel <- benchmark_params$Imax[1]
IC50_sel <- benchmark_params$IC50[1]

# -----------------------------
# 2. Build full typical PK driver
#    from the full PK dataset
# -----------------------------
pk_driver_full <- aggregate(dv ~ time, data = pk_df, mean)
colnames(pk_driver_full)[2] <- "conc"
pk_driver_full <- pk_driver_full[order(pk_driver_full$time), ]
pk_driver_full <- subset(pk_driver_full, !is.na(conc))

# -----------------------------
# 3. Helper: indirect response simulation
# dR/dt = kin * (1 - Imax*C/(IC50 + C)) - kout * R
# -----------------------------
simulate_indirect_response <- function(time, conc, R0, kout, Imax, IC50) {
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
# 4. Helper: interpolation
# -----------------------------
interp_value <- function(x_time, x_value, target_time) {
  if (target_time %in% x_time) {
    return(x_value[which(x_time == target_time)][1])
  }

  if (target_time < min(x_time) || target_time > max(x_time)) {
    return(NA)
  }

  idx_right <- which(x_time > target_time)[1]
  idx_left  <- idx_right - 1

  t1 <- x_time[idx_left]
  t2 <- x_time[idx_right]
  v1 <- x_value[idx_left]
  v2 <- x_value[idx_right]

  v_interp <- v1 + (v2 - v1) * (target_time - t1) / (t2 - t1)
  return(v_interp)
}

# -----------------------------
# 5. Simulate benchmark on full PK grid
# -----------------------------
pk_driver_full$R_sim <- simulate_indirect_response(
  time = pk_driver_full$time,
  conc = pk_driver_full$conc,
  R0   = R0_sel,
  kout = kout_sel,
  Imax = Imax_sel,
  IC50 = IC50_sel
)

pk_driver_full$R_sim_ratio <- pk_driver_full$R_sim / pk_driver_full$R_sim[1]

# -----------------------------
# 6. Interpolate benchmark to PD times
# -----------------------------
pd_times <- sort(unique(fit_df$time))

benchmark_at_pd <- data.frame(
  time = pd_times,
  R_sim = sapply(pd_times, function(tt) interp_value(pk_driver_full$time, pk_driver_full$R_sim, tt)),
  R_sim_ratio = sapply(pd_times, function(tt) interp_value(pk_driver_full$time, pk_driver_full$R_sim_ratio, tt))
)

# -----------------------------
# 7. Observed mean PD summaries on benchmark-ready data
# -----------------------------
pd_mean <- aggregate(dv ~ time, data = fit_df, mean)
colnames(pd_mean)[2] <- "pd_mean"
pd_mean <- pd_mean[order(pd_mean$time), ]

pd_mean_norm <- aggregate(pca_ratio ~ time, data = fit_df, mean)
colnames(pd_mean_norm)[2] <- "pd_mean_ratio"
pd_mean_norm <- pd_mean_norm[order(pd_mean_norm$time), ]

# -----------------------------
# 8. Absolute comparison table
# -----------------------------
compare_abs <- merge(benchmark_at_pd[, c("time", "R_sim")], pd_mean, by = "time", all = TRUE)
compare_abs$residual_mean_minus_benchmark <- compare_abs$pd_mean - compare_abs$R_sim
compare_abs$abs_error <- abs(compare_abs$residual_mean_minus_benchmark)

# -----------------------------
# 9. Normalized comparison table
# -----------------------------
compare_norm <- merge(benchmark_at_pd[, c("time", "R_sim_ratio")], pd_mean_norm, by = "time", all = TRUE)
compare_norm$residual_mean_minus_benchmark <- compare_norm$pd_mean_ratio - compare_norm$R_sim_ratio
compare_norm$abs_error <- abs(compare_norm$residual_mean_minus_benchmark)

# -----------------------------
# 10. Plot absolute subject trajectories + fixed benchmark
# -----------------------------
p1 <- ggplot() +
  geom_line(
    data = fit_df,
    aes(x = time, y = dv, group = id),
    alpha = 0.25
  ) +
  geom_point(
    data = fit_df,
    aes(x = time, y = dv),
    alpha = 0.25,
    size = 1.5
  ) +
  geom_line(
    data = pd_mean,
    aes(x = time, y = pd_mean, color = "Observed mean PD"),
    linetype = "dashed",
    size = 1.1
  ) +
  geom_point(
    data = pd_mean,
    aes(x = time, y = pd_mean, color = "Observed mean PD"),
    size = 2.5
  ) +
  geom_line(
    data = benchmark_at_pd,
    aes(x = time, y = R_sim, color = "Final indirect-response benchmark"),
    size = 1.3
  ) +
  geom_point(
    data = benchmark_at_pd,
    aes(x = time, y = R_sim, color = "Final indirect-response benchmark"),
    size = 2.2
  ) +
  labs(
    title = "Subject-Level PD Trajectories with Final Indirect-Response Benchmark (Fixed Grid)",
    x = "Time",
    y = "PCA response",
    color = "Curve"
  ) +
  theme_minimal()

# -----------------------------
# 11. Plot normalized subject trajectories + fixed benchmark
# -----------------------------
p2 <- ggplot() +
  geom_line(
    data = fit_df,
    aes(x = time, y = pca_ratio, group = id),
    alpha = 0.25
  ) +
  geom_point(
    data = fit_df,
    aes(x = time, y = pca_ratio),
    alpha = 0.25,
    size = 1.5
  ) +
  geom_line(
    data = pd_mean_norm,
    aes(x = time, y = pd_mean_ratio, color = "Observed mean normalized PD"),
    linetype = "dashed",
    size = 1.1
  ) +
  geom_point(
    data = pd_mean_norm,
    aes(x = time, y = pd_mean_ratio, color = "Observed mean normalized PD"),
    size = 2.5
  ) +
  geom_line(
    data = benchmark_at_pd,
    aes(x = time, y = R_sim_ratio, color = "Final normalized benchmark"),
    size = 1.3
  ) +
  geom_point(
    data = benchmark_at_pd,
    aes(x = time, y = R_sim_ratio, color = "Final normalized benchmark"),
    size = 2.2
  ) +
  labs(
    title = "Normalized Subject-Level PD Trajectories with Final Benchmark (Fixed Grid)",
    x = "Time",
    y = "PCA / Baseline PCA",
    color = "Curve"
  ) +
  theme_minimal()

# -----------------------------
# 12. Print diagnostic tables
# -----------------------------
cat("Absolute-scale comparison table (fixed grid):\n")
print(compare_abs)

cat("\nNormalized-scale comparison table (fixed grid):\n")
print(compare_norm)

# -----------------------------
# 13. Save outputs
# -----------------------------
dir.create("results", showWarnings = FALSE)

ggsave(
  "results/subject_level_pd_with_final_indirect_benchmark_fixed.png",
  plot = p1, width = 10, height = 6
)

ggsave(
  "results/subject_level_normalized_pd_with_final_indirect_benchmark_fixed.png",
  plot = p2, width = 10, height = 6
)

write.csv(
  compare_abs,
  "results/subject_level_benchmark_comparison_absolute_fixed.csv",
  row.names = FALSE
)

write.csv(
  compare_norm,
  "results/subject_level_benchmark_comparison_normalized_fixed.csv",
  row.names = FALSE
)

write.csv(
  benchmark_at_pd,
  "results/final_benchmark_interpolated_to_pd_times.csv",
  row.names = FALSE
)

# -----------------------------
# 14. Print plots
# -----------------------------
print(p1)
print(p2)

cat("\nSaved fixed-grid absolute overlay plot to results/subject_level_pd_with_final_indirect_benchmark_fixed.png\n")
cat("Saved fixed-grid normalized overlay plot to results/subject_level_normalized_pd_with_final_indirect_benchmark_fixed.png\n")
cat("Saved fixed-grid absolute comparison table to results/subject_level_benchmark_comparison_absolute_fixed.csv\n")
cat("Saved fixed-grid normalized comparison table to results/subject_level_benchmark_comparison_normalized_fixed.csv\n")
cat("Saved interpolated benchmark table to results/final_benchmark_interpolated_to_pd_times.csv\n")