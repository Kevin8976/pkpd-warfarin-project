# 27_plot_indirect_response_benchmark_vs_subjects.R
# Overlay finalized indirect-response benchmark against subject-level PD trajectories

library(ggplot2)

# -----------------------------
# 1. Load subject-level benchmark-ready PD dataset
# -----------------------------
fit_df <- read.csv("data/derived/warfarin_indirect_response_fit_data_benchmark.csv")
fit_df <- fit_df[order(fit_df$id, fit_df$time), ]

# -----------------------------
# 2. Load finalized benchmark parameters
# -----------------------------
benchmark_params <- read.csv("results/warfarin_final_indirect_response_benchmark_params.csv")

R0_sel   <- benchmark_params$R0[1]
kout_sel <- benchmark_params$kout[1]
Imax_sel <- benchmark_params$Imax[1]
IC50_sel <- benchmark_params$IC50[1]

# -----------------------------
# 3. Build typical PK driver from benchmark-ready rows
# -----------------------------
# Use mean matched PK concentration at each PD time
pk_driver_typical <- aggregate(pk_conc_matched ~ time, data = fit_df, mean)
colnames(pk_driver_typical)[2] <- "conc"
pk_driver_typical <- pk_driver_typical[order(pk_driver_typical$time), ]

# -----------------------------
# 4. Indirect Response Model I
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
# 5. Simulate finalized benchmark curve on PD time grid
# -----------------------------
pk_driver_typical$R_sim <- simulate_indirect_response(
  time = pk_driver_typical$time,
  conc = pk_driver_typical$conc,
  R0   = R0_sel,
  kout = kout_sel,
  Imax = Imax_sel,
  IC50 = IC50_sel
)

# -----------------------------
# 6. Build observed mean PD summary on same benchmark-ready dataset
# -----------------------------
pd_mean <- aggregate(dv ~ time, data = fit_df, mean)
colnames(pd_mean)[2] <- "pd_mean"
pd_mean <- pd_mean[order(pd_mean$time), ]

pd_mean_norm <- aggregate(pca_ratio ~ time, data = fit_df, mean)
colnames(pd_mean_norm)[2] <- "pd_mean_ratio"
pd_mean_norm <- pd_mean_norm[order(pd_mean_norm$time), ]

# Normalize simulated benchmark curve by its baseline
pk_driver_typical$R_sim_ratio <- pk_driver_typical$R_sim / pk_driver_typical$R_sim[1]

# -----------------------------
# 7. Plot absolute subject trajectories + benchmark + mean PD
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
    data = pk_driver_typical,
    aes(x = time, y = R_sim, color = "Final indirect-response benchmark"),
    size = 1.3
  ) +
  labs(
    title = "Subject-Level PD Trajectories with Final Indirect-Response Benchmark",
    x = "Time",
    y = "PCA response",
    color = "Curve"
  ) +
  theme_minimal()

# -----------------------------
# 8. Plot normalized subject trajectories + normalized benchmark + mean normalized PD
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
    data = pk_driver_typical,
    aes(x = time, y = R_sim_ratio, color = "Final normalized benchmark"),
    size = 1.3
  ) +
  labs(
    title = "Normalized Subject-Level PD Trajectories with Final Benchmark",
    x = "Time",
    y = "PCA / Baseline PCA",
    color = "Curve"
  ) +
  theme_minimal()

# -----------------------------
# 9. Simple time-point comparison table
# -----------------------------
compare_abs <- merge(
  pk_driver_typical[, c("time", "R_sim")],
  pd_mean,
  by = "time",
  all = TRUE
)

compare_abs$residual_mean_minus_benchmark <- compare_abs$pd_mean - compare_abs$R_sim
compare_abs$abs_error <- abs(compare_abs$residual_mean_minus_benchmark)

compare_norm <- merge(
  pk_driver_typical[, c("time", "R_sim_ratio")],
  pd_mean_norm,
  by = "time",
  all = TRUE
)

compare_norm$residual_mean_minus_benchmark <- compare_norm$pd_mean_ratio - compare_norm$R_sim_ratio
compare_norm$abs_error <- abs(compare_norm$residual_mean_minus_benchmark)

cat("Absolute-scale comparison table:\n")
print(compare_abs)

cat("\nNormalized-scale comparison table:\n")
print(compare_norm)

# -----------------------------
# 10. Save outputs
# -----------------------------
dir.create("results", showWarnings = FALSE)

ggsave(
  "results/subject_level_pd_with_final_indirect_benchmark.png",
  plot = p1, width = 10, height = 6
)

ggsave(
  "results/subject_level_normalized_pd_with_final_indirect_benchmark.png",
  plot = p2, width = 10, height = 6
)

write.csv(
  compare_abs,
  "results/subject_level_benchmark_comparison_absolute.csv",
  row.names = FALSE
)

write.csv(
  compare_norm,
  "results/subject_level_benchmark_comparison_normalized.csv",
  row.names = FALSE
)

# -----------------------------
# 11. Print plots
# -----------------------------
print(p1)
print(p2)

cat("\nSaved subject-level absolute overlay plot to results/subject_level_pd_with_final_indirect_benchmark.png\n")
cat("Saved subject-level normalized overlay plot to results/subject_level_normalized_pd_with_final_indirect_benchmark.png\n")
cat("Saved absolute comparison table to results/subject_level_benchmark_comparison_absolute.csv\n")
cat("Saved normalized comparison table to results/subject_level_benchmark_comparison_normalized.csv\n")