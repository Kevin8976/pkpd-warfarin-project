# 25_indirect_response_benchmark_finalize.R
# Finalize the selected warfarin indirect-response benchmark (set D)
# using the observed typical PK driver and observed mean PD profile.

library(ggplot2)

# -----------------------------
# 1. Load prepared datasets
# -----------------------------
pk_df <- read.csv("data/derived/warfarin_pk.csv")
pd_df <- read.csv("data/derived/warfarin_pd.csv")

pk_df <- pk_df[order(pk_df$id, pk_df$time), ]
pd_df <- pd_df[order(pd_df$id, pd_df$time), ]

# -----------------------------
# 2. Build typical PK driver
#    (mean observed concentration at each time)
# -----------------------------
pk_typical <- aggregate(dv ~ time, data = pk_df, mean)
colnames(pk_typical)[2] <- "conc"
pk_typical <- pk_typical[order(pk_typical$time), ]

# Keep non-missing PK driver rows only
pk_typical <- subset(pk_typical, !is.na(conc))

# -----------------------------
# 3. Build observed mean PD profile
# -----------------------------
pd_typical <- aggregate(dv ~ time, data = pd_df, mean)
colnames(pd_typical)[2] <- "pd_obs_mean"
pd_typical <- pd_typical[order(pd_typical$time), ]

# Restrict PD comparison to the PK-supported time window
pd_typical_cmp <- subset(
  pd_typical,
  time >= min(pk_typical$time) & time <= max(pk_typical$time)
)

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

  # safety guard
  R[R < 0] <- 0
  return(R)
}

# -----------------------------
# 5. Final selected benchmark parameter set (D)
# -----------------------------
benchmark_params <- data.frame(
  model = "D_final_benchmark",
  R0    = 96,
  kout  = 0.05,
  Imax  = 0.98,
  IC50  = 1.5
)

R0_sel   <- benchmark_params$R0[1]
kout_sel <- benchmark_params$kout[1]
Imax_sel <- benchmark_params$Imax[1]
IC50_sel <- benchmark_params$IC50[1]

# -----------------------------
# 6. Simulate benchmark response
# -----------------------------
pk_typical$R_sim <- simulate_indirect_response(
  time = pk_typical$time,
  conc = pk_typical$conc,
  R0   = R0_sel,
  kout = kout_sel,
  Imax = Imax_sel,
  IC50 = IC50_sel
)

# -----------------------------
# 7. Merge simulated and observed summaries
# -----------------------------
benchmark_summary <- merge(
  pk_typical[, c("time", "conc", "R_sim")],
  pd_typical_cmp,
  by = "time",
  all.x = TRUE
)

benchmark_summary$residual_obs_minus_sim <- benchmark_summary$pd_obs_mean - benchmark_summary$R_sim
benchmark_summary$abs_error <- abs(benchmark_summary$residual_obs_minus_sim)

# Overall simple benchmark summary metrics
mean_abs_error <- mean(benchmark_summary$abs_error, na.rm = TRUE)
rmse <- sqrt(mean((benchmark_summary$residual_obs_minus_sim)^2, na.rm = TRUE))

cat("Selected benchmark parameters:\n")
print(benchmark_params)
cat("\nBenchmark comparison summary:\n")
cat("Mean absolute error:", round(mean_abs_error, 3), "\n")
cat("RMSE:", round(rmse, 3), "\n\n")

print(benchmark_summary)

# -----------------------------
# 8. Plot 1: Typical PK driver
# -----------------------------
p1 <- ggplot(pk_typical, aes(x = time, y = conc)) +
  geom_line(size = 1.2) +
  geom_point(size = 2) +
  labs(
    title = "Warfarin Final Benchmark: Typical PK Driver",
    x = "Time",
    y = "Mean PK concentration"
  ) +
  theme_minimal()

# -----------------------------
# 9. Plot 2: Final benchmark vs observed mean PD
# -----------------------------
p2 <- ggplot() +
  geom_line(
    data = benchmark_summary,
    aes(x = time, y = R_sim, color = "Simulated indirect response benchmark"),
    size = 1.2
  ) +
  geom_point(
    data = benchmark_summary,
    aes(x = time, y = pd_obs_mean, color = "Observed mean PD"),
    size = 2.5
  ) +
  geom_line(
    data = benchmark_summary,
    aes(x = time, y = pd_obs_mean, color = "Observed mean PD"),
    linetype = "dashed",
    size = 1.0
  ) +
  labs(
    title = "Warfarin Final Indirect-Response Benchmark vs Observed Mean PD",
    x = "Time",
    y = "Response",
    color = "Curve"
  ) +
  theme_minimal()

# -----------------------------
# 10. Plot 3: Benchmark residuals over time
# -----------------------------
p3 <- ggplot(benchmark_summary, aes(x = time, y = residual_obs_minus_sim)) +
  geom_hline(yintercept = 0, linetype = "dashed") +
  geom_point(size = 2.5) +
  geom_line(size = 1.0) +
  labs(
    title = "Warfarin Final Benchmark Residuals (Observed Mean PD - Simulated)",
    x = "Time",
    y = "Residual"
  ) +
  theme_minimal()

# -----------------------------
# 11. Save outputs
# -----------------------------
dir.create("results", showWarnings = FALSE)

ggsave(
  "results/warfarin_final_typical_pk_driver.png",
  plot = p1, width = 8, height = 5
)

ggsave(
  "results/warfarin_final_indirect_response_benchmark.png",
  plot = p2, width = 9, height = 6
)

ggsave(
  "results/warfarin_final_indirect_response_benchmark_residuals.png",
  plot = p3, width = 8, height = 5
)

write.csv(
  benchmark_params,
  "results/warfarin_final_indirect_response_benchmark_params.csv",
  row.names = FALSE
)

write.csv(
  benchmark_summary,
  "results/warfarin_final_indirect_response_benchmark_summary.csv",
  row.names = FALSE
)

# -----------------------------
# 12. Print plots
# -----------------------------
print(p1)
print(p2)
print(p3)

cat("Saved final benchmark PK driver plot to results/warfarin_final_typical_pk_driver.png\n")
cat("Saved final benchmark comparison plot to results/warfarin_final_indirect_response_benchmark.png\n")
cat("Saved final benchmark residual plot to results/warfarin_final_indirect_response_benchmark_residuals.png\n")
cat("Saved final benchmark parameters to results/warfarin_final_indirect_response_benchmark_params.csv\n")
cat("Saved final benchmark summary to results/warfarin_final_indirect_response_benchmark_summary.csv\n")