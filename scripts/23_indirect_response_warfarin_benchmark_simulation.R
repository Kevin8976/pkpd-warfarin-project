# 23_indirect_response_warfarin_benchmark_simulation.R
# Warfarin-specific benchmark simulation using an indirect response model

library(ggplot2)

# -----------------------------
# 1. Load prepared datasets
# -----------------------------
pk_df <- read.csv("data/derived/warfarin_pk.csv")
pd_df <- read.csv("data/derived/warfarin_pd.csv")

# Sort data
pk_df <- pk_df[order(pk_df$id, pk_df$time), ]
pd_df <- pd_df[order(pd_df$id, pd_df$time), ]

# -----------------------------
# 2. Build a typical PK driver
#    (mean observed concentration at each time)
# -----------------------------
pk_typical <- aggregate(dv ~ time, data = pk_df, mean)
colnames(pk_typical)[2] <- "conc"

# Keep only increasing time order
pk_typical <- pk_typical[order(pk_typical$time), ]

# -----------------------------
# 3. Indirect Response Model I simulation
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
  
  return(R)
}

# -----------------------------
# 4. Choose benchmark parameters
# -----------------------------
R0   <- 100
kout <- 0.05
Imax <- 0.9
IC50 <- 4

pk_typical$R_sim <- simulate_indirect_response(
  time = pk_typical$time,
  conc = pk_typical$conc,
  R0 = R0,
  kout = kout,
  Imax = Imax,
  IC50 = IC50
)

# -----------------------------
# 5. Observed PD summary for comparison
#    (mean PD response at each time)
# -----------------------------
pd_typical <- aggregate(dv ~ time, data = pd_df, mean)
colnames(pd_typical)[2] <- "pd_obs_mean"
pd_typical <- pd_typical[order(pd_typical$time), ]

# -----------------------------
# 6. Merge for comparison
# -----------------------------
compare_df <- merge(
  pk_typical[, c("time", "conc", "R_sim")],
  pd_typical,
  by = "time",
  all = TRUE
)

print(compare_df)

# -----------------------------
# 7. Plot 1: typical PK driver
# -----------------------------
p1 <- ggplot(pk_typical, aes(x = time, y = conc)) +
  geom_line(size = 1.2) +
  geom_point(size = 2) +
  labs(
    title = "Warfarin Benchmark: Typical PK Driver",
    x = "Time",
    y = "Mean PK concentration"
  ) +
  theme_minimal()

# -----------------------------
# 8. Plot 2: simulated indirect response vs observed mean PD
# -----------------------------
p2 <- ggplot() +
  geom_line(data = pk_typical, aes(x = time, y = R_sim, color = "Simulated indirect response"), size = 1.2) +
  geom_point(data = pd_typical, aes(x = time, y = pd_obs_mean, color = "Observed mean PD"), size = 2.5) +
  geom_line(data = pd_typical, aes(x = time, y = pd_obs_mean, color = "Observed mean PD"), linetype = "dashed", size = 1.0) +
  labs(
    title = "Warfarin Benchmark: Simulated Indirect Response vs Observed Mean PD",
    x = "Time",
    y = "Response",
    color = "Curve"
  ) +
  theme_minimal()

# -----------------------------
# 9. Save results
# -----------------------------
dir.create("results", showWarnings = FALSE)

ggsave("results/warfarin_typical_pk_driver.png", plot = p1, width = 8, height = 5)
ggsave("results/warfarin_indirect_response_benchmark.png", plot = p2, width = 9, height = 6)

write.csv(compare_df, "results/warfarin_indirect_response_benchmark_summary.csv", row.names = FALSE)

# Print plots
print(p1)
print(p2)

cat("Saved benchmark plots to results/ folder\n")
cat("Saved benchmark summary to results/warfarin_indirect_response_benchmark_summary.csv\n")