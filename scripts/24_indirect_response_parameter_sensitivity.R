# 24_indirect_response_parameter_sensitivity.R
# Parameter sensitivity exploration for warfarin indirect response benchmark

library(ggplot2)

# -----------------------------
# 1. Load prepared datasets
# -----------------------------
pk_df <- read.csv("data/derived/warfarin_pk.csv")
pd_df <- read.csv("data/derived/warfarin_pd.csv")

pk_df <- pk_df[order(pk_df$id, pk_df$time), ]
pd_df <- pd_df[order(pd_df$id, pd_df$time), ]

# -----------------------------
# 2. Typical PK driver
# -----------------------------
pk_typical <- aggregate(dv ~ time, data = pk_df, mean)
colnames(pk_typical)[2] <- "conc"
pk_typical <- pk_typical[order(pk_typical$time), ]

# Keep only times with non-missing concentration
pk_typical <- subset(pk_typical, !is.na(conc))

# -----------------------------
# 3. Observed mean PD
# -----------------------------
pd_typical <- aggregate(dv ~ time, data = pd_df, mean)
colnames(pd_typical)[2] <- "pd_obs_mean"
pd_typical <- pd_typical[order(pd_typical$time), ]

# Restrict PD comparison to times covered by PK driver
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

  R[R < 0] <- 0
  R
}

# -----------------------------
# 5. Candidate parameter sets
# -----------------------------
param_sets <- data.frame(
  model = c("B_ref", "D", "E", "F"),
  R0    = c(96,      96, 96, 96),
  kout  = c(0.03,    0.05, 0.06, 0.05),
  Imax  = c(0.95,    0.98, 0.98, 0.99),
  IC50  = c(2.5,     1.5,  1.2,  1.0)
)

# -----------------------------
# 6. Simulate all parameter sets
# -----------------------------
sim_list <- lapply(seq_len(nrow(param_sets)), function(i) {
  pars <- param_sets[i, ]

  R_sim <- simulate_indirect_response(
    time = pk_typical$time,
    conc = pk_typical$conc,
    R0   = pars$R0,
    kout = pars$kout,
    Imax = pars$Imax,
    IC50 = pars$IC50
  )

  data.frame(
    time = pk_typical$time,
    R_sim = R_sim,
    model = pars$model
  )
})

sim_df <- do.call(rbind, sim_list)

# -----------------------------
# 7. Plot comparison
# -----------------------------
p <- ggplot() +
  geom_point(
    data = pd_typical_cmp,
    aes(x = time, y = pd_obs_mean),
    size = 2.5
  ) +
  geom_line(
    data = pd_typical_cmp,
    aes(x = time, y = pd_obs_mean, linetype = "Observed mean PD"),
    size = 1.0
  ) +
  geom_line(
    data = sim_df,
    aes(x = time, y = R_sim, color = model),
    size = 1.2
  ) +
  labs(
    title = "Indirect Response Parameter Sensitivity vs Observed Mean PD",
    x = "Time",
    y = "Response",
    color = "Parameter set",
    linetype = ""
  ) +
  theme_minimal()

dir.create("results", showWarnings = FALSE)

ggsave(
  "results/indirect_response_parameter_sensitivity.png",
  plot = p, width = 9, height = 6
)

# -----------------------------
# 8. Save summary table
# -----------------------------
write.csv(param_sets,
          "results/indirect_response_parameter_sets.csv",
          row.names = FALSE)

print(param_sets)
print(p)

cat("Saved parameter sensitivity plot to results/indirect_response_parameter_sensitivity.png\n")
cat("Saved parameter table to results/indirect_response_parameter_sets.csv\n")