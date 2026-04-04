# 31_single_subject_indirect_response_simulation.R
# Single-subject indirect-response simulation demo for V2
# First demo subject: ID_29

library(ggplot2)

# -----------------------------
# 1. Load V2 subject-level input dataset
# -----------------------------
input_df <- read.csv("data/derived/warfarin_subject_level_indirect_response_inputs.csv")
input_df <- input_df[order(input_df$id, input_df$time), ]

# -----------------------------
# 2. Choose one demo subject
# -----------------------------
demo_id <- 29
sub_df <- subset(input_df, id == demo_id)
sub_df <- sub_df[order(sub_df$time), ]

# -----------------------------
# 3. Extract subject-specific observed data
# -----------------------------
obs_time <- sub_df$time
obs_pd   <- sub_df$dv
obs_ratio <- sub_df$pca_ratio
obs_conc <- sub_df$pk_conc_matched

baseline_pca <- sub_df$baseline_pca[1]

# -----------------------------
# 4. Define indirect-response simulation function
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
# 5. Use current benchmark-like parameter set
# -----------------------------
R0   <- baseline_pca
kout <- 0.05
Imax <- 0.98
IC50 <- 1.5

# -----------------------------
# 6. Simulate only on rows supported by PK
# -----------------------------
sim_df <- subset(sub_df, supported_by_pk == TRUE)
sim_df <- sim_df[order(sim_df$time), ]

sim_df$R_sim <- simulate_indirect_response(
  time = sim_df$time,
  conc = sim_df$pk_conc_matched,
  R0   = R0,
  kout = kout,
  Imax = Imax,
  IC50 = IC50
)

sim_df$R_sim_ratio <- sim_df$R_sim / R0

# -----------------------------
# 7. Print key outputs
# -----------------------------
cat("Demo subject:", demo_id, "\n")
cat("Subject label:", unique(sub_df$subject_label), "\n")
cat("Baseline PCA:", baseline_pca, "\n")
cat("Number of PD rows:", nrow(sub_df), "\n")
cat("Number of rows supported by PK:", nrow(sim_df), "\n\n")

cat("Observed subject-level data:\n")
print(sub_df)

cat("\nSimulated subject-level benchmark table:\n")
print(sim_df[, c("id", "time", "dv", "pca_ratio", "pk_conc_matched", "R_sim", "R_sim_ratio")])

# -----------------------------
# 8. Plot absolute PD vs simulated PD
# -----------------------------
p1 <- ggplot() +
  geom_point(
    data = sub_df,
    aes(x = time, y = dv, color = "Observed PD"),
    size = 2.5
  ) +
  geom_line(
    data = sub_df,
    aes(x = time, y = dv, color = "Observed PD"),
    linetype = "dashed",
    size = 1.0
  ) +
  geom_point(
    data = sim_df,
    aes(x = time, y = R_sim, color = "Simulated indirect response"),
    size = 2.5
  ) +
  geom_line(
    data = sim_df,
    aes(x = time, y = R_sim, color = "Simulated indirect response"),
    size = 1.2
  ) +
  labs(
    title = paste("Single-Subject Indirect-Response Simulation:", unique(sub_df$subject_label)),
    x = "Time",
    y = "PCA response",
    color = "Curve"
  ) +
  theme_minimal()

# -----------------------------
# 9. Plot normalized PD vs simulated normalized PD
# -----------------------------
p2 <- ggplot() +
  geom_point(
    data = sub_df,
    aes(x = time, y = pca_ratio, color = "Observed normalized PD"),
    size = 2.5
  ) +
  geom_line(
    data = sub_df,
    aes(x = time, y = pca_ratio, color = "Observed normalized PD"),
    linetype = "dashed",
    size = 1.0
  ) +
  geom_point(
    data = sim_df,
    aes(x = time, y = R_sim_ratio, color = "Simulated normalized benchmark"),
    size = 2.5
  ) +
  geom_line(
    data = sim_df,
    aes(x = time, y = R_sim_ratio, color = "Simulated normalized benchmark"),
    size = 1.2
  ) +
  labs(
    title = paste("Single-Subject Normalized Indirect-Response Simulation:", unique(sub_df$subject_label)),
    x = "Time",
    y = "PCA / Baseline PCA",
    color = "Curve"
  ) +
  theme_minimal()

# -----------------------------
# 10. Save outputs
# -----------------------------
dir.create("results", showWarnings = FALSE)

write.csv(
  sim_df,
  sprintf("results/single_subject_ID_%02d_indirect_response_simulation.csv", demo_id),
  row.names = FALSE
)

ggsave(
  sprintf("results/single_subject_ID_%02d_indirect_response_absolute.png", demo_id),
  plot = p1, width = 8, height = 5
)

ggsave(
  sprintf("results/single_subject_ID_%02d_indirect_response_normalized.png", demo_id),
  plot = p2, width = 8, height = 5
)

print(p1)
print(p2)

cat("\nSaved single-subject simulation table to:",
    sprintf("results/single_subject_ID_%02d_indirect_response_simulation.csv", demo_id), "\n")
cat("Saved absolute plot to:",
    sprintf("results/single_subject_ID_%02d_indirect_response_absolute.png", demo_id), "\n")
cat("Saved normalized plot to:",
    sprintf("results/single_subject_ID_%02d_indirect_response_normalized.png", demo_id), "\n")