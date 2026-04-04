# 32_single_subject_parameter_tuning.R
# Explore subject-specific parameter tuning for one demo subject
# Important: this is individual exploration, NOT replacement of population benchmark parameters

library(ggplot2)

# -----------------------------
# 1. Load V2 subject-level input dataset
# -----------------------------
input_df <- read.csv("data/derived/warfarin_subject_level_indirect_response_inputs.csv")
input_df <- input_df[order(input_df$id, input_df$time), ]

# -----------------------------
# 2. Choose demo subject
# -----------------------------
demo_id <- 29
sub_df <- subset(input_df, id == demo_id)
sub_df <- sub_df[order(sub_df$time), ]

baseline_pca <- sub_df$baseline_pca[1]

# Only use rows with matched PK support
sim_df <- subset(sub_df, supported_by_pk == TRUE)
sim_df <- sim_df[order(sim_df$time), ]

# -----------------------------
# 3. Indirect-response simulation function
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
# 4. Candidate parameter sets
# These are for individual exploration only
# -----------------------------
param_sets <- data.frame(
  model = c("A_pop_benchmark", "B_stronger_effect", "C_stronger_faster", "D_slower_recovery"),
  R0    = c(baseline_pca, baseline_pca, baseline_pca, baseline_pca),
  kout  = c(0.05, 0.05, 0.06, 0.04),
  Imax  = c(0.98, 0.99, 0.99, 0.99),
  IC50  = c(1.5, 1.0, 1.0, 1.0)
)

# -----------------------------
# 5. Run simulations for all parameter sets
# -----------------------------
sim_list <- vector("list", nrow(param_sets))
summary_list <- vector("list", nrow(param_sets))

for (j in seq_len(nrow(param_sets))) {
  this_model <- param_sets$model[j]
  this_R0    <- param_sets$R0[j]
  this_kout  <- param_sets$kout[j]
  this_Imax  <- param_sets$Imax[j]
  this_IC50  <- param_sets$IC50[j]

  sim_values <- simulate_indirect_response(
    time = sim_df$time,
    conc = sim_df$pk_conc_matched,
    R0   = this_R0,
    kout = this_kout,
    Imax = this_Imax,
    IC50 = this_IC50
  )

  tmp <- sim_df
  tmp$model <- this_model
  tmp$R_sim <- sim_values
  tmp$R_sim_ratio <- sim_values / this_R0

  tmp$residual_abs <- tmp$dv - tmp$R_sim
  tmp$residual_ratio <- tmp$pca_ratio - tmp$R_sim_ratio

  tmp$abs_error_abs <- abs(tmp$residual_abs)
  tmp$abs_error_ratio <- abs(tmp$residual_ratio)

  sim_list[[j]] <- tmp

  summary_list[[j]] <- data.frame(
    model = this_model,
    R0 = this_R0,
    kout = this_kout,
    Imax = this_Imax,
    IC50 = this_IC50,
    MAE_abs = mean(tmp$abs_error_abs, na.rm = TRUE),
    RMSE_abs = sqrt(mean(tmp$residual_abs^2, na.rm = TRUE)),
    MAE_ratio = mean(tmp$abs_error_ratio, na.rm = TRUE),
    RMSE_ratio = sqrt(mean(tmp$residual_ratio^2, na.rm = TRUE))
  )
}

sim_all <- do.call(rbind, sim_list)
summary_table <- do.call(rbind, summary_list)
row.names(summary_table) <- NULL

summary_table <- summary_table[order(summary_table$RMSE_ratio), ]

# -----------------------------
# 6. Print results
# -----------------------------
cat("Demo subject:", demo_id, "\n")
cat("Subject label:", unique(sub_df$subject_label), "\n")
cat("Baseline PCA:", baseline_pca, "\n\n")

cat("Candidate parameter sets:\n")
print(param_sets)

cat("\nModel comparison summary (sorted by RMSE_ratio):\n")
print(summary_table)

# -----------------------------
# 7. Absolute-scale comparison plot
# -----------------------------
p1 <- ggplot() +
  geom_point(
    data = sim_df,
    aes(x = time, y = dv),
    size = 2.8,
    color = "black"
  ) +
  geom_line(
    data = sim_df,
    aes(x = time, y = dv),
    linewidth = 1.0,
    linetype = "dashed",
    color = "black"
  ) +
  geom_line(
    data = sim_all,
    aes(x = time, y = R_sim, color = model),
    linewidth = 1.1
  ) +
  geom_point(
    data = sim_all,
    aes(x = time, y = R_sim, color = model),
    size = 2.0
  ) +
  labs(
    title = paste("Single-Subject Parameter Tuning (Absolute Scale):", unique(sub_df$subject_label)),
    x = "Time",
    y = "PCA response",
    color = "Parameter set"
  ) +
  theme_minimal()

# -----------------------------
# 8. Normalized-scale comparison plot
# -----------------------------
p2 <- ggplot() +
  geom_point(
    data = sim_df,
    aes(x = time, y = pca_ratio),
    size = 2.8,
    color = "black"
  ) +
  geom_line(
    data = sim_df,
    aes(x = time, y = pca_ratio),
    linewidth = 1.0,
    linetype = "dashed",
    color = "black"
  ) +
  geom_line(
    data = sim_all,
    aes(x = time, y = R_sim_ratio, color = model),
    linewidth = 1.1
  ) +
  geom_point(
    data = sim_all,
    aes(x = time, y = R_sim_ratio, color = model),
    size = 2.0
  ) +
  labs(
    title = paste("Single-Subject Parameter Tuning (Normalized Scale):", unique(sub_df$subject_label)),
    x = "Time",
    y = "PCA / Baseline PCA",
    color = "Parameter set"
  ) +
  theme_minimal()

# -----------------------------
# 9. Save outputs
# -----------------------------
write.csv(
  sim_all,
  sprintf("results/single_subject_ID_%02d_parameter_tuning_all_curves.csv", demo_id),
  row.names = FALSE
)

write.csv(
  summary_table,
  sprintf("results/single_subject_ID_%02d_parameter_tuning_summary.csv", demo_id),
  row.names = FALSE
)

ggsave(
  sprintf("results/single_subject_ID_%02d_parameter_tuning_absolute.png", demo_id),
  plot = p1, width = 9, height = 5.5
)

ggsave(
  sprintf("results/single_subject_ID_%02d_parameter_tuning_normalized.png", demo_id),
  plot = p2, width = 9, height = 5.5
)

print(p1)
print(p2)

cat("\nSaved all tuning curves to:",
    sprintf("results/single_subject_ID_%02d_parameter_tuning_all_curves.csv", demo_id), "\n")
cat("Saved tuning summary to:",
    sprintf("results/single_subject_ID_%02d_parameter_tuning_summary.csv", demo_id), "\n")
cat("Saved absolute tuning plot to:",
    sprintf("results/single_subject_ID_%02d_parameter_tuning_absolute.png", demo_id), "\n")
cat("Saved normalized tuning plot to:",
    sprintf("results/single_subject_ID_%02d_parameter_tuning_normalized.png", demo_id), "\n")