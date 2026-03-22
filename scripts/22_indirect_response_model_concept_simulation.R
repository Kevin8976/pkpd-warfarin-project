# 22_indirect_response_model_concept_simulation.R
# Conceptual simulation of Indirect Response Model I (inhibition of kin)

library(ggplot2)


# 1. Create a simple PK-like concentration curve
time <- seq(0, 144, by = 0.5)

# Simulated concentration-time curve (oral PK-like shape)
C <- 12 * (exp(-0.05 * time) - exp(-1.0 * time))
C[C < 0] <- 0

# -----------------------------
# 2. Simulate Indirect Response Model I
# dR/dt = kin * (1 - Imax*C/(IC50 + C)) - kout * R
# -----------------------------
simulate_indirect_response <- function(time, C, R0, kout, Imax, IC50) {
  R <- numeric(length(time))
  R[1] <- R0
  
  kin <- R0 * kout
  
  for (i in 2:length(time)) {
    dt <- time[i] - time[i - 1]
    
    inhibition <- Imax * C[i - 1] / (IC50 + C[i - 1])
    dR <- kin * (1 - inhibition) - kout * R[i - 1]
    
    R[i] <- R[i - 1] + dR * dt
  }
  
  return(R)
}

# Candidate parameter set
R0   <- 100
kout <- 0.05
Imax <- 0.9
IC50 <- 4

R <- simulate_indirect_response(
  time = time,
  C = C,
  R0 = R0,
  kout = kout,
  Imax = Imax,
  IC50 = IC50
)

# -----------------------------
# 3. Put data into plotting format
# -----------------------------
sim_df <- rbind(
  data.frame(time = time, value = C, curve = "Plasma concentration C(t)"),
  data.frame(time = time, value = R, curve = "Indirect response R(t)")
)

# -----------------------------
# 4. Plot
# -----------------------------
p <- ggplot(sim_df, aes(x = time, y = value, color = curve)) +
  geom_line(size = 1.2) +
  labs(
    title = "Indirect Response Model I Concept Simulation",
    x = "Time",
    y = "Value",
    color = "Curve"
  ) +
  theme_minimal()

# Create results folder if needed
dir.create("results", showWarnings = FALSE)

# Save plot
ggsave("results/indirect_response_concept_simulation.png", plot = p, width = 9, height = 6)

# Print plot
print(p)

cat("Saved indirect response concept plot to results/indirect_response_concept_simulation.png\n")