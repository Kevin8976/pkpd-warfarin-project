# 16_effect_compartment_concept_and_simulation.R
# Conceptual simulation of effect compartment behavior

library(ggplot2)

# Create a simple time grid
time <- seq(0, 48, by = 0.5)

# Simulate a simple PK-like concentration curve
# rising then falling
C <- 12 * (exp(-0.08 * time) - exp(-1.2 * time))
C[C < 0] <- 0

# Effect compartment simulation
simulate_ce <- function(time, C, ke0) {
  Ce <- numeric(length(time))
  Ce[1] <- 0
  
  for (i in 2:length(time)) {
    dt <- time[i] - time[i - 1]
    dCe <- ke0 * (C[i - 1] - Ce[i - 1])
    Ce[i] <- Ce[i - 1] + dCe * dt
  }
  
  return(Ce)
}

# Simulate Ce for different ke0 values
Ce_fast <- simulate_ce(time, C, ke0 = 1.0)
Ce_mid  <- simulate_ce(time, C, ke0 = 0.3)
Ce_slow <- simulate_ce(time, C, ke0 = 0.1)

# Put into data frame for plotting
sim_df <- data.frame(
  time = rep(time, 4),
  value = c(C, Ce_fast, Ce_mid, Ce_slow),
  curve = factor(
    c(
      rep("Plasma concentration C(t)", length(time)),
      rep("Effect-site concentration Ce(t), ke0 = 1.0", length(time)),
      rep("Effect-site concentration Ce(t), ke0 = 0.3", length(time)),
      rep("Effect-site concentration Ce(t), ke0 = 0.1", length(time))
    )
  )
)

# Plot
p <- ggplot(sim_df, aes(x = time, y = value, color = curve)) +
  geom_line(size = 1.1) +
  labs(
    title = "Effect Compartment Concept Simulation",
    x = "Time",
    y = "Concentration / Effect-site Concentration",
    color = "Curve"
  ) +
  theme_minimal()

# Create results folder if needed
dir.create("results", showWarnings = FALSE)

# Save plot
ggsave("results/effect_compartment_concept_simulation.png", plot = p, width = 9, height = 6)

# Print plot
print(p)

cat("Saved effect compartment concept plot to results/effect_compartment_concept_simulation.png\n")