# 07_plot_gof_base_pk_model.R
# GOF plots for base PK model with proportional error

library(nlmixr2)
library(rxode2)
library(ggplot2)

# Load prepared PK dataset
pk_df <- read.csv("data/derived/warfarin_pk.csv")

# Refit the current base model (same as script 06)
one_comp_pk_prop <- function() {
  ini({
    tka <- log(0.6)
    tcl <- log(0.135)
    tv  <- log(7.74)

    eta.ka ~ 0.1
    eta.cl ~ 0.1
    eta.v  ~ 0.1

    prop.err <- 0.2
  })
  model({
    ka <- exp(tka + eta.ka)
    cl <- exp(tcl + eta.cl)
    v  <- exp(tv + eta.v)

    d/dt(depot) = -ka * depot
    d/dt(central) = ka * depot - (cl / v) * central

    cp = central / v
    cp ~ prop(prop.err)
  })
}

fit_one_comp_prop <- nlmixr2(
  one_comp_pk_prop,
  pk_df,
  est = "focei",
  control = foceiControl(
    print = 0,
    outerOpt = "bobyqa"
  )
)

# Extract fit data
fit_data <- as.data.frame(fit_one_comp_prop)

# Keep only observation rows for GOF plots
gof_data <- subset(fit_data, !is.na(DV))

# Create results folder if needed
dir.create("results", showWarnings = FALSE)

# 1. DV vs PRED
p1 <- ggplot(gof_data, aes(x = PRED, y = DV)) +
  geom_point(alpha = 0.6) +
  geom_abline(intercept = 0, slope = 1, color = "red", linetype = "dashed") +
  labs(
    title = "GOF: DV vs PRED",
    x = "Population Prediction (PRED)",
    y = "Observed Concentration (DV)"
  ) +
  theme_minimal()

ggsave("results/gof_dv_vs_pred.png", plot = p1, width = 7, height = 5)

# 2. DV vs IPRED
p2 <- ggplot(gof_data, aes(x = IPRED, y = DV)) +
  geom_point(alpha = 0.6) +
  geom_abline(intercept = 0, slope = 1, color = "red", linetype = "dashed") +
  labs(
    title = "GOF: DV vs IPRED",
    x = "Individual Prediction (IPRED)",
    y = "Observed Concentration (DV)"
  ) +
  theme_minimal()

ggsave("results/gof_dv_vs_ipred.png", plot = p2, width = 7, height = 5)

# 3. WRES vs TIME
p3 <- ggplot(gof_data, aes(x = TIME, y = WRES)) +
  geom_point(alpha = 0.6) +
  geom_hline(yintercept = 0, color = "red", linetype = "dashed") +
  labs(
    title = "GOF: WRES vs TIME",
    x = "Time",
    y = "Weighted Residuals (WRES)"
  ) +
  theme_minimal()

ggsave("results/gof_wres_vs_time.png", plot = p3, width = 7, height = 5)

# 4. WRES vs PRED
p4 <- ggplot(gof_data, aes(x = PRED, y = WRES)) +
  geom_point(alpha = 0.6) +
  geom_hline(yintercept = 0, color = "red", linetype = "dashed") +
  labs(
    title = "GOF: WRES vs PRED",
    x = "Population Prediction (PRED)",
    y = "Weighted Residuals (WRES)"
  ) +
  theme_minimal()

ggsave("results/gof_wres_vs_pred.png", plot = p4, width = 7, height = 5)

print(p1)
print(p2)
print(p3)
print(p4)

cat("GOF plots saved in results/ folder\n")