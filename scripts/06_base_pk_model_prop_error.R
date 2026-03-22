# 06_base_pk_model_prop_error.R
# Base one-compartment oral PK model with proportional error

library(nlmixr2)
library(rxode2)

# Load prepared PK dataset
pk_df <- read.csv("data/derived/warfarin_pk.csv")

# Define one-compartment oral PK model
one_comp_pk_prop <- function() {
  ini({
    tka <- log(0.6)       # typical ka
    tcl <- log(0.135)     # typical clearance
    tv  <- log(7.74)      # typical volume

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

# Fit model
fit_one_comp_prop <- nlmixr2(
  one_comp_pk_prop,
  pk_df,
  est = "focei",
  control = foceiControl(
    print = 5,
    outerOpt = "bobyqa"
  )
)

# Print results
print(fit_one_comp_prop)

# Save model summary
sink("results/base_pk_model_prop_error_summary.txt")
print(fit_one_comp_prop)
sink()

cat("Base PK model with proportional error fit complete.\n")
cat("Model summary saved to results/base_pk_model_prop_error_summary.txt\n")