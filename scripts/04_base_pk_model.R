# 04_base_pk_model.R
# Base one-compartment oral PK model for warfarin

library(nlmixr2)
library(rxode2)

# Load prepared PK dataset
pk_df <- read.csv("data/derived/warfarin_pk.csv")

# Define one-compartment oral PK model
one_comp_pk <- function() {
  ini({
    tka <- log(1)      # typical ka
    tcl <- log(0.1)    # typical clearance
    tv  <- log(10)     # typical volume

    eta.ka ~ 0.1
    eta.cl ~ 0.1
    eta.v  ~ 0.1

    add.err <- 0.5
  })
  model({
    ka <- exp(tka + eta.ka)
    cl <- exp(tcl + eta.cl)
    v  <- exp(tv + eta.v)

    d/dt(depot) = -ka * depot
    d/dt(central) = ka * depot - (cl / v) * central

    cp = central / v
    cp ~ add(add.err)
  })
}

# Fit model
fit_one_comp <- nlmixr2(
  one_comp_pk,
  pk_df,
  est = "focei",
  control = foceiControl(print = 5)
)

# Print results
print(fit_one_comp)

# Save fit object summary
sink("results/base_pk_model_summary.txt")
print(fit_one_comp)
sink()

cat("Base PK model fit complete.\n")
cat("Model summary saved to results/base_pk_model_summary.txt\n")