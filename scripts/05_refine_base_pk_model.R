# 05_refine_base_pk_model.R
# Refine base one-compartment oral PK model using bobyqa optimizer

library(nlmixr2)
library(rxode2)

# Load prepared PK dataset
pk_df <- read.csv("data/derived/warfarin_pk.csv")

# Define one-compartment oral PK model
one_comp_pk <- function() {
  ini({
    tka <- log(0.6)      # typical ka
    tcl <- log(0.135)    # typical clearance
    tv  <- log(7.74)     # typical volume

    eta.ka ~ 0.1
    eta.cl ~ 0.1
    eta.v  ~ 0.1

    add.err <- 1.05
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

# Fit refined model with bobyqa outer optimizer
fit_one_comp_bobyqa <- nlmixr2(
  one_comp_pk,
  pk_df,
  est = "focei",
  control = foceiControl(
    print = 5,
    outerOpt = "bobyqa"
  )
)

# Print results
print(fit_one_comp_bobyqa)

# Save model summary
sink("results/refined_base_pk_model_bobyqa_summary.txt")
print(fit_one_comp_bobyqa)
sink()

cat("Refined base PK model fit complete.\n")
cat("Model summary saved to results/refined_base_pk_model_bobyqa_summary.txt\n")