# 08_compare_pk_models.R
# Compare PK model candidates and save a model comparison table

# Create model comparison table manually based on completed runs

model_comparison <- data.frame(
  model_id = c("04", "05", "06"),
  model_name = c(
    "base_pk_model_add",
    "refined_base_pk_model_add_bobyqa",
    "base_pk_model_prop_bobyqa"
  ),
  structure = c(
    "1-comp oral, 1st-order absorption/elimination",
    "1-comp oral, 1st-order absorption/elimination",
    "1-comp oral, 1st-order absorption/elimination"
  ),
  error_model = c(
    "additive",
    "additive",
    "proportional"
  ),
  optimizer = c(
    "default FOCEi outer optimizer",
    "FOCEi + bobyqa",
    "FOCEi + bobyqa"
  ),
  objf = c(
    439.6604,
    439.5093,
    474.4905
  ),
  aic = c(
    914.9676,
    914.8165,
    949.7977
  ),
  bic = c(
    939.6457,
    939.4946,
    974.4759
  ),
  ka = c(
    0.595,
    0.580,
    0.600
  ),
  cl = c(
    0.135,
    0.135,
    0.136
  ),
  v = c(
    7.74,
    7.71,
    8.16
  ),
  ka_rse = c(
    41.2,
    40.6,
    17.9
  ),
  cl_rse = c(
    1.9,
    1.98,
    1.23
  ),
  v_rse = c(
    1.59,
    1.98,
    0.932
  ),
  ka_shrinkage = c(
    42.8,
    44.1,
    50.1
  ),
  cl_shrinkage = c(
    5.54,
    5.26,
    3.33
  ),
  v_shrinkage = c(
    12.7,
    12.0,
    21.7
  ),
  convergence_note = c(
    "false convergence (8)",
    "ran successfully; similar estimates to 04",
    "ran successfully; improved ka precision"
  ),
  key_comment = c(
    "Base model ran, but ka was unstable and convergence warning remained",
    "Changing optimizer did not materially improve model stability",
    "Proportional error substantially improved ka precision despite higher information criteria; preferred as current practical base model based on parameter behavior and GOF"
  ),
  stringsAsFactors = FALSE
)

# Create results folder if needed
dir.create("results", showWarnings = FALSE)

# Save CSV
write.csv(
  model_comparison,
  "results/pk_model_comparison.csv",
  row.names = FALSE
)

# Print table
print(model_comparison)

cat("PK model comparison table saved to results/pk_model_comparison.csv\n")