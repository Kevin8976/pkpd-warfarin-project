# 30_prepare_subject_level_indirect_response_inputs.R
# Prepare subject-level inputs for V2 indirect-response simulation work

# -----------------------------
# 1. Load benchmark-ready full subject-level dataset
# -----------------------------
fit_df <- read.csv("data/derived/warfarin_indirect_response_fit_data_full.csv")
fit_df <- fit_df[order(fit_df$id, fit_df$time), ]

# -----------------------------
# 2. Add V2-friendly subject labels and timing columns
# -----------------------------
fit_df$subject_label <- sprintf("ID_%02d", fit_df$id)

# time since each subject's first PD row
fit_df$time_since_first_pd <- ave(
  fit_df$time,
  fit_df$id,
  FUN = function(x) x - min(x)
)

# time since baseline row
# for most subjects baseline is first PD row; this keeps naming explicit
fit_df$time_since_baseline <- fit_df$time_since_first_pd

# -----------------------------
# 3. Add subject-level completeness indicators
# -----------------------------
fit_df$n_pd_rows <- ave(fit_df$id, fit_df$id, FUN = length)
fit_df$n_supported_rows <- ave(fit_df$supported_by_pk, fit_df$id, FUN = sum)

fit_df$pk_support_fraction <- fit_df$n_supported_rows / fit_df$n_pd_rows

# whether baseline row exists at time 0
baseline_time_by_subject <- tapply(fit_df$time, fit_df$id, min)
fit_df$has_time0_baseline <- fit_df$id %in% names(baseline_time_by_subject[baseline_time_by_subject == 0])

# -----------------------------
# 4. Define simple eligibility rule for early V2 single-subject modeling
# -----------------------------
# Criteria:
# - baseline available at time 0
# - at least 7 PD rows
# - at least 6 rows supported by matched PK
# - support fraction >= 0.8
fit_df$eligible_for_single_subject_modeling <-
  fit_df$has_time0_baseline &
  fit_df$n_pd_rows >= 7 &
  fit_df$n_supported_rows >= 6 &
  fit_df$pk_support_fraction >= 0.8

# -----------------------------
# 5. Build subject-level summary table
# -----------------------------
subject_summary <- do.call(
  rbind,
  lapply(split(fit_df, fit_df$id), function(df) {
    data.frame(
      id = unique(df$id),
      subject_label = unique(df$subject_label),
      n_pd_rows = unique(df$n_pd_rows),
      n_supported_rows = unique(df$n_supported_rows),
      pk_support_fraction = unique(df$pk_support_fraction),
      first_time = min(df$time),
      last_time = max(df$time),
      baseline_pca = df$baseline_pca[1],
      min_pca = min(df$dv, na.rm = TRUE),
      min_pca_ratio = min(df$pca_ratio, na.rm = TRUE),
      max_pca = max(df$dv, na.rm = TRUE),
      has_time0_baseline = unique(df$has_time0_baseline),
      eligible_for_single_subject_modeling = unique(df$eligible_for_single_subject_modeling)
    )
  })
)

row.names(subject_summary) <- NULL
subject_summary <- subject_summary[order(subject_summary$id), ]

# -----------------------------
# 6. Recommended candidate subjects for first V2 testing
# -----------------------------
candidate_subjects <- subset(
  subject_summary,
  eligible_for_single_subject_modeling == TRUE
)

# rank candidates by:
# - more supported rows first
# - then higher support fraction
# - then lower min_pca_ratio (stronger visible PD signal)
candidate_subjects <- candidate_subjects[
  order(
    -candidate_subjects$n_supported_rows,
    -candidate_subjects$pk_support_fraction,
    candidate_subjects$min_pca_ratio
  ),
]

# -----------------------------
# 7. Print key checks
# -----------------------------
cat("Full subject-level input rows:", nrow(fit_df), "\n")
cat("Number of unique subjects:", length(unique(fit_df$id)), "\n")
cat("Number of eligible subjects for early V2 single-subject modeling:",
    sum(subject_summary$eligible_for_single_subject_modeling), "\n\n")

cat("First rows of V2 subject-level input dataset:\n")
print(head(fit_df, 15))

cat("\nSubject-level summary:\n")
print(subject_summary)

cat("\nRecommended candidate subjects for first V2 testing:\n")
print(candidate_subjects)

cat("\nMissing values in V2 input dataset:\n")
print(colSums(is.na(fit_df)))

# -----------------------------
# 8. Save outputs
# -----------------------------
dir.create("data", showWarnings = FALSE)
dir.create("data/derived", showWarnings = FALSE)
dir.create("results", showWarnings = FALSE)

write.csv(
  fit_df,
  "data/derived/warfarin_subject_level_indirect_response_inputs.csv",
  row.names = FALSE
)

write.csv(
  subject_summary,
  "results/warfarin_subject_level_indirect_response_input_summary.csv",
  row.names = FALSE
)

write.csv(
  candidate_subjects,
  "results/warfarin_v2_candidate_subjects.csv",
  row.names = FALSE
)

cat("\nSaved V2 subject-level input dataset to data/derived/warfarin_subject_level_indirect_response_inputs.csv\n")
cat("Saved subject-level summary to results/warfarin_subject_level_indirect_response_input_summary.csv\n")
cat("Saved recommended candidate subjects to results/warfarin_v2_candidate_subjects.csv\n")