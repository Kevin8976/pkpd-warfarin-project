# 26_prepare_indirect_response_fit_data.R
# Prepare subject-level dataset for indirect-response benchmark / future fitting

# -----------------------------
# 1. Load prepared datasets
# -----------------------------
pk_df <- read.csv("data/derived/warfarin_pk.csv")
pd_df <- read.csv("data/derived/warfarin_pd.csv")

pk_df <- pk_df[order(pk_df$id, pk_df$time), ]
pd_df <- pd_df[order(pd_df$id, pd_df$time), ]

# -----------------------------
# 2. Helper: linear interpolation
# -----------------------------
interp_value <- function(x_time, x_value, target_time) {
  # exact match
  if (target_time %in% x_time) {
    return(x_value[which(x_time == target_time)][1])
  }

  # outside range -> NA
  if (target_time < min(x_time) || target_time > max(x_time)) {
    return(NA)
  }

  idx_right <- which(x_time > target_time)[1]
  idx_left  <- idx_right - 1

  t1 <- x_time[idx_left]
  t2 <- x_time[idx_right]
  v1 <- x_value[idx_left]
  v2 <- x_value[idx_right]

  v_interp <- v1 + (v2 - v1) * (target_time - t1) / (t2 - t1)
  return(v_interp)
}

# -----------------------------
# 3. Match observed PK concentration to each PD row
# -----------------------------
matched_list <- lapply(split(pd_df, pd_df$id), function(pd_sub) {
  sid <- unique(pd_sub$id)
  pk_sub <- pk_df[pk_df$id == sid, ]

  pd_sub$pk_conc_matched <- sapply(pd_sub$time, function(tt) {
    interp_value(pk_sub$time, pk_sub$dv, tt)
  })

  return(pd_sub)
})

fit_df <- do.call(rbind, matched_list)
row.names(fit_df) <- NULL

# -----------------------------
# 4. Add subject-level baseline and normalized PD
# -----------------------------
fit_df$baseline_pca <- ave(fit_df$dv, fit_df$id, FUN = function(x) x[1])
fit_df$pca_ratio    <- fit_df$dv / fit_df$baseline_pca
fit_df$change_from_baseline <- fit_df$dv - fit_df$baseline_pca

# -----------------------------
# 5. Coverage / fitting flags
# -----------------------------
fit_df$supported_by_pk <- !is.na(fit_df$pk_conc_matched)

# usable benchmark rows: PD rows with PK support
fit_df$use_for_indirect_benchmark <- fit_df$supported_by_pk

# -----------------------------
# 6. Subject-level summary
# -----------------------------
subject_summary <- do.call(
  rbind,
  lapply(split(fit_df, fit_df$id), function(df) {
    data.frame(
      id = unique(df$id),
      n_pd_rows = nrow(df),
      n_supported_rows = sum(df$supported_by_pk),
      first_pd_time = min(df$time),
      last_pd_time = max(df$time),
      first_supported_time = ifelse(any(df$supported_by_pk),
                                    min(df$time[df$supported_by_pk]),
                                    NA),
      last_supported_time = ifelse(any(df$supported_by_pk),
                                   max(df$time[df$supported_by_pk]),
                                   NA),
      baseline_pca = df$baseline_pca[1]
    )
  })
)

row.names(subject_summary) <- NULL

# -----------------------------
# 7. Benchmark-ready subset
# -----------------------------
fit_df_benchmark <- subset(fit_df, use_for_indirect_benchmark)

# -----------------------------
# 8. Print checks
# -----------------------------
cat("Full subject-level PD dataset rows:", nrow(fit_df), "\n")
cat("Rows supported by PK coverage:", nrow(fit_df_benchmark), "\n")
cat("Number of subjects:", length(unique(fit_df$id)), "\n")
cat("Rows excluded due to missing matched PK:", sum(!fit_df$supported_by_pk), "\n\n")

cat("First rows of full fit dataset:\n")
print(head(fit_df, 15))

cat("\nSubject-level summary:\n")
print(subject_summary)

cat("\nMissing values in full fit dataset:\n")
print(colSums(is.na(fit_df)))

# -----------------------------
# 9. Save outputs
# -----------------------------
dir.create("data", showWarnings = FALSE)
dir.create("data/derived", showWarnings = FALSE)
dir.create("results", showWarnings = FALSE)

write.csv(
  fit_df,
  "data/derived/warfarin_indirect_response_fit_data_full.csv",
  row.names = FALSE
)

write.csv(
  fit_df_benchmark,
  "data/derived/warfarin_indirect_response_fit_data_benchmark.csv",
  row.names = FALSE
)

write.csv(
  subject_summary,
  "results/warfarin_indirect_response_fit_data_subject_summary.csv",
  row.names = FALSE
)

cat("\nSaved full fit dataset to data/derived/warfarin_indirect_response_fit_data_full.csv\n")
cat("Saved benchmark-ready subset to data/derived/warfarin_indirect_response_fit_data_benchmark.csv\n")
cat("Saved subject summary to results/warfarin_indirect_response_fit_data_subject_summary.csv\n")