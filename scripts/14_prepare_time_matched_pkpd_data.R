# 14_prepare_time_matched_pkpd_data.R
# Prepare time-matched PK-PD dataset using linear interpolation of PK concentrations

# Load prepared datasets
pk_df <- read.csv("data/derived/warfarin_pk.csv")
pd_df <- read.csv("data/derived/warfarin_pd.csv")

# Sort data
pk_df <- pk_df[order(pk_df$id, pk_df$time), ]
pd_df <- pd_df[order(pd_df$id, pd_df$time), ]

# Helper function: linear interpolation
interp_pk <- function(pk_time, pk_conc, target_time) {
  # exact match
  if (target_time %in% pk_time) {
    return(pk_conc[which(pk_time == target_time)][1])
  }
  
  # if outside range, return NA
  if (target_time < min(pk_time) || target_time > max(pk_time)) {
    return(NA)
  }
  
  # find interval
  idx_right <- which(pk_time > target_time)[1]
  idx_left <- idx_right - 1
  
  t1 <- pk_time[idx_left]
  t2 <- pk_time[idx_right]
  c1 <- pk_conc[idx_left]
  c2 <- pk_conc[idx_right]
  
  # linear interpolation
  conc_interp <- c1 + (c2 - c1) * (target_time - t1) / (t2 - t1)
  return(conc_interp)
}

# Match PK concentration to each PD row by subject and time
matched_list <- lapply(split(pd_df, pd_df$id), function(pd_sub) {
  sid <- unique(pd_sub$id)
  pk_sub <- pk_df[pk_df$id == sid, ]
  
  pd_sub$pk_conc_matched <- sapply(pd_sub$time, function(tt) {
    interp_pk(pk_sub$time, pk_sub$dv, tt)
  })
  
  return(pd_sub)
})

pkpd_matched_df <- do.call(rbind, matched_list)
row.names(pkpd_matched_df) <- NULL

# Add normalized PD
pkpd_matched_df$baseline_pca <- ave(pkpd_matched_df$dv, pkpd_matched_df$id, FUN = function(x) x[1])
pkpd_matched_df$pca_ratio <- pkpd_matched_df$dv / pkpd_matched_df$baseline_pca

# Print first rows
print(head(pkpd_matched_df, 15))

# Missing matched PK concentrations
cat("Missing matched PK concentrations:\n")
print(sum(is.na(pkpd_matched_df$pk_conc_matched)))

# Create folders if needed
dir.create("data", showWarnings = FALSE)
dir.create("data/derived", showWarnings = FALSE)
dir.create("results", showWarnings = FALSE)

# Save matched dataset
write.csv(pkpd_matched_df, "data/derived/warfarin_pkpd_matched.csv", row.names = FALSE)

cat("Saved time-matched PK-PD dataset to data/derived/warfarin_pkpd_matched.csv\n")