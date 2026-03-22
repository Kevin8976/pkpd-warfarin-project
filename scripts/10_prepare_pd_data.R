# 10_prepare_pd_data.R
# Prepare PD-only dataset for warfarin project

library(nlmixr2data)

# Load original dataset
data("warfarin")

# Keep PD-related rows only
# dvid == "pca" corresponds to PD response
pd_df <- subset(warfarin, dvid == "pca")

# Print first rows
print(head(pd_df, 10))

# Basic structure
str(pd_df)

# Count unique subjects
cat("Number of PD subjects:", length(unique(pd_df$id)), "\n")

# Count rows
cat("Number of PD rows:", nrow(pd_df), "\n")

# Check observations per subject
pd_obs_count <- aggregate(dv ~ id, data = pd_df, length)
colnames(pd_obs_count)[2] <- "n_pd_obs"

# Check baseline value at first PD time per subject
pd_baseline <- aggregate(dv ~ id, data = pd_df, function(x) x[1])
colnames(pd_baseline)[2] <- "baseline_pd"

# Merge summary
pd_summary <- merge(pd_obs_count, pd_baseline, by = "id")

# Print first rows of summary
print(head(pd_summary, 10))

# Missing values
cat("Missing values in PD dataset:\n")
print(colSums(is.na(pd_df)))

# Sort data
pd_df <- pd_df[order(pd_df$id, pd_df$time), ]

# Create folders if needed
dir.create("data", showWarnings = FALSE)
dir.create("data/derived", showWarnings = FALSE)
dir.create("results", showWarnings = FALSE)

# Save PD dataset
write.csv(pd_df, "data/derived/warfarin_pd.csv", row.names = FALSE)

# Save PD summary
write.csv(pd_summary, "results/pd_subject_summary.csv", row.names = FALSE)

cat("Saved PD dataset to data/derived/warfarin_pd.csv\n")
cat("Saved PD summary to results/pd_subject_summary.csv\n")