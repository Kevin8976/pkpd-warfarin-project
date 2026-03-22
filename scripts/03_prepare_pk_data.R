# 03_prepare_pk_data.R
# Prepare PK-only dataset for base PK model development

library(nlmixr2data)

# Load data
data("warfarin")

# Keep PK-related rows only:
# - dvid == "cp" means plasma concentration
# - keep both dosing rows (evid == 1) and observation rows (evid == 0)
pk_df <- subset(warfarin, dvid == "cp")

# Check dimensions
cat("PK dataset dimensions:", dim(pk_df), "\n")

# Count unique subjects
cat("Number of PK subjects:", length(unique(pk_df$id)), "\n")

# Count rows by event type
cat("Rows with evid == 1 (dose events):", sum(pk_df$evid == 1), "\n")
cat("Rows with evid == 0 (observations):", sum(pk_df$evid == 0), "\n")

# Check observations per subject
obs_count <- aggregate(evid ~ id, data = pk_df, function(x) sum(x == 0))
colnames(obs_count)[2] <- "n_obs"

# Check dose events per subject
dose_count <- aggregate(evid ~ id, data = pk_df, function(x) sum(x == 1))
colnames(dose_count)[2] <- "n_dose"

# Merge summary table
subject_summary <- merge(obs_count, dose_count, by = "id")

# Print first rows
print(head(subject_summary, 10))

# Check missing values
cat("Missing values in PK dataset:\n")
print(colSums(is.na(pk_df)))

# Sort data by subject and time
pk_df <- pk_df[order(pk_df$id, pk_df$time, pk_df$evid), ]

# Create output folders if needed
dir.create("data", showWarnings = FALSE)
dir.create("data/derived", showWarnings = FALSE)
dir.create("results", showWarnings = FALSE)

# Save clean PK dataset
write.csv(pk_df, "data/derived/warfarin_pk.csv", row.names = FALSE)

# Save subject summary
write.csv(subject_summary, "results/pk_subject_summary.csv", row.names = FALSE)

cat("Saved PK dataset to data/derived/warfarin_pk.csv\n")
cat("Saved subject summary to results/pk_subject_summary.csv\n")