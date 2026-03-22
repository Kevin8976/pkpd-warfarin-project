# 12_explore_pk_pd_link.R
# Simple exploratory PK-PD linking analysis for warfarin project

library(ggplot2)

# Load prepared PK and PD datasets
pk_df <- read.csv("data/derived/warfarin_pk.csv")
pd_df <- read.csv("data/derived/warfarin_pd.csv")

# Sort data
pk_df <- pk_df[order(pk_df$id, pk_df$time), ]
pd_df <- pd_df[order(pd_df$id, pd_df$time), ]

# -----------------------------
# Subject-level PK summary
# -----------------------------

# Cmax per subject
pk_cmax <- aggregate(dv ~ id, data = pk_df, max)
colnames(pk_cmax)[2] <- "cmax"

# Tmax per subject
pk_tmax <- aggregate(cbind(time, dv) ~ id, data = pk_df, function(x) x[which.max(x)])
# aggregate() above is awkward for paired extraction, so do it manually
pk_tmax_df <- do.call(rbind, lapply(split(pk_df, pk_df$id), function(df) {
  df_max <- df[which.max(df$dv), ]
  data.frame(id = df_max$id, tmax = df_max$time)
}))

# -----------------------------
# Subject-level PD summary
# -----------------------------

# Minimum PCA per subject
pd_min <- aggregate(dv ~ id, data = pd_df, min)
colnames(pd_min)[2] <- "min_pca"

# Time of minimum PCA per subject
pd_tmin_df <- do.call(rbind, lapply(split(pd_df, pd_df$id), function(df) {
  df_min <- df[which.min(df$dv), ]
  data.frame(id = df_min$id, t_min_pca = df_min$time)
}))

# Baseline PCA per subject
pd_baseline <- do.call(rbind, lapply(split(pd_df, pd_df$id), function(df) {
  df0 <- df[1, ]
  data.frame(id = df0$id, baseline_pca = df0$dv)
}))

# Merge PD summaries
pd_summary <- merge(pd_min, pd_tmin_df, by = "id")
pd_summary <- merge(pd_summary, pd_baseline, by = "id")

# Normalized minimum PCA
pd_summary$pca_ratio_min <- pd_summary$min_pca / pd_summary$baseline_pca

# -----------------------------
# Merge PK and PD summaries
# -----------------------------
subject_link <- merge(pk_cmax, pk_tmax_df, by = "id")
subject_link <- merge(subject_link, pd_summary, by = "id")

# Print table
print(subject_link)

# Create results folder if needed
dir.create("results", showWarnings = FALSE)

# Save subject-level summary
write.csv(subject_link, "results/pk_pd_subject_link_summary.csv", row.names = FALSE)

# -----------------------------
# Plot 1: Cmax vs Minimum PCA
# -----------------------------
p1 <- ggplot(subject_link, aes(x = cmax, y = min_pca)) +
  geom_point(size = 2, alpha = 0.7) +
  geom_smooth(method = "lm", se = FALSE) +
  labs(
    title = "PK-PD Link: Cmax vs Minimum PCA",
    x = "Cmax",
    y = "Minimum PCA response"
  ) +
  theme_minimal()

ggsave("results/pkpd_cmax_vs_minpca.png", plot = p1, width = 7, height = 5)

# -----------------------------
# Plot 2: Cmax vs Normalized Minimum PCA
# -----------------------------
p2 <- ggplot(subject_link, aes(x = cmax, y = pca_ratio_min)) +
  geom_point(size = 2, alpha = 0.7) +
  geom_smooth(method = "lm", se = FALSE) +
  labs(
    title = "PK-PD Link: Cmax vs Normalized Minimum PCA",
    x = "Cmax",
    y = "Minimum PCA / Baseline PCA"
  ) +
  theme_minimal()

ggsave("results/pkpd_cmax_vs_minpca_ratio.png", plot = p2, width = 7, height = 5)

# Print plots
print(p1)
print(p2)

cat("Saved PK-PD subject link summary to results/pk_pd_subject_link_summary.csv\n")
cat("Saved PK-PD exploratory plots to results/ folder\n")