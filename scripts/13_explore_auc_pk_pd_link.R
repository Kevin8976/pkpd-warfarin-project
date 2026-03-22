# 13_explore_auc_pk_pd_link.R
# Exploratory PK-PD linking using AUC proxy for warfarin project

library(ggplot2)

# Load prepared PK and PD datasets
pk_df <- read.csv("data/derived/warfarin_pk.csv")
pd_df <- read.csv("data/derived/warfarin_pd.csv")

# Sort data
pk_df <- pk_df[order(pk_df$id, pk_df$time), ]
pd_df <- pd_df[order(pd_df$id, pd_df$time), ]


# Helper function: trapezoidal AUC
calc_auc_trapezoid <- function(time, conc) {
  n <- length(time)
  auc <- 0
  for (i in 2:n) {
    dt <- time[i] - time[i - 1]
    auc <- auc + (conc[i] + conc[i - 1]) / 2 * dt
  }
  return(auc)
}


# Subject-level PK summary

# Cmax per subject
pk_cmax <- aggregate(dv ~ id, data = pk_df, max)
colnames(pk_cmax)[2] <- "cmax"

# AUC proxy per subject
pk_auc_df <- do.call(rbind, lapply(split(pk_df, pk_df$id), function(df) {
  data.frame(
    id = unique(df$id),
    auc_proxy = calc_auc_trapezoid(df$time, df$dv)
  )
}))

# -----------------------------
# Subject-level PD summary
# -----------------------------

# Minimum PCA per subject
pd_min <- aggregate(dv ~ id, data = pd_df, min)
colnames(pd_min)[2] <- "min_pca"

# Time of minimum PCA
pd_tmin_df <- do.call(rbind, lapply(split(pd_df, pd_df$id), function(df) {
  df_min <- df[which.min(df$dv), ]
  data.frame(id = df_min$id, t_min_pca = df_min$time)
}))

# Baseline PCA
pd_baseline <- do.call(rbind, lapply(split(pd_df, pd_df$id), function(df) {
  df0 <- df[1, ]
  data.frame(id = df0$id, baseline_pca = df0$dv)
}))

# Merge PD summary
pd_summary <- merge(pd_min, pd_tmin_df, by = "id")
pd_summary <- merge(pd_summary, pd_baseline, by = "id")

# Normalized minimum PCA
pd_summary$pca_ratio_min <- pd_summary$min_pca / pd_summary$baseline_pca

# -----------------------------
# Merge PK and PD summaries
# -----------------------------
subject_auc_link <- merge(pk_cmax, pk_auc_df, by = "id")
subject_auc_link <- merge(subject_auc_link, pd_summary, by = "id")

# Print summary
print(subject_auc_link)

# Create results folder if needed
dir.create("results", showWarnings = FALSE)

# Save summary
write.csv(subject_auc_link, "results/pk_pd_auc_link_summary.csv", row.names = FALSE)

# -----------------------------
# Plot 1: AUC proxy vs Minimum PCA
# -----------------------------
p1 <- ggplot(subject_auc_link, aes(x = auc_proxy, y = min_pca)) +
  geom_point(size = 2, alpha = 0.7) +
  geom_smooth(method = "lm", se = FALSE) +
  labs(
    title = "PK-PD Link: AUC Proxy vs Minimum PCA",
    x = "AUC Proxy",
    y = "Minimum PCA response"
  ) +
  theme_minimal()

ggsave("results/pkpd_auc_vs_minpca.png", plot = p1, width = 7, height = 5)

# -----------------------------
# Plot 2: AUC proxy vs Normalized Minimum PCA
# -----------------------------
p2 <- ggplot(subject_auc_link, aes(x = auc_proxy, y = pca_ratio_min)) +
  geom_point(size = 2, alpha = 0.7) +
  geom_smooth(method = "lm", se = FALSE) +
  labs(
    title = "PK-PD Link: AUC Proxy vs Normalized Minimum PCA",
    x = "AUC Proxy",
    y = "Minimum PCA / Baseline PCA"
  ) +
  theme_minimal()

ggsave("results/pkpd_auc_vs_minpca_ratio.png", plot = p2, width = 7, height = 5)

# Print plots
print(p1)
print(p2)

cat("Saved AUC-based PK-PD summary to results/pk_pd_auc_link_summary.csv\n")
cat("Saved AUC-based PK-PD plots to results/ folder\n")