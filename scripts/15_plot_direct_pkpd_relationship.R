# 15_plot_direct_pkpd_relationship.R
# Plot direct PK-PD concentration-effect relationships using matched dataset

library(ggplot2)

# Load time-matched PK-PD dataset
pkpd_df <- read.csv("data/derived/warfarin_pkpd_matched.csv")

# Keep only rows with matched PK concentration
pkpd_plot_df <- subset(pkpd_df, !is.na(pk_conc_matched))

# Print basic info
cat("Number of matched PK-PD rows used for plotting:", nrow(pkpd_plot_df), "\n")

# Create results folder if needed
dir.create("results", showWarnings = FALSE)

# 1. Matched concentration vs absolute PCA
p1 <- ggplot(pkpd_plot_df, aes(x = pk_conc_matched, y = dv)) +
  geom_point(alpha = 0.7, size = 2) +
  geom_smooth(method = "loess", se = FALSE) +
  labs(
    title = "Direct PK-PD Relationship: Matched Concentration vs PCA",
    x = "Matched PK Concentration",
    y = "PCA response"
  ) +
  theme_minimal()

ggsave("results/direct_pkpd_conc_vs_pca.png", plot = p1, width = 7, height = 5)

# 2. Matched concentration vs normalized PCA
p2 <- ggplot(pkpd_plot_df, aes(x = pk_conc_matched, y = pca_ratio)) +
  geom_point(alpha = 0.7, size = 2) +
  geom_smooth(method = "loess", se = FALSE) +
  labs(
    title = "Direct PK-PD Relationship: Matched Concentration vs Normalized PCA",
    x = "Matched PK Concentration",
    y = "PCA / Baseline PCA"
  ) +
  theme_minimal()

ggsave("results/direct_pkpd_conc_vs_pca_ratio.png", plot = p2, width = 7, height = 5)

# 3. Matched concentration vs PCA by subject
p3 <- ggplot(pkpd_plot_df, aes(x = pk_conc_matched, y = dv, color = factor(id))) +
  geom_point(alpha = 0.8, size = 2) +
  labs(
    title = "Direct PK-PD Relationship by Subject",
    x = "Matched PK Concentration",
    y = "PCA response",
    color = "Subject ID"
  ) +
  theme_minimal() +
  theme(legend.position = "none")

ggsave("results/direct_pkpd_conc_vs_pca_by_subject.png", plot = p3, width = 7, height = 5)

# Print plots
print(p1)
print(p2)
print(p3)

cat("Saved direct PK-PD relationship plots to results/ folder\n")