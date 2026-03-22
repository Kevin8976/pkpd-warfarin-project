# 11_plot_pd_data.R
# Exploratory plots for warfarin PD data

library(ggplot2)

# Load prepared PD dataset
pd_df <- read.csv("data/derived/warfarin_pd.csv")

# Sort data
pd_df <- pd_df[order(pd_df$id, pd_df$time), ]

# Create results folder if needed
dir.create("results", showWarnings = FALSE)

# 1. PD scatter plot
p1 <- ggplot(pd_df, aes(x = time, y = dv)) +
  geom_point(alpha = 0.6) +
  labs(
    title = "Warfarin PD Data: PCA Response vs Time",
    x = "Time",
    y = "PCA response (dv)"
  ) +
  theme_minimal()

ggsave("results/pd_scatter.png", plot = p1, width = 7, height = 5)

# 2. PD spaghetti plot by subject
p2 <- ggplot(pd_df, aes(x = time, y = dv, group = factor(id))) +
  geom_line(alpha = 0.5) +
  geom_point(alpha = 0.6, size = 1.5) +
  labs(
    title = "Warfarin PD Spaghetti Plot by Subject",
    x = "Time",
    y = "PCA response (dv)"
  ) +
  theme_minimal()

ggsave("results/pd_spaghetti.png", plot = p2, width = 7, height = 5)

# 3. Baseline PD distribution
baseline_df <- pd_df[!duplicated(pd_df$id), c("id", "dv")]
colnames(baseline_df)[2] <- "baseline_pd"

p3 <- ggplot(baseline_df, aes(x = baseline_pd)) +
  geom_histogram(binwidth = 10, alpha = 0.7, boundary = 0) +
  labs(
    title = "Baseline PD Distribution",
    x = "Baseline PCA response",
    y = "Count"
  ) +
  theme_minimal()

ggsave("results/pd_baseline_histogram.png", plot = p3, width = 7, height = 5)

# 4. Normalize PD to individual baseline
pd_df$baseline_pd <- ave(pd_df$dv, pd_df$id, FUN = function(x) x[1])
pd_df$dv_ratio <- pd_df$dv / pd_df$baseline_pd

p4 <- ggplot(pd_df, aes(x = time, y = dv_ratio, group = factor(id))) +
  geom_line(alpha = 0.5) +
  geom_point(alpha = 0.6, size = 1.5) +
  labs(
    title = "Normalized PD Response by Subject",
    x = "Time",
    y = "PD / Baseline PD"
  ) +
  theme_minimal()

ggsave("results/pd_normalized_spaghetti.png", plot = p4, width = 7, height = 5)

# Print plots
print(p1)
print(p2)
print(p3)
print(p4)

cat("Saved PD plots to results/ folder\n")