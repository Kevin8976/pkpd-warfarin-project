# 02_plot_warfarin_data.R
# Plot PK/PD data for warfarin project

library(ggplot2)
library(nlmixr2data)

# Load data
data("warfarin")

# Split PK and PD
pk_data <- subset(warfarin, dvid == "cp" & evid == 0)
pd_data <- subset(warfarin, dvid == "pca" & evid == 0)

# Make sure results folder exists
dir.create("results", showWarnings = FALSE)

# 1. PK concentration-time scatter plot
p1 <- ggplot(pk_data, aes(x = time, y = dv)) +
  geom_point(alpha = 0.7) +
  labs(
    title = "Warfarin PK Data: Plasma Concentration vs Time",
    x = "Time",
    y = "Concentration (dv)"
  ) +
  theme_minimal()

ggsave("results/pk_scatter.png", plot = p1, width = 8, height = 5)

# 2. PD response-time scatter plot
p2 <- ggplot(pd_data, aes(x = time, y = dv)) +
  geom_point(alpha = 0.7) +
  labs(
    title = "Warfarin PD Data: PCA Response vs Time",
    x = "Time",
    y = "PCA response (dv)"
  ) +
  theme_minimal()

ggsave("results/pd_scatter.png", plot = p2, width = 8, height = 5)

# 3. PK spaghetti plot by subject
p3 <- ggplot(pk_data, aes(x = time, y = dv, group = id)) +
  geom_line(alpha = 0.4) +
  geom_point(alpha = 0.5, size = 1) +
  labs(
    title = "Warfarin PK Spaghetti Plot by Subject",
    x = "Time",
    y = "Concentration (dv)"
  ) +
  theme_minimal()

ggsave("results/pk_spaghetti.png", plot = p3, width = 8, height = 5)

# 4. PK semi-log plot
p4 <- ggplot(pk_data, aes(x = time, y = dv, group = id)) +
  geom_line(alpha = 0.4) +
  geom_point(alpha = 0.5, size = 1) +
  scale_y_log10() +
  labs(
    title = "Warfarin PK Semi-log Plot",
    x = "Time",
    y = "Concentration (log scale)"
  ) +
  theme_minimal()

ggsave("results/pk_semilog.png", plot = p4, width = 8, height = 5)

print(p1)
print(p2)
print(p3)
print(p4)

cat("Plots saved in results/ folder\n")