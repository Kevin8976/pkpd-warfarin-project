# 19_explore_effect_site_pkpd_relationship.R
# Exploratory effect-site concentration (Ce) vs PD relationship analysis

library(ggplot2)

# Load prepared datasets
pk_df <- read.csv("data/derived/warfarin_pk.csv")
pd_df <- read.csv("data/derived/warfarin_pd.csv")

# Sort data
pk_df <- pk_df[order(pk_df$id, pk_df$time), ]
pd_df <- pd_df[order(pd_df$id, pd_df$time), ]


# Helper function: simulate Ce(t)
simulate_ce_subject <- function(time, conc, ke0) {
  Ce <- numeric(length(time))
  Ce[1] <- 0
  conc[conc < 0] <- 0
  
  for (i in 2:length(time)) {
    dt <- time[i] - time[i - 1]
    Ce[i] <- Ce[i - 1] * exp(-ke0 * dt) + conc[i - 1] * (1 - exp(-ke0 * dt))
  }
  
  Ce[Ce < 0] <- 0
  return(Ce)
}


# Helper function: linear interpolation
interp_value <- function(x_time, x_value, target_time) {
  if (target_time %in% x_time) {
    return(x_value[which(x_time == target_time)][1])
  }
  
  if (target_time < min(x_time) || target_time > max(x_time)) {
    return(NA)
  }
  
  idx_right <- which(x_time > target_time)[1]
  idx_left <- idx_right - 1
  
  t1 <- x_time[idx_left]
  t2 <- x_time[idx_right]
  v1 <- x_value[idx_left]
  v2 <- x_value[idx_right]
  
  v_interp <- v1 + (v2 - v1) * (target_time - t1) / (t2 - t1)
  return(v_interp)
}


# Generate Ce trajectories for each subject
pk_with_ce_list <- lapply(split(pk_df, pk_df$id), function(df) {
  df <- df[order(df$time), ]
  
  df$Ce_ke0_1.0 <- simulate_ce_subject(df$time, df$dv, ke0 = 1.0)
  df$Ce_ke0_0.3 <- simulate_ce_subject(df$time, df$dv, ke0 = 0.3)
  df$Ce_ke0_0.1 <- simulate_ce_subject(df$time, df$dv, ke0 = 0.1)
  
  return(df)
})

pk_ce_df <- do.call(rbind, pk_with_ce_list)
row.names(pk_ce_df) <- NULL

# -----------------------------------
# Match Ce to PD time points
# -----------------------------------
matched_ce_list <- lapply(split(pd_df, pd_df$id), function(pd_sub) {
  sid <- unique(pd_sub$id)
  pk_sub <- pk_ce_df[pk_ce_df$id == sid, ]
  
  pd_sub$Ce_matched_ke0_1.0 <- sapply(pd_sub$time, function(tt) {
    interp_value(pk_sub$time, pk_sub$Ce_ke0_1.0, tt)
  })
  
  pd_sub$Ce_matched_ke0_0.3 <- sapply(pd_sub$time, function(tt) {
    interp_value(pk_sub$time, pk_sub$Ce_ke0_0.3, tt)
  })
  
  pd_sub$Ce_matched_ke0_0.1 <- sapply(pd_sub$time, function(tt) {
    interp_value(pk_sub$time, pk_sub$Ce_ke0_0.1, tt)
  })
  
  return(pd_sub)
})

pd_ce_df <- do.call(rbind, matched_ce_list)
row.names(pd_ce_df) <- NULL

# Add baseline-normalized PD
pd_ce_df$baseline_pca <- ave(pd_ce_df$dv, pd_ce_df$id, FUN = function(x) x[1])
pd_ce_df$pca_ratio <- pd_ce_df$dv / pd_ce_df$baseline_pca

# Print first rows
print(head(pd_ce_df, 15))

# Count missing values
cat("Missing Ce matches (ke0 = 1.0):", sum(is.na(pd_ce_df$Ce_matched_ke0_1.0)), "\n")
cat("Missing Ce matches (ke0 = 0.3):", sum(is.na(pd_ce_df$Ce_matched_ke0_0.3)), "\n")
cat("Missing Ce matches (ke0 = 0.1):", sum(is.na(pd_ce_df$Ce_matched_ke0_0.1)), "\n")

# Save matched dataset
dir.create("data", showWarnings = FALSE)
dir.create("data/derived", showWarnings = FALSE)
dir.create("results", showWarnings = FALSE)

write.csv(pd_ce_df, "data/derived/warfarin_pkpd_effect_site_matched.csv", row.names = FALSE)

# -----------------------------------
# Plot with ke0 = 0.3 as benchmark
# -----------------------------------
plot_df <- subset(pd_ce_df, !is.na(Ce_matched_ke0_0.3))

cat("Rows used for Ce benchmark plots (ke0 = 0.3):", nrow(plot_df), "\n")

# 1. Ce vs absolute PCA
p1 <- ggplot(plot_df, aes(x = Ce_matched_ke0_0.3, y = dv)) +
  geom_point(alpha = 0.7, size = 2) +
  geom_smooth(method = "loess", se = FALSE) +
  labs(
    title = "Effect-Site Benchmark: Ce (ke0 = 0.3) vs PCA",
    x = "Matched Effect-Site Concentration Ce",
    y = "PCA response"
  ) +
  theme_minimal()

ggsave("results/effect_site_ce03_vs_pca.png", plot = p1, width = 7, height = 5)

# 2. Ce vs normalized PCA
p2 <- ggplot(plot_df, aes(x = Ce_matched_ke0_0.3, y = pca_ratio)) +
  geom_point(alpha = 0.7, size = 2) +
  geom_smooth(method = "loess", se = FALSE) +
  labs(
    title = "Effect-Site Benchmark: Ce (ke0 = 0.3) vs Normalized PCA",
    x = "Matched Effect-Site Concentration Ce",
    y = "PCA / Baseline PCA"
  ) +
  theme_minimal()

ggsave("results/effect_site_ce03_vs_pca_ratio.png", plot = p2, width = 7, height = 5)

# Print plots
print(p1)
print(p2)

cat("Saved effect-site matched dataset to data/derived/warfarin_pkpd_effect_site_matched.csv\n")
cat("Saved effect-site benchmark plots to results/ folder\n")