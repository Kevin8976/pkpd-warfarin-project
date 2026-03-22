# 01_load_and_check_data.R
# Load and inspect warfarin dataset

library(nlmixr2data)

# Load dataset
data("warfarin")

# Show first rows
print(head(warfarin, 10))

# Check structure
str(warfarin)

# Summary
summary(warfarin)

# Check unique observation types
print(unique(warfarin$dvid))

# Check number of subjects
cat("Number of unique subjects:", length(unique(warfarin$id)), "\n")

# Save a project copy
write.csv(warfarin, "data/derived/warfarin.csv", row.names = FALSE)