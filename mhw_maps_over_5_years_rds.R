library(arrow)
library(dplyr)

# 1. Define the directory
input_dir <- "C:/Thesis/5_Years_MHW_Maps_2018_2022/"
output_file <- paste0(input_dir, "5_Years_MHW_Maps_2018_2022_combined_data.rds")

# 2. Explicitly list ONLY the CSV files
# pattern = "\\.csv$" ensures we don't grab the parquet or rds files
csv_files <- list.files(input_dir, pattern = "\\.csv$", full.names = TRUE)

# 3. Open the dataset using only that list
ds <- open_dataset(csv_files, format = "csv")

# 4. Collect and save
# Note: If this step freezes, your computer's RAM is likely full.
combined_data <- ds %>% collect()
saveRDS(combined_data, file = output_file)

print("Process complete! Combined data saved to .rds")
