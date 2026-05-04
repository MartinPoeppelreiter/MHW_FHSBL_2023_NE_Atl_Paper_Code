library(argoFloats)
library(dplyr)

# 1. Define your parameters
start_date <- as.Date("2018-01-01")
end_date   <- as.Date("2022-12-31")
date_sequence <- seq(start_date, end_date, by = "day")

lonlim <- c(-180, 180)
latlim <- c(-90, 90)

# 2. Get/Subset Index (Spatial subsetting first is faster)
my_argo_data_directory <- "C:/Thesis/Argo/library_data"
local_index <- getIndex(destdir = my_argo_data_directory)
indexRectangle <- subset(local_index, rectangle = list(longitude = lonlim, latitude = latlim))

# 3. Efficient Extraction Loop
all_argo_coords <- lapply(date_sequence, function(current_date) {
  
  # Subset by one specific day
  day_from <- as.character(current_date)
  day_to   <- as.character(current_date + 1)
  
  day_index <- subset(indexRectangle, time = list(from = day_from, to = day_to))
  
  # Only proceed if profiles exist for that day
  if (length(day_index[["ID"]]) > 0) {
    # Extract metadata without downloading/reading full NetCDF profiles for speed
    # Note: indexRectangle@data already contains lon/lat/date/ID!
    coords <- data.frame(
      date      = current_date,
      longitude = day_index[["longitude"]],
      latitude  = day_index[["latitude"]],
      profile_id = day_index[["ID"]]
    )
    return(coords)
  }
  return(NULL)
})

# 4. Combine and Save to RDS
final_df <- bind_rows(all_argo_coords)

# Save as an RDS file
saveRDS(final_df, "C:/Thesis/Argo/argo_5year_subset.rds")