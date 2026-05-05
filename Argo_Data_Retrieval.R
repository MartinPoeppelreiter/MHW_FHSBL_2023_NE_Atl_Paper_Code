library(argoFloats)
library(oce)
library(purrr)


#get data

indexAll <- getIndex(dest=r"(A:\Projects\MHW_Paper\Thesis_backup\Thesis\Argo\data\argo)")

# Set region, subset time

lonlim <- c(-30,0)
latlim <- c(35, 60)
indexRegion <- subset(indexAll, rectangle=list(longitude=lonlim, latitude=latlim))
indexTime <- subset(indexRegion, time=list(from="2023-05-01", to="2023-08-01"))


#get profiles & QC clean them
profiles <- getProfiles(indexTime)
argos <- readProfiles(profiles)
cleanargos <- applyQC(argos)

# process data to get it into a csv

all_profiles <- cleanargos@data$argos
cat("Number of profiles:", length(all_profiles), "\n")

for(i in 1:5) {
  p <- all_profiles[[i]]
  cat("Profile", i, ":\n")
  cat("  p@metadata$time:", p@metadata$time, "\n")
  cat("  p@metadata$date:", if(!is.null(p@metadata$date)) p@metadata$date else "NULL", "\n")
  cat("  Class of time:", class(p@metadata$time), "\n")
  cat("  Available metadata names:", grep("date|time", names(p@metadata), value=TRUE, ignore.case=TRUE), "\n\n")
}


# Now process all the real profiles
extract_correct_profiles <- function(profiles_list) {
  n_profiles <- length(profiles_list)
  all_data <- list()
  
  for(i in seq_len(n_profiles)) {
    tryCatch({
      p <- profiles_list[[i]]
      n_obs <- length(p@data$pressure)
      
      # Helper function to get first value
      get_first <- function(x) {
        if(is.null(x) || length(x) == 0) NA else x[1]
      }
      
      # FIXED DATE EXTRACTION - Take only the first time value
      profile_date <- if(!is.null(p@metadata$time) && length(p@metadata$time) > 0) {
        p@metadata$time[1]  # Take only the first timestamp
      } else {
        NA
      }
      
      # Debug output for first few profiles
      if(i <= 10) {
        cat("Profile", i, "date:", as.character(profile_date), "\n")
      }
      
      df <- data.frame(
        profile_number = i,
        pressure = as.numeric(p@data$pressure),
        pressure_Adj = as.numeric(if(!is.null(p@data$pressureAdjusted)) p@data$pressureAdjusted else rep(NA, n_obs)),
        salinity = as.numeric(p@data$salinity),
        salinity_Adj = as.numeric(if(!is.null(p@data$salinityAdjusted)) p@data$salinityAdjusted else rep(NA, n_obs)),
        temperature = as.numeric(p@data$temperature),
        temperature_Adj = as.numeric(if(!is.null(p@data$temperatureAdjusted)) p@data$temperatureAdjusted else rep(NA, n_obs)),
        date = rep(profile_date, n_obs),  # This will now be a single date
        latitude = rep(get_first(p@data$latitude), n_obs),
        longitude = rep(get_first(p@data$longitude), n_obs),
        wmo = rep(get_first(p@metadata$id), n_obs),
        cycle_number = rep(get_first(p@metadata$cycleNumber), n_obs),
        stringsAsFactors = FALSE
      )
      
      all_data[[i]] <- df
      
      # Progress indicator
      if(i %% 500 == 0) cat("Processed", i, "profiles...\n")
      
    }, error = function(e) {
      cat("Error in profile", i, ":", e$message, "\n")
      NULL
    })
  }
  
  # Remove NULL entries and combine
  all_data <- all_data[!sapply(all_data, is.null)]
  final_data <- do.call(rbind, all_data)
  
  # Create the profile ID column that Python expects
  final_data$Profile_IDs_and_Cycles <- paste0(final_data$wmo, "_", final_data$cycle_number)
  
  return(final_data)
}

# Process the profiles
combined_data <- extract_correct_profiles(all_profiles)

# Format dates properly for CSV output
combined_data$JULD <- format(combined_data$date, "%Y-%m-%d %H:%M:%S")

cat("\nFinal dataset:", nrow(combined_data), "rows from", 
    length(unique(combined_data$profile_number)), "profiles\n")




# Write to CSV with proper date column name
write.csv(combined_data, r"(A:\Projects\MHW_Paper\Thesis_backup\Thesis\Argo\data\argo_concatenated_data.csv)", row.names = FALSE)
    
          
          
          

# Final summary with date info
cat("\n=== FINAL SUMMARY ===\n")
cat("Total measurements:", nrow(combined_data), "\n")
cat("Total profiles:", length(unique(combined_data$profile_number)), "\n")
cat("Profiles with valid dates:", sum(!is.na(combined_data$date)), "\n")
cat("Date range:", as.character(range(combined_data$date, na.rm = TRUE)), "\n")
cat("Latitude range:", range(combined_data$latitude, na.rm = TRUE), "\n")
cat("Longitude range:", range(combined_data$longitude, na.rm = TRUE), "\n")
cat("Unique WMOs:", length(unique(combined_data$wmo)), "\n")

# Show sample of dates in the output
cat("\nSample of dates in CSV:\n")
print(head(unique(combined_data$JULD)))














