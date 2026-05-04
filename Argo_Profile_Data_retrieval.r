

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


#dont run the code above this 


# what has to be said then, when you get this to work and then implement the data: 
#something along the lines of 
# "Data was processed using Argo Quality Control flags 1, 2, and 8. 
# Where Adjusted data was unavailable, Real-Time raw measurements were utilized to ensure vertical continuity."




# 1 = Good, 2 = Probably Good, 8 = Estimated
cleanargos <- applyQC(argos, flags = NULL, actions = NULL, debug = 0)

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


# Processing of the files without faulty double entries for easy use later
extract_correct_profiles <- function(profiles_list) {
  n_profiles <- length(profiles_list)
  all_data <- list()
  
  for(i in seq_len(n_profiles)) {
    tryCatch({
      p <- profiles_list[[i]]
      n_obs <- length(p@data$pressure)
      
      # 1. Extract values
      pres_raw <- as.numeric(p@data$pressure)
      pres_adj <- if(!is.null(p@data$pressureAdjusted)) as.numeric(p@data$pressureAdjusted) else rep(NA, n_obs)
      
      temp_raw <- as.numeric(p@data$temperature)
      temp_adj <- if(!is.null(p@data$temperatureAdjusted)) as.numeric(p@data$temperatureAdjusted) else rep(NA, n_obs)
      
      sal_raw  <- as.numeric(p@data$salinity)
      sal_adj  <- if(!is.null(p@data$salinityAdjusted)) as.numeric(p@data$salinityAdjusted) else rep(NA, n_obs)

      # 2. THE "FILL UP" LOGIC
      # We create a single 'best' column for each variable
      # We prioritize Adjusted, but take Raw if Adjusted is NA
      p_final   <- ifelse(!is.na(pres_adj), pres_adj, pres_raw)
      t_final   <- ifelse(!is.na(temp_adj), temp_adj, temp_raw)
      s_final   <- ifelse(!is.na(sal_adj), sal_adj, sal_raw)
      
      # Helper to get first value for metadata
      get_first <- function(x) if(is.null(x) || length(x) == 0) NA else x[1]
      profile_date <- if(!is.null(p@metadata$time)) p@metadata$time[1] else NA
      
      df <- data.frame(
        profile_number = i,
        pressure_Adj = p_final,
        salinity_Adj = s_final,   # This is now the 'filled' best available data
        temperature_Adj = t_final, # This is now the 'filled' best available data
        date = rep(profile_date, n_obs),
        latitude = rep(get_first(p@data$latitude), n_obs),
        longitude = rep(get_first(p@data$longitude), n_obs),
        wmo = rep(get_first(p@metadata$id), n_obs),
        cycle_number = rep(get_first(p@metadata$cycleNumber), n_obs),
        stringsAsFactors = FALSE
      )
      
      all_data[[i]] <- df
    }, error = function(e) { NULL })
  }
  
  final_data <- do.call(rbind, all_data[!sapply(all_data, is.null)])
  final_data$Profile_IDs_and_Cycles <- paste0(final_data$wmo, "_", final_data$cycle_number)
  return(final_data)
}

# Process the profiles
combined_data <- extract_correct_profiles(all_profiles)

# Format dates properly for CSV output
combined_data$JULD <- format(combined_data$date, "%Y-%m-%d %H:%M:%S")

#%%

cat("\nFinal dataset:", nrow(combined_data), "rows from", 
    length(unique(combined_data$profile_number)), "profiles\n")

# Write to CSV 
write.csv(combined_data, r"(C:\Users\marti\Desktop\last_scripts\argo_concatenated_data.csv)", row.names = FALSE)




# This shows a table of all the QC flags present in your Salinity data
