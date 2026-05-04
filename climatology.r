#climatology

# Libraries
library(argoFloats)
library(oce)
library(lubridate)
library(gsw)

# --- 1) Configuration ---
# Define your 3 Locations
locations <- list(
  "MHW-Close" = c(lon = -12.5, lat = 52.5),
  "MHW-Mid"   = c(lon = -17.5, lat = 47.5),
  "MHW-Far"   = c(lon = -22.5, lat = 42.5)
)

target_year <- 2023
clim_years  <- 2000:2015
target_months <- 5:7 # May, June, July
radius_km <- 300
depth_max <- 300 # Focus on upper 300m for MHW analysis

# Working Directory
wd <- "C:/Argo_Climatology_Project"
if (!dir.exists(wd)) dir.create(wd)
setwd(wd)

# Initialize Index
message("Loading Global Argo Index...")
index_all <- getIndex()

# --- 2) Helper Function to Process a Region ---
get_processed_data <- function(center_lon, center_lat, years, months) {
  # Subset by space
  subset_space <- subset(index_all, circle = list(longitude = center_lon, latitude = center_lat, radius = radius_km))
  
  # Subset by time (years and months)
  dates <- as.Date(subset_space[["date"]])
  keep <- year(dates) %in% years & month(dates) %in% months
  subset_time <- subset(subset_space, keep)
  
  if (length(subset_time[["ID"]]) == 0) return(NULL)
  
  # Download and read
  profiles <- getProfiles(subset_time)
  argos <- readProfiles(profiles)
  argos <- applyQC(argos)
  
  # Interpolate onto a standard 1m grid
  grid <- 0:depth_max
  
  # This part aggregates profiles into monthly means
  monthly_data <- list()
  for (m in months) {
    # Extract profiles for this specific month
    m_idx <- which(month(as.Date(subset_time[["date"]])) == m)
    if (length(m_idx) == 0) next
    
    # Storage for interpolation
    temp_mat <- matrix(NA, nrow = length(grid), ncol = length(m_idx))
    
    for (i in seq_along(m_idx)) {
      p <- argos[[m_idx[i]]]
      # Extract Pressure and Temperature
      pres <- p[["pressure"]]
      temp <- p[["temperature"]]
      if (length(pres) > 5) {
        temp_mat[, i] <- approx(pres, temp, xout = grid, rule = 1)$y
      }
    }
    
    monthly_data[[as.character(m)]] <- rowMeans(temp_mat, na.rm = TRUE)
  }
  return(list(grid = grid, monthly = monthly_data))
}

# --- 3) Data Gathering ---
# We store all results in a nested list: data[[Location]][[Type (Target/Clim)]]
all_results <- list()

for (loc_name in names(locations)) {
  message("Processing Location: ", loc_name)
  lon <- locations[[loc_name]]["lon"]
  lat <- locations[[loc_name]]["lat"]
  
  all_results[[loc_name]]$target <- get_processed_data(lon, lat, target_year, target_months)
  all_results[[loc_name]]$clim   <- get_processed_data(lon, lat, clim_years, target_months)
}

# --- 4) Plotting: The 3x3 Temperature Matrix ---
# Layout: Columns = May, June, July | Rows = Close, Mid, Far
png("MHW_Climatology_Comparison.png", width = 3000, height = 3000, res = 300)
par(mfrow = c(3, 3), mar = c(4, 4, 3, 1), oma = c(2, 2, 4, 2))

month_names <- c("5" = "May", "6" = "June", "7" = "July")

for (loc_name in names(locations)) {
  for (m in target_months) {
    m_str <- as.character(m)
    
    # Initialize plot
    plot(NULL, NULL, xlim = c(8, 22), ylim = c(depth_max, 0),
         xlab = "Temp (°C)", ylab = "Depth (m)",
         main = paste(loc_name, "-", month_names[m_str]))
    grid()
    
    # Plot Climatology (Dashed Black)
    clim_prof <- all_results[[loc_name]]$clim$monthly[[m_str]]
    if (!is.null(clim_prof)) {
      lines(clim_prof, all_results[[loc_name]]$clim$grid, col = "black", lty = 2, lwd = 2)
    }
    
    # Plot Target Year (Solid Color based on Location)
    target_prof <- all_results[[loc_name]]$target$monthly[[m_str]]
    if (!is.null(target_prof)) {
      # Custom color logic: Darker for Close, Lighter for Far
      loc_col <- ifelse(loc_name == "MHW-Close", "darkred", 
                 ifelse(loc_name == "MHW-Mid", "red", "orange"))
      lines(target_prof, all_results[[loc_name]]$target$grid, col = loc_col, lwd = 3)
    }
    
    if (loc_name == "MHW-Close" && m == 5) {
      legend("bottomright", legend = c("Target Year", "Climatology"),
             col = c("darkred", "black"), lty = c(1, 2), lwd = c(3, 2), bty = "n")
    }
  }
}

mtext(paste("Argo Temperature Profiles:", target_year, "vs Climatology (2000-2015)"), 
      side = 3, outer = TRUE, line = 1, cex = 1.5, font = 2)

dev.off()