library(argoFloats)
library(dplyr)
library(ggplot2)
library(sf)
library(rnaturalearth)

# --- 1. SETUP ---
output_dir <- "C:/Thesis/Argo/ARGO/overlay_2023/Region_1"
if(!dir.exists(output_dir)) dir.create(output_dir, recursive = TRUE)

# Load OISST
OISST <- readRDS("C:/Thesis/Argo/ARGO/Rds_Files/OISST/COMBO.rds")
OISST$t <- as.Date(OISST$t)

# Define your 3 specific dates here
target_dates <- as.Date(c("2023-07-24", 
                          "2023-08-24", 
                          "2023-09-24"))

# Load Argo Index
my_argo_data_directory <- "C:/Thesis/Argo/library_data"
local_index <- getIndex(destdir = my_argo_data_directory)
# Filter global index to encompass the range of your target dates
index_global <- subset(local_index, time = list(from = min(target_dates), to = max(target_dates)))

argo_lookup <- data.frame(
  date       = as.Date(index_global[["date"]]),
  longitude  = index_global[["longitude"]],
  latitude   = index_global[["latitude"]],
  profile_id = index_global[["ID"]]
)

world <- ne_countries(scale = "medium", returnclass = "sf")

# --- 2. THE LOOP ---
# We loop only over the target_dates vector now
for (i in seq_along(target_dates)) {
  
  specific_day <- target_dates[i]
  day_label <- format(specific_day, "%Y-%m-%d")
  file_name <- file.path(output_dir, paste0("MHW_Map_", day_label, ".jpg"))
  
  # Filter Data
  filtered_OISST <- OISST %>% filter(t == specific_day)
  day_argo <- argo_lookup %>% filter(date == specific_day)
  
  if(nrow(filtered_OISST) == 0) next
  
  # Generate Plot
  plot1 <- ggplot() +
    geom_sf(data = world, fill = "grey", color = "black") +
    geom_tile(data = filtered_OISST, aes(x = lon, y = lat, fill = category), 
              width = 0.25, height = 0.25) +
    scale_fill_manual(
      name = "Category", 
      values = c("I Moderate" = "#FFCC33", "II Strong" = "#FF8C00", 
                 "III Severe" = "#8B0000", "IV Extreme" = "#6B4423"),
      na.value = "grey50", drop = FALSE
    ) +
    # --- SPECIFIC LOCATION ---
    coord_sf(
      
      
      
      xlim = c(0, -30),  # Adjust these to your specific Longitude
      ylim = c(40, 70)  # Adjust these to your specific Latitude
    
      
      
      
      
      
      
      
      
      
      
      ) +
    theme_bw() +
    labs(title = paste("MHW categories on", day_label), 
         subtitle = paste("Argo floats found:", nrow(day_argo)),
         x = "Lon", y = "Lat")
  
  # Add Argo points with NEW SYMBOLS
  if(nrow(day_argo) > 0) {
    plot1 <- plot1 + 
      geom_point(data = day_argo, aes(x = longitude, y = latitude), 
                 color = "black",   # Changed color for better visibility
                 fill = "cyan",     # Some shapes (21-25) allow a fill color
                 size = 3, 
                 shape = 21,        # Shape 21 is a circle with a border
                 stroke = 1,        # Border thickness
                 inherit.aes = FALSE) +
      geom_text(data = day_argo, 
                aes(x = longitude, y = latitude, label = profile_id),
                color = "black", size = 2.5, vjust = -1.5, fontface = "bold")
  }
  
  ggsave(file_name, plot = plot1, width = 20, height = 15, units = "cm", dpi = 300)
  cat("Successfully plotted:", day_label, "\n")
}