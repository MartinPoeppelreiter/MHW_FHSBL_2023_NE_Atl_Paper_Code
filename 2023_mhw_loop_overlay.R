library(argoFloats)
library(dplyr)
library(ggplot2)
library(sf)
library(rnaturalearth)

# --- 1. SETUP ---
output_dir <- "C:/Thesis/Argo/ARGO/overlay_2023/1"
if(!dir.exists(output_dir)) dir.create(output_dir, recursive = TRUE)

# Load OISST
OISST <- readRDS("C:/Thesis/Argo/ARGO/Rds_Files/OISST/COMBO.rds")
OISST$t <- as.Date(OISST$t)

# Load Argo Index once (The optimized way)
my_argo_data_directory <- "C:/Thesis/Argo/library_data"
local_index <- getIndex(destdir = my_argo_data_directory)
index_global <- subset(local_index, time = list(from = "2023-01-01", to = "2023-12-31"))

argo_lookup <- data.frame(
  date       = as.Date(index_global[["date"]]),
  longitude  = index_global[["longitude"]],
  latitude   = index_global[["latitude"]],
  profile_id = index_global[["ID"]]
)

# Load Base Map
world <- ne_countries(scale = "medium", returnclass = "sf")
all_dates <- seq(as.Date("2023-01-01"), as.Date("2023-12-31"), by = "day")

# --- 2. THE LOOP (Original Logic) ---
for (i in seq_along(all_dates)) {
  
  specific_day <- all_dates[i]
  day_label <- format(specific_day, "%Y-%m-%d")
  file_name <- file.path(output_dir, paste0("MHW_Map_", day_label, ".jpg"))
  
  if (file.exists(file_name)) next
  
  # Filter Data for the day
  filtered_OISST <- OISST %>% filter(t == specific_day)
  day_argo <- argo_lookup %>% filter(date == specific_day)
  
  if(nrow(filtered_OISST) == 0) next
  
  # Generate Plot
  plot1 <- ggplot() +
    geom_sf(data = world, fill = "grey", color = "black") +
    # Your original geom_tile
    geom_tile(data = filtered_OISST, aes(x = lon, y = lat, fill = category), 
              width = 0.25, height = 0.25) +
    scale_fill_manual(
      name = "Category", 
      values = c("I Moderate" = "#FFCC33", "II Strong" = "#FF8C00", 
                 "III Severe" = "#8B0000", "IV Extreme" = "#6B4423"),
      na.value = "grey50", drop = FALSE
    ) +
    
    
    coord_sf(
      
      #longitude
      xlim = c(0, 40),
      
      #latitude
      ylim = c(25, 45)) +
    
    
    
    theme_bw() +
    labs(title = paste("MHW categories on", day_label), 
         subtitle = paste("Argo floats found:", nrow(day_argo)),
         x = "Lon", y = "Lat")
  
  # Add Argo points
  if(nrow(day_argo) > 0) {
    plot1 <- plot1 + 
      geom_point(data = day_argo, aes(x = longitude, y = latitude), 
                 color = "blue", size = 2, shape = 17, inherit.aes = FALSE)+
      # The Label (Adding a small nudge so it's not directly on top of the triangle)
      geom_text(data = day_argo, 
                aes(x = longitude, y = latitude, label = profile_id),
                color = "darkblue", size = 2, vjust = -1, check_overlap = TRUE)
    # Removed geom_text to speed up global rendering and reduce clutter
  }
  
  # Save - Using 2:1 ratio for the world map
  ggsave(file_name, plot = plot1, width = 24, height = 12, units = "cm", dpi = 300)
  
  # Console progress
  if(i %% 5 == 0) {
    cat("Processed:", day_label, "\n")
    gc() # Keeps memory usage stable
  }
}