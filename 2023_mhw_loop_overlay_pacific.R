library(argoFloats)
library(dplyr)
library(ggplot2)
library(sf)
library(rnaturalearth)

# --- 1. SETUP & PATHS ---
output_dir <- "C:/Thesis/Argo/ARGO/overlay_2023/4"
if(!dir.exists(output_dir)) dir.create(output_dir, recursive = TRUE)

# Load OISST
OISST <- readRDS("C:/Thesis/Argo/ARGO/Rds_Files/OISST/COMBO.rds")
OISST$t <- as.Date(OISST$t)

# Load Argo Index
my_argo_data_directory <- "C:/Thesis/Argo/library_data"
local_index <- getIndex(destdir = my_argo_data_directory)
index_global <- subset(local_index, time = list(from = "2023-01-01", to = "2023-12-31"))

argo_lookup <- data.frame(
  date       = as.Date(index_global[["date"]]),
  longitude  = index_global[["longitude"]],
  latitude   = index_global[["latitude"]],
  profile_id = index_global[["ID"]]
)

# --- 2. PACIFIC MAP REPAIR (The "Glitch" Fix) ---
# We disable S2 temporarily to perform a clean 'cut' of the countries 
# so they don't stretch across the Pacific.
sf_use_s2(FALSE)

world <- ne_countries(scale = "medium", returnclass = "sf")

world_pacific <- world %>% 
  st_break_antimeridian(lon_0 = 180) %>% 
  st_shift_longitude()

sf_use_s2(TRUE) # Re-enable for standard operations

all_dates <- seq(as.Date("2023-01-01"), as.Date("2023-12-31"), by = "day")

# --- 3. THE LOOP ---
for (i in seq_along(all_dates)) {
  
  specific_day <- all_dates[i]
  day_label <- format(specific_day, "%Y-%m-%d")
  file_name <- file.path(output_dir, paste0("MHW_Map_", day_label, ".jpg"))
  
  if (file.exists(file_name)) next
  
  # Filter Data for the day
  filtered_OISST <- OISST %>% filter(t == specific_day)
  day_argo <- argo_lookup %>% filter(date == specific_day)
  
  if(nrow(filtered_OISST) == 0) next
  
  # --- COORDINATE TRANSFORMATION ---
  # Convert -180:180 to 0:360 to match the Pacific-centered map
  filtered_OISST_plot <- filtered_OISST %>%
    mutate(lon = ifelse(lon < 0, lon + 360, lon)) %>%
    filter(!is.na(category)) # Ensure we only plot actual MHW data
  
  day_argo_plot <- day_argo %>%
    mutate(longitude = ifelse(longitude < 0, longitude + 360, longitude))
  
  # --- GENERATE PLOT ---
  plot1 <- ggplot() +
    # Plot the repaired land masses first
    geom_sf(data = world_pacific, fill = "grey85", color = "white", size = 0.1) +
    
    # Plot MHW Tiles
    geom_tile(data = filtered_OISST_plot, aes(x = lon, y = lat, fill = category), 
              width = 0.25, height = 0.25) +
    
    scale_fill_manual(
      name = "Category", 
      values = c("I Moderate" = "#FFCC33", "II Strong" = "#FF8C00", 
                 "III Severe" = "#8B0000", "IV Extreme" = "#6B4423"),
      drop = FALSE
    ) +
    
    # Set the view to the Pacific
    coord_sf(
      xlim = c(100, 300), # From SE Asia (100) across Pacific to Americas (300)
      ylim = c(-20, 70),  # Adjusted latitude to see more of the Pacific basin
      expand = FALSE
    ) +
    
    theme_bw() +
    theme(panel.background = element_rect(fill = "white")) + 
    labs(title = paste("Pacific Marine Heatwaves:", day_label), 
         subtitle = paste("Argo floats active:", nrow(day_argo_plot)),
         x = "Longitude", y = "Latitude")
  
  # Add Argo points
  if(nrow(day_argo_plot) > 0) {
    plot1 <- plot1 + 
      geom_point(data = day_argo_plot, aes(x = longitude, y = latitude), 
                 color = "blue", size = 1.2, shape = 17, inherit.aes = FALSE)
  }
  
  # Save - Using a wide aspect ratio for the Pacific basin
  ggsave(file_name, plot = plot1, width = 26, height = 12, units = "cm", dpi = 300)
  
  # Console progress
  if(i %% 5 == 0) {
    cat("Processed Pacific Map for:", day_label, "\n")
    gc() 
  }
}