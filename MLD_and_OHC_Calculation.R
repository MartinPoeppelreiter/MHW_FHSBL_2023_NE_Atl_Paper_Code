library(argoFloats)

# --- Configuration ---
wd <- "C:/Users/marti/Desktop/MHW_Analysis/"
setwd(wd)
locations <- list(
  "MHW-Close" = c(lon = -12.5, lat = 52.5),
  "MHW-Mid"   = c(lon = -17.5, lat = 47.5),
  "MHW-Far"   = c(lon = -22.5, lat = 42.5)
)

index_all <- getIndex()

for (loc_name in names(locations)) {
  message("Downloading data for: ", loc_name)
  lon <- locations[[loc_name]]["lon"]; lat <- locations[[loc_name]]["lat"]
  
  # Spatial subset
  sub <- subset(index_all, circle = list(longitude = lon, latitude = lat, radius = 300))
  
  # Download and Read
  profiles <- getProfiles(sub)
  argos <- readProfiles(profiles)
  
  # Save the raw object to your desktop
  saveRDS(argos, file = paste0("raw_argos_", loc_name, ".rds"))
}
message("✅ All locations downloaded and saved to RDS files.")






























##############################################################################
# ==============================================================================
# Argo Analysis: Phase 2 - Scientific Processing (CSV-Logic Integrated)
# Logic: Priority Adjusted -> Raw | 0.2°C MLD | Multi-Bin Riemann OHC
# ==============================================================================

library(oce)
library(lubridate)
library(gsw)
library(ggplot2)
library(dplyr)

# --- 1) Configuration ---
wd <- "C:/Users/marti/Desktop/MHW_Analysis/"
setwd(wd)

loc_levels <- c("MHW-Close", "MHW-Mid", "MHW-Far")
coords <- list(
  "MHW-Close" = c(lon = -12.5, lat = 52.5),
  "MHW-Mid"   = c(lon = -17.5, lat = 47.5),
  "MHW-Far"   = c(lon = -22.5, lat = 42.5)
)

RHO_0 <- 1025
CP_0  <- 3985
grid_depths <- seq(0, 2000, by = 1)
OHC_BINS    <- c(10, 25, 50, 100, 250, 500, 1000, 2000)

target_year   <- 2023
clim_years    <- 2000:2015
target_months <- 5:7

# --- 2) The Calculation Engine ---
process_cached_data <- function(argos_container, years, label, center_lon, center_lat) {
  
  # Extract individual profiles from the @data$argos slot as seen in your CSV code
  all_profiles <- argos_container@data$argos
  results_list <- list()
  
  # Metrics for tracking
  total <- length(all_profiles)
  kept <- 0
  
  for (i in seq_along(all_profiles)) {
    p <- all_profiles[[i]]
    
    # 1. Date Extraction (Using CSV code convention)
    p_time <- if(!is.null(p@metadata$time)) p@metadata$time[1] else NA
    if (is.na(p_time) || !(year(p_time) %in% years) || !(month(p_time) %in% target_months)) next
    
    # 2. Secure Extraction Logic (The "Fill Up" Logic from your code)
    n_obs <- length(p@data$pressure)
    if(n_obs < 5) next
    
    pres_raw <- as.numeric(p@data$pressure)
    pres_adj <- if(!is.null(p@data$pressureAdjusted)) as.numeric(p@data$pressureAdjusted) else rep(NA, n_obs)
    temp_raw <- as.numeric(p@data$temperature)
    temp_adj <- if(!is.null(p@data$temperatureAdjusted)) as.numeric(p@data$temperatureAdjusted) else rep(NA, n_obs)
    sal_raw  <- as.numeric(p@data$salinity)
    sal_adj  <- if(!is.null(p@data$salinityAdjusted)) as.numeric(p@data$salinityAdjusted) else rep(NA, n_obs)
    
    # Use prioritized best-available values
    p_final <- ifelse(!is.na(pres_adj), pres_adj, pres_raw)
    t_final <- ifelse(!is.na(temp_adj), temp_adj, temp_raw)
    s_final <- ifelse(!is.na(sal_adj), sal_adj, sal_raw)
    
    # 3. Validation & Gatekeeper
    valid_mask <- !is.na(p_final) & !is.na(t_final) & !is.na(s_final)
    if (sum(valid_mask) < 10) next
    
    p_c <- p_final[valid_mask]; t_c <- t_final[valid_mask]; s_c <- s_final[valid_mask]
    
    # Relaxed gatekeeper: must start shallower than 35m
    if (min(p_c) > 35) next 
    
    # 4. Interpolation / Gridding
    # approx(..., ties=mean) is critical because Argo often has depth-doubles
    t_int <- approx(p_c, t_c, xout = grid_depths, rule = 1, ties = mean)$y
    s_int <- approx(p_c, s_c, xout = grid_depths, rule = 1, ties = mean)$y
    
    # Find reference temperature (closest to 10m)
    ref_idx <- which.min(abs(grid_depths - 10))
    if(is.na(t_int[ref_idx])) ref_idx <- which(!is.na(t_int))[1] # Fallback to shallowest
    t_ref <- t_int[ref_idx]
    
    # 5. MLD (0.2°C Drop from Reference)
    mld_depth <- grid_depths[grid_depths > grid_depths[ref_idx] & t_int <= (t_ref - 0.2)][1]
    
    # 6. TEOS-10 Physics & OHC
    SA <- gsw_SA_from_SP(s_int, grid_depths, center_lon, center_lat)
    CT <- gsw_CT_from_t(SA, t_int, grid_depths)
    
    bin_ohc <- setNames(numeric(length(OHC_BINS)), paste0("OHC_", OHC_BINS))
    for (b in OHC_BINS) {
      mask <- grid_depths <= b & !is.na(CT)
      if (sum(mask) > 2) {
        p_v <- grid_depths[mask]; ct_v <- CT[mask]; dz <- diff(p_v)
        t_mid <- (ct_v[-1] + ct_v[-length(ct_v)]) / 2
        bin_ohc[paste0("OHC_", b)] <- sum(RHO_0 * CP_0 * t_mid * dz) / 1e9
      } else { bin_ohc[paste0("OHC_", b)] <- NA }
    }
    
    kept <- kept + 1
    results_list[[length(results_list) + 1]] <- data.frame(
      MLD = as.numeric(mld_depth),
      Month = as.numeric(month(p_time)),
      Group = label,
      as.list(bin_ohc)
    )
  }
  
  message(sprintf("[%s %s] Processed %d profiles, Kept %d", label, years[1], total, kept))
  if (length(results_list) == 0) return(NULL)
  return(do.call(rbind, results_list))
}











# --- 3) Loop through locations ---
final_data <- data.frame()

for (loc in loc_levels) {
  file_name <- paste0("raw_argos_", loc, ".rds")
  if (!file.exists(file_name)) next
  
  message("Analyzing: ", loc)
  raw_container <- readRDS(file_name)
  lon <- coords[[loc]][1]; lat <- coords[[loc]][2]
  
  d_2023 <- process_cached_data(raw_container, target_year, "2023", lon, lat)
  d_clim <- process_cached_data(raw_container, clim_years, "Climatology", lon, lat)
  
  if(!is.null(d_2023)) { d_2023$Location <- loc; final_data <- rbind(final_data, d_2023) }
  if(!is.null(d_clim)) { d_clim$Location <- loc; final_data <- rbind(final_data, d_clim) }
}

# --- 4) Final Visuals ---
if(nrow(final_data) > 0) {
  final_data$Location <- factor(final_data$Location, levels = loc_levels)
  final_data$MonthLabel <- factor(final_data$Month, levels = 5:7, labels = c("May", "Jun", "Jul"))
  
  # Plotting logic for MLD and OHC remains consistent...
  # (Standard ggplot code from previous iterations)
} else {
  message("Still no profiles kept. Check console for 'Processed/Kept' counts.")
}





















library(ggplot2)



# --- 4) Publication Quality Visuals (Updated for ggplot2 4.0.0+) ---





#this is the plot that you want to be using for the MLD - note from 02/05/2026




#hopefully obsolote
# 
# # 1. MLD Boxplot
# p_mld <- ggplot(final_data, aes(x = MonthLabel, y = MLD, fill = Group)) +
#   # Fixed 'fatten' to 'median.linewidth' for new ggplot2 versions
#   geom_boxplot(alpha = 0.8, outlier.size = 1, outlier.alpha = 0.5, median.linewidth = 1.5) +
#   
#   # Use coord_cartesian to zoom in to 100m WITHOUT removing data points > 100m
#   scale_y_reverse(expand = c(0, 0)) + 
#   coord_cartesian(ylim = c(150, 0)) + 
#   
#   scale_fill_manual(values = c("2023" = "#d73027", "Climatology" = "#4575b4")) +
#   
#   facet_wrap(~Location, ncol = 3) +
#   theme_bw(base_size = 14) +
#   theme(
#     panel.grid.minor = element_blank(),
#     strip.background = element_rect(fill = "gray95"),
#     strip.text = element_text(face = "bold"),
#     legend.position = "bottom"
#   ) +
#   labs(
#     title = "Seasonal Mixed Layer Depth Shoaling",
#     subtitle = "Temperature Threshold: 0.2°C | All data included in statistics",
#     x = "", y = "MLD [dbar]", fill = "Dataset"
#   )
# 
# 
# p_mld
# 




# beautiful plots - but they just need to have the statistical difference calculation from
# earlier and then also the asterisks that say how anomalous 2023 was 
# and this has to be done for both - MLD and OHC

# 
# 
# # --- 1. MLD Boxplot with Internal Legend ---
# p_mld <- ggplot(final_data, aes(x = MonthLabel, y = MLD, fill = Group)) +
#   geom_boxplot(alpha = 0.8, outlier.size = 1, outlier.alpha = 0.5, median.linewidth = 1.5) +
#   
#   scale_y_reverse(expand = c(0, 0)) + 
#   coord_cartesian(ylim = c(150, 0)) + 
#   scale_fill_manual(values = c("2023" = "#d73027", "Climatology" = "#4575b4")) +
#   
#   facet_wrap(~Location, ncol = 3) +
#   theme_bw(base_size = 14) +
#   theme(
#     panel.grid.minor = element_blank(),
#     strip.background = element_rect(fill = "gray95"),
#     strip.text = element_text(face = "bold"),
#     
#     # --- INTERNAL LEGEND SETTINGS ---
#     legend.position = c(0.98, 0.02),      # Bottom-right of the entire plot area
#     legend.justification = c("right", "bottom"), # Anchors the legend at its own bottom-right
#     legend.background = element_rect(fill = alpha("white", 0.7), color = "gray80"), # Semi-transparent
#     legend.box.margin = margin(2, 2, 2, 2)
#   ) +
#   labs(
#     title = "Seasonal Mixed Layer Depth Shoaling",
#     subtitle = "Temperature Threshold: 0.2°C | All data included in statistics",
#     x = "", y = "MLD [dbar]", fill = "Dataset"
#   )
# 
# 
# p_mld
# 
# 
# 
# 
# # --- 2. OHC Boxplot with Internal Legend & Y-Axis Clipping ---
# p_ohc_100 <- ggplot(final_data, aes(x = MonthLabel, y = OHC_100, fill = Group)) +
#   geom_boxplot(alpha = 0.8, outlier.size = 1, outlier.alpha = 0.5, median.linewidth = 1.2) +
#   scale_fill_manual(values = c("2023" = "#d73027", "Climatology" = "#4575b4")) +
#   
#   # --- THE CLIP: Set limits here to hide the outlier at ~20 GJ ---
#   coord_cartesian(ylim = c(3, 8)) + 
#   
#   facet_wrap(~Location, ncol = 3) +
#   theme_bw(base_size = 14) +
#   theme(
#     panel.grid.minor = element_blank(),
#     strip.background = element_rect(fill = "gray95"),
#     strip.text = element_text(face = "bold"),
#     
#     # --- INTERNAL LEGEND SETTINGS ---
#     legend.position = c(0.98, 0.02), 
#     legend.justification = c("right", "bottom"),
#     legend.background = element_rect(fill = alpha("white", 0.7), color = "gray80"),
#     legend.box.margin = margin(2, 2, 2, 2)
#   ) +
#   labs(
#     title = "Upper Ocean Heat Content (0-100m)",
#     x = "", y = expression(bold(OHC~(GJ/m^2))), fill = "Dataset"
#   )
# 
# p_ohc_100
# 
# 
# 
# 
# 
# 
# 
# 
































# 
# 
# 
# 
# # 2. OHC Boxplot
# p_ohc_10 <- ggplot(final_data, aes(x = MonthLabel, 
#                                    
#                                    y = OHC_10, 
#                                    
#                                    fill = Group)) +
#   geom_boxplot(alpha = 0.8, outlier.size = 1, outlier.alpha = 0.5, median.linewidth = 1.2) +
#   scale_fill_manual(values = c("2023" = "#d73027", "Climatology" = "#4575b4")) +
#   
#   #coord_cartesian(ylim = c(3, 8)) + 
#   
#   facet_wrap(~Location, ncol = 3) +
#   theme_bw(base_size = 14) +
#   theme(
#     panel.grid.minor = element_blank(),
#     strip.background = element_rect(fill = "gray95"),
#     strip.text = element_text(face = "bold"),
#     legend.position = "bottom"
#   ) +
#   labs(
#     title = "Upper Ocean Heat Content (0-10m)",
#     x = "", y = expression(bold(OHC~(GJ/m^2))), fill = "Dataset"
#   )
# 
# p_ohc_10

#


#OHC_10, OHC_25, OHC_50, OHC_100, OHC_2000

# 
# # 2. OHC Boxplot
# p_ohc_25 <- ggplot(final_data, aes(x = MonthLabel, 
#                                    
#                                    y = OHC_25, 
#                                    
#                                    fill = Group)) +
#   geom_boxplot(alpha = 0.8, outlier.size = 1, outlier.alpha = 0.5, median.linewidth = 1.2) +
#   scale_fill_manual(values = c("2023" = "#d73027", "Climatology" = "#4575b4")) +
#   
#   #coord_cartesian(ylim = c(3, 8)) + 
#   
#   facet_wrap(~Location, ncol = 3) +
#   theme_bw(base_size = 14) +
#   theme(
#     panel.grid.minor = element_blank(),
#     strip.background = element_rect(fill = "gray95"),
#     strip.text = element_text(face = "bold"),
#     legend.position = "bottom"
#   ) +
#   labs(
#     title = "Upper Ocean Heat Content (0-25m)",
#     x = "", y = expression(bold(OHC~(GJ/m^2))), fill = "Dataset"
#   )
# 
# p_ohc_25



#OHC_10, OHC_25, OHC_50, OHC_100, OHC_2000
# 
# 
# # 2. OHC Boxplot
# p_ohc_50 <- ggplot(final_data, aes(x = MonthLabel, 
#                                    
#                                    y = OHC_50, 
#                                    
#                                    fill = Group)) +
#   geom_boxplot(alpha = 0.8, outlier.size = 1, outlier.alpha = 0.5, median.linewidth = 1.2) +
#   scale_fill_manual(values = c("2023" = "#d73027", "Climatology" = "#4575b4")) +
#   
#   #coord_cartesian(ylim = c(3, 8)) + 
#   
#   facet_wrap(~Location, ncol = 3) +
#   theme_bw(base_size = 14) +
#   theme(
#     panel.grid.minor = element_blank(),
#     strip.background = element_rect(fill = "gray95"),
#     strip.text = element_text(face = "bold"),
#     legend.position = "bottom"
#   ) +
#   labs(
#     title = "Upper Ocean Heat Content (0-50m)",
#     x = "", y = expression(bold(OHC~(GJ/m^2))), fill = "Dataset"
#   )
# 
# p_ohc_50


#


# and for the OHC you want to be using this one - now the data works correctly 
# again - with the Outlier value at 20 G/J
# this note is from the 02/05/2026 - the other stuff ain't so necessary - for now
# well those aren't the main plots that are going to be used in the paper...
# maybe the tables but not relevant now!


#hopefully obsolte - the code below

# 
# p_ohc_100 <- ggplot(final_data, aes(x = MonthLabel, y = OHC_100, fill = Group)) +
#   geom_boxplot(alpha = 0.8, outlier.size = 1, outlier.alpha = 0.5, median.linewidth = 1.2) +
#   scale_fill_manual(values = c("2023" = "#d73027", "Climatology" = "#4575b4")) +
#   
#   #coord_cartesian(ylim = c(3, 8)) + 
#   
#   facet_wrap(~Location, ncol = 3) +
#   theme_bw(base_size = 14) +
#   theme(
#     panel.grid.minor = element_blank(),
#     strip.background = element_rect(fill = "gray95"),
#     strip.text = element_text(face = "bold"),
#     legend.position = "bottom"
#   ) +
#   labs(
#     title = "Upper Ocean Heat Content (0-100m)",
#     x = "", y = expression(bold(OHC~(GJ/m^2))), fill = "Dataset"
#   )
# 
# p_ohc_100


































#OHC_10, OHC_25, OHC_50, OHC_100, OHC_2000

# 
# # 2. OHC Boxplot
# p_ohc_2000 <- ggplot(final_data, aes(x = MonthLabel, 
#                                    
#                                    y = OHC_2000, 
#                                    
#                                    fill = Group)) +
#   geom_boxplot(alpha = 0.8, outlier.size = 1, outlier.alpha = 0.5, median.linewidth = 1.2) +
#   scale_fill_manual(values = c("2023" = "#d73027", "Climatology" = "#4575b4")) +
#   
#   #coord_cartesian(ylim = c(3, 8)) + 
#   
#   facet_wrap(~Location, ncol = 3) +
#   theme_bw(base_size = 14) +
#   theme(
#     panel.grid.minor = element_blank(),
#     strip.background = element_rect(fill = "gray95"),
#     strip.text = element_text(face = "bold"),
#     legend.position = "bottom"
#   ) +
#   labs(
#     title = "Upper Ocean Heat Content (0-2000m)",
#     x = "", y = expression(bold(OHC~(GJ/m^2))), fill = "Dataset"
#   )
# 
# p_ohc_2000



#zeigen alle exakt das gleiche - vielleicht 2km nicht ganz aber sonst alle gleich :)


# 
# 
# 
# # Units are set to "cm" to ensure dimensions are 12cm x 7cm
# ggsave("Figure_MLD_Comparison_v2.png", p_mld, 
#        width = 20, height = 15, units = "cm", dpi = 600)
# 
# ggsave("Figure_OHC_100m_Comparison_v2.png", p_ohc, 
#        width = 20, height = 15, units = "cm", dpi = 600)
# 
# 
# message("✅ New plots saved without data clipping.")
# 
# 
# 
# 























# 
# 
# 
# 
# 
# 
# 
# 
# ### code for outputting specific numbers: 
# 
# library(tidyr)
# library(dplyr)
# 
# # View the exact median MLDs for every Location and Month
# mld_summary <- final_data %>%
#   group_by(Location, MonthLabel, Group) %>%
#   summarise(Median_MLD = median(MLD, na.rm = TRUE), .groups = 'drop')
# 
# print(mld_summary)
# 
# # To calculate the specific "Gap" for MHW-Close in June:
# target_val <- mld_summary %>% filter(Location == "MHW-Close", MonthLabel == "Jun", Group == "2023") %>% pull(Median_MLD)
# clim_val   <- mld_summary %>% filter(Location == "MHW-Close", MonthLabel == "Jun", Group == "Climatology") %>% pull(Median_MLD)
# 
# message("Absolute Shoaling: ", clim_val - target_val, " dbar")
# message("Percentage Change: ", ((clim_val - target_val) / clim_val) * 100, "%")
# 
# 
# 
# 
# #
# 
# 
# # Create a comparison table for MLD
# mld_table <- final_data %>%
#   group_by(Location, MonthLabel, Group) %>%
#   summarise(Median_MLD = median(MLD, na.rm = TRUE), .groups = 'drop') %>%
#   pivot_wider(names_from = Group, values_from = Median_MLD) %>%
#   mutate(Difference = Climatology - `2023`,
#          Percent_Change = (Difference / Climatology) * 100)
# 
# #write.csv(mld_table, "MLD_Exact_Results_Table.csv")
# print(mld_table)
# 
# 
# 
# 
# 
# 
# 
# 
# 
# 
# 
# library(dplyr)
# library(tidyr)
# 
# # 1. View exact median OHC (0-100m) for every Location and Month
# # Note: We use OHC_100 because that is the column name in your data
# ohc_summary <- final_data %>%
#   group_by(Location, MonthLabel, Group) %>%
#   summarise(Median_OHC100 = median(OHC_100, na.rm = TRUE), .groups = 'drop')
# 
# print(ohc_summary)
# 
# 
# 
# # 2. Calculate the specific Thermal Gap for MHW-Close in June
# # Corrected to use the lowercase 'ohc_summary' object
# target_ohc <- ohc_summary %>% 
#   filter(Location == "MHW-Close", MonthLabel == "Jun", Group == "2023") %>% 
#   pull(Median_OHC100)
# 
# clim_ohc <- ohc_summary %>% 
#   filter(Location == "MHW-Close", MonthLabel == "Jun", Group == "Climatology") %>% 
#   pull(Median_OHC100)
# 
# # 3. Output corrected messages
# message("Absolute Heat Anomaly: ", target_ohc - clim_ohc, " GJ/m2")
# message("Percentage Heat Increase: ", ((target_ohc - clim_ohc) / clim_ohc) * 100, "%")
# 
# # 4. Comparison table for OHC (0-100m)
# ohc_table <- ohc_summary %>%
#   pivot_wider(names_from = Group, values_from = Median_OHC100) %>%
#   mutate(Difference = `2023` - Climatology,
#          Percent_Change = (Difference / Climatology) * 100)
# 
# print("--- OHC 0-100m Comparison Table ---")
# print(ohc_table)
# 
# 









###


# ==============================================================================
# SECTION 7: OHC Hard Number Extraction for Results Text
# ==============================================================================
# 
# ohc_summary <- final_data %>%
#   group_by(Location, MonthLabel, Group) %>%
#   summarise(
#     Median_OHC_2000 = median(OHC_2000, na.rm = TRUE),
#     Median_OHC_100  = median(OHC_100, na.rm = TRUE),
#     .groups = 'drop'
#   )
# 
# # Calculate Anomalies and Monthly Trends
# ohc_analysis <- ohc_summary %>%
#   pivot_wider(names_from = Group, values_from = c(Median_OHC_2000, Median_OHC_100)) %>%
#   mutate(
#     OHC_2000_Anomaly = `Median_OHC_2000_2023` - `Median_OHC_2000_Climatology`,
#     OHC_100_Anomaly  = `Median_OHC_100_2023` - `Median_OHC_100_Climatology`,
#     Percent_Increase = (OHC_2000_Anomaly / `Median_OHC_2000_Climatology`) * 100
#   )
# 
# print("--- OHC 0-2000m Summary Table ---")
# print(ohc_analysis)
# 
# # To find the 'Stagnation' value (Change between May and June 2023)
# stagnation_val <- ohc_analysis %>%
#   filter(Location == "MHW-Close") %>%
#   arrange(MonthLabel) %>%
#   mutate(Monthly_Trend = `Median_OHC_2000_2023` - lag(`Median_OHC_2000_2023`))
# 
# print("--- Monthly Heat Accumulation Trend (2023) ---")
# print(stagnation_val[, c("Location", "MonthLabel", "Monthly_Trend")])
# 
# 
# 












# and the same for the MLD:

# ==============================================================================
# SECTION 8: MLD Hard Number Extraction for Results Text
# ==============================================================================
# 
# message("\n--- DETAILED MLD SUMMARY FOR RESULTS TEXT ---")
# 
# # 1. Create the comparison summary
# mld_results <- final_data %>%
#   group_by(Location, MonthLabel, Group) %>%
#   summarise(
#     Median_MLD = median(MLD, na.rm = TRUE),
#     .groups = 'drop'
#   ) %>%
#   pivot_wider(names_from = Group, values_from = Median_MLD) %>%
#   # Note: A positive 'Shoaling_m' means the MLD got shallower (shorter)
#   mutate(
#     Shoaling_m = Climatology - `2023`,
#     Percent_Shoaling = (Shoaling_m / Climatology) * 100
#   )
# 
# # 2. Print the table to the console
# print("--- MLD Comparison Table (2023 vs. 15-Year Baseline) ---")
# print(mld_results %>% mutate(across(where(is.numeric), ~round(.x, 2))))
# 
# # 3. Save to CSV for your records
# write.csv(mld_results, "MHW_MLD_Hard_Numbers.csv", row.names = FALSE)
# 
# # 4. Helper for text: Get specific max shoaling info
# max_shoal <- mld_results[which.max(mld_results$Shoaling_m), ]
# message("\n--- Key Finding for Discussion ---")
# message(sprintf("Max Shoaling occurred at %s in %s: %.1f m shallower (%.1f%% shoaling)", 
#                 max_shoal$Location, max_shoal$MonthLabel, max_shoal$Shoaling_m, max_shoal$Percent_Shoaling))
# 
# 






























# 02/05/2026 - this is the code you want to be using - 19:10


# ==============================================================================
# FINAL VISUALIZATION: MLD & OHC with Significance
# ==============================================================================
library(ggpubr)
library(ggplot2)

# --- 1) FINAL MLD PLOT ---
# This version uses FULL column data for math, but CROPS the view to 150m
p_mld_final <- ggplot(final_data, aes(x = MonthLabel, y = MLD, fill = Group)) +
  geom_boxplot(alpha = 0.8, outlier.size = 1, outlier.alpha = 0.5, median.linewidth = 1.2) +
  
  # Statistics: Uses the full dataset (including MLDs > 150m)
  stat_compare_means(aes(group = Group), 
                     label = "p.signif", 
                     method = "wilcox.test", 
                     label.y = 5,
                     hide.ns = TRUE) + 
  
  # Coordinate Control: CRITICAL for significance
  scale_y_reverse(expand = expansion(mult = c(0.1, 0.1))) + 
  coord_cartesian(ylim = c(150, 0)) + 
  
  scale_fill_manual(values = c("2023" = "#d73027", "Climatology" = "#4575b4")) +
  
  
  facet_wrap(~Location, ncol = 3) +
  theme_bw(base_size = 14) +
  theme(
    panel.grid.minor = element_blank(),
    strip.background = element_rect(fill = "gray95"),
    strip.text = element_text(face = "bold"),
    
    # --- INTERNAL LEGEND SETTINGS ---
    legend.position = c(0.98, 0.05),      # Bottom-right of the entire plot area
    legend.justification = c("right", "bottom"), # Anchors the legend at its own bottom-right
    legend.background = element_rect(fill = alpha("white", 0.7), color = "gray80"), # Semi-transparent
    
    # Shrink the text and the colored keys
    legend.title = element_text(size = 7.5), # Smaller title
    legend.text = element_text(size = 7.5),                # Smaller labels
    legend.key.size = unit(0.6, "cm"),                   # Smaller colored boxes
    legend.spacing.y = unit(0.1, "cm"),                  # Tighter vertical spacing
    legend.box.margin = margin(1, 1, 1, 1),               # Minimal padding around the box
  ) +
  labs(
    #title = "Seasonal Mixed Layer Depth Shoaling",
    #subtitle = "Temperature Threshold: 0.2°C | All data included in statistics",
    x = "", y = "MLD [dbar]", #fill = "Dataset"
  )

p_mld_final







# --- 2) FINAL OHC PLOT (0-100m) ---
# Testing the top 100m is the best way to prove the "Lid Effect"
p_ohc_final <- ggplot(final_data, aes(x = MonthLabel, y = OHC_100, fill = Group)) +
  geom_boxplot(alpha = 0.8, outlier.size = 1, outlier.alpha = 0.5, median.linewidth = 1.2) +
  
  stat_compare_means(aes(group = Group), 
                     label = "p.signif", 
                     method = "wilcox.test", 
                     label.y = 7.5,
                     hide.ns = TRUE) +
  
  scale_fill_manual(values = c("2023" = "#d73027", "Climatology" = "#4575b4")) +
  # --- THE CLIP: Set limits here to hide the outlier at ~20 GJ ---
  coord_cartesian(ylim = c(3, 8)) + 
  
  facet_wrap(~Location, ncol = 3) +
  theme_bw(base_size = 14) +
  theme(
    panel.grid.minor = element_blank(),
    strip.background = element_rect(fill = "gray95"),
    strip.text = element_text(face = "bold"),
    
    # --- INTERNAL LEGEND SETTINGS ---
    legend.position = c(0.98, 0.05), 
    legend.justification = c("right", "bottom"),
    legend.background = element_rect(fill = alpha("white", 0.7), color = "gray80"),
    
    
    # Shrink the text and the colored keys
    legend.title = element_text(size = 7.5), # Smaller title
    legend.text = element_text(size = 7.5),                # Smaller labels
    legend.key.size = unit(0.6, "cm"),                   # Smaller colored boxes
    legend.spacing.y = unit(0.1, "cm"),                  # Tighter vertical spacing
    legend.box.margin = margin(1, 1, 1, 1),               # Minimal padding around the box
    
  ) +
  labs(
    #title = "Upper Ocean Heat Content (0-100m)",
    x = "", y = expression(bold(OHC~(GJ/m^2))), #fill = "Dataset"
  )

p_ohc_final

# --- SAVE ---

ggsave("Figure_MLD_Publication.png", p_mld_final, width = 20, height = 15, units = "cm", dpi = 600)
ggsave("Figure_OHC_Publication.png", p_ohc_final, width = 20, height = 15, units = "cm", dpi = 600)
































########################################




# 
# 
# library(dplyr)
# library(tidyr)
# 
# # 1. Create the Master Summary Table
# master_summary <- final_data %>%
#   group_by(Location, MonthLabel, Group) %>%
#   summarise(
#     # MLD Stats
#     Median_MLD = median(MLD, na.rm = TRUE),
#     SD_MLD     = sd(MLD, na.rm = TRUE),
#     
#     # OHC 0-100m Stats
#     Median_OHC100 = median(OHC_100, na.rm = TRUE),
#     SD_OHC100     = sd(OHC_100, na.rm = TRUE),
#     
#     # OHC 0-2000m Stats (Optional, if you want the deep integral too)
#     Median_OHC2000 = median(OHC_2000, na.rm = TRUE),
#     SD_OHC2000     = sd(OHC_2000, na.rm = TRUE),
#     
#     .groups = 'drop'
#   )
# 
# # 2. View the table in the console
# print(master_summary)
# 
# # 3. Save it to a CSV file so you can open it in Excel
# write.csv(master_summary, "MLD_OHC_Summary_Stats.csv", row.names = FALSE)
# 

##############################################



# 
# 
# 
# library(dplyr)
# library(ggplot2)
# 
# # 1. Prepare the summary data (Medians and SD for error bars)
# plot_summary <- final_data %>%
#   group_by(Location, MonthLabel, Group) %>%
#   summarise(
#     Median_OHC100 = median(OHC_100, na.rm = TRUE),
#     SD_OHC100     = sd(OHC_100, na.rm = TRUE),
#     .groups = 'drop'
#   )
# 
# # 2. Create the Connected Point Plot
# p_line_ohc <- ggplot(plot_summary, aes(x = MonthLabel, y = Median_OHC100, 
#                                        color = Group, group = Group)) +
#   # Add lines to show the seasonal trend
#   geom_line(linewidth = 1.2) +
#   
#   # Add points to show the exact median values
#   geom_point(size = 3) +
#   
#   # Optional: Add error bars using the SD we calculated
#   # This helps you describe the "significance" or variability visually
#   geom_errorbar(aes(ymin = Median_OHC100 - SD_OHC100, 
#                     ymax = Median_OHC100 + SD_OHC100), 
#                 width = 0.2, alpha = 0.6) +
#   
#   # Separate by location
#   facet_wrap(~Location) +
#   
#   # Styling
#   theme_minimal(base_size = 14) +
#   scale_color_manual(values = c("2023" = "#d73027", "Climatology" = "#4575b4")) +
#   labs(
#     title = "Ocean Heat Content (0-100m) Seasonal Cycle",
#     subtitle = "Points represent median; bars represent ±1 Standard Deviation",
#     y = expression(bold(OHC~(GJ/m^2))),
#     x = "Month"
#   )
# 
# # View the plot
# print(p_line_ohc)
# 
# # Save the plot
# #ggsave("OHC_100m_LinePlot.png", p_line_ohc, width = 20, height = 12, units = "cm", dpi = 300)
# 

#######################


# 
# 
# 
# library(dplyr)
# library(ggplot2)
# 
# # 1. Prepare the MLD summary data
# mld_plot_summary <- final_data %>%
#   group_by(Location, MonthLabel, Group) %>%
#   summarise(
#     Median_MLD = median(MLD, na.rm = TRUE),
#     SD_MLD     = sd(MLD, na.rm = TRUE),
#     .groups = 'drop'
#   )
# 
# # 2. Create the MLD Trend Plot
# p_line_mld <- ggplot(mld_plot_summary, aes(x = MonthLabel, y = Median_MLD, 
#                                            color = Group, group = Group)) +
#   # Add lines to show the seasonal deepening/shoaling
#   geom_line(linewidth = 1.2) +
#   
#   # Add points for the median values
#   geom_point(size = 3) +
#   
#   # Add error bars (Variation in depth)
#   # geom_errorbar(aes(ymin = Median_MLD - SD_MLD, 
#   #                   ymax = Median_MLD + SD_MLD), 
#   #               width = 0.2, alpha = 0.5) +
#   
#   # REVERSE THE Y-AXIS (Surface at top, deep at bottom)
#   scale_y_reverse() + 
#   coord_cartesian(ylim = c(50, 0)) +  
#   # Separate by location
#   facet_wrap(~Location) +
#   
#   # Styling
#   theme_minimal(base_size = 14) +
#   scale_color_manual(values = c("2023" = "#d73027", "Climatology" = "#4575b4")) +
#   theme(panel.grid.minor = element_blank()) +
#   labs(
#     title = "Mixed Layer Depth (MLD) Seasonal Trend",
#     subtitle = "Reversed Y-Axis: Higher lines indicate a shallower 'lid' (Shoaling)",
#     y = "MLD [dbar]",
#     x = "Month",
#     color = "Dataset"
#   )
# 
# # View the plot
# print(p_line_mld)
# 
# # Save the plot
# #ggsave("MLD_Trend_LinePlot.png", p_line_mld, width = 20, height = 12, units = "cm", dpi = 300)
# 
# 
# 
# 
# 
# 
# 
# 
# 
# 
# 
# 
# 
# 
# 
# 
# 
# 
# 
# 
