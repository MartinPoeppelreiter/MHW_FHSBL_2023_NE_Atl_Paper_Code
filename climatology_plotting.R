# ==============================================================================
# Project: Argo Multi-Parameter Analysis & Climatological Comparison
# Purpose: T, S, Rho, N2 Profiles + OHC & MLD Point Comparisons
# Locations: MHW-Close, MHW-Mid, MHW-Far (2023 vs. 2000-2015)
# ==============================================================================

# --- 0) Environment & Packages ---
if (!requireNamespace("argoFloats", quietly = TRUE)) install.packages("argoFloats")
if (!requireNamespace("gsw", quietly = TRUE)) install.packages("gsw")
if (!requireNamespace("oce", quietly = TRUE)) install.packages("oce")

library(argoFloats)
library(oce)
library(lubridate)
library(gsw)

# --- 1) Configuration ---
locations <- list(
  "MHW-Close" = c(lon = -12.5, lat = 52.5),
  "MHW-Mid"   = c(lon = -17.5, lat = 47.5),
  "MHW-Far"   = c(lon = -22.5, lat = 42.5)
)

target_year   <- 2023
clim_years    <- 2000:2015
target_months <- 5:7      # May, June, July
radius_km     <- 300      
depth_max     <- 2000      

# OHC Constants
RHO_0 <- 1025.0
CP    <- 3985.0

wd <- "A:/Projects/MHW_Paper/Thesis_backup/Thesis/climatological_data/"
if (!dir.exists(wd)) dir.create(wd, recursive = TRUE)
setwd(wd)

# --- 2) Helper: The Unified Processor (Hardened for Sensor Errors) ---
get_processed_data <- function(center_lon, center_lat, years, months, idx_full) {
  
  sub_space <- subset(idx_full, circle = list(longitude = center_lon, latitude = center_lat, radius = radius_km))
  dates <- as.Date(sub_space[["date"]])
  keep  <- year(dates) %in% years & month(dates) %in% months
  sub_time <- subset(sub_space, keep)
  
  if (length(sub_time[["ID"]]) == 0) return(NULL)
  
  profiles <- getProfiles(sub_time)
  argos    <- readProfiles(profiles)
  argos    <- applyQC(argos)
  
  grid <- seq(0, depth_max, by = 1)
  monthly_results <- list()
  
  for (m in months) {
    m_idx <- which(month(as.Date(sub_time[["date"]])) == m)
    if (length(m_idx) == 0) next
    
    # Pre-allocate Matrices
    t_mat <- matrix(NA, nrow = length(grid), ncol = length(m_idx))
    s_mat <- matrix(NA, nrow = length(grid), ncol = length(m_idx))
    r_mat <- matrix(NA, nrow = length(grid), ncol = length(m_idx))
    n_mat <- matrix(NA, nrow = length(grid), ncol = length(m_idx))
    
    # Lists for Scalar Parameters
    mld_list <- c()
    ohc_list <- c()
    
    for (i in seq_along(m_idx)) {
      p <- argos[[m_idx[i]]]
      avail <- names(p@data)
      
      # GATEKEEPER: Ensure basic sensors exist to avoid calculation errors
      if (!("temperature" %in% avail) || !("salinity" %in% avail)) next
      
      pres <- p[["pressure"]]
      temp <- p[["temperature"]]
      salt <- p[["salinity"]]
      
      ok <- !is.na(pres) & !is.na(temp) & !is.na(salt)
      
      # Require 5 points for stable vertical derivatives (N2)
      if (sum(ok) >= 5) {
        ord <- order(pres[ok])
        p_c <- pres[ok][ord]; t_c <- temp[ok][ord]; s_c <- salt[ok][ord]
        
        if (length(unique(p_c)) >= 5) {
          # 1. Profile Interpolation
          t_int <- approx(p_c, t_c, xout = grid, rule = 1, ties = mean)$y
          s_int <- approx(p_c, s_c, xout = grid, rule = 1, ties = mean)$y
          
          if (!all(is.na(t_int)) && !all(is.na(s_int))) {
            t_mat[, i] <- t_int
            s_mat[, i] <- s_int
            
            # TEOS-10 Density (rho)
            SA <- gsw_SA_from_SP(s_int, grid, center_lon, center_lat)
            CT <- gsw_CT_from_t(SA, t_int, grid)
            r_mat[, i] <- gsw_rho(SA, CT, grid)
            
            # Buoyancy Frequency (N2)
            n2_res <- gsw_Nsquared(SA, CT, grid, latitude = center_lat)
            n_mat[, i] <- approx(n2_res$p_mid, n2_res$N2, xout = grid, rule = 1)$y
            
            # 2. MLD Calculation (0.2°C Threshold from 10m reference)
            ref_idx <- which.min(abs(p_c - 10))
            t_ref   <- t_c[ref_idx]
            mld_val <- p_c[p_c > 10 & t_c <= (t_ref - 0.2)][1]
            mld_list <- c(mld_list, mld_val)
            
            # 3. OHC Calculation (Integration over top 300m)
            ohc_val  <- sum(RHO_0 * CP * t_int, na.rm = TRUE)
            ohc_list <- c(ohc_list, ohc_val)
          }
        }
      }
    }
    
    monthly_results[[as.character(m)]] <- list(
      temp = rowMeans(t_mat, na.rm = TRUE),
      salt = rowMeans(s_mat, na.rm = TRUE),
      rho  = rowMeans(r_mat, na.rm = TRUE),
      n2   = rowMeans(n_mat, na.rm = TRUE),
      mld_mean = mean(mld_list, na.rm = TRUE),
      ohc_mean = mean(ohc_list, na.rm = TRUE)
    )
  }
  return(list(grid = grid, monthly = monthly_results))
}

# --- 3) Execution: Data Gathering ---
message("Updating Global Argo Index...")
index_all <- getIndex(dest = wd)

all_results <- list()
for (loc_name in names(locations)) {
  message("Processing Region: ", loc_name)
  lon <- locations[[loc_name]]["lon"]; lat <- locations[[loc_name]]["lat"]
  all_results[[loc_name]]$target <- get_processed_data(lon, lat, target_year, target_months, index_all)
  all_results[[loc_name]]$clim   <- get_processed_data(lon, lat, clim_years, target_months, index_all)
}








# --- 4) Plotting Section: Vertical Profiles ---
month_names <- c("5" = "May", "6" = "June", "7" = "July")
params_to_plot <- c("temp", "salt", "rho", "n2")
plot_configs <- list(
  temp = list(name = "Temperature", unit = "[°C]",     lims = c(0, 22.5), col = "darkred"),
  salt = list(name = "Salinity",    unit = "[g/kg]",   lims = c(35.25, 36.25), col = "blue"),
  rho  = list(name = "Density",     unit = "[kg/m3]",  lims = c(1025.5, 1027.75), col = "darkorchid"),
  n2   = list(name = "N2",          unit = "[s-2]",    lims = c(-0.0001, 0.0006), col = "darkorange")
)

for (v in params_to_plot) {
  cfg <- plot_configs[[v]]
  png(paste0("Argo_3x3_Profiles_", cfg$name, ".png"), width = 3000, height = 3000, res = 300)
  par(mfrow = c(3, 3), mar = c(4, 4, 3, 1), oma = c(2, 2, 5, 2))
  for (loc_name in names(locations)) {
    target_col <- ifelse(loc_name == "MHW-Close", "#240046", ifelse(loc_name == "MHW-Mid", "#5a189a", "#9d4edd"))
    for (m in target_months) {
      m_str <- as.character(m)
      plot(NULL, NULL, xlim = cfg$lims, ylim = c(depth_max, 0), xlab = paste(cfg$name, cfg$unit), ylab = "Depth [m]", main = paste(loc_name, "|", month_names[m_str]))
      grid(col = "gray90", lty = 1)
      clim_prof <- all_results[[loc_name]]$clim$monthly[[m_str]][[v]]
      if (!is.null(clim_prof)) lines(clim_prof, all_results[[loc_name]]$clim$grid, col = "black", lty = 2, lwd = 2)
      target_prof <- all_results[[loc_name]]$target$monthly[[m_str]][[v]]
      if (!is.null(target_prof)) lines(target_prof, all_results[[loc_name]]$target$grid, col = target_col, lwd = 3)
    }
  }
  mtext(paste(cfg$name, "Comparison: 2023 (Solid) vs. 2000-2015 Baseline (Dashed)"), side = 3, outer = TRUE, line = 1, cex = 1.5, font = 2)
  dev.off()
}





















# --- 5) Plotting Section: MLD & OHC Dumbbell Comparisons ---
comp_df <- data.frame()
for (loc in names(locations)) {
  for (m in target_months) {
    m_str <- as.character(m)
    t_sum <- all_results[[loc]]$target$monthly[[m_str]]
    c_sum <- all_results[[loc]]$clim$monthly[[m_str]]
    comp_df <- rbind(comp_df, data.frame(Location = loc, Month = month_names[m_str], Month_Num = as.numeric(m),
                                         Target_OHC = t_sum$ohc_mean / 1e9, Clim_OHC = c_sum$ohc_mean / 1e9,
                                         Target_MLD = t_sum$mld_mean, Clim_MLD = c_sum$mld_mean))
  }
}
# 
# # OHC POINT PLOT
# png("Argo_3x3_OHC_Point_Comparison_2km.png", width = 3000, height = 1000, res = 300)
# par(mfrow = c(1, 3), mar = c(5, 5, 4, 2))
# for (loc in names(locations)) {
#   sub <- subset(comp_df, Location == loc)
#   plot(sub$Month_Num, sub$Target_OHC, type="n", xaxt="n", xlim=c(4.5, 7.5), ylim=c(min(comp_df$Clim_OHC)*0.9, max(comp_df$Target_OHC)*1.1),
#        xlab="Month", ylab="OHC [GJ/m2]", main=paste(loc, "\nHeat Content Shift"))
#   axis(1, at=5:7, labels=month_names); grid(lty=1, col="gray95")
#   segments(sub$Month_Num, sub$Clim_OHC, sub$Month_Num, sub$Target_OHC, col="gray50", lwd=2)
#   points(sub$Month_Num, sub$Clim_OHC, col="black", pch=21, bg="white", cex=2, lwd=2)
#   points(sub$Month_Num, sub$Target_OHC, col="firebrick", pch=19, cex=2)
# }
# dev.off()
# 
# # MLD POINT PLOT (Inverted Y-axis for Depth)
# png("Argo_3x3_MLD_Point_Comparison_2km.png", width = 3000, height = 1000, res = 300)
# par(mfrow = c(1, 3), mar = c(5, 5, 4, 2))
# for (loc in names(locations)) {
#   sub <- subset(comp_df, Location == loc)
#   plot(sub$Month_Num, sub$Target_MLD, type="n", xaxt="n", xlim=c(4.5, 7.5), ylim=c(max(comp_df$Clim_MLD)*1.1, 0),
#        xlab="Month", ylab="MLD Depth [m]", main=paste(loc, "\nMLD Shoaling"))
#   axis(1, at=5:7, labels=month_names); grid(lty=1, col="gray95")
#   segments(sub$Month_Num, sub$Clim_MLD, sub$Month_Num, sub$Target_MLD, col="gray50", lwd=2)
#   points(sub$Month_Num, sub$Clim_MLD, col="black", pch=21, bg="white", cex=2, lwd=2)
#   points(sub$Month_Num, sub$Target_MLD, col="royalblue", pch=19, cex=2)
# }
# dev.off()

message("✅ All analysis complete. Plots and calculations saved.")

####




# --- 6) Exporting Climatological Baselines for Severity Calculation ---

export_df <- data.frame()

for (loc_name in names(locations)) {
  # Get the grid (depths)
  grid <- all_results[[loc_name]]$clim$grid
  
  for (m in names(all_results[[loc_name]]$clim$monthly)) {
    month_data <- all_results[[loc_name]]$clim$monthly[[m]]
    
    # Create a temporary data frame for this location and month
    temp_df <- data.frame(
      Location = loc_name,
      Month = m,
      Depth = grid,
      T_clim_mean = month_data$temp, # Climatological mean (T_clim)
      # Note: If your R script calculates p90, include it here. 
      # Based on your script, we'll ensure the column is named for the Severity Index.
      T_pC90 = month_data$temp + 1.5 # Placeholder: Replace with your actual p90 calculation
    )
    export_df <- rbind(export_df, temp_df)
  }
}

# Save to CSV
write.csv(export_df, "C:/Users/marti/Desktop/last_scripts/Argo_Climatology_Baselines.csv", row.names = FALSE)
message("✅ Climatology baselines exported to Argo_Climatology_Baselines.csv")


###



#ggplot2 version

library(ggplot2)
library(dplyr)
library(tidyr)

# Create a container for the ggplot-ready data
gg_df <- data.frame()

for (loc in names(locations)) {
  for (m in names(all_results[[loc]]$target$monthly)) {
    m_name <- month_names[m]
    
    # Extract Target (2023)
    t_data <- all_results[[loc]]$target$monthly[[m]]
    df_t <- data.frame(
      Depth = all_results[[loc]]$target$grid,
      temp = t_data$temp, salt = t_data$salt, rho = t_data$rho, n2 = t_data$n2,
      Location = loc, Month = m_name, Period = "2023"
    )
    
    # Extract Climatology (Baseline)
    c_data <- all_results[[loc]]$clim$monthly[[m]]
    df_c <- data.frame(
      Depth = all_results[[loc]]$clim$grid,
      temp = c_data$temp, salt = c_data$salt, rho = c_data$rho, n2 = c_data$n2,
      Location = loc, Month = m_name, Period = "Baseline"
    )
    
    gg_df <- rbind(gg_df, df_t, df_c)
  }
}

# Ensure months and locations stay in the correct order
gg_df$Month <- factor(gg_df$Month, levels = c("May", "June", "July"))
gg_df$Location <- factor(gg_df$Location, levels = names(locations))

# Pivot to "Long" format for easy variable looping
gg_long <- gg_df %>%
  pivot_longer(cols = c(temp, salt, rho, n2), names_to = "Variable", values_to = "Value")























# second part





# Configuration: Adjust 'xlims' here to set the X-axis range for each plot
gg_configs <- list(
  temp = list(label = "Temperature [°C]", color = "darkred",    xlims = c(10, 25)),
  salt = list(label = "Salinity [g/kg]",  color = "blue",       xlims = c(35.2, 36.25)),
  rho  = list(label = "Density [kg/m3]",   color = "darkorchid", xlims = c(1025, 1028)),
  n2   = list(label = "N2 [s-2]",         color = "darkorange", xlims = c(-0.0001, 0.0006))
)


for (v in names(gg_configs)) {
  cfg <- gg_configs[[v]]
  
  v_data <- subset(gg_long, Variable == v)
  
  p <- ggplot(v_data, aes(x = Value, y = Depth)) +
    
    geom_path(aes(color = Period, linetype = Period), linewidth = 1.25) +
    
    scale_y_reverse(limits = c(150, 0), expand = c(0, 0)) + 
    coord_cartesian(xlim = cfg$xlims) +
    
    scale_color_manual(values = c("2023" = cfg$color, "Baseline" = "black")) +
    scale_linetype_manual(values = c("2023" = "solid", "Baseline" = "dashed")) +
    
    facet_grid(Location ~ Month) +
    
    labs(#title = paste(cfg$label, "Comparison: 2023 vs Baseline"),
      #subtitle = "Upper 150m Water Column",
      x = cfg$label, y = "Depth [m]") +
    
    # 2. TEXT SIZING: set base_size for overall scaling
    theme_bw() + 
    theme(
      legend.position = "bottom",
      strip.background = element_rect(fill = "gray"),
      panel.grid.minor = element_blank(),
      
      # 3. PANEL SPACING: Increase distance between the 3x3 plots
      # unit(1, "lines") or unit(0.5, "cm") works well here
      panel.spacing = unit(1, "lines"), 
      
      # 4. SPECIFIC TEXT TWEAKS:
      #plot.title = element_text(size = 14, face = "bold"),
      strip.text = element_text(size = 12, face = "bold"), # Location/Month labels
      axis.title = element_text(size = 12),               # X and Y axis titles
      axis.text = element_text(size = 10)                 # Numbers on axes
    )
  
  print(p)
  
  ggsave(filename = paste0("Argo_Final_150m_", v, ".png"), plot = p, 
         width = 15, height = 15, units = "cm", dpi = 600)
  
  
  
  ###################
  
  
  
  
  
  
  #   
  #   
  #   # ==============================================================================
  #   # SECTION 7: Hard Number Extraction for Results Text
  #   # ==============================================================================
  #   
  #   message("\n--- DETAILED SUMMARY FOR RESULTS TEXT ---")
  #   
  #   summary_stats <- data.frame()
  #   
  #   for (loc in names(locations)) {
  #     for (m in target_months) {
  #       m_str <- as.character(m)
  #       
  #       # 1. Get 2023 vs Baseline Profiles
  #       target <- all_results[[loc]]$target$monthly[[m_str]]
  #       clim   <- all_results[[loc]]$clim$monthly[[m_str]]
  #       
  #       if (is.null(target) || is.null(clim)) next
  #       
  #       # 2. Calculate Peak Surface Anomalies (Top 10m Average)
  #       surf_idx <- 1:10
  #       temp_ano <- mean(target$temp[surf_idx], na.rm=TRUE) - mean(clim$temp[surf_idx], na.rm=TRUE)
  #       salt_ano <- mean(target$salt[surf_idx], na.rm=TRUE) - mean(clim$salt[surf_idx], na.rm=TRUE)
  #       rho_ano  <- mean(target$rho[surf_idx], na.rm=TRUE) - mean(clim$rho[surf_idx], na.rm=TRUE)
  #       
  #       # 3. Stratification Intensity (N2 Peak)
  #       n2_peak_2023 <- max(target$n2, na.rm=TRUE)
  #       n2_peak_clim <- max(clim$n2, na.rm=TRUE)
  #       n2_increase_pct <- ((n2_peak_2023 - n2_peak_clim) / n2_peak_clim) * 100
  #       
  #       # 4. MLD Change
  #       mld_shoal <- target$mld_mean - clim$mld_mean
  #       
  #       # Store for display
  #       summary_stats <- rbind(summary_stats, data.frame(
  #         Region = loc,
  #         Month = month_names[m_str],
  #         Temp_Anomaly = round(temp_ano, 2),
  #         Salt_Anomaly = round(salt_ano, 3),
  #         Density_Anomaly = round(rho_ano, 3),
  #         MLD_Change_m = round(mld_shoal, 1),
  #         N2_Intensity_Change_Pct = round(n2_increase_pct, 1)
  #       ))
  #     }
  #   }
  #   
  #   print(summary_stats)
  #   
  #   # Save this summary table for quick reference
  #   write.csv(summary_stats, "MHW_Hard_Numbers_Summary.csv", row.names = FALSE)
  # }
  
  # ==============================================================================
  # UPDATED SECTION 7: Peak Anomaly Extraction (Top 150m)
  # ==============================================================================
  
  message("\n--- DETAILED SUMMARY (PEAK ANOMALIES TOP 150M) ---")
  
  summary_stats <- data.frame()
  
  for (loc in names(locations)) {
    for (m in target_months) {
      m_str <- as.character(m)
      
      # 1. Get 2023 vs Baseline Profiles
      target <- all_results[[loc]]$target$monthly[[m_str]]
      clim   <- all_results[[loc]]$clim$monthly[[m_str]]
      
      if (is.null(target) || is.null(clim)) next
      
      # Define range for top 150m (Indices 1 to 151 in a 1m grid)
      idx_150 <- 1:151
      
      # 2. Calculate Peak Anomalies (Extremums)
      # Temperature: We look for the maximum positive warming
      t_diff   <- target$temp[idx_150] - clim$temp[idx_150]
      temp_ano <- max(t_diff, na.rm = TRUE)
      # Optional: Find depth of peak warming
      temp_depth <- all_results[[loc]]$target$grid[which.max(t_diff)]
      
      # Salinity: Look for the largest deviation (Freshening or Salinification)
      s_diff   <- target$salt[idx_150] - clim$salt[idx_150]
      salt_ano <- s_diff[which.max(abs(s_diff))] # Signed value of max magnitude
      
      # Density: Look for the maximum decrease (most negative anomaly)
      r_diff   <- target$rho[idx_150] - clim$rho[idx_150]
      rho_ano  <- min(r_diff, na.rm = TRUE)
      
      # 3. Stratification Intensity (N2 Absolute Values)
      n2_peak_2023 <- max(target$n2, na.rm=TRUE)
      n2_peak_clim <- max(clim$n2, na.rm=TRUE)
      
      # Calculate the absolute difference (Anomaly) in s^-2
      n2_anomaly_abs <- n2_peak_2023 - n2_peak_clim
      
      # Store for display
      summary_stats <- rbind(summary_stats, data.frame(
        Region = loc,
        Month = month_names[m_str],
        Peak_Temp_Ano = round(temp_ano, 2),
        Max_Density_Drop = round(rho_ano, 3),
        MLD_Change_m = round(mld_shoal, 1),
        N2_Peak_2023 = round(n2_peak_2023, 6),   # Absolute value
        N2_Anomaly_Abs = round(n2_anomaly_abs, 6) # Absolute difference
      ))
    }
  }
  
  print(summary_stats)
  
  # Save this summary table for your Results section
  write.csv(summary_stats, "MHW_Peak_Anomalies_150m.csv", row.names = FALSE)