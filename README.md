“Argo_Data_Retrieval.R”

This script serves as the primary data retrieval for the project, utilizing the “argoFloats” and “oce” libraries to interface with the International Argo Program’s Global Data Assembly Centers. The workflow automates the acquisition of profiling float data within a specific spatial bounding box (35°N–60°N, 30°W–0°E) and a temporal window (May–August 2023) to capture the selected North Atlantic Marine Heatwave. Selected export parameters were temperature, salinity, and pressure, so that TEOS-10 Variables could be calculated in further scripts. Quality Control (QC) filtering is performed, and the adjusted data is prioritized when generating the export tables (CSV format).

---

“Important_Bits.ipynb”

This Jupyter Notebook serves as the primary integration hub for the 2023 Northeastern Atlantic MHW study, synthesizing in-situ Argo observations with satellite-derived surface products and ERA5 atmospheric reanalysis. The notebook is structured to facilitate the analysis of the MHW by mapping atmospheric flux dynamics directly onto the high-resolution hydrographic transects.

It consists of multiple analytical components, these being:

• The Transect Geometry & Spatial Mapping: Implements a geospatial logic using the geopy library to define a ~2,000 km transect. It calculates non-overlapping search radii for three primary midpoints (Close, Middle, and Far).
• TEOS-10 Point & Layer Diagnostics: A Python-based implementation of the gsw library that processes concatenated Argo data to derive Conservative Temperature, Absolute Salinity, and in-situ density and calculates the Brunt-Väisälä Frequency, to diagnose water column stratification.
• Surface Lifecycle Analysis: Automated extraction of SST, SSS, and SSD from multi-file NetCDF datasets (NASA/CMEMS). It includes a “neighborhood pixel” validation routine (3×3 grid) for every sampled MHW stage.
• MHW Severity Index: Implements the vertical severity framework (based on Sen Gupta et al 2020 and Malan et al. 2025) to quantify thermal anomalies relative to the 90th percentile climatology, calculating penetration depths and maximum subsurface intensification.
• Atmospheric Flux Integration (ERA5): Temporal matching (within 24h) of Argo Floats surfacing to capture: Precipitation, Evaporation, and Wind Speed. It also allows the calculation of the Net Freshwater Flux (Evaporation - Precipitation).

---

“MLD_and_OHC_Calculation.R”

Argo Integrated Processing and Statistical Visualization Workflow
This comprehensive R workflow performs a scientific analysis of Argo profiling data to quantify the thermodynamic shifts associated with the 2023 Northeastern Atlantic MHW. The script is structured in two distinct phases: 1) a data ingestion phase that downloads and caches raw spatial subsets as RDS files, and 2) a calculation phase that derives physical metrics and generates plots.

Parts:

• Sensor-Prioritized Ingestion: Implements a robust extraction logic that prioritizes “Adjusted” sensor values over raw data, full high-quality profiles.
• Vertical Gridding & Integration: Standardizes irregular Argo profiles onto a 1 m vertical grid using linear interpolation. It calculates Ocean Heat Content (OHC) using a trapezoidal Riemann sum integration.
• Mixed Layer Dynamics: Derived using a 0.2 °C temperature threshold from a 10 m reference depth (after De Boyer Montegut 2004) to quantify shoaling
• Statistical Validation: Includes automated non-parametric significance testing (Wilcoxon rank-sum test) via the ggpubr library to compare the 2023 anomalies against the 15-year climatological baseline.

---

"climatology_plotting.R"

Argo Comparative Thermodynamics and Climatological Baseline Workflow
This script facilitates a comparative analysis between the 2023 Northeastern Atlantic Marine Heatwave and a 15-year climatological baseline (2000–2015). It implements a processing pipeline that prioritizes adjusted parameters to then derive key thermodynamic variables (Temperature, Salinity, Pressure, Buoyancy Frequency) using the TEOS-10 framework. The analysis is spatially focused on three key regions (MHW-Close, MHW-Mid, and MHW-Far) and extracts data within a 300 km radius.

Modules:

• Vertical Grid Interpolation: Standardizes irregular profiling data onto a consistent 1 m vertical grid (from 0 to 2000 m) to allow for direct point-to-point comparison between years.
• Thermodynamic Derivations: Uses the gsw (Gibbs SeaWater) library to calculate Absolute Salinity, Conservative Temperature, and In-situ Density as well as Buoyancy Frequency to quantify stratification.
