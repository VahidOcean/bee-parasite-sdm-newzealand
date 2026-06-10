# =============================================================================
# 00_setup.R
# Project: Climate change-driven shifts in habitat suitability of
#          Varroa destructor and Apis mellifera in New Zealand
# Author:  Vahid Sepahvand
# Date:    2024
#
# Purpose: Install required packages and create project directory structure.
#          Run this script ONCE before any other script.
# =============================================================================

# --- Required packages -------------------------------------------------------
packages <- c(
  # Data download
  "rgbif",        # GBIF occurrence data download
  # Spatial
  "terra",        # Raster operations
  "sf",           # Vector operations
  "geodata",      # WorldClim, CMIP6, and GADM boundary data
  # Thinning
  "spThin",       # Spatial thinning (legacy; raster-cell method used here)
  # SDM
  "ENMeval",      # MaxEnt tuning and spatial block cross-validation
  "maxnet",       # MaxEnt R implementation
  # Evaluation
  "ecospat",      # Continuous Boyce Index
  # Data wrangling
  "dplyr",
  "tidyr",
  # Visualisation
  "ggplot2",
  "patchwork",
  "scales",
  "corrplot"
)

# Install any missing packages
installed <- rownames(installed.packages())
to_install <- packages[!packages %in% installed]
if (length(to_install) > 0) {
  message("Installing: ", paste(to_install, collapse = ", "))
  install.packages(to_install)
} else {
  message("All packages already installed.")
}

# --- Project directory structure ---------------------------------------------
dirs <- c(
  "data/raw",
  "data/processed",
  "outputs/maps",
  "outputs/figures",
  "outputs/tables",
  "outputs/models"
)

for (d in dirs) {
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
}

message("Project directories created.")
message("Run scripts in order: 01 -> 02 -> 03 -> 04 -> 05 -> 06")
