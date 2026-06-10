# =============================================================================
# 04_projections.R
# Project: Varroa destructor SDM — New Zealand
#
# Purpose: Project Varroa destructor and Apis mellifera MaxEnt models onto
#          New Zealand under current (1970-2000) and future climate scenarios
#          (SSP2-4.5 and SSP5-8.5; 2050s and 2070s). Computes co-occurrence
#          risk surfaces as min(parasite, host suitability).
#
# Inputs:
#   outputs/models/best_model_varroa.rds
#   outputs/models/best_model_host.rds
#   data/processed/selected_variables.rds
#   data/processed/varroa_global_clean.csv  (for threshold computation)
#   data/raw/wc2.1_2.5m_bio_*.tif
#   data/raw/cmip6_*
#
# Outputs:
#   outputs/maps/suitability_current_varroa.tif
#   outputs/maps/suitability_current_host.tif
#   outputs/maps/overlap_current.tif
#   outputs/maps/suitability_{scenario}.tif     (x4)
#   outputs/maps/host_suitability_{scenario}.tif (x4)
#   outputs/maps/overlap_{scenario}.tif          (x4)
#   outputs/maps/change_{scenario}_fixed.tif     (x4)
#   outputs/tables/model_validation_nz.csv
#   outputs/tables/thresholds.csv
# =============================================================================

library(terra)
library(geodata)
library(sf)
library(dplyr)
library(maxnet)

source("R/functions.R")

# --- 1. Load models and data ------------------------------------------------
cat("Loading models and data...\n")

best_varroa_model <- readRDS("outputs/models/best_model_varroa.rds")
best_host_model   <- readRDS("outputs/models/best_model_host.rds")
selected_vars     <- readRDS("data/processed/selected_variables.rds")
varroa_clean      <- read.csv("data/processed/varroa_global_clean.csv")
varroa_nz         <- read.csv("data/processed/varroa_nz_validation.csv")

# --- 2. Load and prepare NZ climate layers ---------------------------------
cat("Preparing NZ climate layers...\n")

bioclim_current <- geodata::worldclim_global(
  var="bio", res=2.5, path="data/raw"
)
names(bioclim_current) <- paste0("bio", 1:19)

nz_boundary <- geodata::gadm(country="NZL", level=0, path="data/raw")
nz_sf       <- sf::st_as_sf(nz_boundary)
nz_ext      <- terra::ext(nz_boundary) + 1
nz_tight    <- terra::ext(165, 179, -48, -33)

predictors_nz <- terra::mask(
  terra::crop(bioclim_current[[selected_vars]], nz_ext),
  terra::vect(nz_sf)
)

cat("NZ predictor stack:", paste(names(predictors_nz), collapse=", "), "\n")

# --- 3. Project models onto current NZ climate -----------------------------
cat("\nProjecting onto current NZ climate...\n")

current_varroa <- predict_nz(predictors_nz, best_varroa_model, selected_vars)
current_host   <- predict_nz(predictors_nz, best_host_model,   selected_vars)
current_overlap <- min(current_varroa, current_host)
names(current_overlap) <- "suitability"

cat("Varroa suitability range:",
    round(terra::minmax(current_varroa, compute=TRUE), 3), "\n")
cat("Host suitability range:  ",
    round(terra::minmax(current_host,   compute=TRUE), 3), "\n")

terra::writeRaster(current_varroa,  "outputs/maps/suitability_current_varroa.tif", overwrite=TRUE)
terra::writeRaster(current_host,    "outputs/maps/suitability_current_host.tif",   overwrite=TRUE)
terra::writeRaster(current_overlap, "outputs/maps/overlap_current.tif",            overwrite=TRUE)

# --- 4. Compute thresholds (10th percentile of training occurrence suitability)
cat("\nComputing classification thresholds...\n")

occ_pts_varroa <- terra::vect(varroa_clean, geom=c("lon","lat"), crs="EPSG:4326")
occ_env_varroa <- as.data.frame(
  terra::extract(bioclim_current[[selected_vars]], occ_pts_varroa, ID=FALSE)
)
occ_env_varroa <- occ_env_varroa[complete.cases(occ_env_varroa), ]

train_suit_varroa <- predict(best_varroa_model,
                              newdata=occ_env_varroa,
                              type="cloglog")
threshold_varroa <- quantile(train_suit_varroa, probs=0.10, na.rm=TRUE)

# Host threshold from NZ training occurrences
host_nz_clean <- read.csv("data/processed/apis_mellifera_nz_clean.csv")
host_pts      <- terra::vect(host_nz_clean, geom=c("lon","lat"), crs="EPSG:4326")
host_env      <- as.data.frame(
  terra::extract(bioclim_current[[selected_vars]], host_pts, ID=FALSE)
)
host_env      <- host_env[complete.cases(host_env), ]
train_suit_host <- predict(best_host_model, newdata=host_env, type="cloglog")
threshold_host  <- quantile(train_suit_host, probs=0.10, na.rm=TRUE)

cat("Varroa threshold (p10):", round(threshold_varroa, 4), "\n")
cat("Host threshold (p10):  ", round(threshold_host,   4), "\n")

write.csv(
  data.frame(
    species   = c("Varroa destructor", "Apis mellifera"),
    threshold = c(round(threshold_varroa, 4), round(threshold_host, 4)),
    method    = "10th percentile training occurrence suitability"
  ),
  "outputs/tables/thresholds.csv",
  row.names = FALSE
)

# --- 5. Validate against NZ occurrences ------------------------------------
cat("\nValidating against NZ occurrence records...\n")

nz_occ_pts <- terra::vect(varroa_nz, geom=c("lon","lat"), crs="EPSG:4326")
nz_pred    <- as.data.frame(
  terra::extract(current_varroa, nz_occ_pts, ID=FALSE)
)
names(nz_pred) <- "suitability"

validation_summary <- data.frame(
  n_occurrences         = nrow(nz_pred),
  mean_suitability      = round(mean(nz_pred$suitability, na.rm=TRUE), 3),
  min_suitability       = round(min( nz_pred$suitability, na.rm=TRUE), 3),
  max_suitability       = round(max( nz_pred$suitability, na.rm=TRUE), 3),
  n_above_threshold     = sum(nz_pred$suitability >= threshold_varroa,
                               na.rm=TRUE),
  pct_above_threshold   = round(
    sum(nz_pred$suitability >= threshold_varroa, na.rm=TRUE) /
      nrow(nz_pred) * 100, 1)
)

cat("\nNZ validation summary:\n")
print(validation_summary)

write.csv(validation_summary, "outputs/tables/model_validation_nz.csv",
          row.names=FALSE)

# --- 6. Future projections --------------------------------------------------
cat("\nRunning future projections...\n")

scenarios <- list(
  ssp245_2050 = list(ssp="245", time="2041-2060"),
  ssp245_2070 = list(ssp="245", time="2061-2080"),
  ssp585_2050 = list(ssp="585", time="2041-2060"),
  ssp585_2070 = list(ssp="585", time="2061-2080")
)

binary_current <- current_varroa >= threshold_varroa

for (sc_name in names(scenarios)) {
  sc <- scenarios[[sc_name]]
  cat("\nScenario:", sc_name, "\n")

  # Load future climate
  fut_raw <- geodata::cmip6_world(
    model="MRI-ESM2-0", ssp=sc$ssp, time=sc$time,
    var="bioc", res=2.5, path="data/raw"
  )
  names(fut_raw) <- paste0("bio", 1:19)

  fut_nz <- terra::mask(
    terra::crop(fut_raw[[selected_vars]], nz_ext),
    terra::vect(nz_sf)
  )

  # Project both species
  fut_varroa  <- predict_nz(fut_nz, best_varroa_model, selected_vars)
  fut_host    <- predict_nz(fut_nz, best_host_model,   selected_vars)
  fut_overlap <- min(fut_varroa, fut_host)
  names(fut_overlap) <- "suitability"

  cat("  Varroa suitability:",
      round(terra::minmax(fut_varroa, compute=TRUE), 3), "\n")

  # Save suitability maps
  terra::writeRaster(fut_varroa,
    paste0("outputs/maps/suitability_", sc_name, ".tif"),
    overwrite=TRUE)
  terra::writeRaster(fut_host,
    paste0("outputs/maps/host_suitability_", sc_name, ".tif"),
    overwrite=TRUE)
  terra::writeRaster(fut_overlap,
    paste0("outputs/maps/overlap_", sc_name, ".tif"),
    overwrite=TRUE)

  # --- Change classification -----------------------------------------------
  # 0 = stable unsuitable, 1 = lost, 2 = gained, 3 = stable suitable
  bin_future  <- fut_varroa >= threshold_varroa

  cur_vals    <- terra::values(binary_current, na.rm=FALSE)[, 1]
  fut_vals    <- terra::values(bin_future,     na.rm=FALSE)[, 1]

  change_vals <- rep(NA_integer_, length(cur_vals))
  change_vals[!is.na(cur_vals) & cur_vals==0 & !is.na(fut_vals) & fut_vals==0] <- 0L
  change_vals[!is.na(cur_vals) & cur_vals==1 & !is.na(fut_vals) & fut_vals==0] <- 1L
  change_vals[!is.na(cur_vals) & cur_vals==0 & !is.na(fut_vals) & fut_vals==1] <- 2L
  change_vals[!is.na(cur_vals) & cur_vals==1 & !is.na(fut_vals) & fut_vals==1] <- 3L

  change <- binary_current
  terra::values(change) <- change_vals

  cat("  Change categories (0=unsuit, 1=lost, 2=gained, 3=stable):\n")
  print(table(change_vals, useNA="always"))

  terra::writeRaster(change,
    paste0("outputs/maps/change_", sc_name, ".tif"),
    overwrite=TRUE)
}

cat("\n=== Projections complete ===\n")
cat("Proceed to: Rscript R/05_change_analysis.R\n")
