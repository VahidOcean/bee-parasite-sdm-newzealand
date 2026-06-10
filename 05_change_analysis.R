# =============================================================================
# 05_change_analysis.R
# Project: Varroa destructor SDM — New Zealand
#
# Purpose: Compute area statistics for habitat gain, loss, and stable zones
#          across all four future climate scenarios. Produces Table 3 of the
#          manuscript and centroid shift analysis.
#
# Inputs:
#   outputs/maps/suitability_current_varroa.tif
#   outputs/maps/suitability_{scenario}.tif  (x4)
#   outputs/maps/change_{scenario}.tif       (x4)
#   outputs/tables/thresholds.csv
#
# Outputs:
#   outputs/tables/area_statistics.csv
#   outputs/tables/centroid_shifts.csv
# =============================================================================

library(terra)
library(dplyr)

# --- 1. Load rasters and threshold ------------------------------------------
cat("Loading rasters and thresholds...\n")

nz_tight <- terra::ext(165, 179, -48, -33)

crop_rast <- function(path) terra::crop(terra::rast(path), nz_tight)

current_varroa <- crop_rast("outputs/maps/suitability_current_varroa.tif")

sc_names <- c("ssp245_2050","ssp245_2070","ssp585_2050","ssp585_2070")

future_maps <- setNames(
  lapply(sc_names, function(s)
    crop_rast(paste0("outputs/maps/suitability_", s, ".tif"))),
  sc_names
)

change_maps <- setNames(
  lapply(sc_names, function(s)
    crop_rast(paste0("outputs/maps/change_", s, ".tif"))),
  sc_names
)

thresholds    <- read.csv("outputs/tables/thresholds.csv")
threshold_p10 <- thresholds$threshold[thresholds$species == "Varroa destructor"]

cat("Varroa threshold:", threshold_p10, "\n")

# --- 2. Compute cell area in km² --------------------------------------------
# Approximate cell area at mean NZ latitude (~-41°)
# 1 degree latitude ≈ 111.32 km; 1 degree longitude ≈ 111.32 * cos(lat) km
mean_lat_rad  <- abs(mean(c(-34, -47.5))) * pi / 180
res_deg       <- terra::res(current_varroa)[1]
cell_area_km2 <- (res_deg * 111.32) * (res_deg * 111.32 * cos(mean_lat_rad))

cat("Approximate cell area at mean NZ latitude:", round(cell_area_km2, 2), "km²\n")

binary_current <- current_varroa >= threshold_p10
current_suitable_km2 <- sum(terra::values(binary_current)==1,
                             na.rm=TRUE) * cell_area_km2

cat("Current suitable area:", round(current_suitable_km2, 0), "km²\n")
cat("(NZ total land area: ~268,021 km² — sanity check)\n\n")

# --- 3. Area statistics per scenario ----------------------------------------
cat("Computing area statistics...\n")

area_stats <- lapply(sc_names, function(sc) {
  cm   <- change_maps[[sc]]
  vals <- terra::values(cm, na.rm=FALSE)
  bfut <- future_maps[[sc]] >= threshold_p10
  data.frame(
    scenario             = sc,
    current_suitable_km2 = round(current_suitable_km2, 0),
    future_suitable_km2  = round(
      sum(terra::values(bfut)==1, na.rm=TRUE) * cell_area_km2, 0),
    area_lost_km2        = round(sum(vals==1, na.rm=TRUE) * cell_area_km2, 0),
    area_gained_km2      = round(sum(vals==2, na.rm=TRUE) * cell_area_km2, 0),
    area_stable_km2      = round(sum(vals==3, na.rm=TRUE) * cell_area_km2, 0)
  )
}) %>% dplyr::bind_rows()

area_stats$pct_change <- round(
  (area_stats$future_suitable_km2 - area_stats$current_suitable_km2) /
    area_stats$current_suitable_km2 * 100, 1
)

cat("\nArea statistics:\n")
print(area_stats)

write.csv(area_stats, "outputs/tables/area_statistics.csv", row.names=FALSE)

# --- 4. Centroid shift analysis --------------------------------------------
cat("\nComputing centroid shifts...\n")

compute_centroid <- function(suit_rast, threshold) {
  bin  <- suit_rast >= threshold
  vals <- terra::values(bin, na.rm=FALSE)[, 1]
  xy   <- terra::crds(bin)
  suit <- terra::values(suit_rast, na.rm=FALSE)[, 1]
  ok   <- !is.na(vals) & vals == 1 & !is.na(suit)
  if (sum(ok) == 0) return(data.frame(lon=NA, lat=NA))
  data.frame(
    lon = weighted.mean(xy[ok, 1], suit[ok]),
    lat = weighted.mean(xy[ok, 2], suit[ok])
  )
}

centroids <- dplyr::bind_rows(
  data.frame(scenario="current",
             compute_centroid(current_varroa, threshold_p10)),
  lapply(sc_names, function(sc)
    data.frame(scenario=sc,
               compute_centroid(future_maps[[sc]], threshold_p10)))
)

centroids$lat_shift_km <- round(
  (centroids$lat - centroids$lat[1]) * 111.32, 1
)

cat("\nCentroid positions and latitudinal shifts:\n")
print(centroids)

write.csv(centroids, "outputs/tables/centroid_shifts.csv", row.names=FALSE)

cat("\n=== Change analysis complete ===\n")
cat("Proceed to: Rscript R/06_figures.R\n")
