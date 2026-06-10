# =============================================================================
# 02_data_cleaning.R
# Project: Varroa destructor SDM — New Zealand
#
# Purpose: Clean GBIF occurrence records, apply raster-cell spatial thinning,
#          generate background points, and select non-collinear predictor
#          variables for modelling.
#
# Inputs:
#   data/raw/varroa_global_gbif_raw.csv
#   data/raw/apis_mellifera_nz_gbif_raw.csv
#   data/raw/wc2.1_2.5m_bio_*.tif
#
# Outputs:
#   data/processed/varroa_global_clean.csv
#   data/processed/apis_mellifera_nz_clean.csv
#   data/processed/background_points_global.csv
#   data/processed/background_points_nz.csv
#   data/processed/selected_variables.rds
#   outputs/tables/variable_selection.csv
#   outputs/figures/correlation_matrix.png
# =============================================================================

library(terra)
library(geodata)
library(dplyr)

source("R/functions.R")

# --- 1. Load raw data -------------------------------------------------------
cat("Loading raw occurrence data...\n")

varroa_raw <- read.csv("data/raw/varroa_global_gbif_raw.csv",
                        stringsAsFactors = FALSE)
host_raw   <- read.csv("data/raw/apis_mellifera_nz_gbif_raw.csv",
                        stringsAsFactors = FALSE)

cat("Varroa raw:", nrow(varroa_raw), "records\n")
cat("Host raw:  ", nrow(host_raw),   "records\n")

# --- 2. Load reference raster -----------------------------------------------
cat("\nLoading WorldClim reference raster...\n")

bioclim_current <- geodata::worldclim_global(
  var = "bio", res = 2.5, path = "data/raw"
)
names(bioclim_current) <- paste0("bio", 1:19)
ref_raster <- bioclim_current[[1]]

cat("Reference raster loaded:", terra::res(ref_raster)[1],
    "degree resolution\n")

# --- 3. Clean and thin occurrence records -----------------------------------
cat("\nCleaning and thinning occurrence records...\n")

varroa_clean <- clean_occ_raster(varroa_raw, ref_raster)
host_clean   <- clean_occ_raster(host_raw,   ref_raster)

cat("\nCleaning summary:\n")
cat("  Varroa global unique grid cells:", nrow(varroa_clean), "\n")
cat("  Host NZ unique grid cells:      ", nrow(host_clean),   "\n")

# NZ-only Varroa for validation
nz_boundary <- geodata::gadm(country = "NZL", level = 0, path = "data/raw")
nz_ext      <- terra::ext(nz_boundary) + 1

varroa_nz <- varroa_clean %>%
  dplyr::filter(
    lon >= terra::xmin(nz_ext), lon <= terra::xmax(nz_ext),
    lat >= terra::ymin(nz_ext), lat <= terra::ymax(nz_ext)
  )

cat("  Varroa NZ records (validation):", nrow(varroa_nz), "\n")

# Country breakdown of global Varroa records
cat("\nGlobal Varroa records by country (top 15):\n")
if ("countryCode" %in% names(varroa_clean)) {
  print(sort(table(varroa_clean$countryCode), decreasing = TRUE)[1:15])
}

# Save cleaned occurrence data
write.csv(varroa_clean, "data/processed/varroa_global_clean.csv",
          row.names = FALSE)
write.csv(host_clean,   "data/processed/apis_mellifera_nz_clean.csv",
          row.names = FALSE)
write.csv(varroa_nz,    "data/processed/varroa_nz_validation.csv",
          row.names = FALSE)

cat("\nCleaned data saved to data/processed/\n")

# --- 4. Generate background points ------------------------------------------
cat("\nGenerating background points...\n")

# Global background for Varroa model (n = 10,000)
set.seed(42)
bg_global_raw <- terra::spatSample(
  ref_raster,
  size   = 10000,
  method = "random",
  na.rm  = TRUE,
  xy     = TRUE,
  values = FALSE
)
bg_global <- data.frame(lon = bg_global_raw[, 1], lat = bg_global_raw[, 2])

# NZ background for host model (n = 5,000)
nz_sf     <- sf::st_as_sf(nz_boundary)
pred_nz   <- terra::mask(
  terra::crop(bioclim_current[[1]], nz_ext),
  terra::vect(nz_sf)
)
bg_nz_raw <- terra::spatSample(
  pred_nz,
  size   = 5000,
  method = "random",
  na.rm  = TRUE,
  xy     = TRUE,
  values = FALSE
)
bg_nz <- data.frame(lon = bg_nz_raw[, 1], lat = bg_nz_raw[, 2])

cat("  Global background points:", nrow(bg_global), "\n")
cat("  NZ background points:    ", nrow(bg_nz),     "\n")

write.csv(bg_global, "data/processed/background_points_global.csv",
          row.names = FALSE)
write.csv(bg_nz,     "data/processed/background_points_nz.csv",
          row.names = FALSE)

# --- 5. Variable selection (collinearity filtering) -------------------------
cat("\nRunning collinearity filter (|r| > 0.7)...\n")

# Extract climate values at occurrences and background
occ_pts <- terra::vect(varroa_clean, geom = c("lon","lat"), crs="EPSG:4326")
bg_pts  <- terra::vect(bg_global,    geom = c("lon","lat"), crs="EPSG:4326")

occ_env <- as.data.frame(terra::extract(bioclim_current, occ_pts, ID=FALSE))
bg_env  <- as.data.frame(terra::extract(bioclim_current, bg_pts,  ID=FALSE))
occ_env <- occ_env[complete.cases(occ_env), ]
bg_env  <- bg_env[complete.cases(bg_env),   ]

cat("  Occurrence points with complete data:", nrow(occ_env), "\n")
cat("  Background points with complete data:", nrow(bg_env),  "\n")

# Pearson correlation matrix
combined_env <- rbind(occ_env, bg_env)
cor_matrix   <- cor(combined_env, use = "pairwise.complete.obs")

# Priority variables to retain based on Varroa biology
priority_vars <- c("bio1","bio4","bio5","bio6","bio12","bio15")

var_selection  <- remove_correlated(cor_matrix,
                                    threshold = 0.7,
                                    priority  = priority_vars)
selected_vars  <- var_selection$selected

cat("\nVariables selected (n =", length(selected_vars), "):\n")
cat(" ", paste(sort(selected_vars), collapse=", "), "\n")
cat("\nVariables removed due to collinearity (n =",
    length(var_selection$removed), "):\n")
cat(" ", paste(sort(var_selection$removed), collapse=", "), "\n")

# Save variable selection results
var_table <- data.frame(
  variable       = paste0("bio", 1:19),
  selected       = paste0("bio", 1:19) %in% selected_vars,
  removed_reason = ifelse(
    paste0("bio", 1:19) %in% var_selection$removed,
    "collinear (|r| > 0.7)", ""
  )
)
write.csv(var_table, "outputs/tables/variable_selection.csv",
          row.names = FALSE)

# Save selected variables for use in subsequent scripts
saveRDS(selected_vars, "data/processed/selected_variables.rds")

# Correlation plot of selected variables
library(corrplot)
png("outputs/figures/correlation_matrix_selected.png",
    width = 1600, height = 1400, res = 200)
corrplot::corrplot(
  cor_matrix[selected_vars, selected_vars],
  method      = "color",
  type        = "lower",
  addCoef.col = "black",
  number.cex  = 0.7,
  tl.cex      = 0.9,
  title       = "Pearson correlations — selected bioclimatic variables",
  mar         = c(0, 0, 2, 0)
)
dev.off()

cat("\n=== Data cleaning complete ===\n")
cat("Proceed to: Rscript R/03_model_fitting.R\n")
