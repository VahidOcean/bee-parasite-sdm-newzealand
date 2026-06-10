# =============================================================================
# 01_data_acquisition.R
# Project: Varroa destructor SDM — New Zealand
#
# Purpose: Download occurrence records from GBIF and climate layers from
#          WorldClim 2.1 / CMIP6. Saves raw data to data/raw/.
#
# Outputs:
#   data/raw/varroa_global_gbif_raw.csv   — V. destructor global occurrences
#   data/raw/apis_mellifera_nz_gbif_raw.csv — A. mellifera NZ occurrences
#   data/raw/gbif_download_dois.txt        — citable DOIs for methods section
#   data/raw/wc2.1_2.5m_bio_*.tif         — WorldClim 2.1 current climate
#   data/raw/cmip6_*                       — CMIP6 future climate layers
#
# GBIF credentials required for occ_download() (citable, reproducible):
#   Run usethis::edit_r_environ() and add:
#     GBIF_USER="your_username"
#     GBIF_PWD="your_password"
#     GBIF_EMAIL="your@email.com"
# =============================================================================

library(rgbif)
library(geodata)
library(dplyr)

source("R/functions.R")

# --- 1. GBIF: Varroa destructor (global) ------------------------------------
# Taxon key 2188249 confirmed as ACCEPTED name in GBIF backbone taxonomy.
# Using taxonKey (not scientificName) avoids silent zero-record downloads.

cat("Submitting Varroa destructor download request to GBIF...\n")

dl_varroa <- rgbif::occ_download(
  rgbif::pred("taxonKey",           2188249),
  rgbif::pred("hasCoordinate",      TRUE),
  rgbif::pred("hasGeospatialIssue", FALSE),
  rgbif::pred_gte("year",           1980),
  format = "SIMPLE_CSV"
)

cat("Download key:", rgbif::occ_download_meta(dl_varroa)$key, "\n")
cat("Waiting for GBIF to prepare download...\n")
rgbif::occ_download_wait(dl_varroa, status_ping = 30)

varroa_raw <- rgbif::occ_download_get(dl_varroa, path = "data/raw") %>%
  rgbif::occ_download_import()

cat("Downloaded:", nrow(varroa_raw), "records\n")

# Save citable DOI for Methods section
varroa_doi <- rgbif::occ_download_meta(dl_varroa)$doi
cat("GBIF DOI:", varroa_doi, "\n")
write(paste0("Varroa destructor GBIF DOI: ", varroa_doi),
      "data/raw/gbif_download_dois.txt", append = FALSE)

write.csv(flatten_gbif(varroa_raw),
          "data/raw/varroa_global_gbif_raw.csv",
          row.names = FALSE)

# --- 2. GBIF: Apis mellifera (New Zealand) ----------------------------------
cat("\nDownloading Apis mellifera NZ records...\n")

host_raw <- rgbif::occ_data(
  scientificName     = "Apis mellifera",
  country            = "NZ",
  hasCoordinate      = TRUE,
  hasGeospatialIssue = FALSE,
  limit              = 10000
)$data

cat("Downloaded:", nrow(host_raw), "records\n")

write.csv(flatten_gbif(host_raw),
          "data/raw/apis_mellifera_nz_gbif_raw.csv",
          row.names = FALSE)

cat("Host data saved.\n")

# --- 3. WorldClim 2.1 — current climate (1970-2000 baseline) ---------------
cat("\nDownloading WorldClim 2.1 bioclimatic variables (2.5 arc-min)...\n")

bioclim_current <- geodata::worldclim_global(
  var  = "bio",
  res  = 2.5,
  path = "data/raw"
)

cat("WorldClim layers downloaded:", terra::nlyr(bioclim_current), "\n")

# --- 4. CMIP6 future climate (MRI-ESM2-0) -----------------------------------
# Four scenarios: SSP2-4.5 and SSP5-8.5 x 2050s and 2070s
cat("\nDownloading CMIP6 future climate layers...\n")

scenarios <- list(
  ssp245_2050 = list(ssp = "245", time = "2041-2060"),
  ssp245_2070 = list(ssp = "245", time = "2061-2080"),
  ssp585_2050 = list(ssp = "585", time = "2041-2060"),
  ssp585_2070 = list(ssp = "585", time = "2061-2080")
)

for (sc_name in names(scenarios)) {
  sc <- scenarios[[sc_name]]
  cat("  Downloading:", sc_name, "\n")
  geodata::cmip6_world(
    model = "MRI-ESM2-0",
    ssp   = sc$ssp,
    time  = sc$time,
    var   = "bioc",
    res   = 2.5,
    path  = "data/raw"
  )
}

cat("\n=== Data acquisition complete ===\n")
cat("Raw data saved to data/raw/\n")
cat("Proceed to: Rscript R/02_data_cleaning.R\n")
