# =============================================================================
# 03_model_fitting.R
# Project: Varroa destructor SDM — New Zealand
#
# Purpose: Fit MaxEnt models for Varroa destructor (global training) and
#          Apis mellifera (NZ training) using ENMeval with spatial block
#          cross-validation. Selects optimal settings by minimum AICc.
#
# Inputs:
#   data/processed/varroa_global_clean.csv
#   data/processed/apis_mellifera_nz_clean.csv
#   data/processed/background_points_global.csv
#   data/processed/background_points_nz.csv
#   data/processed/selected_variables.rds
#   data/raw/wc2.1_2.5m_bio_*.tif
#
# Outputs:
#   outputs/models/enmeval_varroa.rds
#   outputs/models/enmeval_host.rds
#   outputs/models/best_model_varroa.rds
#   outputs/models/best_model_host.rds
#   outputs/tables/enmeval_varroa_results.csv
#   outputs/tables/enmeval_host_results.csv
#   outputs/figures/enmeval_aicc_varroa.png
#   outputs/figures/enmeval_auc_varroa.png
# =============================================================================

library(terra)
library(geodata)
library(ENMeval)
library(maxnet)
library(dplyr)

source("R/functions.R")

# --- 1. Load data -----------------------------------------------------------
cat("Loading cleaned data...\n")

varroa_clean  <- read.csv("data/processed/varroa_global_clean.csv")
host_clean    <- read.csv("data/processed/apis_mellifera_nz_clean.csv")
bg_global     <- read.csv("data/processed/background_points_global.csv")
bg_nz         <- read.csv("data/processed/background_points_nz.csv")
selected_vars <- readRDS("data/processed/selected_variables.rds")

cat("Varroa occurrences:", nrow(varroa_clean), "\n")
cat("Host occurrences:  ", nrow(host_clean),   "\n")
cat("Selected variables:", paste(selected_vars, collapse=", "), "\n")

# --- 2. Load and prepare predictor rasters ----------------------------------
cat("\nLoading predictor rasters...\n")

bioclim_current <- geodata::worldclim_global(
  var="bio", res=2.5, path="data/raw"
)
names(bioclim_current) <- paste0("bio", 1:19)
predictors_global <- bioclim_current[[selected_vars]]

# NZ extent for host model
nz_boundary    <- geodata::gadm(country="NZL", level=0, path="data/raw")
nz_sf          <- sf::st_as_sf(nz_boundary)
nz_ext         <- terra::ext(nz_boundary) + 1
predictors_nz  <- terra::mask(
  terra::crop(bioclim_current[[selected_vars]], nz_ext),
  terra::vect(nz_sf)
)

# Occurrence coordinates as plain data.frames
varroa_coords <- data.frame(lon=varroa_clean$lon, lat=varroa_clean$lat)
host_coords   <- data.frame(lon=host_clean$lon,   lat=host_clean$lat)

# --- 3. ENMeval: Varroa destructor (global) ---------------------------------
cat("\n--- Fitting Varroa destructor model ---\n")
cat("Testing", 5*4, "parameter combinations...\n")
cat("This may take 15-30 minutes.\n\n")

set.seed(42)
enmeval_varroa <- ENMeval::ENMevaluate(
  occs      = varroa_coords,
  envs      = predictors_global,
  bg        = bg_global,
  algorithm = "maxnet",
  tune.args = list(
    rm = c(0.5, 1, 1.5, 2, 3),
    fc = c("L", "LQ", "LQH", "H")
  ),
  partitions = "block",
  partition.settings = list(orientation = "lat_lon"),
  taxon.name   = "Varroa_destructor",
  parallel     = FALSE,   # set TRUE to speed up (may cause errors on some systems)
  updateProgress = FALSE
)

# Extract results
varroa_results <- enmeval_varroa@results
varroa_results_clean <- varroa_results[!is.na(varroa_results$AICc), ]

# Select optimal model (min AICc)
best_varroa_idx   <- which.min(varroa_results_clean$AICc)
best_varroa_model <- enmeval_varroa@models[[
  as.integer(rownames(varroa_results_clean)[best_varroa_idx])
]]

cat("\n=== VARROA MODEL — optimal settings ===\n")
cat("rm:             ", varroa_results_clean$rm[best_varroa_idx],          "\n")
cat("fc:             ", varroa_results_clean$fc[best_varroa_idx],          "\n")
cat("AICc:           ", round(varroa_results_clean$AICc[best_varroa_idx], 2),    "\n")
cat("ncoef:          ", varroa_results_clean$ncoef[best_varroa_idx],       "\n")
cat("Validation AUC: ", round(varroa_results_clean$auc.val.avg[best_varroa_idx], 3), "\n")
cat("CBI:            ", round(varroa_results_clean$cbi.val.avg[best_varroa_idx], 3), "\n")

# Save
saveRDS(enmeval_varroa,   "outputs/models/enmeval_varroa.rds")
saveRDS(best_varroa_model,"outputs/models/best_model_varroa.rds")

write.csv(varroa_results,
          "outputs/tables/enmeval_varroa_results.csv",
          row.names = FALSE)
write.csv(varroa_results_clean %>% dplyr::arrange(AICc) %>% head(10),
          "outputs/tables/enmeval_varroa_top10.csv",
          row.names = FALSE)

# AICc diagnostic plot
fc_levels  <- unique(varroa_results$fc)
fc_colours <- c("#E24B4A","#1D9E75","#185FA5","#F4A736")
col_vec    <- fc_colours[as.integer(factor(varroa_results$fc,
                                            levels=fc_levels))]

png("outputs/figures/enmeval_aicc_varroa.png",
    width=1400, height=900, res=200)
plot(varroa_results$rm, varroa_results$AICc,
     col=col_vec, pch=16, cex=1.4,
     xlab="Regularisation multiplier (rm)",
     ylab="AICc",
     main="ENMeval — Varroa destructor model selection")
legend("topright", legend=fc_levels,
       col=fc_colours[seq_along(fc_levels)], pch=16, title="fc")
points(varroa_results_clean$rm[best_varroa_idx],
       varroa_results_clean$AICc[best_varroa_idx],
       pch=8, cex=2, lwd=2)
dev.off()

png("outputs/figures/enmeval_auc_varroa.png",
    width=1400, height=900, res=200)
plot(varroa_results$rm, varroa_results$auc.val.avg,
     col=col_vec, pch=16, cex=1.4,
     xlab="Regularisation multiplier (rm)",
     ylab="Validation AUC",
     main="ENMeval — Varroa destructor validation AUC",
     ylim=c(0.5, 1))
legend("bottomright", legend=fc_levels,
       col=fc_colours[seq_along(fc_levels)], pch=16, title="fc")
dev.off()

# --- 4. ENMeval: Apis mellifera (NZ) ----------------------------------------
cat("\n--- Fitting Apis mellifera model ---\n")
cat("Testing", 5*3, "parameter combinations (H excluded for NZ dataset)...\n")

set.seed(42)
enmeval_host <- ENMeval::ENMevaluate(
  occs      = host_coords,
  envs      = predictors_nz,
  bg        = bg_nz,
  algorithm = "maxnet",
  tune.args = list(
    rm = c(0.5, 1, 1.5, 2, 3),
    fc = c("L", "LQ", "LQH")     # H excluded: causes errors with NZ partition sizes
  ),
  partitions = "block",
  partition.settings = list(orientation = "lat_lon"),
  taxon.name   = "Apis_mellifera",
  parallel     = FALSE,
  updateProgress = FALSE
)

# Extract results
host_results       <- enmeval_host@results
host_results_clean <- host_results[!is.na(host_results$AICc), ]
best_host_idx      <- which.min(host_results_clean$AICc)
best_host_model    <- enmeval_host@models[[
  as.integer(rownames(host_results_clean)[best_host_idx])
]]

cat("\n=== HOST MODEL — optimal settings ===\n")
cat("rm:             ", host_results_clean$rm[best_host_idx],          "\n")
cat("fc:             ", host_results_clean$fc[best_host_idx],          "\n")
cat("AICc:           ", round(host_results_clean$AICc[best_host_idx], 2),    "\n")
cat("ncoef:          ", host_results_clean$ncoef[best_host_idx],       "\n")
cat("Validation AUC: ", round(host_results_clean$auc.val.avg[best_host_idx], 3), "\n")
cat("CBI:            ", round(host_results_clean$cbi.val.avg[best_host_idx], 3), "\n")

# Save
saveRDS(enmeval_host,   "outputs/models/enmeval_host.rds")
saveRDS(best_host_model,"outputs/models/best_model_host.rds")

write.csv(host_results,
          "outputs/tables/enmeval_host_results.csv",
          row.names = FALSE)

cat("\n=== Model fitting complete ===\n")
cat("Proceed to: Rscript R/04_projections.R\n")
