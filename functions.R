# =============================================================================
# functions.R
# Project: Varroa destructor SDM — New Zealand
#
# Purpose: All shared helper functions used across the analysis pipeline.
#          Source this file at the top of every script with: source("R/functions.R")
# =============================================================================

library(terra)
library(dplyr)


# =============================================================================
# DATA CLEANING
# =============================================================================

#' Remove nested list columns from a GBIF data.frame
#'
#' GBIF occ_data() and occ_download_import() return columns such as `media`,
#' `issues`, and `extensions` as list-columns. These cannot be written to CSV.
#' This function removes them silently.
#'
#' @param df A data.frame returned by rgbif functions.
#' @return A data.frame with only atomic (non-list) columns.
flatten_gbif <- function(df) {
  if (is.null(df)) return(NULL)
  df[, sapply(df, function(x) !is.list(x)), drop = FALSE]
}


#' Clean and raster-cell thin occurrence records
#'
#' Applies coordinate validity filters and reduces spatial autocorrelation
#' by retaining one record per raster grid cell (cell-based thinning).
#'
#' @param df         A data.frame with columns decimalLongitude, decimalLatitude,
#'                   year, basisOfRecord.
#' @param ras        A SpatRaster defining the modelling grid resolution.
#' @param min_year   Minimum year to retain (default 1980).
#' @return A cleaned data.frame with columns lon, lat, year, basisOfRecord.
clean_occ_raster <- function(df, ras, min_year = 1980) {

  # Standardise column names (handle both occ_data and occ_download formats)
  if ("decimallongitude" %in% tolower(names(df))) {
    names(df) <- tolower(names(df))
  }
  if (!"decimalLongitude" %in% names(df) && "decimallongitude" %in% names(df)) {
    df <- dplyr::rename(df,
      decimalLongitude = decimallongitude,
      decimalLatitude  = decimallatitude
    )
  }

  cat("  Input records:", nrow(df), "\n")

  # Step 1: coordinate and record quality filters
  df_clean <- df %>%
    dplyr::filter(
      !is.na(decimalLongitude), !is.na(decimalLatitude),
      decimalLongitude >= -180, decimalLongitude <= 180,
      decimalLatitude  >= -90,  decimalLatitude  <= 90,
      is.na(year) | year >= min_year,
      !basisOfRecord %in% c("FOSSIL_SPECIMEN", "LIVING_SPECIMEN")
    ) %>%
    dplyr::rename(lon = decimalLongitude, lat = decimalLatitude)

  cat("  After coordinate filter:", nrow(df_clean), "\n")

  # Step 2: raster-cell thinning
  pts   <- terra::vect(df_clean, geom = c("lon","lat"), crs = "EPSG:4326")
  cells <- terra::cellFromXY(ras, terra::crds(pts))

  df_clean$cell <- cells
  df_clean <- df_clean %>%
    dplyr::filter(!is.na(cell)) %>%
    dplyr::distinct(cell, .keep_all = TRUE) %>%
    dplyr::select(-cell)

  cat("  After raster-cell thinning:", nrow(df_clean), "\n")
  df_clean
}


#' Safe write: only writes if df is non-NULL
#'
#' @param df   A data.frame (or NULL).
#' @param path File path to write to.
safe_write <- function(df, path) {
  if (is.null(df)) {
    warning("Skipping write — data is NULL: ", path)
    return(invisible(NULL))
  }
  write.csv(flatten_gbif(df), path, row.names = FALSE)
  cat("Saved:", path, "(", nrow(df), "rows)\n")
}


#' Safe GBIF occ_data download with NULL check
#'
#' @param scientific_name Species scientific name string.
#' @param country_code    ISO2 country code (or NULL for global).
#' @param limit           Maximum records to return.
#' @return A data.frame or NULL if download failed.
safe_occ_data <- function(scientific_name, country_code = NULL,
                            limit = 10000) {
  result <- rgbif::occ_data(
    scientificName     = scientific_name,
    country            = country_code,
    hasCoordinate      = TRUE,
    hasGeospatialIssue = FALSE,
    limit              = limit
  )
  df <- result$data
  if (is.null(df) || nrow(df) == 0) {
    warning("No records returned for: ", scientific_name)
    return(NULL)
  }
  cat("Downloaded", nrow(df), "records for", scientific_name, "\n")
  df
}


# =============================================================================
# VARIABLE SELECTION
# =============================================================================

#' Iteratively remove collinear predictors
#'
#' At each step, identifies the variable involved in the most pairwise
#' correlations above the threshold and removes it. Priority variables
#' are protected from removal where possible.
#'
#' @param cor_mat   Pearson correlation matrix (variables x variables).
#' @param threshold Absolute correlation threshold (default 0.7).
#' @param priority  Character vector of variable names to protect.
#' @return List with elements: `selected` (kept) and `removed` (dropped).
remove_correlated <- function(cor_mat, threshold = 0.7, priority = NULL) {
  remaining <- colnames(cor_mat)
  removed   <- c()

  repeat {
    sub_mat  <- cor_mat[remaining, remaining]
    high_cor <- which(
      abs(sub_mat) > threshold & upper.tri(sub_mat),
      arr.ind = TRUE
    )
    if (nrow(high_cor) == 0) break

    all_involved <- c(rownames(high_cor),
                      colnames(sub_mat)[high_cor[, 2]])
    involved     <- table(all_involved)
    non_priority <- names(involved)[!names(involved) %in% priority]

    to_remove <- if (length(non_priority) > 0) {
      non_priority[which.max(involved[non_priority])]
    } else {
      names(which.max(involved))
    }

    removed   <- c(removed, to_remove)
    remaining <- setdiff(remaining, to_remove)
  }

  list(selected = remaining, removed = removed)
}


# =============================================================================
# MODEL PREDICTION
# =============================================================================

#' Project a maxnet model onto a SpatRaster (NZ extent)
#'
#' Avoids terra/maxnet incompatibility by extracting raster values to a
#' data.frame, predicting on complete cases only, and filling back into
#' the raster geometry.
#'
#' @param predictors  A SpatRaster with named layers matching `vars`.
#' @param model       A fitted maxnet model object.
#' @param vars        Character vector of predictor variable names.
#' @return A single-layer SpatRaster of habitat suitability (cloglog scale).
predict_nz <- function(predictors, model, vars) {
  pred_vals    <- as.data.frame(predictors, xy = TRUE, na.rm = FALSE)
  complete_idx <- complete.cases(pred_vals[, vars])

  preds <- predict(
    model,
    newdata = pred_vals[complete_idx, vars],
    type    = "cloglog"
  )

  suit_vals               <- rep(NA_real_, nrow(pred_vals))
  suit_vals[complete_idx] <- preds

  out <- predictors[[1]]
  terra::values(out) <- suit_vals
  names(out) <- "suitability"
  out
}


# =============================================================================
# SESSION MANAGEMENT
# =============================================================================

#' Standard session starter
#'
#' Reloads all terra objects from disk (pointers do not survive .RData saves)
#' and loads plain R objects from the checkpoint file.
#' Call this at the start of every interactive session.
#'
#' @param checkpoint_path Path to the .RData checkpoint file.
load_session <- function(checkpoint_path = "data/processed/workspace_checkpoint.RData") {

  # Load plain R objects
  if (file.exists(checkpoint_path)) {
    load(checkpoint_path, envir = .GlobalEnv)
    cat("Checkpoint loaded:", checkpoint_path, "\n")
  } else {
    warning("Checkpoint not found: ", checkpoint_path)
  }

  # Reload terra objects (always reload from disk — never save in .RData)
  bioclim_current <- geodata::worldclim_global(
    var = "bio", res = 2.5, path = "data/raw"
  )
  names(bioclim_current) <- paste0("bio", 1:19)
  assign("bioclim_current", bioclim_current, envir = .GlobalEnv)
  assign("ref_raster",      bioclim_current[[1]], envir = .GlobalEnv)

  # Rebuild predictor stack from selected_vars if available
  if (exists("selected_vars", envir = .GlobalEnv)) {
    sv <- get("selected_vars", envir = .GlobalEnv)
    assign("predictors_global", bioclim_current[[sv]], envir = .GlobalEnv)
    cat("Predictor stack rebuilt:", paste(sv, collapse=", "), "\n")
  }

  cat("Session ready.\n")
}


#' Save checkpoint (excludes terra objects which cannot be serialised)
#'
#' @param ... Named R objects to save (do NOT include SpatRaster objects).
#' @param path Output path for the .RData file.
save_checkpoint <- function(..., path = "data/processed/workspace_checkpoint.RData") {
  save(..., file = path)
  cat("Checkpoint saved:", path, "\n")
}
