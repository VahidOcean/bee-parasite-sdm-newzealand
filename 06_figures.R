# =============================================================================
# 06_figures.R
# Project: Varroa destructor SDM — New Zealand
#
# Purpose: Generate all publication-quality figures (Figures 1-9) and save
#          as individual PNG files (300 dpi) and a single multi-page PDF
#          editable in Adobe Illustrator.
#
# Inputs:
#   outputs/maps/*.tif
#   outputs/models/best_model_varroa.rds
#   outputs/models/best_model_host.rds
#   data/processed/*.csv
#   outputs/tables/area_statistics.csv
#
# Outputs:
#   outputs/figures/Fig1_Varroa_current.png
#   outputs/figures/Fig2_Host_current.png
#   outputs/figures/Fig3_Cooccurrence_current.png
#   outputs/figures/Fig4_Varroa_future.png
#   outputs/figures/Fig5_Host_future.png
#   outputs/figures/Fig6_Cooccurrence_future.png
#   outputs/figures/Fig7_Change_maps.png
#   outputs/figures/Fig8_Area_statistics.png
#   outputs/figures/Fig9_Model_diagnostics.png
#   outputs/figures/NZ_Varroa_SDM_figures.pdf
# =============================================================================

library(ggplot2)
library(patchwork)
library(terra)
library(sf)
library(geodata)
library(dplyr)
library(tidyr)
library(scales)
library(maxnet)
library(grid)

source("R/functions.R")

# =============================================================================
# 1. LOAD ALL DATA
# =============================================================================
cat("Loading data...\n")

best_varroa_model <- readRDS("outputs/models/best_model_varroa.rds")
best_host_model   <- readRDS("outputs/models/best_model_host.rds")
selected_vars     <- readRDS("data/processed/selected_variables.rds")
varroa_nz         <- read.csv("data/processed/varroa_nz_validation.csv")
host_nz_clean     <- read.csv("data/processed/apis_mellifera_nz_clean.csv")
area_stats        <- read.csv("outputs/tables/area_statistics.csv")
thresholds        <- read.csv("outputs/tables/thresholds.csv")

threshold_varroa <- thresholds$threshold[thresholds$species=="Varroa destructor"]
threshold_host   <- thresholds$threshold[thresholds$species=="Apis mellifera"]

# Reload terra objects from disk
bioclim_current <- geodata::worldclim_global(var="bio", res=2.5, path="data/raw")
names(bioclim_current) <- paste0("bio", 1:19)

nz_boundary <- geodata::gadm(country="NZL", level=0, path="data/raw")
nz_regions  <- geodata::gadm(country="NZL", level=1, path="data/raw")
nz_sf       <- sf::st_as_sf(nz_boundary)
nz_reg_sf   <- sf::st_as_sf(nz_regions)
nz_ext      <- terra::ext(nz_boundary) + 1
nz_tight    <- terra::ext(165, 179, -48, -33)

sc_names <- c("ssp245_2050","ssp245_2070","ssp585_2050","ssp585_2070")

crop_r <- function(path) terra::crop(terra::rast(path), nz_tight)

current_varroa  <- crop_r("outputs/maps/suitability_current_varroa.tif")
current_host    <- crop_r("outputs/maps/suitability_current_host.tif")
current_overlap <- crop_r("outputs/maps/overlap_current.tif")

future_varroa   <- setNames(lapply(sc_names, function(s)
  crop_r(paste0("outputs/maps/suitability_", s, ".tif"))), sc_names)

future_host     <- setNames(lapply(sc_names, function(s)
  crop_r(paste0("outputs/maps/host_suitability_", s, ".tif"))), sc_names)

future_overlap  <- setNames(lapply(sc_names, function(s)
  crop_r(paste0("outputs/maps/overlap_", s, ".tif"))), sc_names)

change_maps     <- setNames(lapply(sc_names, function(s)
  crop_r(paste0("outputs/maps/change_", s, ".tif"))), sc_names)

# Reload occurrence environment data for response curves
occ_pts     <- terra::vect(varroa_nz, geom=c("lon","lat"), crs="EPSG:4326")
varroa_all  <- read.csv("data/processed/varroa_global_clean.csv")
occ_pts_all <- terra::vect(varroa_all, geom=c("lon","lat"), crs="EPSG:4326")
occ_env     <- as.data.frame(
  terra::extract(bioclim_current[[selected_vars]], occ_pts_all, ID=FALSE)
)
occ_env <- occ_env[complete.cases(occ_env), ]

cat("All data loaded.\n")

# =============================================================================
# 2. SHARED SETTINGS
# =============================================================================

NZ_XLIM   <- c(166, 178)
NZ_YLIM   <- c(-47.5, -34)
FONT_MIN  <- 10

suit_cols   <- c("#2C7BB6","#ABD9E9","#FFFFBF","#FDAE61","#D7191C")
risk_cols   <- c("#FFFFCC","#FEB24C","#E31A1C")
change_cols <- c("0"="#D3D1C7","1"="#E24B4A","2"="#1D9E75","3"="#185FA5")
change_labs <- c("0"="Stable unsuitable","1"="Lost",
                 "2"="Gained","3"="Stable suitable")

sc_labels <- c(
  ssp245_2050 = "SSP2-4.5  |  2041-2060",
  ssp245_2070 = "SSP2-4.5  |  2061-2080",
  ssp585_2050 = "SSP5-8.5  |  2041-2060",
  ssp585_2070 = "SSP5-8.5  |  2061-2080"
)

# --- Publication theme -------------------------------------------------------
theme_pub <- function(base_size = FONT_MIN) {
  theme_bw(base_size = base_size) +
  theme(
    text             = element_text(size=base_size, family="Helvetica"),
    plot.title       = element_text(face="bold", size=base_size+2,
                                     hjust=0.5, margin=margin(b=5)),
    plot.subtitle    = element_text(size=base_size, hjust=0.5,
                                     colour="grey35", margin=margin(b=4)),
    plot.caption     = element_text(size=base_size, colour="grey40",
                                     hjust=0, margin=margin(t=5)),
    axis.text        = element_text(size=base_size),
    axis.title       = element_blank(),
    legend.title     = element_text(face="bold", size=base_size),
    legend.text      = element_text(size=base_size),
    legend.key.height= unit(1.4,"cm"),
    legend.key.width = unit(0.45,"cm"),
    panel.grid.major = element_line(colour="grey80", linewidth=0.3),
    panel.border     = element_rect(colour="grey30", linewidth=0.6),
    strip.text       = element_text(face="bold", size=base_size),
    strip.background = element_rect(fill="grey92"),
    plot.margin      = margin(8,8,8,8)
  )
}

# --- Map helper functions ----------------------------------------------------
r2df <- function(r, vname="suitability") {
  df <- as.data.frame(r, xy=TRUE)
  names(df) <- c("x","y",vname)
  df[!is.na(df[[vname]]), ]
}

suit_map <- function(r, title_txt, subtitle_txt=NULL, caption_txt=NULL,
                     cols=suit_cols, leg_name="Habitat\nsuitability",
                     show_legend=TRUE, point_df=NULL,
                     point_fill="yellow", point_size=2.5) {
  df <- r2df(r)
  p  <- ggplot() +
    geom_sf(data=nz_sf,     fill="grey88", colour=NA) +
    geom_tile(data=df,      aes(x=x, y=y, fill=suitability)) +
    geom_sf(data=nz_reg_sf, fill=NA, colour="white",  linewidth=0.35) +
    geom_sf(data=nz_sf,     fill=NA, colour="grey25", linewidth=0.5) +
    scale_fill_gradientn(
      colours=cols, limits=c(0,1), name=leg_name,
      guide=guide_colorbar(barwidth=1, barheight=9,
                           ticks.colour="grey30",
                           frame.colour="grey30")
    ) +
    coord_sf(xlim=NZ_XLIM, ylim=NZ_YLIM, expand=FALSE,
             crs=sf::st_crs(4326)) +
    labs(title=title_txt, subtitle=subtitle_txt, caption=caption_txt) +
    theme_pub() +
    theme(legend.position=if (show_legend) "right" else "none")
  if (!is.null(point_df))
    p <- p + geom_point(data=point_df, aes(x=lon, y=lat),
                        shape=21, fill=point_fill, colour="black",
                        size=point_size, stroke=0.5, alpha=0.9)
  p
}

chg_map <- function(r, title_txt, show_legend=TRUE) {
  df     <- r2df(r, "change")
  df$cat <- factor(df$change, levels=0:3, labels=change_labs)
  ggplot() +
    geom_sf(data=nz_sf,     fill="grey88", colour=NA) +
    geom_tile(data=df,      aes(x=x, y=y, fill=cat)) +
    geom_sf(data=nz_reg_sf, fill=NA, colour="white",  linewidth=0.3) +
    geom_sf(data=nz_sf,     fill=NA, colour="grey25", linewidth=0.5) +
    scale_fill_manual(
      values=change_cols, labels=change_labs,
      name="Change category", drop=FALSE,
      guide=guide_legend(keywidth=unit(0.5,"cm"), keyheight=unit(0.5,"cm"),
                         override.aes=list(colour=NA))
    ) +
    coord_sf(xlim=NZ_XLIM, ylim=NZ_YLIM, expand=FALSE,
             crs=sf::st_crs(4326)) +
    labs(title=title_txt) +
    theme_pub() +
    theme(legend.position=if (show_legend) "right" else "none")
}

panel_2x2 <- function(map_list, titles, main_title, caption_txt=NULL,
                       type="suit", cols=suit_cols,
                       leg_name="Habitat\nsuitability") {
  panels <- lapply(seq_along(map_list), function(i) {
    last <- i == length(map_list)
    if (type=="suit")
      suit_map(map_list[[i]], titles[i], cols=cols,
               leg_name=leg_name, show_legend=last)
    else
      chg_map(map_list[[i]], titles[i], show_legend=last)
  })
  (panels[[1]] + panels[[2]]) / (panels[[3]] + panels[[4]]) +
    patchwork::plot_annotation(title=main_title, caption=caption_txt,
      theme=theme(
        plot.title  =element_text(face="bold", size=FONT_MIN+3,
                                   hjust=0.5, family="Helvetica"),
        plot.caption=element_text(size=FONT_MIN, colour="grey40",
                                   family="Helvetica")))
}

# =============================================================================
# 3. BUILD FIGURES
# =============================================================================
cat("Building figures...\n")

# --- Fig 1: Varroa current suitability --------------------------------------
fig1 <- suit_map(current_varroa,
  title_txt    = expression(italic("Varroa destructor") ~
                               "— current habitat suitability"),
  subtitle_txt = "WorldClim 2.1 baseline (1970-2000)",
  caption_txt  = paste0("Yellow points = GBIF occurrence records (n = ",
                         nrow(varroa_nz), ")"),
  point_df     = varroa_nz,
  point_fill   = "yellow"
)
cat("  Fig 1 done\n")

# --- Fig 2: Host current suitability ----------------------------------------
fig2 <- suit_map(current_host,
  title_txt    = expression(italic("Apis mellifera") ~
                               "— current habitat suitability"),
  subtitle_txt = "WorldClim 2.1 baseline (1970-2000)",
  caption_txt  = paste0("Cyan points = GBIF occurrence records (n = ",
                         nrow(host_nz_clean), ")"),
  point_df     = host_nz_clean,
  point_fill   = "cyan",
  point_size   = 1.2
)
cat("  Fig 2 done\n")

# --- Fig 3: Co-occurrence risk (current) ------------------------------------
fig3 <- suit_map(current_overlap,
  title_txt    = expression("Co-occurrence risk —" ~
                               italic("V. destructor") ~ "&" ~
                               italic("A. mellifera")),
  subtitle_txt = "min(parasite, host suitability) | current climate",
  caption_txt  = "High values = areas simultaneously suitable for both species",
  cols         = risk_cols,
  leg_name     = "Co-occurrence\nrisk"
)
cat("  Fig 3 done\n")

# --- Fig 4: Varroa future suitability 2x2 -----------------------------------
fig4 <- panel_2x2(
  future_varroa, sc_labels,
  main_title  = expression(italic("Varroa destructor") ~
                              "— projected future habitat suitability"),
  caption_txt = "MaxEnt | MRI-ESM2-0 | CMIP6"
)
cat("  Fig 4 done\n")

# --- Fig 5: Host future suitability 2x2 -------------------------------------
fig5 <- panel_2x2(
  future_host, sc_labels,
  main_title  = expression(italic("Apis mellifera") ~
                              "— projected future habitat suitability"),
  caption_txt = "MaxEnt | MRI-ESM2-0 | CMIP6"
)
cat("  Fig 5 done\n")

# --- Fig 6: Future co-occurrence risk 2x2 -----------------------------------
fig6 <- panel_2x2(
  future_overlap, sc_labels,
  main_title  = "Projected co-occurrence risk — Varroa & Apis mellifera",
  caption_txt = "Co-occurrence risk = min(parasite, host suitability) | MRI-ESM2-0 | CMIP6",
  cols        = risk_cols,
  leg_name    = "Co-occurrence\nrisk"
)
cat("  Fig 6 done\n")

# --- Fig 7: Change maps 2x2 -------------------------------------------------
fig7 <- panel_2x2(
  change_maps, sc_labels,
  main_title  = expression("Projected change in " ~
                              italic("Varroa destructor") ~
                              "habitat suitability — New Zealand"),
  caption_txt = paste0(
    "Blue = stable suitable  |  Green = gained  |  ",
    "Red = lost  |  Grey = stable unsuitable\n",
    "Threshold: 10th percentile of training occurrence suitability (p = ",
    threshold_varroa, ")"
  ),
  type = "change"
)
cat("  Fig 7 done\n")

# --- Fig 8: Area statistics bar chart ---------------------------------------
area_long <- area_stats %>%
  dplyr::select(scenario, area_lost_km2, area_gained_km2, area_stable_km2) %>%
  tidyr::pivot_longer(-scenario, names_to="cat", values_to="area_km2") %>%
  dplyr::mutate(
    cat = dplyr::recode(cat,
      "area_lost_km2"   = "Lost",
      "area_gained_km2" = "Gained",
      "area_stable_km2" = "Stable suitable"),
    scenario = dplyr::recode(scenario,
      "ssp245_2050"="SSP2-4.5\n2050s", "ssp585_2050"="SSP5-8.5\n2050s",
      "ssp245_2070"="SSP2-4.5\n2070s", "ssp585_2070"="SSP5-8.5\n2070s")
  )

fig8 <- ggplot(area_long, aes(x=scenario, y=area_km2/1000, fill=cat)) +
  geom_col(position="dodge", alpha=0.85, width=0.7,
           colour="white", linewidth=0.3) +
  scale_fill_manual(
    values=c("Lost"="#E24B4A","Gained"="#1D9E75",
             "Stable suitable"="#185FA5"), name=NULL) +
  scale_y_continuous(labels=scales::comma,
                     expand=expansion(mult=c(0,0.05))) +
  labs(
    x       = "Climate scenario and time period",
    y       = "Area (\u00d7 1,000 km\u00b2)",
    title   = expression("Changes in " ~ italic("Varroa destructor") ~
                           "suitable habitat area — New Zealand"),
    caption = paste0("Current suitable area: ",
                     scales::comma(area_stats$current_suitable_km2[1]),
                     " km\u00b2 | Threshold: p = ", threshold_varroa)
  ) +
  theme_pub() +
  theme(legend.position    ="bottom",
        legend.key.height  =unit(0.4,"cm"),
        legend.key.width   =unit(0.6,"cm"),
        panel.grid.major.x =element_blank())
cat("  Fig 8 done\n")

# --- Fig 9: Variable importance + response curves ---------------------------

# Aggregate coefficients by base variable name
beta_df <- data.frame(
  coef_name  = names(best_varroa_model$betas),
  coef_value = as.numeric(best_varroa_model$betas),
  stringsAsFactors = FALSE
)
beta_df$variable <- gsub(".*\\(([^)]+)\\).*", "\\1", beta_df$coef_name)
beta_df$variable[!grepl("\\(", beta_df$coef_name)] <-
  beta_df$coef_name[!grepl("\\(", beta_df$coef_name)]
beta_df <- beta_df %>% dplyr::filter(variable %in% selected_vars)

var_imp <- beta_df %>%
  dplyr::group_by(variable) %>%
  dplyr::summarise(importance=sum(abs(coef_value)), .groups="drop") %>%
  dplyr::arrange(dplyr::desc(importance)) %>%
  dplyr::mutate(
    var_label = dplyr::recode(variable,
      "bio2" ="BIO2: Mean diurnal\ntemperature range",
      "bio4" ="BIO4: Temperature\nseasonality",
      "bio5" ="BIO5: Max temperature\nwarmest month",
      "bio12"="BIO12: Annual\nprecipitation",
      "bio15"="BIO15: Precipitation\nseasonality"),
    var_label = factor(var_label, levels=rev(var_label))
  )

fig9a <- ggplot(var_imp, aes(x=importance, y=var_label)) +
  geom_col(fill="#1D9E75", alpha=0.85, colour="white",
           linewidth=0.4, width=0.65) +
  geom_text(aes(label=round(importance,1)),
            hjust=-0.15, size=3.2, colour="grey30") +
  scale_x_continuous(expand=expansion(mult=c(0,0.18)),
                     name="Summed absolute MaxEnt coefficient") +
  labs(title=expression(italic("V. destructor") ~ "— variable importance"),
       y=NULL) +
  theme_pub() +
  theme(panel.grid.major.y=element_blank())

# Response curves — ordered by importance
imp_order  <- var_imp$variable
var_labels <- c(
  bio2 ="BIO2: Mean diurnal\ntemperature range",
  bio4 ="BIO4: Temperature\nseasonality",
  bio5 ="BIO5: Max temp.\nwarmest month",
  bio12="BIO12: Annual\nprecipitation (mm)",
  bio15="BIO15: Precipitation\nseasonality"
)

make_resp <- function(vn, n=200) {
  vm  <- colMeans(occ_env[, selected_vars], na.rm=TRUE)
  vr  <- seq(min(occ_env[[vn]],na.rm=TRUE),
              max(occ_env[[vn]],na.rm=TRUE), length.out=n)
  nd  <- as.data.frame(matrix(rep(vm,n), nrow=n, byrow=TRUE,
                               dimnames=list(NULL,selected_vars)))
  nd[[vn]] <- vr
  data.frame(x=vr,
             suit=predict(best_varroa_model, newdata=nd, type="cloglog"),
             variable=vn)
}

resp_df <- dplyr::bind_rows(lapply(selected_vars, make_resp))
resp_df$variable <- factor(resp_df$variable, levels=imp_order)

fig9b <- ggplot(resp_df, aes(x=x, y=suit)) +
  geom_ribbon(aes(ymin=0, ymax=suit), fill="#185FA5", alpha=0.12) +
  geom_line(colour="#185FA5", linewidth=1.1) +
  facet_wrap(~variable, scales="free_x", nrow=1,
             labeller=labeller(variable=var_labels)) +
  scale_y_continuous(limits=c(0,1),
                     breaks=c(0,0.25,0.5,0.75,1),
                     name="Habitat suitability") +
  scale_x_continuous(name=NULL) +
  labs(title=expression(italic("V. destructor") ~ "— response curves")) +
  theme_pub() +
  theme(strip.text=element_text(size=FONT_MIN, face="bold"),
        panel.spacing=unit(0.5,"cm"),
        panel.grid.minor=element_blank())

fig9 <- fig9a / fig9b +
  patchwork::plot_layout(heights=c(1,1.1)) +
  patchwork::plot_annotation(
    title  ="Model diagnostics",
    caption=paste0("MaxEnt | rm=1, fc=H | Validation AUC=0.887 | ",
                    "CBI=0.873 | n=286 global occurrences | ",
                    "Variable importance = summed |coefficients| per predictor"),
    theme=theme(plot.title  =element_text(face="bold",size=FONT_MIN+3,
                                           hjust=0.5,family="Helvetica"),
                plot.caption=element_text(size=8.5,colour="grey40",
                                           family="Helvetica"))
  )
cat("  Fig 9 done\n")

# =============================================================================
# 4. SAVE INDIVIDUAL PNGs
# =============================================================================
cat("\nSaving PNG files (300 dpi)...\n")

ggsave("outputs/figures/Fig1_Varroa_current.png",    fig1, width=7,  height=9,  dpi=300, bg="white")
ggsave("outputs/figures/Fig2_Host_current.png",      fig2, width=7,  height=9,  dpi=300, bg="white")
ggsave("outputs/figures/Fig3_Cooccurrence_current.png",fig3,width=7, height=9,  dpi=300, bg="white")
ggsave("outputs/figures/Fig4_Varroa_future.png",     fig4, width=12, height=13, dpi=300, bg="white")
ggsave("outputs/figures/Fig5_Host_future.png",       fig5, width=12, height=13, dpi=300, bg="white")
ggsave("outputs/figures/Fig6_Cooccurrence_future.png",fig6,width=12, height=13, dpi=300, bg="white")
ggsave("outputs/figures/Fig7_Change_maps.png",       fig7, width=12, height=13, dpi=300, bg="white")
ggsave("outputs/figures/Fig8_Area_statistics.png",   fig8, width=8,  height=5,  dpi=300, bg="white")
ggsave("outputs/figures/Fig9_Model_diagnostics.png", fig9, width=12, height=7,  dpi=300, bg="white")

cat("All PNGs saved.\n")

# =============================================================================
# 5. SAVE MULTI-PAGE PDF (editable in Adobe Illustrator)
# =============================================================================
cat("\nWriting multi-page PDF...\n")

pdf_path <- "outputs/figures/NZ_Varroa_SDM_figures.pdf"

pdf(pdf_path,
    width      = 8.27,    # A4 portrait
    height     = 11.69,
    useDingbats= FALSE,   # ensures text is editable in Illustrator
    family     = "Helvetica",
    onefile    = TRUE)

# Cover page
grid::grid.newpage()
grid::grid.rect(gp=grid::gpar(fill="#1a3a5c", col=NA))
grid::grid.text("Varroa destructor in New Zealand",
                x=0.5, y=0.78,
                gp=grid::gpar(col="white", fontsize=20,
                               fontface="bold", fontfamily="Helvetica"))
grid::grid.text("Species Distribution Modelling",
                x=0.5, y=0.70,
                gp=grid::gpar(col="#ABD9E9", fontsize=14,
                               fontfamily="Helvetica"))
grid::grid.text("Under Current and Future Climate Change",
                x=0.5, y=0.64,
                gp=grid::gpar(col="#ABD9E9", fontsize=14,
                               fontfamily="Helvetica"))
grid::grid.lines(x=c(0.1,0.9), y=c(0.58,0.58),
                 gp=grid::gpar(col="white", lwd=0.5))
meta <- c(
  paste0("Generated: ", Sys.Date()),
  "Occurrence data: GBIF DOI: 10.15468/dl.gucbvg",
  "Model: MaxEnt (ENMeval v2.0.5)  |  AUC=0.887  |  CBI=0.873",
  "Baseline: WorldClim 2.1 (1970-2000)",
  "Future: CMIP6 MRI-ESM2-0  |  SSP2-4.5 & SSP5-8.5",
  "Periods: 2041-2060 and 2061-2080"
)
for (i in seq_along(meta)) {
  grid::grid.text(meta[i], x=0.5, y=0.51-(i-1)*0.05,
                  gp=grid::gpar(col="white", fontsize=10,
                                 fontfamily="Helvetica"))
}

# Table of contents
grid::grid.newpage()
grid::grid.text("Table of Contents", x=0.5, y=0.93,
                gp=grid::gpar(fontsize=16, fontface="bold",
                               fontfamily="Helvetica"))
toc <- c(
  "Figure 1    Varroa destructor — current habitat suitability",
  "Figure 2    Apis mellifera — current habitat suitability",
  "Figure 3    Current co-occurrence risk zone",
  "Figure 4    Varroa destructor — projected future suitability (4 scenarios)",
  "Figure 5    Apis mellifera — projected future suitability (4 scenarios)",
  "Figure 6    Future co-occurrence risk zones (4 scenarios)",
  "Figure 7    Habitat change maps — gain, loss, stable (4 scenarios)",
  "Figure 8    Area statistics — suitable habitat change by scenario",
  "Figure 9    Model diagnostics — variable importance & response curves"
)
for (i in seq_along(toc)) {
  grid::grid.text(toc[i], x=0.08, y=0.84-(i-1)*0.075,
                  just="left",
                  gp=grid::gpar(fontsize=11, fontfamily="Helvetica"))
}

# Print figures
all_figs <- list(fig1, fig2, fig3, fig4, fig5, fig6, fig7, fig8, fig9)
for (i in seq_along(all_figs)) {
  cat("  Writing Figure", i, "to PDF\n")
  print(all_figs[[i]])
}

dev.off()

cat("\n=== All figures complete ===\n")
cat("PNGs: outputs/figures/Fig1_*.png through Fig9_*.png\n")
cat("PDF:  outputs/figures/NZ_Varroa_SDM_figures.pdf\n")
cat("\nNote: Open PDF in Adobe Illustrator to edit text and vector elements.\n")
