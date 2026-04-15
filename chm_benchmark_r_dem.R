#!/usr/bin/env Rscript
# CHM generation using a pre-made DEM for height normalisation
# Compare with PDAL hag_dem approach
library(lidR)
library(terra)

base_dir <- "/home/christopher-bradley/repos/chm_crown_comparisons"
laz_file <- file.path(base_dir, "input.laz")
dem_file <- file.path(base_dir, "data",
                      "Young201702-PHO3-AHD_6306194_55_0002_0002_5m.tif")
output_dir <- file.path(base_dir, "output")
dir.create(output_dir, showWarnings = FALSE)

# --- Load LAZ ---
cat("=== Loading LAZ ===\n")
t0 <- proc.time()
las <- readLAS(laz_file)
load_time <- (proc.time() - t0)[3]
cat(sprintf("Load time: %.2f s\n", load_time))
cat(sprintf("Points: %d\n", nrow(las@data)))

# --- Load DEM ---
cat("\n=== Loading DEM raster ===\n")
t0 <- proc.time()
dem <- rast(dem_file)
dem_load_time <- (proc.time() - t0)[3]
cat(sprintf("DEM load time: %.2f s\n", dem_load_time))

# --- Normalise heights using DEM ---
cat("\n=== Normalising heights using DEM ===\n")
t0 <- proc.time()
las_norm <- normalize_height(las, dem)
norm_time <- (proc.time() - t0)[3]
cat(sprintf("Normalisation time (DEM): %.2f s\n", norm_time))

# --- P2R CHM ---
cat("\n=== CHM: P2R method ===\n")
t0 <- proc.time()
chm <- rasterize_canopy(las_norm, res = 1, algorithm = p2r())
chm_time <- (proc.time() - t0)[3]
cat(sprintf("P2R CHM time: %.2f s\n", chm_time))
writeRaster(chm, file.path(output_dir, "chm_r_hag_dem.tif"), overwrite = TRUE)

total_time <- norm_time + chm_time
cat(sprintf("\n=== Total (normalise + CHM): %.2f s ===\n", total_time))
cat(sprintf("  DEM normalisation: %.2f s\n", norm_time))
cat(sprintf("  P2R rasterisation: %.2f s\n", chm_time))
cat(sprintf("  (LAZ load: %.2f s, DEM load: %.2f s — not included)\n",
            load_time, dem_load_time))

cat("\nOutput: output/chm_r_hag_dem.tif\n")
cat("Done!\n")
