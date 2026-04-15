#!/usr/bin/env Rscript
# CHM Benchmark: P2R, TIN, PIT methods using lidR
library(lidR)
library(terra)

laz_file <- "/home/christopher-bradley/repos/empty/input.laz"
output_dir <- "/home/christopher-bradley/repos/empty/output"
dir.create(output_dir, showWarnings = FALSE)

cat("=== Loading LAZ file ===\n")
t0 <- proc.time()
las <- readLAS(laz_file)
load_time <- (proc.time() - t0)[3]
cat(sprintf("LAZ load time: %.2f seconds\n", load_time))
cat(sprintf("Number of points: %d\n", nrow(las@data)))
cat("Classification already present in ELVIS data (skipping ground classification)\n")

# Normalize heights
cat("\n=== Normalizing heights ===\n")
t0 <- proc.time()
las_norm <- normalize_height(las, algorithm = tin())
norm_time <- (proc.time() - t0)[3]
cat(sprintf("Height normalization time: %.2f seconds\n", norm_time))

results <- data.frame(method=character(), time_seconds=numeric(), stringsAsFactors=FALSE)

# --- P2R Method ---
cat("\n=== CHM: P2R method ===\n")
t0 <- proc.time()
chm_p2r <- rasterize_canopy(las_norm, res = 1, algorithm = p2r())
p2r_time <- (proc.time() - t0)[3]
cat(sprintf("P2R time: %.2f seconds\n", p2r_time))
writeRaster(chm_p2r, file.path(output_dir, "chm_p2r.tif"), overwrite=TRUE)
results <- rbind(results, data.frame(method="P2R", time_seconds=p2r_time))

# --- TIN Method ---
cat("\n=== CHM: TIN method ===\n")
t0 <- proc.time()
chm_tin <- rasterize_canopy(las_norm, res = 1, algorithm = dsmtin())
tin_time <- (proc.time() - t0)[3]
cat(sprintf("TIN time: %.2f seconds\n", tin_time))
writeRaster(chm_tin, file.path(output_dir, "chm_tin.tif"), overwrite=TRUE)
results <- rbind(results, data.frame(method="TIN", time_seconds=tin_time))

# --- PIT Method ---
cat("\n=== CHM: Pitfree method ===\n")
t0 <- proc.time()
chm_pit <- rasterize_canopy(las_norm, res = 1, algorithm = pitfree())
pit_time <- (proc.time() - t0)[3]
cat(sprintf("Pitfree time: %.2f seconds\n", pit_time))
writeRaster(chm_pit, file.path(output_dir, "chm_pitfree.tif"), overwrite=TRUE)
results <- rbind(results, data.frame(method="Pitfree", time_seconds=pit_time))

cat("\n=== CHM Generation Summary ===\n")
print(results)

# Save results for later use
write.csv(results, file.path(output_dir, "chm_r_timings.csv"), row.names=FALSE)

# Also save the normalized point cloud and a CHM for tree segmentation
cat("\nSaving normalized LAS and best CHM for tree crown segmentation...\n")
writeLAS(las_norm, file.path(output_dir, "normalized.laz"))

cat("\n=== Preprocessing times ===\n")
cat(sprintf("LAZ load: %.2f s\n", load_time))
cat(sprintf("Height normalization: %.2f s\n", norm_time))
cat("\nDone!\n")
