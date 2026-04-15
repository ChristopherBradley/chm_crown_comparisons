#!/usr/bin/env Rscript
# Tree Crown Segmentation Benchmark
# Using memory-efficient approach: read only needed attributes
library(lidR)
library(terra)

output_dir <- "/home/christopher-bradley/repos/empty/output"
laz_file <- "/home/christopher-bradley/repos/empty/input.laz"

# Load normalized point cloud with minimal attributes to save memory
cat("=== Loading normalized LAZ (minimal attributes) ===\n")
t0 <- proc.time()
las_norm <- readLAS(file.path(output_dir, "normalized.laz"),
                     select = "xyz")
load_time <- (proc.time() - t0)[3]
cat(sprintf("Load time: %.2f seconds\n", load_time))
cat(sprintf("Points: %d\n", nrow(las_norm@data)))

# Load and smooth CHM
cat("\n=== Loading & smoothing CHM ===\n")
chm <- rast(file.path(output_dir, "chm_p2r.tif"))
kernel <- matrix(1, 3, 3) / 9
chm_smooth <- focal(chm, w = kernel, fun = mean, na.rm = TRUE)

# Detect tree tops
cat("\n=== Detecting tree tops ===\n")
t0 <- proc.time()
ttops <- locate_trees(chm_smooth, lmf(ws = 5, hmin = 2))
ttop_time <- (proc.time() - t0)[3]
cat(sprintf("Tree top detection time: %.2f seconds\n", ttop_time))
cat(sprintf("Number of trees detected: %d\n", nrow(ttops)))

results <- data.frame(method=character(), time_seconds=numeric(),
                       num_segments=integer(), stringsAsFactors=FALSE)

# --- 1. Dalponte method ---
cat("\n=== Tree Crowns: Dalponte method ===\n")
gc()
t0 <- proc.time()
algo_dalp <- dalponte2016(chm_smooth, ttops)
las_dalp <- segment_trees(las_norm, algo_dalp)
dalp_time <- (proc.time() - t0)[3]
cat(sprintf("Dalponte method time: %.2f seconds\n", dalp_time))
n_dalp <- length(unique(las_dalp$treeID[!is.na(las_dalp$treeID)]))
cat(sprintf("Dalponte segments: %d\n", n_dalp))
results <- rbind(results, data.frame(method="Dalponte2016", time_seconds=dalp_time,
                                      num_segments=n_dalp))
las_dalp <- NULL
gc()

# --- 2. Silva method ---
cat("\n=== Tree Crowns: Silva method ===\n")
t0 <- proc.time()
algo_silva <- silva2016(chm_smooth, ttops)
las_silva <- segment_trees(las_norm, algo_silva)
silva_time <- (proc.time() - t0)[3]
cat(sprintf("Silva method time: %.2f seconds\n", silva_time))
n_silva <- length(unique(las_silva$treeID[!is.na(las_silva$treeID)]))
cat(sprintf("Silva segments: %d\n", n_silva))
results <- rbind(results, data.frame(method="Silva2016", time_seconds=silva_time,
                                      num_segments=n_silva))
las_silva <- NULL
gc()

# --- 3. Watershed method ---
cat("\n=== Tree Crowns: Watershed method ===\n")
t0 <- proc.time()
algo_ws <- lidR::watershed(chm_smooth)
las_ws <- segment_trees(las_norm, algo_ws)
ws_time <- (proc.time() - t0)[3]
cat(sprintf("Watershed method time: %.2f seconds\n", ws_time))
n_ws <- length(unique(las_ws$treeID[!is.na(las_ws$treeID)]))
cat(sprintf("Watershed segments: %d\n", n_ws))
results <- rbind(results, data.frame(method="Watershed", time_seconds=ws_time,
                                      num_segments=n_ws))
las_ws <- NULL
gc()

# --- 4. Li method ---
cat("\n=== Tree Crowns: Li method ===\n")
t0 <- proc.time()
las_li <- segment_trees(las_norm, li2012(hmin = 2))
li_time <- (proc.time() - t0)[3]
cat(sprintf("Li method time: %.2f seconds\n", li_time))
n_li <- length(unique(las_li$treeID[!is.na(las_li$treeID)]))
cat(sprintf("Li segments: %d\n", n_li))
results <- rbind(results, data.frame(method="Li2012", time_seconds=li_time,
                                      num_segments=n_li))
las_li <- NULL
gc()

# --- Summary ---
cat("\n=== Tree Crown Segmentation Summary ===\n")
print(results)

write.csv(results, file.path(output_dir, "tree_crown_timings.csv"), row.names=FALSE)

cat(sprintf("\nTree top detection time: %.2f s (shared preprocessing)\n", ttop_time))
cat("\nDone!\n")
