#!/usr/bin/env Rscript
# Tree Crown Segmentation Benchmark: Li, Watershed, Silva, Dalponte methods
library(lidR)
library(terra)
library(ForestTools)

output_dir <- "/home/christopher-bradley/repos/empty/output"
laz_file <- "/home/christopher-bradley/repos/empty/input.laz"

# Load normalized point cloud
cat("=== Loading normalized LAZ ===\n")
t0 <- proc.time()
las_norm <- readLAS(file.path(output_dir, "normalized.laz"))
load_time <- (proc.time() - t0)[3]
cat(sprintf("Load time: %.2f seconds\n", load_time))

# Load CHM (use the P2R one for tree-top detection, fastest to generate)
cat("\n=== Loading CHM raster ===\n")
chm <- rast(file.path(output_dir, "chm_p2r.tif"))

# Smooth the CHM for better tree detection
cat("Smoothing CHM...\n")
kernel <- matrix(1, 3, 3) / 9
chm_smooth <- focal(chm, w = kernel, fun = mean, na.rm = TRUE)

# Detect tree tops using local maximum filter
cat("\n=== Detecting tree tops ===\n")
t0 <- proc.time()
f <- function(x) { x * 0.05 + 0.6 }
ttops <- locate_trees(las_norm, lmf(ws = f))
ttop_time <- (proc.time() - t0)[3]
cat(sprintf("Tree top detection time: %.2f seconds\n", ttop_time))
cat(sprintf("Number of trees detected: %d\n", nrow(ttops)))

results <- data.frame(method=character(), time_seconds=numeric(), 
                       num_segments=integer(), stringsAsFactors=FALSE)

# --- 1. Li et al. (2012) method ---
# Works on point cloud directly
cat("\n=== Tree Crowns: Li method ===\n")
t0 <- proc.time()
las_li <- segment_trees(las_norm, li2012())
li_time <- (proc.time() - t0)[3]
cat(sprintf("Li method time: %.2f seconds\n", li_time))
n_li <- length(unique(las_li$treeID[!is.na(las_li$treeID)]))
cat(sprintf("Li segments: %d\n", n_li))
results <- rbind(results, data.frame(method="Li2012", time_seconds=li_time, 
                                      num_segments=n_li))

# Create crown raster from Li result
crown_li <- crown_metrics(las_li, func = ~list(treeID = unique(treeID)), geom = "concave")
st_write(crown_li, file.path(output_dir, "crowns_li.gpkg"), delete_layer = TRUE, quiet = TRUE)

# --- 2. Dalponte method ---
# Requires CHM + tree tops
cat("\n=== Tree Crowns: Dalponte method ===\n")
t0 <- proc.time()
algo_dalp <- dalponte2016(chm_smooth, ttops)
las_dalp <- segment_trees(las_norm, algo_dalp)
dalp_time <- (proc.time() - t0)[3]
cat(sprintf("Dalponte method time: %.2f seconds\n", dalp_time))
n_dalp <- length(unique(las_dalp$treeID[!is.na(las_dalp$treeID)]))
cat(sprintf("Dalponte segments: %d\n", n_dalp))
results <- rbind(results, data.frame(method="Dalponte2016", time_seconds=dalp_time, 
                                      num_segments=n_dalp))

crown_dalp <- crown_metrics(las_dalp, func = ~list(treeID = unique(treeID)), geom = "concave")
st_write(crown_dalp, file.path(output_dir, "crowns_dalponte.gpkg"), delete_layer = TRUE, quiet = TRUE)

# --- 3. Silva method ---
# Requires CHM + tree tops 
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

crown_silva <- crown_metrics(las_silva, func = ~list(treeID = unique(treeID)), geom = "concave")
st_write(crown_silva, file.path(output_dir, "crowns_silva.gpkg"), delete_layer = TRUE, quiet = TRUE)

# --- 4. Watershed method ---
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

crown_ws <- crown_metrics(las_ws, func = ~list(treeID = unique(treeID)), geom = "concave")
st_write(crown_ws, file.path(output_dir, "crowns_watershed.gpkg"), delete_layer = TRUE, quiet = TRUE)

# --- Summary ---
cat("\n=== Tree Crown Segmentation Summary ===\n")
print(results)

# Save results
write.csv(results, file.path(output_dir, "tree_crown_timings.csv"), row.names=FALSE)

cat(sprintf("\nTree top detection time: %.2f s (shared preprocessing)\n", ttop_time))
cat("\nDone!\n")
