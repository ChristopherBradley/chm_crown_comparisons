#!/usr/bin/env Rscript
# Tree Crown Segmentation: Watershed and Li methods only
library(lidR)
library(terra)

output_dir <- "/home/christopher-bradley/repos/empty/output"

cat("=== Loading normalized LAZ ===\n")
t0 <- proc.time()
las_norm <- readLAS(file.path(output_dir, "normalized.laz"))
load_time <- (proc.time() - t0)[3]
cat(sprintf("Load time: %.2f seconds\n", load_time))

# Load and smooth CHM
chm <- rast(file.path(output_dir, "chm_p2r.tif"))
kernel <- matrix(1, 3, 3) / 9
chm_smooth <- focal(chm, w = kernel, fun = mean, na.rm = TRUE)

# Detect tree tops
ttops <- locate_trees(chm_smooth, lmf(ws = 5, hmin = 2))
cat(sprintf("Tree tops: %d\n", nrow(ttops)))

# --- Watershed ---
cat("\n=== Tree Crowns: Watershed method ===\n")
t0 <- proc.time()
algo_ws <- lidR::watershed(chm_smooth)
las_ws <- segment_trees(las_norm, algo_ws)
ws_time <- (proc.time() - t0)[3]
cat(sprintf("Watershed method time: %.2f seconds\n", ws_time))
n_ws <- length(unique(las_ws$treeID[!is.na(las_ws$treeID)]))
cat(sprintf("Watershed segments: %d\n", n_ws))
las_ws <- NULL
gc()

# --- Li ---
cat("\n=== Tree Crowns: Li method ===\n")
t0 <- proc.time()
las_li <- segment_trees(las_norm, li2012(hmin = 2))
li_time <- (proc.time() - t0)[3]
cat(sprintf("Li method time: %.2f seconds\n", li_time))
n_li <- length(unique(las_li$treeID[!is.na(las_li$treeID)]))
cat(sprintf("Li segments: %d\n", n_li))

cat("\nDone!\n")
