#!/usr/bin/env Rscript
# Crown segmentation benchmark: Silva and Dalponte using chm_pdal_hag_dem.tif
library(lidR)
library(terra)
library(sf)

base_dir <- "/home/christopher-bradley/repos/chm_crown_comparisons"
output_dir <- file.path(base_dir, "output")
chm_file <- file.path(output_dir, "chm_pdal_hag_dem.tif")

# --- Load CHM ---
cat("=== Loading CHM (chm_pdal_hag_dem.tif) ===\n")
chm <- rast(chm_file)

# Smooth with 3x3 mean kernel (same as previous benchmarks)
kernel <- matrix(1, 3, 3) / 9
chm_smooth <- focal(chm, w = kernel, fun = mean, na.rm = TRUE)

# --- Detect tree tops ---
cat("\n=== Detecting tree tops ===\n")
t0 <- proc.time()
ttops <- locate_trees(chm_smooth, lmf(ws = 5, hmin = 2))
ttop_time <- (proc.time() - t0)[3]
cat(sprintf("Tree top detection time: %.2f s\n", ttop_time))
cat(sprintf("Number of trees detected: %d\n", nrow(ttops)))

results <- data.frame(method = character(), time_seconds = numeric(),
                      num_segments = integer(), stringsAsFactors = FALSE)

# --- Silva (2016) ---
cat("\n=== Crown Segmentation: Silva (2016) ===\n")
t0 <- proc.time()
crowns_silva <- silva2016(chm_smooth, ttops)()
silva_time <- (proc.time() - t0)[3]
cat(sprintf("Silva time: %.2f s\n", silva_time))

# Convert to polygons and export
t0 <- proc.time()
silva_polys <- as.polygons(crowns_silva) |> st_as_sf()
names(silva_polys)[1] <- "treeID"
silva_polys <- silva_polys[silva_polys$treeID > 0, ]
n_silva <- nrow(silva_polys)
cat(sprintf("Silva segments: %d\n", n_silva))
st_write(silva_polys, file.path(output_dir, "crowns_r_silva.gpkg"),
         delete_dsn = TRUE, quiet = TRUE)
silva_export_time <- (proc.time() - t0)[3]
cat(sprintf("Silva export time: %.2f s\n", silva_export_time))
results <- rbind(results, data.frame(method = "Silva2016",
                                     time_seconds = silva_time,
                                     num_segments = n_silva))

# --- Dalponte (2016) ---
cat("\n=== Crown Segmentation: Dalponte (2016) ===\n")
t0 <- proc.time()
crowns_dalp <- dalponte2016(chm_smooth, ttops)()
dalp_time <- (proc.time() - t0)[3]
cat(sprintf("Dalponte time: %.2f s\n", dalp_time))

# Convert to polygons and export
t0 <- proc.time()
dalp_polys <- as.polygons(crowns_dalp) |> st_as_sf()
names(dalp_polys)[1] <- "treeID"
dalp_polys <- dalp_polys[dalp_polys$treeID > 0, ]
n_dalp <- nrow(dalp_polys)
cat(sprintf("Dalponte segments: %d\n", n_dalp))
st_write(dalp_polys, file.path(output_dir, "crowns_r_dalponte.gpkg"),
         delete_dsn = TRUE, quiet = TRUE)
dalp_export_time <- (proc.time() - t0)[3]
cat(sprintf("Dalponte export time: %.2f s\n", dalp_export_time))
results <- rbind(results, data.frame(method = "Dalponte2016",
                                     time_seconds = dalp_time,
                                     num_segments = n_dalp))

# --- Summary ---
cat("\n=== Summary ===\n")
print(results)
cat(sprintf("\nTree top detection: %.2f s (shared preprocessing)\n", ttop_time))
write.csv(results, file.path(output_dir, "crown_r_timings.csv"), row.names = FALSE)
cat("\nOutputs:\n")
cat("  crowns_r_silva.gpkg\n")
cat("  crowns_r_dalponte.gpkg\n")
cat("Done!\n")
