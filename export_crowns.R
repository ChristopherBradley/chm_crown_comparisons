#!/usr/bin/env Rscript
# Export Dalponte and Silva tree crown polygons as GeoPackage
library(lidR)
library(terra)
library(sf)

output_dir <- "/home/christopher-bradley/repos/empty/output"

cat("=== Loading CHM and tree tops ===\n")
chm <- rast(file.path(output_dir, "chm_pdal_p2r.tif"))
kernel <- matrix(1, 3, 3) / 9
chm_smooth <- focal(chm, w = kernel, fun = mean, na.rm = TRUE)
ttops <- locate_trees(chm_smooth, lmf(ws = 5, hmin = 2))

cat("=== Loading normalized point cloud ===\n")
las_norm <- readLAS(file.path(output_dir, "normalized.laz"), select = "xyz")

cat("=== Dalponte crowns -> GPKG ===\n")
algo_dalp <- dalponte2016(chm_smooth, ttops)
las_dalp <- segment_trees(las_norm, algo_dalp)
crowns_dalp <- st_as_sf(delineate_crowns(las_dalp))
st_write(crowns_dalp, file.path(output_dir, "crowns_dalponte.gpkg"), delete_dsn = TRUE, quiet = TRUE)
cat(sprintf("Saved: crowns_dalponte.gpkg  (%d crowns)\n", nrow(crowns_dalp)))
las_dalp <- NULL; gc()

cat("=== Silva crowns -> GPKG ===\n")
algo_silva <- silva2016(chm_smooth, ttops)
las_silva <- segment_trees(las_norm, algo_silva)
crowns_silva <- st_as_sf(delineate_crowns(las_silva))
st_write(crowns_silva, file.path(output_dir, "crowns_silva.gpkg"), delete_dsn = TRUE, quiet = TRUE)
cat(sprintf("Saved: crowns_silva.gpkg  (%d crowns)\n", nrow(crowns_silva)))

cat("\nDone!\n")
