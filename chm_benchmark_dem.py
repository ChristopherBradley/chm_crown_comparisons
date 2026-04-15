#!/usr/bin/env python3
"""
CHM generation benchmark: hag_nn vs hag_dem (pre-made DEM).

Compares two approaches to P2R CHM generation:
  1. filters.hag_nn  — normalise heights from classified ground points in LAZ
  2. filters.hag_dem — normalise heights from a pre-made DEM raster

Both produce a max-in-cell (P2R-like) CHM at 1 m resolution.
"""

import time
import json
import os
import csv
import pdal

BASE_DIR = "/home/christopher-bradley/repos/chm_crown_comparisons"
LAZ_FILE = os.path.join(BASE_DIR, "input.laz")
DEM_FILE = os.path.join(BASE_DIR, "data",
                        "Young201702-PHO3-AHD_6306194_55_0002_0002_5m.tif")
OUTPUT_DIR = os.path.join(BASE_DIR, "output")
os.makedirs(OUTPUT_DIR, exist_ok=True)
RESOLUTION = 1.0

timings = {}

# ============================================================
# Method 1: hag_nn — normalise from ground-classified points
# ============================================================
print("=== Method 1: P2R CHM via hag_nn (ground points) ===")
t0 = time.time()

pipeline_json = json.dumps({
    "pipeline": [
        {"type": "readers.las", "filename": LAZ_FILE},
        {"type": "filters.hag_nn"},
        {"type": "writers.gdal",
         "filename": os.path.join(OUTPUT_DIR, "chm_pdal_hag_nn.tif"),
         "resolution": RESOLUTION,
         "output_type": "max",
         "dimension": "HeightAboveGround",
         "data_type": "float32",
         "gdalopts": "COMPRESS=DEFLATE"}
    ]
})
pipeline = pdal.Pipeline(pipeline_json)
pipeline.execute()

t_hag_nn = time.time() - t0
print(f"  Time: {t_hag_nn:.2f} s")
timings["hag_nn_p2r"] = t_hag_nn

# ============================================================
# Method 2: hag_dem — normalise from pre-made DEM raster
# ============================================================
print("\n=== Method 2: P2R CHM via hag_dem (pre-made DEM) ===")
t0 = time.time()

pipeline_json = json.dumps({
    "pipeline": [
        {"type": "readers.las", "filename": LAZ_FILE},
        {"type": "filters.hag_dem",
         "raster": DEM_FILE},
        {"type": "writers.gdal",
         "filename": os.path.join(OUTPUT_DIR, "chm_pdal_hag_dem.tif"),
         "resolution": RESOLUTION,
         "output_type": "max",
         "dimension": "HeightAboveGround",
         "data_type": "float32",
         "gdalopts": "COMPRESS=DEFLATE"}
    ]
})
pipeline = pdal.Pipeline(pipeline_json)
pipeline.execute()

t_hag_dem = time.time() - t0
print(f"  Time: {t_hag_dem:.2f} s")
timings["hag_dem_p2r"] = t_hag_dem

# ============================================================
# Summary
# ============================================================
print("\n=== Summary ===")
print(f"{'Method':<20} {'Time (s)':>10}")
print("-" * 32)
for k, v in timings.items():
    print(f"{k:<20} {v:>10.2f}")

speedup = t_hag_nn / t_hag_dem if t_hag_dem > 0 else float("inf")
print(f"\nSpeedup (hag_dem vs hag_nn): {speedup:.1f}x")

with open(os.path.join(OUTPUT_DIR, "chm_dem_timings.csv"), "w", newline="") as f:
    writer = csv.writer(f)
    writer.writerow(["method", "time_seconds"])
    for k, v in timings.items():
        writer.writerow([k, f"{v:.3f}"])

print("\nOutputs:")
print(f"  hag_nn CHM → output/chm_pdal_hag_nn.tif")
print(f"  hag_dem CHM → output/chm_pdal_hag_dem.tif")
print("Done!")
