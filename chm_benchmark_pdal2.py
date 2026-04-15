#!/usr/bin/env python3
"""CHM generation benchmark using python-pdal pipelines."""

import time
import json
import os
import csv
import numpy as np
import pdal
import rasterio
from rasterio.transform import from_bounds

LAZ_FILE = "/home/christopher-bradley/repos/empty/input.laz"
OUTPUT_DIR = "/home/christopher-bradley/repos/empty/output"
os.makedirs(OUTPUT_DIR, exist_ok=True)
RESOLUTION = 1.0

timings = {}

# ============================================================
# Method 1: PDAL pipeline → normalize with HAG + max grid (P2R-like)
# ============================================================
print("=== PDAL CHM: Full pipeline (HAG + max grid) ===")
t0 = time.time()

pipeline_json = json.dumps({
    "pipeline": [
        {"type": "readers.las", "filename": LAZ_FILE},
        {"type": "filters.hag_nn"},
        {"type": "writers.gdal",
         "filename": os.path.join(OUTPUT_DIR, "chm_pdal_p2r.tif"),
         "resolution": RESOLUTION,
         "output_type": "max",
         "dimension": "HeightAboveGround",
         "data_type": "float32",
         "gdalopts": "COMPRESS=DEFLATE"}
    ]
})
pipeline = pdal.Pipeline(pipeline_json)
pipeline.execute()

t_full = time.time() - t0
print(f"PDAL full pipeline (P2R-like) time: {t_full:.2f} seconds")
timings['pdal_p2r_pipeline'] = t_full

# ============================================================
# Method 2: PDAL pipeline → normalize with HAG + IDW interpolation
# ============================================================
print("\n=== PDAL CHM: Full pipeline (HAG + IDW) ===")
t0 = time.time()

pipeline_json = json.dumps({
    "pipeline": [
        {"type": "readers.las", "filename": LAZ_FILE},
        {"type": "filters.hag_nn"},
        {"type": "writers.gdal",
         "filename": os.path.join(OUTPUT_DIR, "chm_pdal_idw.tif"),
         "resolution": RESOLUTION,
         "output_type": "idw",
         "dimension": "HeightAboveGround",
         "data_type": "float32",
         "gdalopts": "COMPRESS=DEFLATE"}
    ]
})
pipeline = pdal.Pipeline(pipeline_json)
pipeline.execute()

t_idw = time.time() - t0
print(f"PDAL full pipeline (IDW) time: {t_idw:.2f} seconds")
timings['pdal_idw_pipeline'] = t_idw

# ============================================================
# Summary
# ============================================================
print("\n=== PDAL CHM Generation Summary ===")
print(f"{'Method':<30} {'Time (s)':>10}")
print("-" * 42)
for k, v in timings.items():
    print(f"{k:<30} {v:>10.2f}")

with open(os.path.join(OUTPUT_DIR, "chm_pdal_timings.csv"), 'w', newline='') as f:
    writer = csv.writer(f)
    writer.writerow(["method", "time_seconds"])
    for k, v in timings.items():
        writer.writerow([k, f"{v:.3f}"])

print("\nDone!")
