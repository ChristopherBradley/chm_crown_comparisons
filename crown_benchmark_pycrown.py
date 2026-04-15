#!/usr/bin/env python3
"""
Crown segmentation benchmark using PyCrown's Dalponte numba algorithm.

Uses chm_pdal_hag_dem.tif as input and produces a GeoPackage of crown polygons.
The PyCrown Dalponte algorithm is imported directly from the cloned source
(the full package cannot be pip-installed on modern Python).
"""

import sys
import os
import time
import numpy as np
import rasterio
import geopandas as gpd
from scipy import ndimage
from scipy.ndimage import maximum_filter
from shapely.geometry import shape
from rasterio.features import shapes as rio_shapes

# Add pycrown source to path
sys.path.insert(0, os.path.join(
    os.path.dirname(__file__), "_pycrown_src", "pycrown"))
from _crown_dalponte_numba import _crown_dalponte
from _crown_dalponteCIRC_numba import _crown_dalponteCIRC

BASE_DIR = "/home/christopher-bradley/repos/chm_crown_comparisons"
CHM_FILE = os.path.join(BASE_DIR, "output", "chm_pdal_hag_dem.tif")
OUTPUT_DIR = os.path.join(BASE_DIR, "output")

timings = {}

# ============================================================
# Load CHM
# ============================================================
print("=== Loading CHM (chm_pdal_hag_dem.tif) ===")
with rasterio.open(CHM_FILE) as src:
    chm_raw = src.read(1).astype(np.float32)
    transform = src.transform
    crs = src.crs
    resolution = abs(transform[0])

# Replace NaN/nodata with 0
chm_raw = np.nan_to_num(chm_raw, nan=0.0)

# ============================================================
# Smooth CHM: 3x3 mean kernel (same as R benchmark)
# ============================================================
print("Smoothing CHM (3x3 mean)...")
kernel = np.ones((3, 3)) / 9.0
chm = ndimage.convolve(chm_raw, kernel).astype(np.float32)

# ============================================================
# Detect tree tops: local maximum filter (same params as R: ws=5, hmin=2)
# ============================================================
print("\n=== Detecting tree tops ===")
t0 = time.time()

ws_pixels = int(5 / resolution)  # 5m window converted to pixels
footprint = np.ones((ws_pixels, ws_pixels))

chm_max = maximum_filter(chm, footprint=footprint)
tree_maxima = (chm == chm_max) & (chm > 2.0)

# Label connected components and find centres of mass
tree_markers, num_trees = ndimage.label(tree_maxima)
yx = np.array(
    ndimage.center_of_mass(chm, tree_markers, range(1, num_trees + 1)),
    dtype=np.float32
) + 0.5
# Trees array: shape (2, ntops) — row 0 = col (x), row 1 = row (y)
seeds = np.array([yx[:, 1], yx[:, 0]], dtype=np.int32)

ttop_time = time.time() - t0
print(f"  Tree tops detected: {num_trees}")
print(f"  Time: {ttop_time:.2f} s")


def crowns_to_gpkg(crowns_raster, transform, crs, out_path):
    """Convert a labelled crown raster to polygon GeoPackage."""
    mask = crowns_raster > 0
    geoms = []
    vals = []
    for geom_dict, val in rio_shapes(crowns_raster, mask=mask,
                                     transform=transform):
        geoms.append(shape(geom_dict))
        vals.append(int(val))
    gdf = gpd.GeoDataFrame({"treeID": vals}, geometry=geoms, crs=crs)
    gdf.to_file(out_path, driver="GPKG")
    return len(gdf)


# ============================================================
# PyCrown Dalponte (standard numba)
# ============================================================
print("\n=== PyCrown Dalponte (numba) ===")
t0 = time.time()
crowns_dalp = _crown_dalponte(
    chm, seeds,
    th_seed=0.45, th_crown=0.55, th_tree=2.0,
    max_crown=10.0 / resolution
)
dalp_time = time.time() - t0
print(f"  Delineation time: {dalp_time:.2f} s")
n_dalp = crowns_to_gpkg(crowns_dalp, transform, crs,
                        os.path.join(OUTPUT_DIR, "crowns_pycrown_dalponte.gpkg"))
print(f"  Segments: {n_dalp}")
timings["pycrown_dalponte"] = dalp_time

# ============================================================
# PyCrown DalponteCIRC (circular numba — faster variant)
# ============================================================
print("\n=== PyCrown DalponteCIRC (numba, circular) ===")
t0 = time.time()
crowns_circ = _crown_dalponteCIRC(
    chm, seeds,
    th_seed=0.45, th_crown=0.55, th_tree=2.0,
    max_crown=10.0 / resolution
)
circ_time = time.time() - t0
print(f"  Delineation time: {circ_time:.2f} s")
n_circ = crowns_to_gpkg(crowns_circ, transform, crs,
                        os.path.join(OUTPUT_DIR,
                                     "crowns_pycrown_dalponteCIRC.gpkg"))
print(f"  Segments: {n_circ}")
timings["pycrown_dalponteCIRC"] = circ_time

# ============================================================
# Summary
# ============================================================
print("\n=== Summary ===")
print(f"{'Method':<30} {'Time (s)':>10}")
print("-" * 42)
for k, v in timings.items():
    print(f"{k:<30} {v:>10.2f}")
print(f"\nTree top detection: {ttop_time:.2f} s (shared)")

print("\nOutputs:")
print("  crowns_pycrown_dalponte.gpkg")
print("  crowns_pycrown_dalponteCIRC.gpkg")
print("Done!")
