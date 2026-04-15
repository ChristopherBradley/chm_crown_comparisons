#!/usr/bin/env python3
"""
Process 3 CALS property LAZ files through:
  1. PDAL hag_dem CHM pipeline  → output/{stub}_chm.tif
  2. PyCrown DalponteCIRC crowns → output/{stub}_crowns.gpkg  (with 'height' column)

Usage:
  conda activate shelterbelts
  python cals_chm_crowns.py
"""

import sys
import os
import time
import json
import numpy as np
import pdal
import rasterio
import geopandas as gpd
from scipy import ndimage
from scipy.ndimage import maximum_filter
from shapely.geometry import shape
from rasterio.features import shapes as rio_shapes

# ---------------------------------------------------------------------------
# PyCrown source
# ---------------------------------------------------------------------------
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "_pycrown_src", "pycrown"))
from _crown_dalponteCIRC_numba import _crown_dalponteCIRC

# ---------------------------------------------------------------------------
# Paths
# ---------------------------------------------------------------------------
BASE_DIR = os.path.dirname(os.path.abspath(__file__))
DATA_DIR = os.path.join(BASE_DIR, "data", "cals_property")
DEM_FILE = os.path.join(DATA_DIR, "Michelago-DEM-AHD_55_5m", "Michelago-DEM-AHD_55_5m.asc")
OUTPUT_DIR = os.path.join(BASE_DIR, "output")
os.makedirs(OUTPUT_DIR, exist_ok=True)

RESOLUTION = 1.0

# (filename, epsg_override or None)
LAZ_FILES = [
    ("ACT2015_4ppm-C3-AHD_6926038_55_0002_0002.laz",      28355),  # no CRS in file
    ("ACT2020-12ppm-C3-AHD_6936039_55_0001_0001.laz",     None),
    ("ACT-16ppm_2025_SW_693000_6039000_1k_class_AHD.laz", None),
]


# ---------------------------------------------------------------------------
# CHM generation
# ---------------------------------------------------------------------------

def generate_chm(laz_path, dem_path, chm_path, epsg=None):
    """Run PDAL hag_dem pipeline to produce a 1 m CHM GeoTIFF."""
    if epsg is not None:
        reader = {
            "type": "readers.las",
            "filename": laz_path,
            "spatialreference": f"EPSG:{epsg}",
        }
    else:
        reader = laz_path

    pipeline_json = json.dumps({
        "pipeline": [
            reader,
            {"type": "filters.hag_dem", "raster": dem_path},
            {
                "type": "writers.gdal",
                "filename": chm_path,
                "resolution": RESOLUTION,
                "output_type": "max",
                "dimension": "HeightAboveGround",
                "data_type": "float32",
                "gdalopts": "COMPRESS=DEFLATE",
            },
        ]
    })
    pipeline = pdal.Pipeline(pipeline_json)
    pipeline.execute()


# ---------------------------------------------------------------------------
# Crown segmentation
# ---------------------------------------------------------------------------

def segment_crowns(chm_path, crowns_path):
    """
    Run PyCrown DalponteCIRC on a CHM and save crown polygons to a GeoPackage.

    The 'height' column contains the max CHM value within each crown.

    Returns (n_crowns, ttop_time_s, crown_time_s).
    """
    with rasterio.open(chm_path) as src:
        chm_raw = src.read(1).astype(np.float32)
        transform = src.transform
        crs = src.crs
        resolution = abs(transform[0])

    chm_raw = np.nan_to_num(chm_raw, nan=0.0)

    # 3×3 mean smooth (same as R benchmark)
    kernel = np.ones((3, 3)) / 9.0
    chm = ndimage.convolve(chm_raw, kernel).astype(np.float32)

    # Tree-top detection: 5 m window, 2 m min height
    t0 = time.time()
    ws_pixels = max(1, int(5 / resolution))
    chm_max = maximum_filter(chm, footprint=np.ones((ws_pixels, ws_pixels)))
    tree_maxima = (chm == chm_max) & (chm > 2.0)
    tree_markers, num_trees = ndimage.label(tree_maxima)
    yx = np.array(
        ndimage.center_of_mass(chm, tree_markers, range(1, num_trees + 1)),
        dtype=np.float32,
    ) + 0.5
    seeds = np.array([yx[:, 1], yx[:, 0]], dtype=np.int32)
    ttop_time = time.time() - t0

    # Crown delineation
    t0 = time.time()
    crowns_raster = _crown_dalponteCIRC(
        chm, seeds,
        th_seed=0.45, th_crown=0.55, th_tree=2.0,
        max_crown=10.0 / resolution,
    )
    crown_time = time.time() - t0

    # Polygonise
    mask = crowns_raster > 0
    geoms, tree_ids = [], []
    for geom_dict, val in rio_shapes(crowns_raster, mask=mask, transform=transform):
        geoms.append(shape(geom_dict))
        tree_ids.append(int(val))

    # Max CHM height per crown label
    label_ids = np.array(tree_ids)
    heights = ndimage.maximum(chm, labels=crowns_raster, index=label_ids).astype(float)

    gdf = gpd.GeoDataFrame(
        {"treeID": tree_ids, "height": heights},
        geometry=geoms,
        crs=crs,
    )
    gdf.to_file(crowns_path, driver="GPKG")

    return len(gdf), ttop_time, crown_time


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------

print(f"DEM : {DEM_FILE}")
print(f"Out : {OUTPUT_DIR}\n")

timings = []

for laz_name, epsg in LAZ_FILES:
    stub = os.path.splitext(laz_name)[0]
    laz_path    = os.path.join(DATA_DIR, laz_name)
    chm_path    = os.path.join(OUTPUT_DIR, f"{stub}_chm.tif")
    crowns_path = os.path.join(OUTPUT_DIR, f"{stub}_crowns.gpkg")

    print("=" * 70)
    print(f"File : {laz_name}")
    if epsg:
        print(f"      (forcing EPSG:{epsg})")

    print("  Generating CHM ...", flush=True)
    t0 = time.time()
    generate_chm(laz_path, DEM_FILE, chm_path, epsg=epsg)
    chm_time = time.time() - t0
    print(f"  Saved: {chm_path}  [{chm_time:.1f} s]")

    print("  Segmenting crowns ...", flush=True)
    n_crowns, ttop_time, crown_time = segment_crowns(chm_path, crowns_path)
    print(f"  Tree tops: {n_crowns}  (ttop: {ttop_time:.1f} s  delineation: {crown_time:.1f} s)")
    print(f"  Saved: {crowns_path}  [{crown_time:.1f} s]")

    timings.append((laz_name, chm_time, ttop_time, crown_time, n_crowns))

print("\n" + "=" * 70)
print(f"{'File':<52} {'CHM':>6} {'Tops':>6} {'Crown':>7} {'N':>6}")
print(f"{'':52} {'(s)':>6} {'(s)':>6} {'(s)':>7} {'':>6}")
print("-" * 80)
for name, chm_t, ttop_t, crown_t, n in timings:
    print(f"{name:<52} {chm_t:>6.1f} {ttop_t:>6.1f} {crown_t:>7.1f} {n:>6}")

print("\nDone!")
