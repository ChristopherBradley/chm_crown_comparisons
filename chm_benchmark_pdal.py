#!/usr/bin/env python3
"""CHM generation benchmark using python-pdal + scipy/rasterio."""

import time
import json
import numpy as np
import pdal
import rasterio
from rasterio.transform import from_bounds
from scipy.interpolate import griddata
from scipy.ndimage import maximum_filter
import os

LAZ_FILE = "/home/christopher-bradley/repos/empty/input.laz"
OUTPUT_DIR = "/home/christopher-bradley/repos/empty/output"
os.makedirs(OUTPUT_DIR, exist_ok=True)

RESOLUTION = 1.0

def read_laz(filepath):
    """Read LAZ file using PDAL and return arrays."""
    t0 = time.time()
    pipeline_json = json.dumps({
        "pipeline": [
            {"type": "readers.las", "filename": filepath}
        ]
    })
    pipeline = pdal.Pipeline(pipeline_json)
    pipeline.execute()
    arrays = pipeline.arrays[0]
    elapsed = time.time() - t0
    print(f"PDAL read time: {elapsed:.2f} seconds")
    print(f"Number of points: {len(arrays)}")
    return arrays, elapsed


def normalize_heights(arrays):
    """Normalize heights by subtracting a ground surface (TIN of ground points)."""
    t0 = time.time()
    
    # Extract ground points (classification == 2)
    ground_mask = arrays['Classification'] == 2
    ground_pts = arrays[ground_mask]
    
    x = arrays['X']
    y = arrays['Y']
    z = arrays['Z']
    
    gx = ground_pts['X']
    gy = ground_pts['Y']
    gz = ground_pts['Z']
    
    # Interpolate ground surface at all point locations using linear (TIN-like) interpolation
    ground_z = griddata(
        np.column_stack([gx, gy]),
        gz,
        np.column_stack([x, y]),
        method='linear'
    )
    
    # For points outside the convex hull, use nearest neighbor
    nan_mask = np.isnan(ground_z)
    if nan_mask.any():
        ground_z[nan_mask] = griddata(
            np.column_stack([gx, gy]),
            gz,
            np.column_stack([x[nan_mask], y[nan_mask]]),
            method='nearest'
        )
    
    normalized_z = z - ground_z
    elapsed = time.time() - t0
    print(f"Height normalization time: {elapsed:.2f} seconds")
    return x, y, normalized_z, elapsed


def create_grid(x, y, resolution):
    """Create output grid parameters."""
    xmin, xmax = x.min(), x.max()
    ymin, ymax = y.min(), y.max()
    
    cols = int(np.ceil((xmax - xmin) / resolution))
    rows = int(np.ceil((ymax - ymin) / resolution))
    
    return xmin, xmax, ymin, ymax, rows, cols


def save_raster(grid, xmin, xmax, ymin, ymax, rows, cols, filepath, crs="EPSG:28355"):
    """Save a 2D array as a GeoTIFF."""
    transform = from_bounds(xmin, ymin, xmax, ymax, cols, rows)
    with rasterio.open(
        filepath, 'w', driver='GTiff',
        height=rows, width=cols,
        count=1, dtype=grid.dtype,
        crs=crs, transform=transform,
        nodata=np.nan
    ) as dst:
        dst.write(grid, 1)


def chm_max_grid(x, y, z, resolution, xmin, ymin, rows, cols):
    """P2R-like: assign max Z to each grid cell (point-to-raster)."""
    t0 = time.time()
    
    col_idx = np.clip(((x - xmin) / resolution).astype(int), 0, cols - 1)
    row_idx = np.clip(((y - ymin) / resolution).astype(int), 0, rows - 1)
    # Flip row index (raster convention: top row = max y)
    row_idx = rows - 1 - row_idx
    
    grid = np.full((rows, cols), np.nan, dtype=np.float32)
    
    # Use np.maximum.at for max aggregation
    flat_idx = row_idx * cols + col_idx
    flat_grid = grid.ravel()
    # Initialize with -inf where we have points
    for i in range(len(flat_idx)):
        idx = flat_idx[i]
        if np.isnan(flat_grid[idx]):
            flat_grid[idx] = z[i]
        elif z[i] > flat_grid[idx]:
            flat_grid[idx] = z[i]
    
    grid = flat_grid.reshape(rows, cols)
    elapsed = time.time() - t0
    return grid, elapsed


def chm_max_grid_fast(x, y, z, resolution, xmin, ymin, rows, cols):
    """P2R-like: assign max Z to each grid cell using pandas-like groupby."""
    t0 = time.time()
    
    col_idx = np.clip(((x - xmin) / resolution).astype(int), 0, cols - 1)
    row_idx = np.clip(rows - 1 - ((y - ymin) / resolution).astype(int), 0, rows - 1)
    
    grid = np.full((rows, cols), np.nan, dtype=np.float32)
    flat_idx = row_idx * cols + col_idx
    
    # Sort by index, then by z descending to get max per cell
    order = np.lexsort((-z, flat_idx))
    sorted_idx = flat_idx[order]
    sorted_z = z[order]
    
    # First occurrence per unique index is the max
    unique_mask = np.empty(len(sorted_idx), dtype=bool)
    unique_mask[0] = True
    unique_mask[1:] = sorted_idx[1:] != sorted_idx[:-1]
    
    grid.ravel()[sorted_idx[unique_mask]] = sorted_z[unique_mask].astype(np.float32)
    
    elapsed = time.time() - t0
    return grid, elapsed


def chm_tin_interpolation(x, y, z, resolution, xmin, xmax, ymin, ymax, rows, cols):
    """TIN-like: Triangulate all first-return/highest points and interpolate."""
    t0 = time.time()
    
    # Create grid coordinates
    xi = np.linspace(xmin + resolution/2, xmax - resolution/2, cols)
    yi = np.linspace(ymax - resolution/2, ymin + resolution/2, rows)
    xi_grid, yi_grid = np.meshgrid(xi, yi)
    
    grid = griddata(
        np.column_stack([x, y]),
        z,
        (xi_grid, yi_grid),
        method='linear'
    ).astype(np.float32)
    
    elapsed = time.time() - t0
    return grid, elapsed


def main():
    timings = {}
    
    # Read LAZ
    arrays, read_time = read_laz(LAZ_FILE)
    timings['pdal_read'] = read_time
    
    # Normalize
    x, y, z_norm, norm_time = normalize_heights(arrays)
    timings['normalize'] = norm_time
    
    # Grid setup
    xmin, xmax, ymin, ymax, rows, cols = create_grid(x, y, RESOLUTION)
    print(f"Grid size: {rows} x {cols}")
    
    # --- Method 1: P2R-like (max per cell) ---
    print("\n=== PDAL CHM: P2R-like (max per cell) ===")
    grid_p2r, t_p2r = chm_max_grid_fast(x, y, z_norm, RESOLUTION, xmin, ymin, rows, cols)
    print(f"P2R-like time: {t_p2r:.2f} seconds")
    save_raster(grid_p2r, xmin, xmax, ymin, ymax, rows, cols,
                os.path.join(OUTPUT_DIR, "chm_pdal_p2r.tif"))
    timings['pdal_p2r'] = t_p2r
    
    # --- Method 2: TIN interpolation ---
    print("\n=== PDAL CHM: TIN interpolation ===")
    grid_tin, t_tin = chm_tin_interpolation(x, y, z_norm, RESOLUTION,
                                             xmin, xmax, ymin, ymax, rows, cols)
    print(f"TIN interpolation time: {t_tin:.2f} seconds")
    save_raster(grid_tin, xmin, xmax, ymin, ymax, rows, cols,
                os.path.join(OUTPUT_DIR, "chm_pdal_tin.tif"))
    timings['pdal_tin'] = t_tin
    
    # --- Summary ---
    print("\n=== PDAL CHM Generation Summary ===")
    print(f"{'Method':<25} {'Time (s)':>10}")
    print("-" * 37)
    for k, v in timings.items():
        print(f"{k:<25} {v:>10.2f}")
    
    # Save timings
    import csv
    with open(os.path.join(OUTPUT_DIR, "chm_pdal_timings.csv"), 'w', newline='') as f:
        writer = csv.writer(f)
        writer.writerow(["method", "time_seconds"])
        for k, v in timings.items():
            writer.writerow([k, f"{v:.3f}"])
    
    print("\nDone!")


if __name__ == "__main__":
    main()
