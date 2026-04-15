# LiDAR Processing Performance Comparison

## Dataset

- **Source:** ELVIS (NSW Government) — Young 2017 LiDAR capture
- **File:** `Young201709-LID1-C3-AHD_6306194_55_0002_0002.laz`
- **Points:** 11,635,955
- **CRS:** EPSG:28355 (MGA Zone 55)
- **Pre-classified:** Ground (class 2), vegetation (classes 3–5), other
- **System:** Ubuntu 24.04, 30 GB RAM, 6 CPU threads

---

## 1. CHM Generation — R (lidR)

Height normalisation was performed once using TIN interpolation on the pre-classified ground points, then shared across all three CHM methods.

| Step | Time (s) |
|---|---|
| Load LAZ | 4.43 |
| Normalise heights (TIN) | 12.88 |

| CHM Method | Time (s) | Output File |
|---|---|---|
| **P2R** (point-to-raster) | **0.76** | `output/chm_p2r.tif` |
| **TIN** (Delaunay triangulation) | **8.49** | `output/chm_tin.tif` |
| **Pitfree** (pit-free algorithm) | **14.69** | `output/chm_pitfree.tif` |

**Fastest:** P2R — simple maximum-value rasterisation with no interpolation.
**Best quality:** Pitfree — removes pits common in rasterised CHMs, at the cost of longer runtime.

---

## 2. CHM Generation — Python (PDAL)

PDAL pipelines use `filters.hag_nn` for height normalisation (nearest-neighbour HAG from classified ground points), then `writers.gdal` for rasterisation. Timings include height normalisation + rasterisation combined.

| CHM Method | Time (s) | Output File |
|---|---|---|
| **P2R-like** (max in cell) | **12.89** | `output/chm_pdal_p2r.tif` |
| **IDW** (inverse distance weighting) | **14.46** | `output/chm_pdal_idw.tif` |

**Note:** PDAL timings include height normalisation in every pipeline run, unlike R where normalisation is done once and reused. For a fairer comparison, the R normalisation time (12.88 s) should be added to each R CHM method time:

| Method | Total Time (normalise + CHM) |
|---|---|
| R P2R | 13.64 s |
| R TIN | 21.37 s |
| R Pitfree | 27.57 s |
| PDAL P2R-like | 12.89 s |
| PDAL IDW | 14.46 s |

When normalisation is included, PDAL P2R and R P2R are comparable. R's individual CHM generation step is faster because it reuses a pre-normalised point cloud in memory.

### Using a Pre-made DEM (`filters.hag_dem`)

Since most of the PDAL pipeline time is spent on height normalisation via `filters.hag_nn` (nearest-neighbour interpolation from classified ground points), we tested whether supplying a pre-made 5 m DEM (`Young201702-PHO3-AHD_6306194_55_0002_0002_5m.tif`) via `filters.hag_dem` could speed things up.

| Method | Time (s) | Output File |
|---|---|---|
| **hag_nn** (ground points) | **10.94** | `output/chm_pdal_hag_nn.tif` |
| **hag_dem** (pre-made DEM) | **3.22** | `output/chm_pdal_hag_dem.tif` |

**Speedup: 3.4×.** Using a pre-made DEM eliminates the expensive nearest-neighbour ground interpolation, reducing CHM generation from ~11 s to ~3 s. This makes it the fastest end-to-end CHM generation method tested, beating R P2R (13.64 s incl. normalisation) by over 4×.

---

## 3. Tree Crown Segmentation — R (lidR)

All methods used the P2R CHM (`chm_p2r.tif`) smoothed with a 3×3 mean kernel. Tree tops were detected using `lmf(ws = 5, hmin = 2)`, yielding **28,892 tree tops** in 1.81 s.

| Segmentation Method | Time (s) | Segments | Notes |
|---|---|---|---|
| **Silva (2016)** | **6.60** | 28,700 | Raster-based; fastest method |
| **Dalponte (2016)** | **10.15** | 28,691 | Raster-based region growing |
| **Watershed** | **274.51** | 18,433 | Raster-based marker-controlled watershed; significantly slower |
| **Li (2012)** | **still running*** | — | Point-based; reached 4% of segmentation after ~10 min |

\* The Li2012 method operates directly on the 3D point cloud rather than a raster. At 11.6 M points on a single thread, the tree growing phase is extremely slow and was still running at ~4% progress. This method is impractical for datasets of this size without chunked/parallel processing.

**Fastest:** Silva2016 — a fast raster-based approach.
**Most segments:** Silva and Dalponte both produced ~28,700 segments (close to the 28,892 detected tree tops). Watershed produced only 18,433 — it merges more adjacent crowns.
**Slowest:** Li2012 (point-based, single-threaded) and Watershed (274 s).

---

## 4. Output Files

All outputs are in the `output/` directory:

### CHM Rasters
| File | Method | Tool |
|---|---|---|
| `chm_p2r.tif` | Point-to-Raster | R (lidR) |
| `chm_tin.tif` | TIN interpolation | R (lidR) |
| `chm_pitfree.tif` | Pit-free algorithm | R (lidR) |
| `chm_pdal_p2r.tif` | Max in cell (P2R-like) | Python (PDAL) |
| `chm_pdal_idw.tif` | Inverse Distance Weighting | Python (PDAL) |
| `chm_pdal_hag_nn.tif` | P2R via hag_nn (ground points) | Python (PDAL) |
| `chm_pdal_hag_dem.tif` | P2R via hag_dem (pre-made DEM) | Python (PDAL) |

### Intermediate Files
| File | Description |
|---|---|
| `normalized.laz` | Height-normalised point cloud (used for tree segmentation) |
| `chm_r_timings.csv` | R CHM benchmark timings |
| `chm_pdal_timings.csv` | PDAL CHM benchmark timings |
| `chm_dem_timings.csv` | PDAL hag_nn vs hag_dem benchmark timings |

---

## 5. Key Takeaways

1. **For CHM generation**, R's P2R method is the fastest single step (0.76 s), but PDAL's all-in-one pipeline approach (12.89 s) is competitive when R's normalisation overhead is included.
2. **For tree crown segmentation**, Silva2016 is the fastest (6.60 s) with results very similar to Dalponte2016 (10.15 s). Both are raster-based and scale well.
3. **Watershed** is much slower (274 s) and produces fewer segments due to crown merging.
4. **Li2012** is impractical for large datasets (11.6 M points) without tiling or parallel processing — it operates on raw 3D points rather than a CHM raster.
