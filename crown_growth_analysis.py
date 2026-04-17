#!/usr/bin/env python3
"""
Match tree crowns across 2015, 2020, and 2025 using spatial overlap (IoU).
Height is the max raw CHM pixel within each crown.
Output crown polygon is the 2025 crown (most accurate LiDAR).

Outputs:
  output/matched_crowns_growth.gpkg  — matched 2025 crown polygons with height/growth attrs
  output/matched_crowns_growth.csv   — same data as CSV
  output/crown_growth_analysis.png   — combined 4-panel figure

Usage:
  conda activate shelterbelts
  python crown_growth_analysis.py
"""

import os
import warnings
import numpy as np
import pandas as pd
import geopandas as gpd
import rasterio
from rasterio.mask import mask as rio_mask
from scipy import stats
from scipy.stats import gaussian_kde
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

warnings.filterwarnings("ignore")

# ---------------------------------------------------------------------------
# Config  — change OVERLAP_THRESHOLD after reviewing the threshold table
# ---------------------------------------------------------------------------
BASE_DIR = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(BASE_DIR, "output")

YEARS = {
    2015: {
        "crowns": os.path.join(OUT, "ACT2015_4ppm-C3-AHD_6926038_55_0002_0002_crowns.gpkg"),
        "chm":    os.path.join(OUT, "ACT2015_4ppm-C3-AHD_6926038_55_0002_0002_chm.tif"),
    },
    2020: {
        "crowns": os.path.join(OUT, "ACT2020-12ppm-C3-AHD_6936039_55_0001_0001_crowns.gpkg"),
        "chm":    os.path.join(OUT, "ACT2020-12ppm-C3-AHD_6936039_55_0001_0001_chm.tif"),
    },
    2025: {
        "crowns": os.path.join(OUT, "ACT-16ppm_2025_SW_693000_6039000_1k_class_AHD_crowns.gpkg"),
        "chm":    os.path.join(OUT, "ACT-16ppm_2025_SW_693000_6039000_1k_class_AHD_chm.tif"),
    },
}

OVERLAP_THRESHOLD = 0.5       # change after reviewing threshold table below
GROWTH_YLIM = (-2.0, 2.0)    # y-axis clip for growth plots
MIN_PIXELS = 3
MIN_PIX_HT = 0.5


# ---------------------------------------------------------------------------
# Spatial matching
# ---------------------------------------------------------------------------

def _iou(a, b):
    try:
        inter = a.intersection(b).area
        return 0.0 if inter == 0 else inter / a.union(b).area
    except Exception:
        return 0.0


def match_crowns(gdf_ref, gdf_target, threshold):
    """One-to-one best-IoU matching. Returns dict: ref_iloc -> (target_iloc, iou)."""
    sindex = gdf_target.sindex
    used = set()
    matches = {}
    for i, geom_ref in enumerate(gdf_ref.geometry):
        candidates = list(sindex.intersection(geom_ref.bounds))
        best_iou, best_j = threshold - 1e-9, None
        for j in candidates:
            if j in used:
                continue
            iou = _iou(geom_ref, gdf_target.geometry.iloc[j])
            if iou > best_iou:
                best_iou, best_j = iou, j
        if best_j is not None:
            matches[i] = (best_j, best_iou)
            used.add(best_j)
    return matches


def run_matching(gdfs, threshold):
    """Run 2015→2020→2025 matching at a given threshold; return (n_15_20, n_20_25, n_3way)."""
    m1 = match_crowns(gdfs[2015], gdfs[2020], threshold)
    matched_20_ilocs = [v[0] for v in m1.values()]
    pos_lookup = {iloc: pos for pos, iloc in enumerate(matched_20_ilocs)}
    gdf_20_sub = gdfs[2020].iloc[matched_20_ilocs].reset_index(drop=True)
    m2 = match_crowns(gdf_20_sub, gdfs[2025], threshold)
    n3 = sum(1 for i15 in m1 if pos_lookup[m1[i15][0]] in m2)
    return len(m1), len(m2), n3


# ---------------------------------------------------------------------------
# CHM max height extraction
# ---------------------------------------------------------------------------

def extract_max_heights(chm_path, gdf):
    """Return list of max raw CHM pixel values for each crown in gdf."""
    heights = []
    with rasterio.open(chm_path) as src:
        nodata = src.nodata
        for geom in gdf.geometry:
            try:
                out, _ = rio_mask(src, [geom.__geo_interface__], crop=True, all_touched=False)
                px = out[0].astype(np.float32).ravel()
                if nodata is not None:
                    px = px[px != nodata]
                px = px[np.isfinite(px) & (px > MIN_PIX_HT)]
                heights.append(float(px.max()) if len(px) >= MIN_PIXELS else np.nan)
            except Exception:
                heights.append(np.nan)
    return heights


# ---------------------------------------------------------------------------
# Combined plot
# ---------------------------------------------------------------------------

def _reg_label(x, y):
    mask = np.isfinite(x) & np.isfinite(y)
    if mask.sum() < 5:
        return None, None, ""
    slope, intercept, r, p, _ = stats.linregress(x[mask], y[mask])
    return slope, intercept, f"slope={slope:+.3f}  r={r:.2f}  p={p:.3f}  n={mask.sum()}"


def make_combined_plot(df, out_path):
    fig = plt.figure(figsize=(14, 11))
    fig.suptitle(
        "Tree crown height growth analysis  (max CHM height, 2025 crown geometry)",
        fontsize=13, fontweight="bold", y=0.98,
    )
    gs = fig.add_gridspec(2, 2, hspace=0.38, wspace=0.32,
                          left=0.08, right=0.97, top=0.93, bottom=0.07)

    ax_kde  = fig.add_subplot(gs[0, 0])   # KDE height distributions
    ax_box  = fig.add_subplot(gs[0, 1])   # boxplots per growth period
    ax_sc1  = fig.add_subplot(gs[1, 0])   # scatter 2015→2020
    ax_sc2  = fig.add_subplot(gs[1, 1])   # scatter 2020→2025

    h15 = df["height_2015"].values.astype(float)
    h20 = df["height_2020"].values.astype(float)
    h25 = df["height_2025"].values.astype(float)
    g1  = df["growth_15_20"].values.astype(float)
    g2  = df["growth_20_25"].values.astype(float)
    g_t = df["growth_15_25"].values.astype(float)

    # --- KDE distributions ---
    all_vals = np.concatenate([h15, h20, h25])
    xr = np.linspace(np.nanmin(all_vals), np.nanmax(all_vals), 300)
    for vals, color, label in [
        (h15, "steelblue",  "2015"),
        (h20, "seagreen",   "2020"),
        (h25, "tomato",     "2025"),
    ]:
        v = vals[np.isfinite(vals)]
        kde = gaussian_kde(v, bw_method="scott")
        ax_kde.plot(xr, kde(xr), lw=2, color=color, label=label)
        ax_kde.fill_between(xr, kde(xr), alpha=0.12, color=color)
    ax_kde.set_title("Height distributions — matched crowns")
    ax_kde.set_xlabel("Height (m)")
    ax_kde.set_ylabel("Density")
    ax_kde.legend()

    # --- Boxplots ---
    g_data = [
        g1[np.isfinite(g1) & (g1 >= GROWTH_YLIM[0]) & (g1 <= GROWTH_YLIM[1])],
        g2[np.isfinite(g2) & (g2 >= GROWTH_YLIM[0]) & (g2 <= GROWTH_YLIM[1])],
        g_t[np.isfinite(g_t) & (g_t >= GROWTH_YLIM[0]) & (g_t <= GROWTH_YLIM[1])],
    ]
    bx = ax_box.boxplot(g_data, labels=["2015→2020", "2020→2025", "2015→2025"],
                        patch_artist=True, widths=0.5)
    box_colors = ["steelblue", "darkorange", "purple"]
    for patch, c in zip(bx["boxes"], box_colors):
        patch.set_facecolor(c)
        patch.set_alpha(0.6)
    ax_box.axhline(0, color="gray", lw=1, ls="--")
    ax_box.set_ylim(*GROWTH_YLIM)
    ax_box.set_title("Growth distribution by period")
    ax_box.set_ylabel("Height gain (m)")

    # --- Scatter plots ---
    for ax, y, period_label, color in [
        (ax_sc1, g1, "2015 → 2020", "steelblue"),
        (ax_sc2, g2, "2020 → 2025", "darkorange"),
    ]:
        ax.scatter(h15, y, alpha=0.3, s=14, color=color, linewidths=0)
        slope, intercept, label = _reg_label(h15, y)
        if slope is not None:
            xl = np.array([np.nanmin(h15[np.isfinite(h15)]),
                           np.nanmax(h15[np.isfinite(h15)])])
            ax.plot(xl, slope * xl + intercept, "k--", lw=1.8, label=label)
            ax.legend(fontsize=8)
        ax.axhline(0, color="gray", lw=0.8, ls=":")
        ax.set_ylim(*GROWTH_YLIM)
        ax.set_title(f"Growth vs 2015 baseline height  ({period_label})")
        ax.set_xlabel("2015 height — max (m)")
        ax.set_ylabel("Height gain (m)")

    fig.savefig(out_path, dpi=150)
    plt.close(fig)
    print(f"  Saved: {out_path}")


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------

def main():
    print("Loading crown GeoPackages...")
    gdfs = {}
    for year in [2015, 2020, 2025]:
        gdf = gpd.read_file(YEARS[year]["crowns"])
        print(f"  {year}: {len(gdf)} crowns  (CRS: {gdf.crs.to_epsg()})")
        gdfs[year] = gdf

    ref_crs = gdfs[2015].crs
    for y in [2020, 2025]:
        if gdfs[y].crs != ref_crs:
            print(f"  Reprojecting {y} → {ref_crs}")
            gdfs[y] = gdfs[y].to_crs(ref_crs)

    # --- Threshold comparison table ---
    print("\nIoU threshold comparison (to help you pick OVERLAP_THRESHOLD):")
    print(f"  {'Threshold':>10}  {'2015→2020':>10}  {'2020→2025':>10}  {'3-way':>7}")
    print(f"  {'-'*46}")
    for thresh in [0.20, 0.30, 0.40, 0.50, 0.60]:
        n1, n2, n3 = run_matching(gdfs, thresh)
        marker = "  ← current" if abs(thresh - OVERLAP_THRESHOLD) < 0.001 else ""
        print(f"  {thresh:>10.2f}  {n1:>10}  {n2:>10}  {n3:>7}{marker}")
    print()

    # --- Run matching at configured threshold ---
    print(f"Matching crowns (IoU ≥ {OVERLAP_THRESHOLD})...")
    m_15_20 = match_crowns(gdfs[2015], gdfs[2020], OVERLAP_THRESHOLD)
    print(f"  2015 → 2020: {len(m_15_20)} / {len(gdfs[2015])} matched")

    matched_20_ilocs = [v[0] for v in m_15_20.values()]
    pos_lookup = {iloc: pos for pos, iloc in enumerate(matched_20_ilocs)}
    gdf_20_sub = gdfs[2020].iloc[matched_20_ilocs].reset_index(drop=True)

    m_20_25 = match_crowns(gdf_20_sub, gdfs[2025], OVERLAP_THRESHOLD)
    print(f"  2020 → 2025: {len(m_20_25)} / {len(gdf_20_sub)} matched")

    # --- Build three-way match table ---
    rows = []
    for i_15, (i_20_sub_iloc, iou_a) in m_15_20.items():
        pos = pos_lookup[i_20_sub_iloc]
        if pos not in m_20_25:
            continue
        i_25, iou_b = m_20_25[pos]
        rows.append({
            "iloc_2015": i_15,
            "iloc_2020": i_20_sub_iloc,
            "iloc_2025": i_25,
            "iou_15_20": round(iou_a, 4),
            "iou_20_25": round(iou_b, 4),
            "geometry": gdfs[2025].iloc[i_25].geometry,  # 2025 crown = most recent/accurate
        })

    df = pd.DataFrame(rows)
    print(f"\n  Three-way matched crowns: {len(df)}")
    if len(df) == 0:
        print("ERROR: no three-way matches. Try lowering OVERLAP_THRESHOLD.")
        return

    # --- Extract max CHM heights ---
    print("\nExtracting max CHM heights...")
    for year, prefix, iloc_col in [
        (2015, "height_2015", "iloc_2015"),
        (2020, "height_2020", "iloc_2020"),
        (2025, "height_2025", "iloc_2025"),
    ]:
        print(f"  {year}...", flush=True)
        sub_gdf = gdfs[year].iloc[df[iloc_col].tolist()].reset_index(drop=True)
        df[prefix] = extract_max_heights(YEARS[year]["chm"], sub_gdf)

    # --- Growth columns ---
    df["growth_15_20"] = df["height_2020"] - df["height_2015"]
    df["growth_20_25"] = df["height_2025"] - df["height_2020"]
    df["growth_15_25"] = df["height_2025"] - df["height_2015"]

    # --- Lat / lon of 2025 crown centroid ---
    gdf_out = gpd.GeoDataFrame(df, geometry="geometry", crs=ref_crs)
    centroids_wgs = gdf_out.geometry.centroid.to_crs("EPSG:4326")
    df["longitude"] = centroids_wgs.x.round(7).values
    df["latitude"]  = centroids_wgs.y.round(7).values

    # --- Save GeoPackage (clean columns, 2025 crown geometry) ---
    gpkg_cols = [
        "height_2015", "height_2020", "height_2025",
        "growth_15_20", "growth_20_25", "growth_15_25",
        "latitude", "longitude",
        "iou_15_20", "iou_20_25",
        "geometry",
    ]
    gdf_out = gpd.GeoDataFrame(
        df[[c for c in gpkg_cols if c in df.columns or c == "geometry"]],
        geometry="geometry", crs=ref_crs,
    )
    # Re-attach geometry which is in df
    gdf_out = gpd.GeoDataFrame(df, geometry="geometry", crs=ref_crs)[gpkg_cols]

    gpkg_path = os.path.join(OUT, "matched_crowns_growth.gpkg")
    gdf_out.to_file(gpkg_path, driver="GPKG")
    print(f"\nSaved: {gpkg_path}")

    # --- Save CSV ---
    csv_path = os.path.join(OUT, "matched_crowns_growth.csv")
    csv_cols = [c for c in gpkg_cols if c != "geometry"]
    df[csv_cols].to_csv(csv_path, index=False)
    print(f"Saved: {csv_path}")

    # --- Combined plot ---
    print("\nGenerating plot...")
    make_combined_plot(df, os.path.join(OUT, "crown_growth_analysis.png"))

    # --- Console summary ---
    print("\n=== Growth summary (max height) ===")
    print(f"  {'Period':<12}  {'Mean':>7}  {'Median':>7}  {'Std':>6}  {'n':>5}")
    print(f"  {'-'*42}")
    for col, label in [
        ("growth_15_20", "2015→2020"),
        ("growth_20_25", "2020→2025"),
        ("growth_15_25", "2015→2025"),
    ]:
        g = df[col].dropna()
        print(f"  {label:<12}  {g.mean():>7.2f}  {g.median():>7.2f}  {g.std():>6.2f}  {len(g):>5}")

    print("\nHypothesis check (negative slope = shorter trees grew more):")
    x = df["height_2015"].values.astype(float)
    for col, label in [("growth_15_20", "2015→2020"), ("growth_20_25", "2020→2025")]:
        y = df[col].values.astype(float)
        mask = np.isfinite(x) & np.isfinite(y)
        slope, _, r, p, _ = stats.linregress(x[mask], y[mask])
        supported = "YES" if slope < 0 else "NO "
        print(f"  {label}: slope={slope:+.3f}  r={r:.2f}  p={p:.4f}  → {supported}")

    print("\nDone!")


if __name__ == "__main__":
    main()
