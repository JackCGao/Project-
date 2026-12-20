"""
Rasterizes all_islands_maxflux_stream_points.shp (the maxflux stream points
that survived maxflux_stream_points.py's filtering -- dropped wherever the
maxflux raster had no data, or the pixel wasn't within PROXIMITY_PX pixels
of the statewide Streams_reprojected.shp hydrography layer) back onto each
island's own raster grid, producing a stream mask restricted to that
filtered set. This replaces *_streams_unweighted_albers.tif (every D8-derived
stream pixel, including ones far from any real mapped stream) as the mask
used by the erosion-rate map scripts.

Rasterized onto each island's *_erosion_rate_albers.tif grid (same
transform/shape erosion_rate_by_island.py already aligned to the depth
grid), so the output lines up with no further resampling.
"""

import os
import geopandas as gpd
import numpy as np
import rasterio
from rasterio.features import rasterize

BASE_DIR = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
POINTS_SHP = f"{BASE_DIR}/Project-/watershed_outputs/all_islands_maxflux_stream_points.shp"

# island key -> reference grid (defines the output mask's transform/shape)
REF_GRIDS = {
    "hawaii":    f"{BASE_DIR}/Island Data/hawaii/hawaii_erosion_rate_albers.tif",
    "kahoolawe": f"{BASE_DIR}/Island Data/kahoolawe/kahoolawe_erosion_rate_albers.tif",
    "oahu":      f"{BASE_DIR}/Island Data/oahu/new/oahu_erosion_rate_albers.tif",
    "kauai":     f"{BASE_DIR}/Island Data/kauai/new/kauai_erosion_rate_albers.tif",
    "lanai":     f"{BASE_DIR}/Island Data/lanai/new/lanai_erosion_rate_albers.tif",
    "molokai":   f"{BASE_DIR}/Island Data/molokai/new/molokai_erosion_rate_albers.tif",
    "maui":      f"{BASE_DIR}/Island Data/maui/new/maui_erosion_rate_albers.tif",
}

points = gpd.read_file(POINTS_SHP)

for island, ref_path in REF_GRIDS.items():
    with rasterio.open(ref_path) as src:
        transform = src.transform
        out_shape = (src.height, src.width)
        crs = src.crs

    pts = points[points["island"] == island]
    if pts.crs != crs:
        pts = pts.to_crs(crs)

    mask = rasterize(
        ((geom, 1) for geom in pts.geometry),
        out_shape=out_shape,
        transform=transform,
        fill=np.nan,
        dtype="float32",
    )

    out_path = os.path.join(os.path.dirname(ref_path), f"{island}_streams_filtered_albers.tif")
    profile = {
        "driver": "GTiff",
        "dtype": "float32",
        "width": out_shape[1],
        "height": out_shape[0],
        "count": 1,
        "crs": crs,
        "transform": transform,
        "nodata": np.nan,
    }
    with rasterio.open(out_path, "w", **profile) as dst:
        dst.write(mask, 1)

    print(f"[{island}] {len(pts)} filtered points -> {int(np.isfinite(mask).sum())} rasterized pixels -> {out_path}")
