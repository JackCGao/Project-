import rasterio
from rasterio.features import rasterize
import geopandas as gpd
import numpy as np
import os

BASE_DIR = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
AGE_SHP = (
    f"{BASE_DIR}/Jack, Ze-Wen summer project files/Haw_St_shapefiles/"
    "Haw_St_geo_20070426_region_with_age.shp"
)

# island key (matches *_erosion_nans.tif naming) -> (depth tif, ISLAND field value)
ISLANDS = {
    "hawaii":    (f"{BASE_DIR}/Island Data/hawaii/hawaii_erosion_nans.tif", "Hawaii"),
    "kahoolawe": (f"{BASE_DIR}/Island Data/kahoolawe/kahoolawe_erosion_nans.tif", "Kahoolawe"),
    "oahu":      (f"{BASE_DIR}/Island Data/oahu/new/oahu_erosion_nans.tif", "Oahu"),
    "kauai":     (f"{BASE_DIR}/Island Data/kauai/new/kauai_erosion_nans.tif", "Kauai"),
    "lanai":     (f"{BASE_DIR}/Island Data/lanai/new/lanai_erosion_nans.tif", "Lanai"),
    "molokai":   (f"{BASE_DIR}/Island Data/molokai/new/molokai_erosion_nans.tif", "Molokai"),
    "maui":      (f"{BASE_DIR}/Island Data/maui/new/maui_erosion_nans.tif", "Maui"),
}

age_polygons = gpd.read_file(AGE_SHP)
age_polygons["avg_age"] = (age_polygons["min_age_yr"] + age_polygons["max_age_yr"]) / 2.0

for island, (depth_tif, island_field) in ISLANDS.items():
    with rasterio.open(depth_tif) as src:
        depth = src.read(1)
        transform = src.transform
        crs = src.crs
        profile = src.profile

    polys = age_polygons[age_polygons["ISLAND"] == island_field]
    if polys.crs != crs:
        polys = polys.to_crs(crs)

    shapes = (
        (geom, val)
        for geom, val in zip(polys.geometry, polys["avg_age"])
        if geom is not None and np.isfinite(val) and val > 0
    )
    age_raster = rasterize(
        shapes,
        out_shape=depth.shape,
        transform=transform,
        fill=np.nan,
        dtype="float32",
    )

    valid = np.isfinite(depth) & np.isfinite(age_raster)
    erosion_rate = np.full(depth.shape, np.nan, dtype="float32")
    erosion_rate[valid] = (depth[valid] / age_raster[valid]) * 1_000_000  # m/yr -> m/Myr

    out_path = os.path.join(os.path.dirname(depth_tif), f"{island}_erosion_rate_albers.tif")
    profile.update(dtype="float32", nodata=np.nan)
    with rasterio.open(out_path, "w", **profile) as dst:
        dst.write(erosion_rate, 1)

    print(f"[{island}] {valid.sum()}/{np.isfinite(depth).sum()} depth pixels matched to an age -> {out_path}")
