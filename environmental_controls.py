#!/usr/bin/env python3
"""
Shared MAT (mean annual temperature) + PGA (peak ground acceleration,
seismic hazard) sampling, used by segment_controls_regression_weighted.py
and segment_controls_regression_unweighted.py to test what controls the
per-segment stream-power exponents (c, n) / (m, n).

MAT: band 4 ("MAT", degrees C) of
Island Data/Hawaiian Islands Environmental Variables 30m.tif -- a 4-band
GeoTIFF (band descriptions, in order: hab_qual, forest_height, MAP, MAT),
in EPSG:4326. Sampled via usefulfunctions.sample_raster_at_points's band=
parameter (this raster is the reason that parameter was added -- every
existing single-band call site keeps working unchanged since it defaults
to band 1).

PGA: Island Data/Hawaii Seismic Hazard Shapefiles 2021.zip -- 2021 USGS-
style hazard maps at three exceedance probabilities (2% / 5% / 10% in 50
years). Each probability has two shapefiles: *_poly.shp (hazard-level
polygons, whose only attribute is 'range_g', a coarse text bin like
'0.4 - 0.6' or '> 1' -- not usable as a continuous value) and *_arc.shp
(the underlying contour lines, field 'contour_g', a real float in units of
g). This module uses *_arc.shp so PGA comes out as an actual number.
PGA_PROBABILITY below defaults to '10PctIn50' (10% in 50 years, the
conventional "design-basis" / ~475-year-return-period level); pass
probability='2PctIn50' or '5PctIn50' to sample_pga() for the other two.

Every segment centroid is matched to its NEAREST contour line
(geopandas.sjoin_nearest, exact geometry distance, not vertex-
approximated) -- same nearest-neighbor-match approach as
weathering_stream_power_regression.py's clay%/weathering-score matching,
just against contour lines instead of map-unit centroids. That makes PGA
here a piecewise-constant (contour-stepped) estimate, not a smooth
interpolation between contours.

The shapefiles zip is extracted once into a sibling "..._extracted/"
folder next to it and cached there -- re-running skips re-extraction if
that folder already exists, same caching convention as the rest of the
project's watershed_outputs/ steps.
"""

import os
import zipfile
import geopandas as gpd

from usefulfunctions import sample_raster_at_points

base_dir = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
island_data_dir = f'{base_dir}/Island Data'

MAT_MAP_RASTER = f'{island_data_dir}/Hawaiian Islands Environmental Variables 30m.tif'
MAT_BAND = 4  # 1-indexed: 1=hab_qual, 2=forest_height, 3=MAP, 4=MAT

PGA_ZIP = f'{island_data_dir}/Hawaii Seismic Hazard Shapefiles 2021.zip'
PGA_EXTRACT_DIR = f'{island_data_dir}/Hawaii Seismic Hazard Shapefiles 2021_extracted'
PGA_PROBABILITY = '10PctIn50'  # '2PctIn50' / '5PctIn50' also available in the zip

_pga_gdf_cache = {}


def sample_mat(xs, ys, crs):
    """Mean annual temperature (deg C) at each (x, y)."""
    return sample_raster_at_points(MAT_MAP_RASTER, xs, ys, crs=crs, band=MAT_BAND)


def _ensure_pga_extracted():
    if os.path.exists(PGA_EXTRACT_DIR):
        return
    os.makedirs(PGA_EXTRACT_DIR, exist_ok=True)
    with zipfile.ZipFile(PGA_ZIP) as zf:
        zf.extractall(PGA_EXTRACT_DIR)
    print(f"Extracted {PGA_ZIP} -> {PGA_EXTRACT_DIR}")


def _load_pga_contours(probability):
    if probability in _pga_gdf_cache:
        return _pga_gdf_cache[probability]
    _ensure_pga_extracted()
    path = f'{PGA_EXTRACT_DIR}/Hawaii_2021_D_Vs30_260_PGA_{probability}_arc.shp'
    gdf = gpd.read_file(path)[['contour_g', 'geometry']]
    _pga_gdf_cache[probability] = gdf
    return gdf


PGA_JOIN_CRS = 'ESRI:102007'  # same equal-area Albers used everywhere else in
                              # this project -- sjoin_nearest on the raw
                              # EPSG:4326 lon/lat (both contours' and points'
                              # native CRS) would rank "nearest" by distorted
                              # degree-distance instead of true ground distance


def sample_pga(xs, ys, crs, probability=PGA_PROBABILITY):
    """PGA (g) at each (x, y), nearest-contour-line matched (see module
    docstring -- piecewise-constant, not interpolated)."""
    contours = _load_pga_contours(probability).to_crs(PGA_JOIN_CRS)
    pts = gpd.GeoDataFrame(
        {'_i': range(len(xs))},
        geometry=gpd.points_from_xy(xs, ys), crs=crs,
    ).to_crs(PGA_JOIN_CRS)

    joined = gpd.sjoin_nearest(pts, contours, distance_col='_dist')
    joined = joined[~joined.index.duplicated(keep='first')].sort_values('_i')
    return joined['contour_g'].values
