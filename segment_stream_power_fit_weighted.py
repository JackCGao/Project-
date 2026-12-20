#!/usr/bin/env python3
"""
Per-stream-segment fit of the weighted stream-power law:

    E = K * Q^c * S^n

  E = erosional depth (m)
  Q = weighted (precipitation-driven D8 max-flux) discharge proxy, m^3/yr
      -- read directly from each island's already-built, already-masked
      watershed_outputs/{island}/maxflux_stream_points.shp (built by
      maxflux_stream_points.py: one point per stream pixel, restricted to
      pixels within PROXIMITY_PX of Streams_reprojected.shp)
  S = slope (degrees), sampled at those same point locations
  K, c, n = fit per SEGMENT, not per island -- contrast with
      weathering_stream_power_regression.py / depth_over_age_vs_QS_by_island.py,
      which each fit one (K,c,n)/(K,m,n) per whole island

What a "segment" is here
-------------------------
This project's actual confluence-to-confluence reach concept
(watershed.py's streams.shp + resegment_streams.py's streams_segmented.shp,
with network_id/seg_id fields) has never been regenerated under the
current folder layout, and both of those scripts have a stale hardcoded
PROJECT_DIR (the old, space-containing "Summer Work 2026" folder name,
confirmed gone). Using it here would mean first fixing that and then
re-running WhiteboxTools' full DEM pipeline (fill/smooth/breach
depressions/D8/stream extraction) for every island from scratch -- a
long, heavy geoprocessing job.

Instead, a "segment" here is a fast, DEM-free spatial bin: every stream
point is assigned to a square grid cell of side CELL_SIZE_M (in the shared
ESRI:102007 Albers CRS all these point shapefiles are already in), and
every non-empty cell with at least MIN_POINTS_PER_SEGMENT points becomes
one fitting unit. This is an analytic convenience, not a claim that a grid
cell corresponds to one geomorphic reach -- a cell can contain more than
one distinct channel near a confluence, and a single true reach can span
more than one cell. It trades that for being immediate to compute and for
giving far more independent-ish units (hundreds to thousands per island)
than the 7-islands-total granularity of the whole-island fits.

CELL_SIZE_M = 1500 m is not arbitrary: Q (discharge/max-flux) increases
monotonically downstream and changes very little over a short reach unless
a tributary confluence happens to sit inside the cell, so a small cell
gives log(Q) almost no within-segment variation to estimate c from at all
-- empirically, at 300 m, log10(Q)'s within-segment std was <0.02 (out of
a >4-order-of-magnitude island-wide range) for ~73% of candidate segments,
and c's fitted standard error blew up accordingly (median SE(c) ~3.6,
occasionally in the thousands). 1500 m is the smallest cell size tested
here where that stabilizes (median SE(c) ~0.08 across islands) while still
yielding thousands of segments total. See MAX_COEF_SE below for the actual
per-segment acceptance criterion this motivated.

Fit is OLS on the log-log-linearized form, per segment:

    log(E) = log(K) + c*log(Q) + n*log(S)

solved via numpy.linalg.lstsq -- same method as
weathering_stream_power_regression.py's fit_power_law, just run once per
segment instead of once per island.

Segments are written to a CSV (island, seg_id, n_points, centroid lon/lat,
K, c, n, r2) rather than only printed -- this is the first script in the
project to persist fitted stream-power parameters as a table.
segment_controls_regression_weighted.py reads that CSV to test what
controls c and n.
"""

import os
import numpy as np
import pandas as pd
import geopandas as gpd

from usefulfunctions import sample_raster_at_points

base_dir = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
island_data_dir = f'{base_dir}/Island Data'
watershed_out_dir = f'{base_dir}/Project-/watershed_outputs'
output_dir = f'{base_dir}/Temp Output Placements/segment_fits'

CELL_SIZE_M = 1500.0         # grid-cell side, in meters (ESRI:102007 units)
MIN_POINTS_PER_SEGMENT = 15  # need real dof to fit 3 params (K, c, n)

_hawaii_dir    = f'{island_data_dir}/hawaii'
_kahoolawe_dir = f'{island_data_dir}/kahoolawe'
_oahu_dir      = f'{island_data_dir}/oahu/new'

# Slope/erosion rasters only -- Q comes straight from each island's
# maxflux_stream_points.shp (already-masked, already-weighted). Same
# per-island path convention as depth_vs_QS_by_island.py /
# depth_over_age_vs_QS_by_island.py.
island_rasters = {
    'hawaii':    {'slope': f'{_hawaii_dir}/hawaii_slope_nans.tif',
                  'erosion': f'{_hawaii_dir}/hawaii_erosion_nans.tif'},
    'kahoolawe': {'slope': f'{_kahoolawe_dir}/kahoolawe_slope_nans.tif',
                  'erosion': f'{_kahoolawe_dir}/kahoolawe_erosion_nans.tif'},
    'oahu':      {'slope': f'{_oahu_dir}/oahu_slope_nans.tif',
                  'erosion': f'{_oahu_dir}/oahu_erosion_nans.tif'},
    'kauai':     {'slope': f'{island_data_dir}/kauai/new/kauai_slope.tif',
                  'erosion': f'{island_data_dir}/kauai/new/kauai_erosion_nans.tif'},
    'lanai':     {'slope': f'{island_data_dir}/lanai/new/lanai_slope.tif',
                  'erosion': f'{island_data_dir}/lanai/new/lanai_erosion_nans.tif'},
    'molokai':   {'slope': f'{island_data_dir}/molokai/new/molokai_slope_nans.tif',
                  'erosion': f'{island_data_dir}/molokai/new/molokai_erosion_nans.tif'},
    'maui':      {'slope': f'{island_data_dir}/maui/new/maui_slope_nans.tif',
                  'erosion': f'{island_data_dir}/maui/new/maui_erosion_nans.tif'},
}


def load_island_points(island):
    """Q (maxflux), S and E (sampled at those same point locations),
    filtered to the same positivity conditions used elsewhere in the
    project (Q>0, S>0, E>=1 -- weathering_stream_power_regression.py's
    pos_mask). Returns a GeoDataFrame in the point shapefile's native CRS
    (ESRI:102007) with columns Q, S, E, plus geometry."""
    points_path = f'{watershed_out_dir}/{island}/maxflux_stream_points.shp'
    if not os.path.exists(points_path):
        print(f"[{island}] maxflux_stream_points.shp not found, skipping")
        return None

    gdf = gpd.read_file(points_path)
    rasters = island_rasters[island]
    xs, ys = gdf.geometry.x.values, gdf.geometry.y.values

    S = sample_raster_at_points(rasters['slope'], xs, ys, crs=gdf.crs)
    E = sample_raster_at_points(rasters['erosion'], xs, ys, crs=gdf.crs)
    Q = gdf['maxflux'].values

    valid = (np.isfinite(Q) & (Q > 0) &
             np.isfinite(S) & (S > 0) &
             np.isfinite(E) & (E >= 1))

    out = gdf.loc[valid, ['geometry']].copy()
    out['Q'] = Q[valid]
    out['S'] = S[valid]
    out['E'] = E[valid]
    return out.reset_index(drop=True)


def assign_grid_segments(gdf):
    """Bin points into CELL_SIZE_M x CELL_SIZE_M grid cells (segments) --
    see module docstring for why a grid cell stands in for a true reach
    here. Returns gdf with an added 'seg_id' column (string 'ix_iy')."""
    xs, ys = gdf.geometry.x.values, gdf.geometry.y.values
    ix = np.floor(xs / CELL_SIZE_M).astype(int)
    iy = np.floor(ys / CELL_SIZE_M).astype(int)
    gdf = gdf.copy()
    gdf['seg_id'] = [f'{a}_{b}' for a, b in zip(ix, iy)]
    return gdf


# A segment's fitted c or n is only as good as its standard error --
# checking correlation/condition-number between log_Q and log_S turned out
# NOT to be the real problem here (they're only weakly correlated almost
# everywhere); the real problem was log_Q's near-zero within-segment
# variance at small cell sizes, which a raw condition number on the
# unscaled [1, log_Q, log_S] design matrix doesn't even measure correctly
# (the intercept column's different scale dominates it). Directly bounding
# each coefficient's own standard error is the more honest check: reject a
# segment if fitting it left c or n too uncertain to trust, regardless of
# why.
MAX_COEF_SE = 0.5


def fit_segment(Q, S, E):
    """log(E) = log(K) + c*log(Q) + n*log(S), via lstsq -- same method as
    weathering_stream_power_regression.py's fit_power_law, just applied to
    one segment's points instead of one island's. Returns None if c's or
    n's standard error exceeds MAX_COEF_SE (see above)."""
    log_Q, log_S, log_E = np.log10(Q), np.log10(S), np.log10(E)
    X = np.column_stack([np.ones_like(log_Q), log_Q, log_S])

    coeffs, _, _, _ = np.linalg.lstsq(X, log_E, rcond=None)
    log_K, c, n = coeffs

    log_E_pred = X @ coeffs
    resid = log_E - log_E_pred
    dof = len(log_E) - 3
    sigma2 = np.sum(resid ** 2) / dof
    se = np.sqrt(np.diag(np.linalg.inv(X.T @ X)) * sigma2)
    se_c, se_n = se[1], se[2]

    if se_c > MAX_COEF_SE or se_n > MAX_COEF_SE:
        return None

    ss_tot = np.sum((log_E - log_E.mean()) ** 2)
    r2 = 1 - np.sum(resid ** 2) / ss_tot if ss_tot > 0 else np.nan

    return 10 ** log_K, c, n, r2, se_c, se_n


def process_island(island):
    gdf = load_island_points(island)
    if gdf is None or len(gdf) == 0:
        return []

    gdf = assign_grid_segments(gdf)
    # Centroid lon/lat (not the native Albers x/y) is what gets written out,
    # since segment_controls_regression_weighted.py needs a CRS-unambiguous
    # join key to sample MAT (EPSG:4326 raster) / PGA (EPSG:4326 contours).
    gdf_wgs84 = gdf.to_crs('EPSG:4326')

    rows = []
    too_few, too_uncertain = 0, 0
    for seg_id, group in gdf.groupby('seg_id'):
        if len(group) < MIN_POINTS_PER_SEGMENT:
            too_few += 1
            continue
        fit = fit_segment(group['Q'].values, group['S'].values, group['E'].values)
        if fit is None:
            too_uncertain += 1
            continue
        K, c, n, r2, se_c, se_n = fit
        centroid = gdf_wgs84.loc[group.index, 'geometry']
        rows.append({
            'island': island,
            'seg_id': f'{island}_{seg_id}',
            'n_points': len(group),
            'centroid_lon': centroid.x.mean(),
            'centroid_lat': centroid.y.mean(),
            'K': K, 'c': c, 'n': n, 'r2': r2, 'se_c': se_c, 'se_n': se_n,
        })

    print(f"[{island}] {len(rows)} segments fit, {too_few} skipped "
          f"(< {MIN_POINTS_PER_SEGMENT} points), {too_uncertain} skipped "
          f"(SE(c) or SE(n) > {MAX_COEF_SE:g}), from {len(gdf)} points")
    return rows


def main():
    os.makedirs(output_dir, exist_ok=True)
    all_rows = []
    for island in island_rasters:
        all_rows.extend(process_island(island))

    df = pd.DataFrame(all_rows)
    out_path = f'{output_dir}/weighted_segment_fits.csv'
    df.to_csv(out_path, index=False)
    print(f"\nSaved {out_path} ({len(df)} segments total)")
    if len(df):
        print(df[['c', 'n', 'r2']].describe())


if __name__ == '__main__':
    main()
