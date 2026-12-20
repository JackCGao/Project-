#!/usr/bin/env python3
"""
Per-stream-segment fit of the UNweighted stream-power law:

    E = K * Q^m * S^n

  E = erosional depth (m)
  Q = unweighted D8 flow-accumulation (plain contributing-cell count, not
      precipitation-weighted) -- read directly from each island's
      already-built, already-masked watershed_outputs/{island}/
      unweighted_stream_points.shp (built by unweighted_stream_points.py:
      the unweighted counterpart of maxflux_stream_points.py, same masking,
      field 'flow_accum' instead of 'maxflux')
  S = slope (degrees), sampled at those same point locations
  K, m, n = fit per SEGMENT -- exponent named 'm' (not 'c') to match
      weathering_stream_power_regression.py / k_vs_precip_erosion.py's
      convention for the unweighted-Q multivariate fit; see this file's
      weighted counterpart (segment_stream_power_fit_weighted.py) for why
      that script uses 'c' instead -- the project's existing scripts split
      down the middle on this naming and there's no way to satisfy both,
      so each of this pair explicitly follows one precedent.

Everything else (grid-cell "segment" definition, OLS method, output CSV
shape) is identical to segment_stream_power_fit_weighted.py -- see that
script's docstring for the full rationale (in particular, why a segment
here is a DEM-free spatial bin rather than a true confluence-to-confluence
reach). Output is Temp Output Placements/segment_fits/unweighted_segment_fits.csv,
read by segment_controls_regression_unweighted.py.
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
MIN_POINTS_PER_SEGMENT = 15  # need real dof to fit 3 params (K, m, n)

# Same 1500 m choice, and for the same reason, as
# segment_stream_power_fit_weighted.py: Q changes little over a short
# reach unless a confluence sits inside the cell, so a smaller cell leaves
# log(Q) with almost no within-segment variation to estimate m from --
# empirically unstable (median SE(m) in the single digits or worse) below
# ~1500 m. See that script's docstring for the full empirical comparison.

_hawaii_dir    = f'{island_data_dir}/hawaii'
_kahoolawe_dir = f'{island_data_dir}/kahoolawe'
_oahu_dir      = f'{island_data_dir}/oahu/new'

# Slope/erosion rasters only -- Q comes straight from each island's
# unweighted_stream_points.shp (already-masked). Same per-island path
# convention as depth_vs_QS_by_island.py / depth_over_age_vs_QS_by_island.py.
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
    """Q (flow_accum), S and E (sampled at those same point locations),
    filtered to the same positivity conditions used elsewhere in the
    project (Q>0, S>0, E>=1). Returns a GeoDataFrame in the point
    shapefile's native CRS (ESRI:102007) with columns Q, S, E, plus
    geometry."""
    points_path = f'{watershed_out_dir}/{island}/unweighted_stream_points.shp'
    if not os.path.exists(points_path):
        print(f"[{island}] unweighted_stream_points.shp not found, skipping")
        return None

    gdf = gpd.read_file(points_path)
    rasters = island_rasters[island]
    xs, ys = gdf.geometry.x.values, gdf.geometry.y.values

    S = sample_raster_at_points(rasters['slope'], xs, ys, crs=gdf.crs)
    E = sample_raster_at_points(rasters['erosion'], xs, ys, crs=gdf.crs)
    Q = gdf['flow_accum'].values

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
    see segment_stream_power_fit_weighted.py's docstring for why a grid
    cell stands in for a true reach here. Returns gdf with an added
    'seg_id' column (string 'ix_iy')."""
    xs, ys = gdf.geometry.x.values, gdf.geometry.y.values
    ix = np.floor(xs / CELL_SIZE_M).astype(int)
    iy = np.floor(ys / CELL_SIZE_M).astype(int)
    gdf = gdf.copy()
    gdf['seg_id'] = [f'{a}_{b}' for a, b in zip(ix, iy)]
    return gdf


# See segment_stream_power_fit_weighted.py's fit_segment for why this
# checks each coefficient's own standard error rather than a condition
# number on the raw design matrix.
MAX_COEF_SE = 0.5


def fit_segment(Q, S, E):
    """log(E) = log(K) + m*log(Q) + n*log(S), via lstsq -- same method as
    weathering_stream_power_regression.py's fit_power_law, just applied to
    one segment's points instead of one island's. Returns None if m's or
    n's standard error exceeds MAX_COEF_SE (see above)."""
    log_Q, log_S, log_E = np.log10(Q), np.log10(S), np.log10(E)
    X = np.column_stack([np.ones_like(log_Q), log_Q, log_S])

    coeffs, _, _, _ = np.linalg.lstsq(X, log_E, rcond=None)
    log_K, m, n = coeffs

    log_E_pred = X @ coeffs
    resid = log_E - log_E_pred
    dof = len(log_E) - 3
    sigma2 = np.sum(resid ** 2) / dof
    se = np.sqrt(np.diag(np.linalg.inv(X.T @ X)) * sigma2)
    se_m, se_n = se[1], se[2]

    if se_m > MAX_COEF_SE or se_n > MAX_COEF_SE:
        return None

    ss_tot = np.sum((log_E - log_E.mean()) ** 2)
    r2 = 1 - np.sum(resid ** 2) / ss_tot if ss_tot > 0 else np.nan

    return 10 ** log_K, m, n, r2, se_m, se_n


def process_island(island):
    gdf = load_island_points(island)
    if gdf is None or len(gdf) == 0:
        return []

    gdf = assign_grid_segments(gdf)
    # Centroid lon/lat (not the native Albers x/y) is what gets written out,
    # since segment_controls_regression_unweighted.py needs a CRS-unambiguous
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
        K, m, n, r2, se_m, se_n = fit
        centroid = gdf_wgs84.loc[group.index, 'geometry']
        rows.append({
            'island': island,
            'seg_id': f'{island}_{seg_id}',
            'n_points': len(group),
            'centroid_lon': centroid.x.mean(),
            'centroid_lat': centroid.y.mean(),
            'K': K, 'm': m, 'n': n, 'r2': r2, 'se_m': se_m, 'se_n': se_n,
        })

    print(f"[{island}] {len(rows)} segments fit, {too_few} skipped "
          f"(< {MIN_POINTS_PER_SEGMENT} points), {too_uncertain} skipped "
          f"(SE(m) or SE(n) > {MAX_COEF_SE:g}), from {len(gdf)} points")
    return rows


def main():
    os.makedirs(output_dir, exist_ok=True)
    all_rows = []
    for island in island_rasters:
        all_rows.extend(process_island(island))

    df = pd.DataFrame(all_rows)
    out_path = f'{output_dir}/unweighted_segment_fits.csv'
    df.to_csv(out_path, index=False)
    print(f"\nSaved {out_path} ({len(df)} segments total)")
    if len(df):
        print(df[['m', 'n', 'r2']].describe())


if __name__ == '__main__':
    main()
