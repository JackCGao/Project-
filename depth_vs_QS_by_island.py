#!/usr/bin/env python3
"""
Erosional depth d, and erosion rate d / representative volcano age, against
Q x S (precipitation-weighted discharge) and A x S (drainage area) -- one
log-log plot per island plus all islands pooled, for each of FIG_TYPES:

  single product, d = k (XS)^m:   depth_vs_QS, erosion_rate_vs_QS, depth_vs_AS, erosion_rate_vs_AS
  separate exponents, d = k X^c S^n (OLS of log d on log X and log S; the x
  axis is X^c S^n with the fitted exponents, the fit line y = k x):
                                  depth_vs_QcSn, erosion_rate_vs_QcSn, depth_vs_AmSn, erosion_rate_vs_AmSn

Two figure sets, one per stream mask, both then USGS-masked; S and d are
sampled from the same slope / erosion rasters at the stream points either way:

  topotoolbox_streams     the TopoToolbox stream network
                          (Jack-Ze-Wen-Project basin_tt_stream_points.csv,
                          one point per stream pixel), Q its own
                          precipitation-weighted accumulation x TT_Q_SCALE --
                          the weighted_flow rasters' units (they agree to
                          within 1% at ~90% of the points both cover) -- and A
                          its TopoToolbox drainage area (m^2)
  streampoint_shapefiles  the stream-point analysis points
                          (Jack-Ze-Wen-Project watershed_outputs/{island}/,
                          from each island's *_streams_unweighted_albers.shp;
                          Hawaii's is the _10000 threshold variant):
                          maxflux_stream_points.shp for Q (the weighted_flow
                          raster, Island Data/weighted_flow/, at each point),
                          unweighted_stream_points.shp for A (its D8 cell
                          count flow_accum x the unweighted raster's pixel
                          area, m^2)

USGS mask: points are kept only within PROXIMITY_PX pixels (the weighted_flow
raster's resolution) of a line of the statewide hydrography layer Hawaii
Streams USGS MASK/Streams_reprojected.shp, by exact nearest-line distance --
the same filter, threshold and layer as Jack-Ze-Wen-Project/
maxflux_stream_points.py's filter_by_hydro_proximity (which already applied
it to the stream-point shapefiles; reapplying it must keep them all).

Points are colored by representative volcano age (kyr, log scale) on one
scale shared by every figure -- the youngest to the oldest AVG_AGE in
volcano_avg_age_regions.shp -- with Blues started at AGE_CMAP_START so the
youngest volcanoes aren't drawn white; ages
from Jack-Ze-Wen-Project's usefulfunctions.nearest_volcano_age: the volcano
region of volcano_avg_age_regions.shp each point lies in (nearest region if
outside all) -- not this folder's older centroid-nearest version, which puts
~14% of stream points on a neighboring volcano's age.

QS (AS) is the simple product with no separate exponents fit on Q (A) and S
individually (i.e. the single-exponent form d = k*(QS)^m, same method as
recreation.py's Fit 1 / depth_vs_QS.py -- not the multivariate
Q^c*S^n form in weathering_stream_power_regression.py or
depth_over_age_vs_QS.py's second plot).
"""

import importlib.util
import os
import numpy as np
import pandas as pd
import geopandas as gpd
import rasterio
import shapely
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap, LogNorm
from scipy import stats

from usefulfunctions import load_clean

# Derived from this file's own location rather than hardcoded, since the
# project folder has been renamed before (it used to be "Summer Work 2026",
# with spaces) and a stale hardcoded path here silently no-ops every path
# built from it -- same caveat as recreation.py's PROJECT_DIR.
base_dir = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
output_dir = f'{base_dir}/Temp Output Placements'

# Per-island rasters live under Island Data/ (see recreation.py's note on
# the same reorg).
island_data_dir = f'{base_dir}/Island Data'

HYDRO_STREAMS_SHP = f'{base_dir}/Hawaii Streams USGS MASK/Streams_reprojected.shp'
PROXIMITY_PX = 50   # keep only stream pixels within this many pixels of a USGS stream line
JZW_DIR = f'{base_dir}/Jack-Ze-Wen-Project'
TT_POINTS_CSV = f'{JZW_DIR}/longitudinal_profiles/basins/basin_tt_stream_points.csv'   # ESRI:102007
STREAMPOINTS_SHP = {'Q': f'{JZW_DIR}/watershed_outputs/{{island}}/maxflux_stream_points.shp',
                    'A': f'{JZW_DIR}/watershed_outputs/{{island}}/unweighted_stream_points.shp'}
FIG_DIR = f'{output_dir}/stream_power_by_island'
# figure type -> (flow variable, response, separate exponents on flow and S)
FIG_TYPES = {'depth_vs_QS': ('Q', 'depth', False), 'erosion_rate_vs_QS': ('Q', 'rate', False),
             'depth_vs_AS': ('A', 'depth', False), 'erosion_rate_vs_AS': ('A', 'rate', False),
             'depth_vs_QcSn': ('Q', 'depth', True), 'erosion_rate_vs_QcSn': ('Q', 'rate', True),
             'depth_vs_AmSn': ('A', 'depth', True), 'erosion_rate_vs_AmSn': ('A', 'rate', True)}
X_LABEL = {('Q', False): r'Discharge $\times$ Slope ($Q \times S$)',
           ('A', False): r'Drainage Area $\times$ Slope ($A \times S$)',
           ('Q', True): r'Discharge$^{c}$ $\times$ Slope$^{n}$ ($Q^{c} S^{n}$)',
           ('A', True): r'Drainage Area$^{m}$ $\times$ Slope$^{n}$ ($A^{m} S^{n}$)'}
FLOW_EXP = {'Q': 'c', 'A': 'm'}   # exponent name on the flow variable
Y_LABEL = {'depth': 'Erosional Depth (d) [m]', 'rate': 'Erosion Rate (d / Age) [m/yr]'}
TT_Q_SCALE = 1e3    # TopoToolbox Q (x MAXFLUX_SCALE = 1e-3) back to the weighted_flow rasters' units
MASKS = ['topotoolbox_streams', 'streampoint_shapefiles']

# Jack-Ze-Wen-Project's usefulfunctions (same module name as this folder's), for its
# containment-based nearest_volcano_age
_spec = importlib.util.spec_from_file_location('jzw_usefulfunctions', f'{JZW_DIR}/usefulfunctions.py')
_jzw = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(_jzw)
nearest_volcano_age = _jzw.nearest_volcano_age

# one age color scale for every figure: same blue = same age everywhere, and a
# single-volcano island gets its true color instead of a made-up range
_ages_kyr = gpd.read_file(_jzw.VOLCANO_AGE_SHP)['AVG_AGE'].values / 1000.0
AGE_CMAP_START = 0.25   # skip Blues' near-white low end
AGE_CMAP = ListedColormap(plt.cm.Blues(np.linspace(AGE_CMAP_START, 1, 256)))
AGE_NORM = LogNorm(vmin=_ages_kyr.min(), vmax=_ages_kyr.max())

# Weighted flow accumulation (D8 max-flux, already masked to stream pixels)
# -- one raster per island, not under each island's own folder.
weighted_flow_dir = f'{island_data_dir}/weighted_flow'

_hawaii_dir    = f'{island_data_dir}/hawaii'
_kahoolawe_dir = f'{island_data_dir}/kahoolawe'
_oahu_dir      = f'{island_data_dir}/oahu/new'

island_files = {
    'hawaii': {
        'unweighted': f'{_hawaii_dir}/hawaii_unweighted_albers.tif',
        'flow_accum': f'{weighted_flow_dir}/hawaii_d8maxflux_masked_streams_albers.tif',
        'slope':      f'{_hawaii_dir}/hawaii_slope_nans.tif',
        'erosion':    f'{_hawaii_dir}/hawaii_erosion_nans.tif',
    },
    'kahoolawe': {
        'unweighted': f'{_kahoolawe_dir}/kahoolawe_unweighted_albers.tif',
        'flow_accum': f'{weighted_flow_dir}/kahoolawe_d8maxflux_masked_streams_albers.tif',
        'slope':      f'{_kahoolawe_dir}/kahoolawe_slope_nans.tif',
        'erosion':    f'{_kahoolawe_dir}/kahoolawe_erosion_nans.tif',
    },
    'oahu': {
        'unweighted': f'{_oahu_dir}/oahu_unweighted_albers.tif',
        'flow_accum': f'{weighted_flow_dir}/oahu_d8maxflux_masked_streams_albers.tif',
        'slope':      f'{_oahu_dir}/oahu_slope_nans.tif',
        'erosion':    f'{_oahu_dir}/oahu_erosion_nans.tif',
    },
    'kauai': {
        'unweighted': f'{island_data_dir}/kauai/new/kauai_unweighted_albers.tif',
        'flow_accum': f'{weighted_flow_dir}/kauai_d8maxflux_masked_streams_albers.tif',
        'slope':      f'{island_data_dir}/kauai/new/kauai_slope.tif',
        'erosion':    f'{island_data_dir}/kauai/new/kauai_erosion_nans.tif',
    },
    'lanai': {
        'unweighted': f'{island_data_dir}/lanai/new/lanai_unweighted_albers.tif',
        'flow_accum': f'{weighted_flow_dir}/lanai_d8maxflux_masked_streams_albers.tif',
        'slope':      f'{island_data_dir}/lanai/new/lanai_slope.tif',
        'erosion':    f'{island_data_dir}/lanai/new/lanai_erosion_nans.tif',
    },
    'molokai': {
        'unweighted': f'{island_data_dir}/molokai/new/molokai_unweighted_albers.tif',
        'flow_accum': f'{weighted_flow_dir}/molokai_d8maxflux_masked_streams_albers.tif',
        'slope':      f'{island_data_dir}/molokai/new/molokai_slope_nans.tif',
        'erosion':    f'{island_data_dir}/molokai/new/molokai_erosion_nans.tif',
    },
    'maui': {
        'unweighted': f'{island_data_dir}/maui/new/maui_unweighted_albers.tif',
        'flow_accum': f'{weighted_flow_dir}/maui_d8maxflux_masked_streams_albers.tif',
        'slope':      f'{island_data_dir}/maui/new/maui_slope_nans.tif',
        'erosion':    f'{island_data_dir}/maui/new/maui_erosion_nans.tif',
    },
}


def near_usgs_streams(xs, ys, crs, pixel_size, hydro):
    """True for points within PROXIMITY_PX * pixel_size of a USGS stream line
    (exact distance to the line, as sjoin_nearest with max_distance in
    maxflux_stream_points.py)."""
    tree = shapely.STRtree(hydro.to_crs(crs).geometry.values)
    hit = tree.query(shapely.points(np.column_stack([xs, ys])), predicate='dwithin',
                     distance=PROXIMITY_PX * pixel_size)[0]
    near = np.zeros(len(xs), dtype=bool)
    near[hit] = True
    return near


def sample(path, xs, ys):
    """Raster values at the points (ESRI:102007, the rasters' own CRS), NaN
    off the grid or on nodata."""
    arr = load_clean(path)
    with rasterio.open(path) as src:
        assert src.crs.to_string() == 'ESRI:102007', f"{path} is {src.crs}"
        rows, cols = map(np.asarray, rasterio.transform.rowcol(src.transform, xs, ys))
    ok = (rows >= 0) & (rows < arr.shape[0]) & (cols >= 0) & (cols < arr.shape[1])
    out = np.full(len(xs), np.nan)
    out[ok] = arr[rows[ok], cols[ok]]
    return out


def stream_points(island, mask, var, tt):
    """(x, y, Q or A) of the island's stream points under `mask`, and the
    pixel size of the raster the flow variable comes from (the USGS mask's
    unit, as in maxflux_ / unweighted_stream_points.py)."""
    paths = island_files[island]
    raster = paths['flow_accum' if var == 'Q' else 'unweighted']
    with rasterio.open(raster) as src:
        pixel_size = src.res[0]
    if mask == 'topotoolbox_streams':
        t = tt[tt['island'] == island]
        flow = t['Q'].values * TT_Q_SCALE if var == 'Q' else t['A'].values
        return t['x'].values, t['y'].values, flow, pixel_size
    pts = gpd.read_file(STREAMPOINTS_SHP[var].format(island=island))
    assert pts.crs.to_string() == 'ESRI:102007', pts.crs
    xs, ys = pts.geometry.x.values, pts.geometry.y.values
    if var == 'Q':
        return xs, ys, sample(raster, xs, ys), pixel_size
    # the shapefile's flow_accum is the unweighted raster's cell count at the point
    assert np.allclose(pts['flow_accum'].values, sample(raster, xs, ys)), f"{island}: flow_accum != raster"
    return xs, ys, pts['flow_accum'].values * pixel_size ** 2, pixel_size


def get_island_data(island, mask, var, tt, hydro):
    """Q or A, S, d and representative volcano age (yr) at the stream
    points: positive flow and S, d >= 1 m, then only points near a USGS
    stream line (near_usgs_streams)."""
    paths = island_files[island]
    xs, ys, flow, pixel_size = stream_points(island, mask, var, tt)
    S, d = sample(paths['slope'], xs, ys), sample(paths['erosion'], xs, ys)
    ok = np.isfinite(flow) & np.isfinite(S) & np.isfinite(d) & (flow > 0) & (S > 0) & (d >= 1)
    crs = 'ESRI:102007'
    near = near_usgs_streams(xs[ok], ys[ok], crs, pixel_size, hydro)
    if mask == 'streampoint_shapefiles':
        assert near.all(), f"{island}: stream-point shapefile points beyond the USGS mask"
    print(f"[{mask} {var} {island}] {len(xs):,} stream points, {ok.sum():,} with {var}, S, d; USGS mask kept "
          f"{near.sum():,} ({near.mean():.1%}) within {PROXIMITY_PX} px ({PROXIMITY_PX * pixel_size:.0f} m)")
    x, y = xs[ok][near], ys[ok][near]
    age = nearest_volcano_age(x, y, crs)
    assert np.isfinite(age).all() and (age > 0).all(), f"{island}: point without a volcano age"
    return flow[ok][near], S[ok][near], d[ok][near], age


def fit(fig_type, flow, S, yvals):
    """x values, fit-line multiplier k, the exponents, R2 (log space), rho
    and printed fit summary."""
    var, resp, multi = FIG_TYPES[fig_type]
    log_y = np.log10(yvals)
    if not multi:
        XS = flow * S
        m, b, r, p, se = stats.linregress(np.log10(XS), log_y)
        rho = stats.spearmanr(XS, yvals)[0]
        return XS, 10 ** b, m, None, r ** 2, rho, (f"log10(y) = {m:.6f} * log10({var}S) + {b:.6f}   "
                                                   f"(k = {10**b:.6g}, p = {p:.3g}, slope SE = {se:.3g})")
    M = np.column_stack([np.ones(len(log_y)), np.log10(flow), np.log10(S)])
    beta = np.linalg.lstsq(M, log_y, rcond=None)[0]
    b, e_flow, n = beta
    resid = log_y - M @ beta
    se = np.sqrt(np.diag(np.sum(resid ** 2) / (len(log_y) - 3) * np.linalg.inv(M.T @ M)))
    r2 = 1 - np.sum(resid ** 2) / np.sum((log_y - log_y.mean()) ** 2)
    X = flow ** e_flow * S ** n
    rho = stats.spearmanr(X, yvals)[0]
    return X, 10 ** b, e_flow, n, r2, rho, (f"log10(y) = {e_flow:.6f} * log10({var}) + {n:.6f} * log10(S) + {b:.6f}   "
                                            f"(k = {10**b:.6g}, {FLOW_EXP[var]} SE = {se[1]:.3g}, n SE = {se[2]:.3g})")


def plot_fit(island, fig_type, flow, S, yvals, age, out_dir, title=None):
    var, resp, multi = FIG_TYPES[fig_type]
    XS, k, e_flow, n, r2, rho, summary = fit(fig_type, flow, S, yvals)
    log_x = np.log10(XS)
    print(f"[{fig_type} {island}]  {summary}  R2 = {r2:.4f}, rho = {rho:.4f}, n = {len(yvals):,}")

    x_fit = np.logspace(log_x.min(), log_x.max(), 200)

    fig, ax = plt.subplots(figsize=(7 * 0.75, 7 * 0.75))   # square, scaled 0.75 so text is larger relative to the figure
    age_kyr = age / 1000.0
    assert AGE_NORM.vmin <= age_kyr.min() and age_kyr.max() <= AGE_NORM.vmax
    sc = ax.scatter(XS, yvals, c=age_kyr, cmap=AGE_CMAP, norm=AGE_NORM,
                    s=3, alpha=0.2, edgecolors='none')
    cbar = fig.colorbar(sc, ax=ax, pad=0.02)
    cbar.solids.set_alpha(1)   # the bar at full color, not the points' transparency
    cbar.set_label('Representative Volcano Age (kyr)')
    if multi:   # fitted exponents in the line's label (k and the exponents stay off the box)
        label = f"OLS fit: ${var}^{{{e_flow:.3f}}} S^{{{n:.3f}}}$"
        y_fit = k * x_fit
    else:
        label, y_fit = 'OLS fit', k * x_fit ** e_flow
    ax.plot(x_fit, y_fit, color='black', linewidth=1.8, label=label)

    ax.set_xscale('log')
    ax.set_yscale('log')
    ax.minorticks_on()
    ax.set_xlabel(X_LABEL[(var, multi)])
    ax.set_ylabel(Y_LABEL[resp])
    ax.set_title(title or island.capitalize())
    if resp == 'depth':
        ax.set_ylim(bottom=1)   # d >= 1 m is kept, so nothing belongs below 10^0

    textstr = (f"Spearman's rho = {rho:.4f}\n"
               f"Log-Log R2 = {r2:.4f}")   # k and m stay in the printed fit line
    ax.text(0.05, 0.05, textstr, transform=ax.transAxes,
            fontsize=9, verticalalignment='bottom',
            bbox=dict(boxstyle='round', facecolor='white', alpha=0.99, edgecolor='gray'))
    ax.legend(fontsize=9, loc='upper left')

    plt.tight_layout()
    out_path = f'{out_dir}/{island}_{fig_type}.png'
    plt.savefig(out_path, dpi=200)
    plt.close(fig)
    print(f"  Saved {out_path}")
    return {'mask': os.path.basename(os.path.dirname(out_dir)), 'fig_type': fig_type, 'island': island,
            'N': len(yvals), 'rho': rho, 'R2': r2, 'k': k,
            'exp_flow' if multi else 'exp_product': e_flow, 'n': n}


def main():
    hydro = gpd.read_file(HYDRO_STREAMS_SHP)[['geometry']]
    tt = pd.read_csv(TT_POINTS_CSV, usecols=['island', 'x', 'y', 'Q', 'A'])
    rows = []
    for mask in MASKS:
        for var in ('Q', 'A'):
            data = {}
            for island in island_files:
                flow, S, d, age = get_island_data(island, mask, var, tt, hydro)
                if len(flow) < 10:
                    print(f"[{island}] too few valid points ({len(flow)}), skipping")
                    continue
                data[island] = (flow, S, d, age)
            data['all_islands'] = tuple(np.concatenate([v[i] for v in data.values()]) for i in range(4))
            for fig_type, (v, resp, _) in FIG_TYPES.items():
                if v != var:
                    continue
                out_dir = f'{FIG_DIR}/{mask}/{fig_type}'
                os.makedirs(out_dir, exist_ok=True)
                for island, (flow, S, d, age) in data.items():
                    y = d if resp == 'depth' else d / age
                    rows.append(plot_fit(island, fig_type, flow, S, y, age, out_dir,
                                         title='All Islands' if island == 'all_islands' else None))
    t = pd.DataFrame(rows)
    t.to_csv(f'{FIG_DIR}/fits.csv', index=False)
    print(t.pivot_table(index='island', columns=['fig_type', 'mask'], values='rho').round(3).to_string())


if __name__ == '__main__':
    main()
