#!/usr/bin/env python3
"""
What controls the per-segment WEIGHTED stream-power exponents c and n?

Reads Temp Output Placements/segment_fits/weighted_segment_fits.csv (built
by segment_stream_power_fit_weighted.py -- one row per spatial-bin segment,
fields island, seg_id, n_points, centroid_lon/lat, K, c, n, r2) and
regresses c and n, separately, on:

  MAT = mean annual temperature (deg C), Hawaiian Islands Environmental
        Variables 30m.tif band 4 (environmental_controls.sample_mat)
  PGA = peak ground acceleration (g), 10%-in-50-years 2021 seismic hazard
        contours, nearest-line matched (environmental_controls.sample_pga)

following the ScienceDirect global-10Be-denudation-rates paper's approach
(regress each stream-power parameter on candidate environmental
predictors), but reporting more than a plain p-value per predictor:

  - raw beta       unstandardized OLS coefficient ("per deg C", "per g")
  - std beta       standardized OLS coefficient (MAT/PGA/response all
                    z-scored first) -- comparable effect sizes regardless
                    of MAT's/PGA's raw units
  - p              two-sided t-test p-value on the raw-unit coefficient
  - partial R^2    variance uniquely explained by that predictor -- the
                    drop in residual sum of squares from adding it to a
                    model that already has the other predictor
  - R^2 / adj R^2  of the whole two-predictor model
  - VIF            variance inflation factor for MAT and PGA, to flag
                    whether the two predictors are too collinear with
                    each other to interpret cleanly

Implemented with plain numpy/scipy rather than statsmodels (not installed
in this project's Project_2026 conda env at time of writing).
"""

import os
import numpy as np
import pandas as pd
from scipy import stats

from environmental_controls import sample_mat, sample_pga

base_dir = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
segment_fits_dir = f'{base_dir}/Temp Output Placements/segment_fits'
FITS_CSV = f'{segment_fits_dir}/weighted_segment_fits.csv'
RESPONSE_VARS = ['c', 'n']  # the weighted fit's exponent names
PREDICTOR_NAMES = ['MAT', 'PGA']


def _ols(X, y):
    """Plain multiple OLS with an intercept. X: (n, p) predictor matrix
    (no intercept column, one column per predictor). Returns coefficients,
    standard errors, t-stats, p-values, R^2/adjusted R^2, and the residual
    sum of squares (SSE, needed by _partial_r2 below)."""
    n, p = X.shape
    Xd = np.column_stack([np.ones(n), X])
    beta, _, _, _ = np.linalg.lstsq(Xd, y, rcond=None)
    resid = y - Xd @ beta
    dof = n - Xd.shape[1]
    sse = np.sum(resid ** 2)
    sigma2 = sse / dof
    XtX_inv = np.linalg.inv(Xd.T @ Xd)
    se = np.sqrt(np.diag(XtX_inv) * sigma2)
    t_stats = beta / se
    p_values = 2 * stats.t.sf(np.abs(t_stats), dof)

    ss_tot = np.sum((y - y.mean()) ** 2)
    r2 = 1 - sse / ss_tot
    adj_r2 = 1 - (1 - r2) * (n - 1) / dof

    return {'beta': beta, 'se': se, 't': t_stats, 'p': p_values,
            'r2': r2, 'adj_r2': adj_r2, 'sse': sse, 'dof': dof, 'n': n}


def _partial_r2(X, y, drop_col):
    """Partial R^2 of predictor `drop_col`: (SSE_reduced - SSE_full) /
    SSE_reduced -- the fraction of the reduced model's leftover variance
    this predictor uniquely explains once every other predictor is
    already in the model."""
    full = _ols(X, y)
    reduced_X = np.delete(X, drop_col, axis=1)
    reduced = _ols(reduced_X, y)
    return (reduced['sse'] - full['sse']) / reduced['sse']


def _vif(X):
    """VIF_j = 1 / (1 - R_j^2), R_j^2 from regressing predictor j on every
    other predictor. VIF > ~5-10 flags problematic collinearity."""
    n, p = X.shape
    vifs = []
    for j in range(p):
        others = np.delete(X, j, axis=1)
        fit = _ols(others, X[:, j])
        vifs.append(1 / (1 - fit['r2']) if fit['r2'] < 1 else np.inf)
    return vifs


def standardize(a):
    return (a - a.mean()) / a.std(ddof=1)


def load_segments_with_predictors():
    if not os.path.exists(FITS_CSV):
        raise FileNotFoundError(
            f"{FITS_CSV} not found -- run segment_stream_power_fit_weighted.py first")
    df = pd.read_csv(FITS_CSV)
    df['MAT'] = sample_mat(df['centroid_lon'].values, df['centroid_lat'].values, crs='EPSG:4326')
    df['PGA'] = sample_pga(df['centroid_lon'].values, df['centroid_lat'].values, crs='EPSG:4326')
    before = len(df)
    df = df.dropna(subset=['MAT', 'PGA'] + RESPONSE_VARS).reset_index(drop=True)
    print(f"{len(df)}/{before} segments have valid MAT + PGA + fitted exponents")
    return df


def run_for_response(df, response):
    X_raw = np.column_stack([df['MAT'].values, df['PGA'].values])
    y_raw = df[response].values
    X_std = np.column_stack([standardize(X_raw[:, 0]), standardize(X_raw[:, 1])])
    y_std = standardize(y_raw)

    raw_fit = _ols(X_raw, y_raw)
    std_fit = _ols(X_std, y_std)
    partial_r2 = [_partial_r2(X_raw, y_raw, drop_col=j) for j in range(X_raw.shape[1])]
    vifs = _vif(X_raw)

    print(f"\n=== Controls on {response} (n={raw_fit['n']}) ===")
    print(f"  R^2 = {raw_fit['r2']:.4f}   adj R^2 = {raw_fit['adj_r2']:.4f}   "
          f"intercept = {raw_fit['beta'][0]:.5f} (p={raw_fit['p'][0]:.3g})")
    for j, name in enumerate(PREDICTOR_NAMES):
        i = j + 1  # +1 to skip the intercept slot in raw_fit['beta']/['p']
        print(f"  {name:5s}  raw beta={raw_fit['beta'][i]: .5f}   "
              f"std beta={std_fit['beta'][i]: .4f}   p={raw_fit['p'][i]:.3g}   "
              f"partial R^2={partial_r2[j]:.4f}   VIF={vifs[j]:.2f}")

    result = {'response': response, 'n': raw_fit['n'],
              'r2': raw_fit['r2'], 'adj_r2': raw_fit['adj_r2'],
              'intercept': raw_fit['beta'][0]}
    for j, name in enumerate(PREDICTOR_NAMES):
        i = j + 1
        result[f'raw_beta_{name}'] = raw_fit['beta'][i]
        result[f'std_beta_{name}'] = std_fit['beta'][i]
        result[f'p_{name}'] = raw_fit['p'][i]
        result[f'partial_r2_{name}'] = partial_r2[j]
        result[f'VIF_{name}'] = vifs[j]
    return result


def main():
    df = load_segments_with_predictors()
    results = [run_for_response(df, r) for r in RESPONSE_VARS]

    out_path = f'{segment_fits_dir}/weighted_controls_regression.csv'
    pd.DataFrame(results).to_csv(out_path, index=False)
    print(f"\nSaved {out_path}")


if __name__ == '__main__':
    main()
