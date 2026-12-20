#chmod +x "/Users/jackgao/SummerWork2026/Project-/hawaii_basin_3d_view.sh"
#!/bin/bash
#
# 3D perspective view of one Hawaiian drainage basin (selected by basin_id
# from basin_stream_power_fit.py's fits), draping the basin outline and
# its maxflux stream network over a DEM terrain surface, built with GMT.
# Modeled on mars_basin22_3d_view.sh's single-basin 3D layout, with stream
# coloring following hawaii_erosion_rate_map.sh's log10+viridis
# erosion-rate convention.
#
# Basin polygon: watershed_shapefiles/dissolved_basins.gpkg (the cached,
# already-dissolved basin partition label_streams_by_basin.py builds --
# basin_id here is stable/persisted, see that module's docstring).
#
# Streams: watershed_outputs/all_islands_maxflux_stream_lines_labeled.shp,
# filtered to this basin_id (every KEPT maxflux segment already tagged
# with the basin it falls in). Each segment is colored by the erosion
# RATE (Island Data/<island>/[new/]<island>_erosion_rate_albers.tif, the
# age-normalized rate hawaii_erosion_rate_map.sh uses, NOT the raw
# erosion depth basin_stream_power_fit.py's own E fits against -- native
# units m/Myr, converted to cm/yr for display), averaged over 5 points
# along each segment's length (endpoints + quarter/half/three-quarter
# marks) rather than trusting a single midpoint sample, log10-transformed,
# mapped through matplotlib's viridis in Python and baked into each
# segment's GMT pen color directly (rather than relying on GMT's own
# per-segment -Z+CPT lookup, so the
# coloring is guaranteed correct) -- a separate viridis colorbar built
# from the same log10 range still serves as the color key.
#
# Elevation: cut from that island's *_dem_enforced_qgis_albers.tif (same
# DEM_PATHS dict delineate_watersheds.py uses), already in ESRI:102007 --
# the same equal-area meters CRS the basin/stream/DEM data all already
# share, so it's plotted as a Cartesian frame (-JX), no further
# reprojection needed (same approach as hawaii_erosion_rate_map.sh).
#
# Draping: the basin outline and stream segments are 2D (x, y) geometry
# with no Z of their own, so grdtrack samples this DEM at their vertices
# to get an elevation, lifted +15m to avoid z-fighting with the terrain
# mesh (smaller offset than mars_basin22_3d_view.sh's +40m since a single
# Hawaiian sub-basin's relief is far smaller than a Mars basin's), before
# plot3d draws them -- same -R/-J/-JZ/-p as the grdview call throughout.
#
# Key: a text-only gmt legend box (Basin ID, island, n_points, K, c, n
# with their SEs, r^2, MAT, PGA) reads directly from
# basin_stream_power_fits.csv -- this is "the key for the fitted
# variables" the elevation/erosion-rate colorbars can't carry, since both
# colorbars are already spoken for by the surface and the streams.
#
# Requires GMT 6 (conda install -c conda-forge gmt) and the
# Project_2026 conda env (geopandas/rasterio/matplotlib).
#
# Usage: ./hawaii_basin_3d_view.sh [BASIN_ID]   (default BASIN_ID: 17406,
#        a Lana'i basin: r^2=0.71, 638 points -- see basin_stream_power_fits.csv)
# Output: <OUT_DIR>/hawaii_basin<BASIN_ID>_3d_view.png

set -euo pipefail
export PATH="/Users/jackgao/miniconda3/bin:$PATH"
PYTHON="/Users/jackgao/miniconda3/envs/Project_2026/bin/python"

BASIN_ID="${1:-14236}"

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
BASE_DIR="$(dirname "$SCRIPT_DIR")"
OUT_DIR="$BASE_DIR/Temp Output Placements"
mkdir -p "$OUT_DIR"

BASINS_GPKG="$SCRIPT_DIR/watershed_shapefiles/dissolved_basins.gpkg"
LINES_SHP="$SCRIPT_DIR/watershed_outputs/all_islands_maxflux_stream_lines_labeled.shp"
FITS_CSV="$OUT_DIR/segment_fits/basin_stream_power_fits.csv"

for f in "$BASINS_GPKG" "$LINES_SHP" "$FITS_CSV"; do
    if [[ ! -f "$f" ]]; then
        echo "Required input not found: $f" >&2
        echo "(run label_streams_by_basin.py and basin_stream_power_fit.py first)" >&2
        exit 1
    fi
done

WORKDIR="$SCRIPT_DIR/hawaii_basin_map_work/basin${BASIN_ID}"
mkdir -p "$WORKDIR"

# --- select the basin, its stream segments + fit row; color segments by
#     log10(erosion rate) via matplotlib viridis; write GMT text files ---
echo "Selecting basin_id=$BASIN_ID, sampling erosion rate along its streams..."
cd "$SCRIPT_DIR"
"$PYTHON" - "$BASINS_GPKG" "$LINES_SHP" "$FITS_CSV" "$BASIN_ID" "$WORKDIR" << 'PYEOF'
import sys
import numpy as np
import pandas as pd
import geopandas as gpd
import rasterio
import matplotlib.cm as cm
import matplotlib.colors as mcolors

from delineate_watersheds import DEM_PATHS

basins_path, lines_path, fits_csv, basin_id, workdir = (
    sys.argv[1], sys.argv[2], sys.argv[3], int(sys.argv[4]), sys.argv[5]
)

# Reuse the exact per-island erosion-rate paths hawaii_erosion_rate_map.sh
# uses -- script cd's into SCRIPT_DIR (Project-) before invoking this, so
# its parent is BASE_DIR (SummerWork2026).
import os
island_data_dir = os.path.join(os.path.dirname(os.getcwd()), 'Island Data')
EROSION_RATE_PATHS = {
    'hawaii':    f'{island_data_dir}/hawaii/hawaii_erosion_rate_albers.tif',
    'kahoolawe': f'{island_data_dir}/kahoolawe/kahoolawe_erosion_rate_albers.tif',
    'oahu':      f'{island_data_dir}/oahu/new/oahu_erosion_rate_albers.tif',
    'kauai':     f'{island_data_dir}/kauai/new/kauai_erosion_rate_albers.tif',
    'lanai':     f'{island_data_dir}/lanai/new/lanai_erosion_rate_albers.tif',
    'molokai':   f'{island_data_dir}/molokai/new/molokai_erosion_rate_albers.tif',
    'maui':      f'{island_data_dir}/maui/new/maui_erosion_rate_albers.tif',
}

basins = gpd.read_file(basins_path)
match = basins[basins['basin_id'] == basin_id]
if len(match) == 0:
    sys.exit(f"No basin with basin_id={basin_id} in {basins_path}")
basin_row = match.iloc[0]
basin_geom = basin_row.geometry
island = basin_row['island']
minx, miny, maxx, maxy = match.total_bounds
print(f"  island={island}  bounds={minx:.1f}/{maxx:.1f}/{miny:.1f}/{maxy:.1f}")

pad = max(0.25 * max(maxx - minx, maxy - miny), 300.0)
region = (minx - pad, maxx + pad, miny - pad, maxy + pad)

lines = gpd.read_file(lines_path)
seg = lines[lines['basin_id'] == basin_id].copy()
if len(seg) == 0:
    sys.exit(f"No labeled stream segments found for basin_id={basin_id}")
print(f"  {len(seg)} stream segments in this basin")

# Average, not a single midpoint sample: each segment is sampled at 5
# points along its length (endpoints + quarter/half/three-quarter marks)
# and averaged, same basin-averaging philosophy as MAT/PGA in
# basin_stream_power_fit.py (averaged over a basin's points there,
# averaged along a segment's length here) rather than trusting one
# sample to represent the whole segment.
SAMPLE_FRACS = [0.0, 0.25, 0.5, 0.75, 1.0]
erosion_path = EROSION_RATE_PATHS[island]
CM_PER_YR_PER_M_PER_MYR = 1e-4  # m/Myr -> cm/yr
with rasterio.open(erosion_path) as src:
    nodata = src.nodata
    avg_vals = np.full(len(seg), np.nan)
    for i, geom in enumerate(seg.geometry):
        pts = [geom.interpolate(f, normalized=True) for f in SAMPLE_FRACS]
        xs = [p.x for p in pts]
        ys = [p.y for p in pts]
        vals = np.array([v[0] for v in src.sample(zip(xs, ys))], dtype=float)
        if nodata is not None:
            vals[np.isclose(vals, nodata, rtol=0, atol=1e-6)] = np.nan
        vals = vals[np.isfinite(vals) & (vals > 0)]
        if len(vals):
            avg_vals[i] = vals.mean()

seg['erate_m_myr'] = avg_vals
seg['erate'] = seg['erate_m_myr'] * CM_PER_YR_PER_M_PER_MYR  # cm/yr, for display
valid = np.isfinite(seg['erate'])
n_dropped = (~valid).sum()
seg = seg[valid].copy()
seg['log_erate'] = np.log10(seg['erate'])
print(f"  {len(seg)} segments with valid erosion rate ({n_dropped} dropped: "
      f"no positive sample among the {len(SAMPLE_FRACS)} points along the segment)")

lo, hi = seg['log_erate'].min(), seg['log_erate'].max()
norm = mcolors.Normalize(vmin=lo, vmax=hi)
rgba = cm.viridis(norm(seg['log_erate'].values))

def write_outline(geom, path):
    with open(path, 'w') as f:
        parts = [geom.exterior] if geom.geom_type == 'Polygon' else \
            [g.exterior for g in geom.geoms]
        for part in parts:
            f.write(">\n")
            for x, y in part.coords:
                f.write(f"{x:.3f} {y:.3f}\n")

def write_colored_segments(gdf, rgba, path):
    with open(path, 'w') as f:
        for (_, row), (r, g, b, _) in zip(gdf.iterrows(), rgba):
            R, G, B = int(r * 255), int(g * 255), int(b * 255)
            f.write(f">-W1.6p,{R}/{G}/{B}\n")
            geom = row.geometry
            coords = geom.coords if geom.geom_type == 'LineString' else \
                [c for part in geom.geoms for c in part.coords]
            for x, y in coords:
                f.write(f"{x:.3f} {y:.3f}\n")

write_outline(basin_geom, f'{workdir}/outline.txt')
write_colored_segments(seg, rgba, f'{workdir}/streams.txt')

with open(f'{workdir}/region.txt', 'w') as f:
    f.write(f"{region[0]:.3f} {region[1]:.3f} {region[2]:.3f} {region[3]:.3f}\n")
with open(f'{workdir}/island.txt', 'w') as f:
    f.write(island)
with open(f'{workdir}/erate_range.txt', 'w') as f:
    f.write(f"{lo:.4f} {hi:.4f}\n")
with open(f'{workdir}/dem_path.txt', 'w') as f:
    f.write(DEM_PATHS[island])

fits = pd.read_csv(fits_csv)
frow = fits[fits['basin_id'] == basin_id]
if len(frow) == 0:
    sys.exit(f"basin_id={basin_id} has no row in {fits_csv} (fit rejected -- "
              f"too few points or SE too high; pick a different basin_id)")
frow = frow.iloc[0]
with open(f'{workdir}/legend.txt', 'w') as f:
    f.write(f"H 12p,Helvetica-Bold Basin {basin_id} ({island})\n")
    f.write("D 0.1c 1p\n")
    f.write(f"L 9p,Helvetica L n_points = {int(frow.n_points)}\n")
    f.write(f"L 9p,Helvetica L K = {frow.K:.3g}\n")
    f.write(f"L 9p,Helvetica L c = {frow.c:.3f} (SE {frow.se_c:.3f})\n")
    f.write(f"L 9p,Helvetica L n = {frow.n:.3f} (SE {frow.se_n:.3f})\n")
    f.write(f"L 9p,Helvetica L r@+2@+ = {frow.r2:.3f}\n")
    f.write(f"L 9p,Helvetica L MAT = {frow.MAT:.1f} \\260C\n")
    f.write(f"L 9p,Helvetica L PGA = {frow.PGA:.2f} g\n")

print(f"Saved GMT inputs to {workdir}")
PYEOF

read -r RX0 RX1 RY0 RY1 < "$WORKDIR/region.txt"
PADDED_REGION="$RX0/$RX1/$RY0/$RY1"
ISLAND=$(cat "$WORKDIR/island.txt")
DEM_SRC=$(cat "$WORKDIR/dem_path.txt")
read -r ERLO ERHI < "$WORKDIR/erate_range.txt"

if [[ ! -f "$DEM_SRC" ]]; then
    echo "DEM not found for island=$ISLAND: $DEM_SRC" >&2
    exit 1
fi

# --- DEM: crop to this basin's padded bounding box ---
echo "Cutting DEM for basin $BASIN_ID's area ($ISLAND)..."
gmt grdcut "$DEM_SRC" -R"$PADDED_REGION" -G"$WORKDIR/dem.grd"
gmt grdgradient "$WORKDIR/dem.grd" -Nt1 -A315/45 -G"$WORKDIR/hillshade.grd"

read -r ZMIN ZMAX _ <<< "$(gmt grdinfo -Cn "$WORKDIR/dem.grd" | awk '{print $5, $6}')"
BROWN_LOW="60/45/20"
BROWN_HIGH="230/215/180"
gmt makecpt -C"$BROWN_LOW,$BROWN_HIGH" -T"$ZMIN"/"$ZMAX" > "$WORKDIR/elev.cpt"

read -r RX0 RX1 RY0 RY1 _ <<< "$(gmt grdinfo -Cn "$WORKDIR/dem.grd")"
REGION3D="$RX0/$RX1/$RY0/$RY1/$ZMIN/$ZMAX"

# --- drape the outline + colored stream segments onto the DEM ---
# A vertex sitting right at (or a hair outside) the cropped DEM's edge
# samples NaN elevation from grdtrack; passing that through as literal
# "nan" text corrupted plot3d's line rendering into a long spurious
# streak across the whole scene (seen on basin 13's elongated, edge-
# hugging outline) rather than just a small gap -- dropping those
# vertices instead (tolower() catches grdtrack's "NaN") leaves a clean
# gap that GMT's multi-segment line drawing handles fine.
gmt grdtrack "$WORKDIR/outline.txt" -G"$WORKDIR/dem.grd" \
    | awk '{if ($1==">") print; else if (tolower($3)!="nan") printf "%s %s %.3f\n", $1, $2, $3+15}' > "$WORKDIR/outline_z.txt"
# preserve each segment's -W color header while grdtrack adds elevation to its data rows
gmt grdtrack "$WORKDIR/streams.txt" -G"$WORKDIR/dem.grd" \
    | awk '{if ($1==">") print; else if (tolower($3)!="nan") printf "%s %s %.3f\n", $1, $2, $3+15}' > "$WORKDIR/streams_z.txt"

# erosion-rate CPT, used only to draw the colorbar key (segments are
# already colored directly -- see script header)
gmt makecpt -Cviridis -T"$ERLO"/"$ERHI" > "$WORKDIR/erate.cpt"

# --- render ---
MAP_NAME="hawaii_basin${BASIN_ID}_3d_view"
JX=16c
JZ=5c
PVIEW=200/42

# GMT modern mode's `gmt begin <name>` silently mangles paths containing
# spaces, so cd into the output directory first (same fix as
# hawaii_maxflux_map.sh / mars_basin22_3d_view.sh) -- "Temp Output
# Placements" has spaces in it.
cd "$OUT_DIR"

gmt begin "$MAP_NAME" png
    gmt grdview "$WORKDIR/dem.grd" -R"$REGION3D" -JX"$JX" -JZ"$JZ" -p"$PVIEW" \
        -Qs -C"$WORKDIR/elev.cpt" -I"$WORKDIR/hillshade.grd" \
        -Bxaf+l"Easting (m)" -Byaf+l"Northing (m)" -Bzaf+l"Elevation (m)" \
        -BWSneZ+t"Basin $BASIN_ID -- $ISLAND"
    gmt plot3d "$WORKDIR/outline_z.txt" -R"$REGION3D" -JX"$JX" -JZ"$JZ" -p"$PVIEW" -W1.5p,white
    gmt plot3d "$WORKDIR/streams_z.txt" -R"$REGION3D" -JX"$JX" -JZ"$JZ" -p"$PVIEW"
    gmt colorbar -DJMR+o1.4c/0+w7c/0.4c -C"$WORKDIR/elev.cpt" -Bxaf+l"Elevation (m)"
    gmt colorbar -DJBC+w10c/0.4c+h+o0/1.4c -C"$WORKDIR/erate.cpt" \
        -Bxaf+l"log@-10@-(stream erosion rate, cm/yr)"
    gmt legend "$WORKDIR/legend.txt" -DjTL+w5c+o0.2c/0.2c -F+p1p+gwhite@15
gmt end

echo "Saved $OUT_DIR/${MAP_NAME}.png"
