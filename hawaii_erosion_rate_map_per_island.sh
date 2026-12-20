#!/bin/bash
#
# Same erosion-rate stream-network map as hawaii_erosion_rate_map.sh, but
# rendered as one separate figure per island instead of a single combined
# figure -- each island gets its own region and its own log10 color range
# (fit to that island's data only), so smaller/lower-rate islands like
# kahoolawe aren't washed out by Hawaii's much larger values on a shared
# scale. See hawaii_erosion_rate_map.sh's header for the processing chain
# (grdclip -> stream mask -> log10 -> grdfilter thicken/downsample).
#
# The grdfilter dilation window (DILATE_MS) is scaled per island rather
# than fixed at Hawaii's 450m, and is the smaller of two independent
# constraints:
#
#   1. Merge-safety: a 450m window mostly stays within one channel's own
#      buffer on Hawaii, whose channels are relatively sparse (raw
#      stream-pixel coverage ~0.40% of the island, i.e. ~2500m mean
#      channel spacing). The other islands are more deeply dissected and
#      pack channels ~2-3x closer together (coverage ~0.85-1.06%,
#      ~900-1200m spacing); at a fixed 450m window that spacing means the
#      window routinely spans multiple adjacent channels, merging them
#      into solid blobs instead of distinct thickened lines. This bounds
#      dilation at ~18% of that island's measured channel spacing
#      (Hawaii's own ratio), from `stream_px / total_px` on each
#      *_streams_unweighted_albers.tif.
#   2. Page-scale: every per-island figure is rendered at the same
#      WIDTH_CM regardless of the island's real size, so a small island
#      is zoomed in far more (more cm per meter) than Hawaii. Reusing
#      Hawaii's 450m absolute window on e.g. Kahoolawe (22km wide vs.
#      Hawaii's 145km) draws a stroke ~5x thicker on the page than
#      Hawaii's -- wide enough that the round "max in window" footprint
#      along each channel becomes visible as overlapping circles/pearls
#      rather than a clean line, even though no merging occurred. This
#      bounds dilation at Hawaii's own dilate_m/width_m fraction (~0.31%
#      of island width) so every map has the same on-page stroke weight.
#
# If the stream masks are regenerated with materially different channel
# density, or WIDTH_CM changes, recompute both bounds and update this
# array (values below: 450, 70, 205, 170, 85, 195, 170).
#
# DISP_RESS (the downsample/resample spacing) is NOT simply DILATE_M/3 --
# it's sized so each island's map gets roughly the same number of samples
# across its width (~950, matching Hawaii's own width/150m). Hawaii is
# ~145km wide, so 150m spacing already gives ~950 samples; Kahoolawe is
# only ~22km wide, so reusing that same DILATE_M/3 ratio (120m) gives just
# ~190 samples across the whole island -- each "coarse" cell then covers
# a large fraction of the map, which is what actually produced the
# blocky/quilted look (not channel merging -- the raw stream mask and
# depth grid are both clean at native resolution; the coarsening step
# was throwing away resolution the small islands could still afford).
#
# Requires GMT 6 (conda install -c conda-forge gmt) with GDAL/OGR support.
# Requires Island Data/<island>/[new/]<island>_erosion_rate_albers.tif and
# <island>_streams_filtered_albers.tif to already exist -- run
# erosion_rate_by_island.py and build_filtered_stream_mask.py first if
# they don't. The filtered mask (vs. *_streams_unweighted_albers.tif) is
# all_islands_maxflux_stream_points.shp rasterized back onto each grid --
# only D8-derived stream pixels close to the statewide mapped hydrography
# layer, dropping spurious segments; see hawaii_erosion_rate_map.sh's
# header for the full derivation.
#
# Usage: ./hawaii_erosion_rate_map_per_island.sh
# Output: <OUT_DIR>/erosion_rate_maps/<island>_erosion_rate_map.png

set -euo pipefail
export PATH="/Users/jackgao/miniconda3/bin:$PATH"

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
BASE_DIR="$(dirname "$SCRIPT_DIR")"
OUT_DIR="$BASE_DIR/Temp Output Placements/erosion_rate_maps"
mkdir -p "$OUT_DIR"

COASTLINE_SHP="$SCRIPT_DIR/Coastline.shp"

ISLANDS=(hawaii kahoolawe oahu kauai lanai molokai maui)
DILATE_MS=(       450        70   205   170    85   195     170)
# island width (m):          144940 22402 66212 54229 26905 62867  75329
DISP_RESS=(        150         25    70    60    30    65      80)
TIFS=(
    "$BASE_DIR/Island Data/hawaii/hawaii_erosion_rate_albers.tif"
    "$BASE_DIR/Island Data/kahoolawe/kahoolawe_erosion_rate_albers.tif"
    "$BASE_DIR/Island Data/oahu/new/oahu_erosion_rate_albers.tif"
    "$BASE_DIR/Island Data/kauai/new/kauai_erosion_rate_albers.tif"
    "$BASE_DIR/Island Data/lanai/new/lanai_erosion_rate_albers.tif"
    "$BASE_DIR/Island Data/molokai/new/molokai_erosion_rate_albers.tif"
    "$BASE_DIR/Island Data/maui/new/maui_erosion_rate_albers.tif"
)
STREAM_TIFS=(
    "$BASE_DIR/Island Data/hawaii/hawaii_streams_filtered_albers.tif"
    "$BASE_DIR/Island Data/kahoolawe/kahoolawe_streams_filtered_albers.tif"
    "$BASE_DIR/Island Data/oahu/new/oahu_streams_filtered_albers.tif"
    "$BASE_DIR/Island Data/kauai/new/kauai_streams_filtered_albers.tif"
    "$BASE_DIR/Island Data/lanai/new/lanai_streams_filtered_albers.tif"
    "$BASE_DIR/Island Data/molokai/new/molokai_streams_filtered_albers.tif"
    "$BASE_DIR/Island Data/maui/new/maui_streams_filtered_albers.tif"
)

WORKDIR=$(mktemp -d)
trap 'rm -rf "$WORKDIR"' EXIT

COASTLINE_GMT="$WORKDIR/coastline_albers.gmt"
if [[ -f "$COASTLINE_SHP" ]]; then
    ogr2ogr -f "OGR_GMT" "$COASTLINE_GMT" -t_srs ESRI:102007 "$COASTLINE_SHP"
else
    echo "Coastline.shp not found at $COASTLINE_SHP -- skipping island fill" >&2
    COASTLINE_GMT=""
fi

WIDTH_CM=18

for i in "${!ISLANDS[@]}"; do
    island="${ISLANDS[$i]}"
    tif="${TIFS[$i]}"
    stream_tif="${STREAM_TIFS[$i]}"
    dilate_m="${DILATE_MS[$i]}"
    disp_res_m="${DISP_RESS[$i]}"

    if [[ ! -f "$tif" ]]; then
        echo "[$island] erosion-rate tif not found, skipping: $tif" >&2
        continue
    fi
    if [[ ! -f "$stream_tif" ]]; then
        echo "[$island] streams tif not found, skipping: $stream_tif" >&2
        continue
    fi

    echo "[$island] building log10(erosion rate) stream-network grid..."

    clipped="$WORKDIR/${island}_clipped.grd"
    mask="$WORKDIR/${island}_streammask.grd"
    log10="$WORKDIR/${island}_streams_log10.grd"
    coarse="$WORKDIR/${island}_streams_log10_coarse.grd"

    gmt grdclip "$tif" -Sb0/NaN+e -G"$clipped"
    gmt grdclip "$stream_tif" -Sb0.5/NaN+e -G"$mask"
    gmt grdmath "$clipped" "$mask" MUL LOG10 = "$log10"
    gmt grdfilter "$log10" -Fu"$dilate_m" -D0 -I"$disp_res_m" -Ni -G"$coarse"

    read -r x0 x1 y0 y1 z0 z1 _ <<< "$(gmt grdinfo -Cn "$coarse")"
    REGION="$x0/$x1/$y0/$y1"
    HEIGHT_CM=$(awk -v x0="$x0" -v x1="$x1" -v y0="$y0" -v y1="$y1" -v w="$WIDTH_CM" \
        'BEGIN{printf "%.3f", w*(y1-y0)/(x1-x0)}')

    echo "  [$island] region: $REGION   log10(erosion rate) range: $z0 to $z1"

    MAP_NAME="${island}_erosion_rate_map"
    # macOS ships bash 3.2, which lacks ${var^} case modification
    island_title="$(tr '[:lower:]' '[:upper:]' <<< "${island:0:1}")${island:1}"

    # cd into the output directory first -- gmt begin's psconvert step
    # mishandles paths with spaces (see hawaii_erosion_rate_map.sh note)
    cd "$OUT_DIR"

    gmt begin "$MAP_NAME" png
        gmt basemap -R"$REGION" -JX"${WIDTH_CM}c/${HEIGHT_CM}c" \
            -Baf -BWSen+t"${island_title} -- Streams by Erosion Rate"
        if [[ -n "$COASTLINE_GMT" ]]; then
            gmt plot "$COASTLINE_GMT" -G230 -W0.3p,gray40
        fi
        gmt makecpt -Cviridis -T"$z0"/"$z1"
        gmt grdimage "$coarse" -Q
        gmt colorbar -DJBC+w"${WIDTH_CM}"c/0.4c+h+o0/1c -Bxaf+l"log@-10@-(stream erosion rate, m/Myr)"
    gmt end

    echo "  [$island] saved $OUT_DIR/${MAP_NAME}.png"
done
