#!/usr/bin/env bash
# Lock patch products to LROC WAC: cutout, registration per look, locked product, frames, MP4.
# Usage (inside an allocation): scripts/lroc-lock.sh SRC_DIR OUT_DIR NAME:TITLE...
set -euo pipefail
src=${1:?source product directory}
out=${2:?output directory}
shift 2
source scripts/env-sanya.sh
wac=/gpfs/pub/data_other/juha/moon/20261127/lroc/Lunar_LRO_LROC-WAC_Mosaic_global_100m_June2013.tif
geo=/gpfs/pub/data_other/juha/lunar-20261127/sector-states.h5
ff=/opt/soft/source/ffmpeg-7.0.2-amd64-static/ffmpeg
mkdir -p "$out"
for pair in "$@"; do
  n=${pair%%:*}; t=${pair#*:}
  target/release/lroc-patch $wac "$src/$n.h5" "$out/$n-lroc.h5"
  target/release/plot-lroc "$out/$n-lroc.h5" "$out/$n-lroc.png" "$t"
  echo "== $n"
  target/release/register-lroc "$src/$n.h5" "$out/$n-lroc.h5" "$out/$n-shifts.h5" --apply "$out/$n.h5"
  rm -rf "$out/$n-frames"
  target/release/plot-patch-looks "$out/$n.h5" "$out/$n-frames" "$t" --geometry $geo > /dev/null
  $ff -loglevel error -y -framerate 2 -i "$out/$n-frames/look-%02d.png" -vf "pad=ceil(iw/2)*2:ceil(ih/2)*2" \
    -c:v libx264 -pix_fmt yuv420p -crf 16 "$out/$n.mp4"
done
