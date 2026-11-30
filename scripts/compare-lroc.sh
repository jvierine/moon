#!/usr/bin/env bash
# Doppler-notch filter, side-by-side LROC comparisons and filtered videos for corrected sites.
# Usage (inside an allocation): scripts/compare-lroc.sh SRC_DIR LROC_DIR OUT_DIR NAME:TITLE...
set -euo pipefail
src=${1:?}; lroc=${2:?}; out=${3:?}; shift 3
source scripts/env-sanya.sh
geo=/gpfs/pub/data_other/juha/lunar-20261127/sector-states.h5
ff=/opt/soft/source/ffmpeg-7.0.2-amd64-static/ffmpeg
mkdir -p "$out"
for pair in "$@"; do
  n=${pair%%:*}; t=${pair#*:}
  target/release/doppler-notch "$src/$n.h5" "$out/$n-filtered.h5"
  for v in "$src/$n.h5:" "$out/$n-filtered.h5:-filtered"; do
    f=${v%%:*}; tag=${v#*:}
    target/release/plot-lroc-compare "$f" "$lroc/$n-lroc.h5" "$out/$n$tag-mean.png" "$t"
    target/release/plot-lroc-compare "$f" "$lroc/$n-lroc.h5" "$out/$n$tag-look08.png" "$t" --look 8
  done
  rm -rf "$out/$n-filtered-frames"
  target/release/plot-patch-looks "$out/$n-filtered.h5" "$out/$n-filtered-frames" "$t" --geometry $geo > /dev/null
  $ff -loglevel error -y -framerate 2 -i "$out/$n-filtered-frames/look-%02d.png" -vf "pad=ceil(iw/2)*2:ceil(ih/2)*2" \
    -c:v libx264 -pix_fmt yuv420p -crf 16 "$out/$n-filtered.mp4"
  echo "ok $n"
done
