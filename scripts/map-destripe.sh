#!/usr/bin/env bash
# Moon map 1.0 finishing: destripe every patch (one stripe orientation per look), then mosaic
# and render both the plain and the destriped maps.
# Usage: sbatch -w NODE scripts/map-destripe.sh MAP_DIR ROOT
#SBATCH -J claude-destripe
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=64
#SBATCH --mem=200G
#SBATCH -t 4:00:00
set -euo pipefail
map=${1:?}; root=${2:?}
source scripts/env-sanya.sh
mkdir -p "$map/destriped"
ls "$map"/patches/patch-*.h5 | xargs -P 64 -I{} bash -c 'o="$0/destriped/$(basename {})"; [ -s "$o" ] || target/release/doppler-notch {} "$o.tmp" > /dev/null && mv "$o.tmp" "$o" 2>/dev/null || true' "$map"
echo "destriped $(ls "$map"/destriped/*.h5 | wc -l) patches"
for v in patches destriped; do
  target/release/mosaic "$map/$v" "$map/mosaic-$v.h5"
  target/release/plot-map "$root" "$map/mosaic-$v.h5" "$map/moon-map1-$v.png" --pixel-km 1
  target/release/plot-map "$root" "$map/mosaic-$v.h5" "$map/moon-map1-$v-latlon.png" --latlon --pixel-km 1
done
