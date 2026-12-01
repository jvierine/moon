#!/usr/bin/env bash
# Map 1.0 views: full disk, simple cylindrical, and regional orthographic close-ups.
# Usage: scripts/map-views.sh ROOT MOSAIC_H5 OUT_DIR
set -euo pipefail
root=${1:?}; m=${2:?}; out=${3:?}
mkdir -p "$out"
p=target/release/plot-map
$p "$root" "$m" "$out/01-earth-facing.png" --pixel-km 1
$p "$root" "$m" "$out/02-simple-cylindrical.png" --latlon --pixel-km 1
v() { $p "$root" "$m" "$out/$1.png" --view "$2" "$3" "$4" --pixel-km "$5" --title "$6"; }
v 03-schiller-zucchius -44.2 -55.7 300 0.5 "Schiller-Zucchius basin at 440 MHz"
v 04-imbrium-frigoris -15 45 700 0.75 "Mare Imbrium and Mare Frigoris at 440 MHz"
v 05-pythagoras -63 63.5 300 0.5 "Pythagoras region at 440 MHz"
v 06-south-pole 0 -90 500 0.5 "South polar region at 440 MHz"
v 07-tycho -11.2 -43.3 250 0.5 "Tycho at 440 MHz"
v 08-copernicus -20.1 9.6 250 0.5 "Copernicus at 440 MHz"
v 09-plato-alps -9.4 51.6 250 0.5 "Plato and Montes Alpes at 440 MHz"
v 10-north-pole 0 90 500 0.5 "North polar region at 440 MHz"
