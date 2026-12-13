#!/bin/bash
#SBATCH -p node
#SBATCH -n1
#SBATCH -c4
#SBATCH --mem=12G
#SBATCH -t 00:45:00
#SBATCH -J FAST-limb
set -euo pipefail
export LD_LIBRARY_PATH="$HOME/opt/moon:/opt/soft/Anaconda3/lib:${LD_LIBRARY_PATH:-}"
cd "${FAST_ROOT:?}"
for pol in oc sc; do
  files=("$FAST_WORK"/patches/south/"$pol"/patch-*.h5)
  [[ ${#files[@]} == 64 ]] || exit 2
done
"${MOON_BIN:-$HOME/opt/moon}/fast-mosaic" "$FAST_WORK/limb.h5" x 185.5181 -86 320 0.25 "$FAST_WORK/patches/south/oc" "$FAST_WORK/patches/south/sc" --no-png
