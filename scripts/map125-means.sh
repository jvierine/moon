#!/usr/bin/env bash
# On Sanya, while the 125 m map run is going: every 15 minutes, filter the opposite-hemisphere
# Doppler streaks out of each finished patch (doppler-notch, a per-patch stand-in for the joint
# removal possible once all patches are merged) and keep only the 32-bit mean of the seven
# filtered looks (about 3.7 MB per patch) in MEANS_DIR. A small 4-core job each time; stops
# when every patch has a mean. The full patches are left untouched.
# Usage (login node, from the repository): scripts/map125-means.sh PATCH_DIR MEANS_DIR [TOTAL]
set -uo pipefail
pdir=${1:?}; mdir=${2:?}; total=${3:-1871}
export PATH=/opt/slurm/slurm-22.05.11/bin:$PATH
mkdir -p "$mdir"
while :; do
  srun -n1 -c4 --mem=16G -t 60 -J claude-means bash -c "source scripts/env-sanya.sh
  ls $pdir/patch-*.h5 | xargs -P 4 -I{} sh -c 'o=$mdir/\$(basename {}); [ -s \"\$o\" ] || target/release/doppler-notch {} \"\$o.tmp\" --mean-only > /dev/null && mv \"\$o.tmp\" \"\$o\" 2>/dev/null'" 2>/dev/null
  n=$(ls "$mdir"/patch-*.h5 2>/dev/null | wc -l)
  echo "$(date '+%H:%M') $n / $total filtered means"
  [ "$n" -ge "$total" ] && break
  sleep 900
done
