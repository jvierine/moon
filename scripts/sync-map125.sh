#!/usr/bin/env bash
# Keep a local copy of the 125 m near-side map patches while the run is going: every 10 minutes
# copy finished patches from Sanya, remove the opposite-hemisphere Doppler streaks per patch
# (doppler-notch; a per-patch stand-in for the joint removal possible once all patches are
# merged) and render the all-look mean of both. Stops when all patches are local and filtered.
# Usage (on the workstation, from the repository): scripts/sync-map125.sh LOCAL_DIR REMOTE_DIR [TOTAL]
set -uo pipefail
dir=${1:?}; remote=${2:?}; total=${3:-1871}
mkdir -p "$dir/patches" "$dir/filtered" "$dir/png-raw" "$dir/png-filtered"
bin=$(pwd)/target/release
while :; do
  rsync -a -e 'ssh -p 11033 -o BatchMode=yes' "juha@iggcas.syisr.com:$remote/" "$dir/patches/" 2>/dev/null
  ls "$dir"/patches/patch-*.h5 2>/dev/null | xargs -P 8 -I{} sh -c 'o="$0/filtered/$(basename {})"; [ -s "$o" ] || "$1/doppler-notch" {} "$o.tmp" > /dev/null && mv "$o.tmp" "$o" 2>/dev/null' "$dir" "$bin"
  "$bin/plot-patch-mean" "$dir/png-raw" "$dir"/patches/patch-*.h5 > /dev/null 2>&1
  "$bin/plot-patch-mean" "$dir/png-filtered" "$dir"/filtered/patch-*.h5 > /dev/null 2>&1
  n=$(ls "$dir"/filtered/patch-*.h5 2>/dev/null | wc -l | tr -d ' ')
  echo "$(date '+%H:%M') $n / $total patches local and filtered"
  [ "$n" -ge "$total" ] && break
  sleep 600
done
