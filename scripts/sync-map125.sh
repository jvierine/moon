#!/usr/bin/env bash
# Keep a local copy of the filtered 7-look means of the 125 m map patches (made on Sanya by
# map125-means.sh, about 3.7 MB each): every 10 minutes copy new means and render them.
# The full patches stay on Sanya. Stops when all means are local.
# Usage (on the workstation, from the repository): scripts/sync-map125.sh LOCAL_DIR REMOTE_MEANS_DIR [TOTAL]
set -uo pipefail
dir=${1:?}; remote=${2:?}; total=${3:-1871}
mkdir -p "$dir/means" "$dir/png-filtered"
bin=$(pwd)/target/release
while :; do
  rsync -a -e 'ssh -p 11033 -o BatchMode=yes' "juha@iggcas.syisr.com:$remote/" "$dir/means/" 2>/dev/null
  "$bin/plot-patch-mean" "$dir/png-filtered" "$dir"/means/patch-*.h5 > /dev/null 2>&1
  n=$(ls "$dir"/means/patch-*.h5 2>/dev/null | wc -l | tr -d ' ')
  echo "$(date '+%H:%M') $n / $total filtered means local"
  [ "$n" -ge "$total" ] && break
  sleep 600
done
