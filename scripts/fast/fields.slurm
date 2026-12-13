#!/bin/bash
#SBATCH -p node
#SBATCH -n1
#SBATCH -c4
#SBATCH --mem=24G
#SBATCH -t 01:00:00
#SBATCH -J FAST-fields
set -euo pipefail
export LD_LIBRARY_PATH="$HOME/opt/moon:/opt/soft/Anaconda3/lib:${LD_LIBRARY_PATH:-}"
cd "${FAST_ROOT:?}"
case $SLURM_ARRAY_TASK_ID in
0) set -- p1-A 356.77 49.84 ;;
1) set -- p1-B 32.1519 20.3954 ;;
2) set -- p1-C 37.2592 -28.6088 ;;
3) set -- p1-D 3.66312 -62.9241 ;;
4) set -- p1-E 323.501 -31.2402 ;;
5) set -- p1-F 325.315 17.9808 ;;
*) exit 2 ;;
esac
for pol in oc sc; do
  dir=$FAST_WORK/$1-$pol
  mkdir -p "$dir"
  for file in "$FAST_ROOT"/o18d/$pol/$1/patch-0????.h5; do ln -s "$file" "$dir/"; done
done
"${MOON_BIN:-$HOME/opt/moon}/fast-mosaic" "$FAST_WORK/$1.h5" x "$2" "$3" 450 0.5 "$FAST_WORK/$1-oc" "$FAST_WORK/$1-sc" --no-png
