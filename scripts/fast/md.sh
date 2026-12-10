#!/usr/bin/env bash
# Relative map-drift autofocus for FAST (no external reference): image the patches with short looks,
# measure look-to-look Doppler-direction shifts against the mean of the other looks, fit a smooth
# zero-mean added Doppler, and add its integrated phase. Usage: md.sh DAY OUT CENTRES PRIOR ITERS [opts]
# Environment: LOOK_S (600), KNOT_S (300), LAMBDA (1e-5), MINQ (3), CELL_KM (0.5), CELLS (120).
set -euo pipefail
day=$1; out=$2; centres=$3; phase=$4; iters=$5; shift 5
extra=("$@")
export PATH=/opt/slurm/slurm-22.05.11/bin:$PATH LD_LIBRARY_PATH=$HOME/opt/moon:/opt/soft/Anaconda3/lib
root=/pub/data_other/juha/fast/root-$day
for i in $(seq 1 "$iters"); do
  it=$out/md-$i; mkdir -p "$it"
  if [ ! -f "$it/next-phase.h5" ]; then
    sbatch --wait -p node -w "${NODE:-node02}" -N1 -n64 --mem=200G -t 120 -J fast-md -o "$it/disk.log" \
      --wrap "NP=64 $HOME/fast/focus.sh $day $it/disk --centres $centres --phase $phase --cell-km ${CELL_KM:-0.5} --cells ${CELLS:-120} --sub 4 --look-seconds ${LOOK_S:-600} --echo-dataset ${ECHO:-oc_echo} ${extra[*]}" > /dev/null
    $HOME/opt/moon/map-drift measure $it/relative.h5 $root/sector-states.h5 $it/disk/patch-*.h5 > $it/measure.txt 2>&1
    $HOME/opt/moon/map-drift fit $it/next-phase.h5 $phase 1 $it/relative.h5 --min-quality ${MINQ:-3} --knot-s ${KNOT_S:-300} --lambda ${LAMBDA:-1e-5} --carrier-hz 430.22e6 > $it/fit.txt 2>&1
  fi
  echo "== md iteration $i"; grep -v "weak version" $it/fit.txt | tail -6
  phase=$it/next-phase.h5
done
