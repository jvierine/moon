#!/usr/bin/env bash
# FAST version of the lunar TEC/clock phase iteration (as scripts/tec-pipeline.sh, on the data server).
# Each iteration images the listed patch centres with the current phase, registers every look of
# every patch to the LROC WAC mosaic, checks the time/delay/Doppler bias model, and fits a smooth
# added Doppler to the per-look median LROC Doppler error; its integrated phase is added for the
# next iteration.
# Usage: tec.sh DAY OUT CENTRES_H5 PRIOR_PHASE_H5 ITERATIONS [fft-patch-looks options]
# Environment: CELL_KM (0.25), CELLS (240), LOOK_S (1800), SUB (4), MAX_SHIFT (48), KNOT_S (900),
#   MIN_NCC (0.1), LAMBDA (1e-5), NODE (node01), ECHO (oc_echo).
set -euo pipefail
day=$1; out=$2; centres=$3; phase=$4; iters=$5; shift 5
extra=("$@")
export PATH=/opt/slurm/slurm-22.05.11/bin:$PATH
export LD_LIBRARY_PATH=$HOME/opt/moon:/opt/soft/Anaconda3/lib
B=$HOME/opt/moon; root=/pub/data_other/juha/fast/root-$day
wac=/pub/data_other/juha/fast/lroc/Lunar_LRO_LROC-WAC_Mosaic_global_100m_June2013.tif
cell=${CELL_KM:-0.25}; cells=${CELLS:-240}; look=${LOOK_S:-1800}; sub=${SUB:-4}; ms=${MAX_SHIFT:-48}
mkdir -p "$out/lroc"
for i in $(seq 1 "$iters"); do
  it=$out/iter-$i; mkdir -p "$it/logs" "$it/shifts"
  if [ ! -f "$it/next-phase.h5" ]; then
    if [ ! -f "$it/disk.done" ]; then
      sbatch --wait -p node -w "${NODE:-node01}" -N1 -n64 --mem=200G -t 180 -J fast-tec -o "$it/logs/disk.log" \
        --wrap "NP=64 $HOME/fast/focus.sh $day $it/disk --centres $centres --phase $phase --cell-km $cell --cells $cells --sub $sub --look-seconds $look --echo-dataset ${ECHO:-oc_echo} ${extra[*]}" > /dev/null
      touch "$it/disk.done"
    fi
    srun -p node -w "${NODE:-node01}" -n1 -c32 --mem=100G -t 180 -J fast-lroc bash -c "
      export LD_LIBRARY_PATH=$LD_LIBRARY_PATH
      ls $it/disk/patch-*.h5 | xargs -P 32 -I{} bash -c 'p={}; n=\$(basename \$p .h5)
        [ -f $out/lroc/\$n.h5 ] || $B/lroc-patch $wac \$p $out/lroc/\$n.h5 > /dev/null 2>&1
        $B/register-lroc \$p $out/lroc/\$n.h5 $it/shifts/\$n.h5 --max-shift $ms > $it/shifts/\$n.txt 2>/dev/null'
      pairs=(); for p in $it/disk/patch-*.h5; do pairs+=(\"\$p=$it/shifts/\$(basename \$p)\"); done
      $B/fit-bias-model $root \"\${pairs[@]}\" > $it/bias-model.txt 2>&1 || echo bias model failed >> $it/bias-model.txt
      $B/map-drift fit-lroc $it/next-phase.h5 $phase \"\${pairs[@]}\" --knot-s ${KNOT_S:-900} --lambda ${LAMBDA:-1e-5} \
        --min-ncc ${MIN_NCC:-0.1} --max-shift-km \$(echo \"($ms - 0.5) * $cell\" | bc -l) > $it/fit.txt 2>&1" < /dev/null
  fi
  echo "== iteration $i"; grep -v "weak version" "$it/fit.txt" | tail -12
  phase=$it/next-phase.h5
done
echo DONE
