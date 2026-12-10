#!/usr/bin/env bash
# Phase iteration for a FAST session that hops between beam fields (18 October): every field's
# patches are imaged only within that field's dwell, with short looks. Each iteration measures the
# look-to-look shifts within every dwell (map-drift measure per field) and registers every look to
# the LROC WAC mosaic; MODE=relative fits the smooth zero-mean Doppler from the relative shifts,
# MODE=lroc the absolute Doppler from the LROC registrations (constant kept).
# Usage: tec-fields.sh DAY FIELD_DIR OUT PRIOR_PHASE ITERS
# FIELD_DIR holds one centres file per field and windows.txt (name start_s end_s since the root epoch).
# Environment: MODE (relative), LOOK_S (300), KNOT_S (300), CELL_KM (0.25), CELLS (240), NODE (node01).
set -euo pipefail
day=$1; fdir=$2; out=$3; phase=$4; iters=$5
export PATH=/opt/slurm/slurm-22.05.11/bin:$PATH LD_LIBRARY_PATH=$HOME/opt/moon:/opt/soft/Anaconda3/lib
B=$HOME/opt/moon; root=/pub/data_other/juha/fast/root-$day
wac=/pub/data_other/juha/fast/lroc/Lunar_LRO_LROC-WAC_Mosaic_global_100m_June2013.tif
cell=${CELL_KM:-0.25}; cells=${CELLS:-240}; look=${LOOK_S:-300}; mode=${MODE:-relative}
mkdir -p $out/lroc
for i in $(seq 1 $iters); do
  it=$out/$mode-$i; mkdir -p $it/shifts
  if [ ! -f $it/next-phase.h5 ]; then
    cmds=""
    while read name w0 w1; do
      cmds+="NP=64 $HOME/fast/focus.sh $day $it/disk-$name --centres $fdir/$name.h5 --phase $phase --window $w0 $w1 --cell-km $cell --cells $cells --sub 4 --look-seconds $look --echo-dataset ${ECHO:-oc_echo} > $it/disk-$name.log 2>&1; "
    done < $fdir/windows.txt
    sbatch --wait -p node -w ${NODE:-node01} -N1 -n64 --mem=230G -t 240 -J fast-fields -o $it/disk.log --wrap "$cmds" > /dev/null
    srun -p node -w ${NODE:-node01} -n1 -c32 --mem=100G -t 120 -J fast-fit bash -c "
      export LD_LIBRARY_PATH=$LD_LIBRARY_PATH
      ls $it/disk-*/patch-*.h5 | xargs -P 32 -I{} bash -c 'p={}; n=\$(basename \$p .h5)
        [ -f $out/lroc/\$n.h5 ] || $B/lroc-patch $wac \$p $out/lroc/\$n.h5 > /dev/null 2>&1
        $B/register-lroc \$p $out/lroc/\$n.h5 $it/shifts/\$n.h5 --max-shift 48 > $it/shifts/\$n.txt 2>/dev/null'
      ms=(); for d in $it/disk-*/; do f=\$(basename \$d); $B/map-drift measure $it/rel-\$f.h5 $root/sector-states.h5 \$d/patch-*.h5 > $it/rel-\$f.txt 2>&1 && ms+=($it/rel-\$f.h5); done
      pairs=(); for p in $it/disk-*/patch-*.h5; do pairs+=(\"\$p=$it/shifts/\$(basename \$p)\"); done
      $B/fit-bias-model $root \"\${pairs[@]}\" > $it/bias-model.txt 2>&1 || true
      if [ $mode = relative ]; then
        $B/map-drift fit $it/next-phase.h5 $phase 1 \"\${ms[@]}\" --min-quality ${MINQ:-3} --knot-s ${KNOT_S:-300} --lambda ${LAMBDA:-1e-5} --carrier-hz 430.22e6 > $it/fit.txt 2>&1
      else
        $B/map-drift fit-lroc $it/next-phase.h5 $phase \"\${pairs[@]}\" --knot-s ${KNOT_S:-300} --lambda ${LAMBDA:-1e-5} --min-ncc ${MIN_NCC:-0.1} --max-shift-km \$(echo \"47.5 * $cell\" | bc -l) > $it/fit.txt 2>&1
      fi" < /dev/null
  fi
  echo "== $mode iteration $i"; grep -v "weak version" $it/fit.txt | grep -E "span|passing|rror"
  cat $it/rel-*.txt 2>/dev/null | grep -v "weak version" | awk '{for(k=4;k<=NF;k++){s+=$k*$k;n++}} END{if(n) printf "rms within-dwell shift %.2f km over %d\n", sqrt(s/n), n}'
  phase=$it/next-phase.h5
done
echo DONE
