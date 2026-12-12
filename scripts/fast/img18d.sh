#!/usr/bin/env bash
# Full-dwell 18 Oct images with the disc-outline Doppler phase and the LROC-calibrated group delay:
# --delay-bias = (6.05 - 0.86 (t_mid - 1666048675 s)/3600 s) us per dwell (delay-bias-20221018.txt; t_mid = dwell UTC midpoint), fitted to LROC tile shifts of the
# uncorrected images (fit_shift_model.py); the leading-edge trend agrees (-1.2 us/h).
# Usage: img18d.sh OUT POL SET DWELL...   SET = "" (footprint) or "-ext" (limb extension). One job per chunk.
out=$1; pol=$2; set=$3; shift 3; C=/pub/data_other/juha/fast/centres; PH=/pub/data_other/juha/fast/root-20221018/outline-phase.h5
export PATH=/opt/slurm/slurm-22.05.11/bin:$PATH
for name in "$@"; do
  read _ s e < <(grep "^$name " $C/20221018-one/windows.txt)
  db=$(awk -v n=$name '$1==n{print $2}' $HOME/fast/delay-bias-20221018.txt)   # per-dwell table, seconds
  for c in $C/20221018-$name$set-chunks/chunk-*.h5; do
    k=$name$set-$pol-$(basename $c .h5); mkdir -p $out/logs
    sbatch -p node -N1 -n32 --mem=120G -t 120 -J o18d -o $out/logs/$k.log \
      --wrap "NP=32 $HOME/fast/focus.sh 20221018 $out/$pol/$name --centres $c --phase $PH --window $s $e --look-seconds $((e-s)) --cell-km 0.25 --cells 400 --sub 4 --echo-dataset ${pol}_echo --delay-bias $db" > /dev/null
  done
done
