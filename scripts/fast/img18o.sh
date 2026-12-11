#!/usr/bin/env bash
# Full-dwell images of 18 Oct dwells with the disc-outline phase (one measured-track phase for the day).
# Usage: img18o.sh OUT POL SET DWELL...   SET = "" (footprint) or "-ext" (limb extension). One job per chunk.
out=$1; pol=$2; set=$3; shift 3; C=/pub/data_other/juha/fast/centres; PH=/pub/data_other/juha/fast/root-20221018/outline-phase.h5
export PATH=/opt/slurm/slurm-22.05.11/bin:$PATH
for name in "$@"; do
  read _ s e < <(grep "^$name " $C/20221018-one/windows.txt)
  for c in $C/20221018-$name$set-chunks/chunk-*.h5; do
    k=$name$set-$(basename $c .h5); mkdir -p $out/logs
    sbatch -p node -N1 -n32 --mem=120G -t 120 -J o18-$pol -o $out/logs/$k.log \
      --wrap "NP=32 $HOME/fast/focus.sh 20221018 $out/$name --centres $c --phase $PH --window $s $e --look-seconds $((e-s)) --cell-km 0.25 --cells 400 --sub 4 --echo-dataset ${pol}_echo" > /dev/null
  done
done
