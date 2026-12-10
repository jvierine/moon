#!/usr/bin/env bash
# Image every centre chunk of one field with one full-pass look, chunk by chunk (resumable).
# Usage: mapday.sh DAY CHUNK_DIR OUT PHASE POL NODE LOOK_S WINDOW0 WINDOW1
set -euo pipefail
day=$1; cdir=$2; out=$3; phase=$4; pol=$5; node=$6; look=$7; w0=$8; w1=$9
export PATH=/opt/slurm/slurm-22.05.11/bin:$PATH
mkdir -p $out/logs
for c in $cdir/chunk-*.h5; do
  k=$(basename $c .h5)
  [ -f $out/logs/$k.done ] && continue
  sbatch --wait -p node -w $node -N1 -n64 --mem=230G -t 240 -J fm-$pol -o $out/logs/$k.log \
    --wrap "NP=64 $HOME/fast/focus.sh $day $out/patches --centres $c --phase $phase --window $w0 $w1 --cell-km 0.125 --cells 640 --sub 4 --look-seconds $look --echo-dataset ${pol}_echo" > /dev/null
  grep -q "pulses gridded" $out/logs/$k.log && touch $out/logs/$k.done || { echo "$k failed"; exit 1; }
  echo "$k $(grep -v 'weak version' $out/logs/$k.log | tail -1)"
done
echo ALLDONE
