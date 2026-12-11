#!/usr/bin/env bash
# Image the limb-extension patches (beam gain below -6 dB, out to the limb) of 18 Oct dwells with each
# dwell's current autofocused phase, into the same per-dwell directories as the footprint patches.
# Usage: map18ext.sh POL NODE OUT DWELL... (phase from $P/<dwell>/caf-phase.h5; P per dwell via PDIR_<dwell>)
set -uo pipefail
pol=$1; node=$2; out=$3; shift 3; C=/pub/data_other/juha/fast/centres
export PATH=/opt/slurm/slurm-22.05.11/bin:$PATH
for name in "$@"; do
  read _ s e < <(grep "^$name " $C/20221018-one/windows.txt)
  v=PDIR_${name//-/_}; P=${!v:-/pub/data_other/juha/fast/cf18}
  for c in $C/20221018-$name-ext-chunks/chunk-*.h5; do
    k=$name-ext-$(basename $c .h5); mkdir -p $out/logs
    [ -f $out/logs/$k.done ] && continue
    sbatch --wait -p node -w $node -N1 -n64 --mem=200G -t 240 -J x18-$pol -o $out/logs/$k.log \
      --wrap "NP=64 $HOME/fast/focus.sh 20221018 $out/$name --centres $c --phase $P/$name/caf-phase.h5 --window $s $e --look-seconds $((e-s)) --cell-km 0.25 --cells 400 --sub 4 --echo-dataset ${pol}_echo" > /dev/null
    grep -q "pulses gridded" $out/logs/$k.log && touch $out/logs/$k.done || echo "$k failed"
    echo "$k $(grep -v "weak version" $out/logs/$k.log | tail -1 | cut -c1-80)"
  done
done
echo ALLDONE
