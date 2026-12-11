#!/usr/bin/env bash
# Map-drift input: coarse 60 s look images of every 18 Oct dwell over its footprint, with the
# smooth start phase (before any autofocus), 1 km cells over 100 km patches. Submits one job per chunk.
# Usage: md60.sh OUT DWELL...
out=$1; shift; C=/pub/data_other/juha/fast/centres; S=/pub/data_other/juha/fast/cf18
export PATH=/opt/slurm/slurm-22.05.11/bin:$PATH
for name in "$@"; do
  read _ s e < <(grep "^$name " $C/20221018-one/windows.txt)
  for c in $C/20221018-$name-chunks/chunk-*.h5; do
    k=$name-$(basename $c .h5); mkdir -p $out/logs
    sbatch -p node -N1 -n64 --mem=120G -t 60 -J md60 -o $out/logs/$k.log \
      --wrap "NP=64 $HOME/fast/focus.sh 20221018 $out/$name --centres $c --phase $S/$name/start-phase.h5 --window $s $e --look-seconds 60 --cell-km 1 --cells 100 --sub 1 --echo-dataset oc_echo" > /dev/null
  done
done
