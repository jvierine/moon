#!/usr/bin/env bash
# Per-dwell OC+SC gain-corrected mosaics of the outline-phase images (footprint + limb patches), square-cropped.
cd ${BASE:-/pub/data_other/juha/fast/o18}; export LD_LIBRARY_PATH=$HOME/opt/moon:/opt/soft/Anaconda3/lib
for d in "$@"; do (
  for p in oc sc; do mkdir -p m/$d-$p; rm -f m/$d-$p/*; for f in $p/$d/patch-*.h5; do ln -s $PWD/$f m/$d-$p/patch-$d-$(basename $f | sed s/patch-//); done; done
  sc=m/$d-sc; [ -n "$(ls $sc)" ] || sc=
  /opt/slurm/slurm-22.05.11/bin/srun -p node -n1 -c4 --mem=60G -t 60 ~/opt/moon/fast-mosaic m/$d-full.h5 x 0 -5 ${HALF:-2470} 1.0 m/$d-oc $sc $( [ "$GAIN" = none ] || echo --gain ${GAIN:-/pub/data_other/juha/fast/gain-table-full.h5} - ) --no-png > m/$d.log 2>&1 \
    && /opt/soft/Anaconda3/bin/python3 ~/fast/crop2.py m/$d-full.h5 m/sq-$d.h5 || echo "fail $d" ) &
done
wait
