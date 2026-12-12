#!/usr/bin/env bash
# Combined 18 Oct full-disc OC+SC mosaic of all 12 outline-phase dwells (footprint + limb patches),
# gains removed with the full gain table; overlapping dwells are blended by received-power weight.
cd ${BASE:-/pub/data_other/juha/fast/o18}; export LD_LIBRARY_PATH=$HOME/opt/moon:/opt/soft/Anaconda3/lib
for p in oc sc; do mkdir -p m/all-$p; rm -f m/all-$p/*
  for d in p1-A p1-B p1-C p1-D p1-E p1-F p2-A p2-B p2-C p2-D p2-E p2-F; do
    for f in $p/$d/patch-*.h5; do ln -s $PWD/$f m/all-$p/patch-$d-$(basename $f | sed s/patch-//); done; done; done
/opt/slurm/slurm-22.05.11/bin/srun -p node -n1 -c8 --mem=120G -t 120 ~/opt/moon/fast-mosaic m/${NAME:-all}.h5 x 0 -5 1700 1.0 m/all-oc m/all-sc \
  --gain ${GAIN:-/pub/data_other/juha/fast/gain-table-full.h5} - --no-png > m/${NAME:-all}.log 2>&1
tail -3 m/${NAME:-all}.log
