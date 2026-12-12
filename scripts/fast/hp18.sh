#!/usr/bin/env bash
# Native-resolution HEALPix (NSIDE 8192, 0.217 km) full-disc 18 Oct OC+SC mosaic of all 12 calibrated
# dwells (footprint + limb), gains removed. Usage: hp18.sh NAME GAIN_TABLE
cd /pub/data_other/juha/fast/o18d; export LD_LIBRARY_PATH=$HOME/opt/moon:/opt/soft/Anaconda3/lib
for p in oc sc; do mkdir -p hp-$p; rm -f hp-$p/*
  for d in p1-A p1-B p1-C p1-D p1-E p1-F p2-A p2-B p2-C p2-D p2-E p2-F; do
    for f in $p/$d/patch-*.h5; do ln -s $PWD/$f hp-$p/patch-$d-$(basename $f | sed s/patch-//); done; done; done
/opt/slurm/slurm-22.05.11/bin/srun -p node -n1 -c32 --mem=110G -t 240 ~/opt/moon/fast-healpix build m/$1.h5 8192 hp-oc hp-sc \
  --gain $2 - --threads 32 2>&1 | grep -v "weak version"
