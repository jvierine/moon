#!/bin/bash
# Gain-corrected mosaic of each 18 Oct dwell on its own (no cross-dwell stitching, no patch QC),
# 1 km equal-area grid at (0 E, 5 S), cropped to the dwell's footprint.
export LD_LIBRARY_PATH=$HOME/opt/moon:/opt/soft/Anaconda3/lib
M=/pub/data_other/juha/fast/map18; G=${GAIN:-/pub/data_other/juha/fast/gain-table.h5}; O=$M/dwell
mkdir -p $O
for d in ${DWELLS:-p1-A p1-B p1-C p1-D p1-E p1-F p2-A p2-B p2-C p2-D p2-E p2-F}; do
  for pol in oc sc; do
    mkdir -p $O/$d-$pol; rm -f $O/$d-$pol/*.h5
    for f in $M/$pol/$d/patch-*.h5; do ln -s $f $O/$d-$pol/patch-$d-$(basename $f | sed 's/patch-//'); done
  done
  /opt/slurm/slurm-22.05.11/bin/sbatch -p node -w node03 -n1 -c4 --mem=60G -t 60 -J dm-$d -o $O/$d.log --wrap \
   "~/opt/moon/fast-mosaic $O/$d-full.h5 x 0 -5 1700 1.0 $O/$d-oc $O/$d-sc --gain $G - --no-png && /opt/soft/Anaconda3/bin/python3 ~/fast/cropdwell.py $O/$d-full.h5 $O/$d.h5"
done
