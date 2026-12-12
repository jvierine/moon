#!/usr/bin/env bash
# Display views of the 18 Oct HEALPix mosaic: full disc (1 km) and native-sampling crops (0.25 km).
cd /pub/data_other/juha/fast/o18d/m; export LD_LIBRARY_PATH=$HOME/opt/moon:/opt/soft/Anaconda3/lib
H=${1:-hp-qc.h5}; B=$(basename $H .h5); mkdir -p views
run() { /opt/slurm/slurm-22.05.11/bin/srun -p node -n1 -c2 --mem=40G -t 60 ~/opt/moon/fast-healpix view $H views/$B-$1.h5 $2 $3 $4 $5 2>&1 | grep -v "weak version"; }
run disc 0 -5 2470 1.0 &   # limb at 2 R sin(45 deg) = 2457 km in this equal-area view
run tycho -11.36 -43.31 120 0.25 &
run copernicus -20.08 9.62 120 0.25 &
run plato -9.3 51.6 120 0.25 &
run southpole 0 -86 250 0.25 &
wait
ls -la views
