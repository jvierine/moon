#!/usr/bin/env bash
# Image the four 27 November test sites with the adopted geometry (time tag -0.23 s, delay
# +6.43 us, no Doppler offset) and the fitted slant-TEC carrier phase, then register to LROC.
# Usage (login node): scripts/adopted-geometry.sh OUT PHASE_H5 [DT] [DELAY_BIAS]
set -euo pipefail
out=${1:?output directory}; phase=${2:?TEC phase HDF5}; dt=${3:--0.230}; db=${4:-6.43e-6}
root=/gpfs/pub/data_other/juha/lunar-20261127
law=/gpfs/pub/data_other/juha/moon/20261127/claude-tycho/inputs/scattering-law.h5
lock=/gpfs/pub/data_other/juha/moon/20261127/claude-fft/locked
export PATH=/opt/slurm/slurm-22.05.11/bin:$PATH
mkdir -p "$out"
srun -n1 -c8 --mem=16G -t 20 -J claude-build bash -c "source scripts/env-sanya.sh; cargo build --release --features mpi,plot --bin fft-patch-looks --bin register-lroc --bin fit-bias-model --bin plot-patch-looks 2>&1 | tail -1"
sites=("tycho Tycho -11.36 -43.31 64" "plato Plato -9.38 51.62 64" "pythagoras Pythagoras -62.99 63.68 64" "schiller-zucchius Schiller-Zucchius -44.7 -55.7 32")
for s in "${sites[@]}"; do set -- $s
  PATCH_TITLE=$2 sbatch --wait --ntasks=$5 --mem=200G -J claude-adopt -o "$out/$1.log" \
    scripts/slurm-fft-patch.sh $root "$out" $1 $3 $4 $law --time-offset $dt --delay-bias $db --phase "$phase" > /dev/null &
done
wait
args=""
for s in "${sites[@]}"; do set -- $s; args="$args $out/$1.h5=$out/$1-shifts.h5"; done
srun -n1 -c8 --mem=24G -t 30 -J claude-check bash -c "source scripts/env-sanya.sh
for s in tycho plato pythagoras schiller-zucchius; do echo == \$s; target/release/register-lroc $out/\$s.h5 $lock/\$s-lroc.h5 $out/\$s-shifts.h5 --max-shift 30; done
target/release/fit-bias-model $root $args"
echo DONE
