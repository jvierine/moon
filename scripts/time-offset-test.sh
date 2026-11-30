#!/usr/bin/env bash
# Image the four test sites without phase correction at a given time-tag offset, register
# them to LROC and fit the bias models. Usage (login node): scripts/time-offset-test.sh DT OUT
set -euo pipefail
dt=${1:?time offset s}
out=${2:?output directory}
root=/gpfs/pub/data_other/juha/lunar-20261127
law=/gpfs/pub/data_other/juha/moon/20261127/claude-tycho/inputs/scattering-law.h5
lock=/gpfs/pub/data_other/juha/moon/20261127/claude-fft/locked
export PATH=/opt/slurm/slurm-22.05.11/bin:$PATH
mkdir -p "$out"
srun -n1 -c8 --mem=16G -t 20 -J claude-build bash -c "source scripts/env-sanya.sh; cargo build --release --features mpi --bin fft-patch-looks --bin fit-bias-model --bin register-lroc 2>&1 | tail -1"
for s in "tycho Tycho -11.36 -43.31 64" "plato Plato -9.38 51.62 64" "pythagoras Pythagoras -62.99 63.68 64" "schiller-zucchius Schiller-Zucchius -44.7 -55.7 32"; do
  set -- $s
  PATCH_TITLE=$2 sbatch --wait --ntasks=$5 --mem=200G -J claude-dt -o "$out/$1.log" \
    scripts/slurm-fft-patch.sh $root "$out" $1 $3 $4 $law --time-offset "$dt" > /dev/null
done
args=""
for n in tycho plato pythagoras schiller-zucchius; do args="$args $out/$n.h5=$out/$n-shifts.h5"; done
srun -n1 -c8 --mem=24G -t 30 -J claude-dtfit bash -c "source scripts/env-sanya.sh
for n in tycho plato pythagoras schiller-zucchius; do target/release/register-lroc $out/\$n.h5 $lock/\$n-lroc.h5 $out/\$n-shifts.h5 --max-shift 30 > /dev/null; done
target/release/fit-bias-model $root $args"
