#!/usr/bin/env bash
# Autofocus injection test. A known phase error (1 rad at 300 s period plus 0.7 rad at 1200 s)
# is added to the current phase, and the autofocus is rerun from that prior on the same point
# targets as focus-fine.sh, with 60- and 30-minute objective looks. If the estimator works,
# (increment from the injected prior) - (increment from the clean prior) is the negative of
# the injected error, apart from the unobservable constant and linear trend.
# Usage (login node): scripts/inject-test.sh OUT PRIOR_PHASE_H5 FOCUS_FINE_DIR
set -euo pipefail
out=${1:?}; prior=${2:?}; ff=${3:?}
root=/gpfs/pub/data_other/juha/lunar-20261127
geo="--time-offset -0.230 --delay-bias 6.43e-6"
export PATH=/opt/slurm/slurm-22.05.11/bin:$PATH
mkdir -p "$out"
srun -n1 -c8 --mem=16G -t 30 -J claude-build bash -c "source scripts/env-sanya.sh
cargo build --release --features mpi,plot --bin inject-phase --bin autofocus-sharpness 2>&1 | tail -1
target/release/inject-phase $prior $out/injected.h5 1 300 0.7 1200"
args=()
for f in "$ff"/points/site-*.h5; do args+=(--points "$f"); done
for L in 3600 1800; do
  sbatch --wait --ntasks=24 --mem=200G -J claude-inj-$L -o "$out/af-$L.log" scripts/slurm-autofocus-points.sh $root "$out/phase-$L.h5" "$out/injected.h5" \
    "${args[@]}" --half-km 0.5 --step-km 0.03 --block-seconds 10 --lambda 1e-3 --look-seconds $L $geo > /dev/null &
done
wait
srun -n1 -c2 --mem=8G -t 10 -J claude-cmp bash -c "source scripts/env-sanya.sh
cargo build --release --bin compare-injection 2>&1 | tail -1
for L in 3600 1800; do echo === \$L s objective looks; target/release/compare-injection $out/injected.h5 $out/phase-\$L.h5 $ff/phase-b10-l1e-3-L\$((L / 60)).h5 300 1200; done"
echo DONE
