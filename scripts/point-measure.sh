#!/usr/bin/env bash
# Find point targets, image chips at native resolution with a given phase, and report.
# Usage (login node): scripts/point-measure.sh OUT PHASE_H5 [extra fft-patch-looks options]
set -euo pipefail
out=${1:?}; phase=${2:?}; shift 2
extra=("$@")
root=/gpfs/pub/data_other/juha/lunar-20261127
law=/gpfs/pub/data_other/juha/moon/20261127/claude-tycho/inputs/scattering-law.h5
ref=/gpfs/pub/data_other/juha/moon/20261127/claude-fft/corrected/final
export PATH=/opt/slurm/slurm-22.05.11/bin:$PATH
mkdir -p "$out"
srun -n1 -c8 --mem=16G -t 20 -J claude-build bash -c "source scripts/env-sanya.sh; cargo build --release --features mpi,plot --bin fft-patch-looks --bin find-points --bin chip-report --bin psf-report 2>&1 | tail -1
[ -f $out/plato-points.h5 ] || target/release/find-points $ref/plato.h5 $out/plato-points.h5 --n 30 --window -40 40 -40 40
[ -f $out/pythagoras-points.h5 ] || target/release/find-points $ref/pythagoras.h5 $out/pythagoras-points.h5 --n 30 --window -45 40 -45 35"
for s in "plato -9.38 51.62" "pythagoras -62.99 63.68"; do
  set -- $s
  NO_RENDER=1 sbatch --wait --ntasks=64 --mem=200G -J claude-chips -o "$out/$1.log" scripts/slurm-fft-patch.sh $root "$out" $1 $2 $3 $law \
    --time-offset -0.5 --delay-bias 8.3e-6 --phase "$phase" --chips "$out/$1-points.h5" "${extra[@]}" > /dev/null
done
srun -n1 -c4 --mem=8G -t 20 -J claude-chiprep bash -c "source scripts/env-sanya.sh; for n in plato pythagoras; do echo == \$n; target/release/chip-report $out/\$n.h5; done"
