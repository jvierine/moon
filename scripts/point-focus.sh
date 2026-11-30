#!/usr/bin/env bash
# Point-target autofocus for Plato and Pythagoras, then rendered images, chip report and
# LROC comparisons. Usage (login node): scripts/point-focus.sh OUT BEFORE_DIR PRIOR_PHASE_H5
set -euo pipefail
out=${1:?}; before=${2:?}; prior=${3:?}
root=/gpfs/pub/data_other/juha/lunar-20261127
law=/gpfs/pub/data_other/juha/moon/20261127/claude-tycho/inputs/scattering-law.h5
lock=/gpfs/pub/data_other/juha/moon/20261127/claude-fft/locked
export PATH=/opt/slurm/slurm-22.05.11/bin:$PATH
while pgrep -u "$USER" -f point-measure.sh > /dev/null; do sleep 30; done
mkdir -p "$out"
srun -n1 -c8 --mem=16G -t 20 -J claude-build bash -c "source scripts/env-sanya.sh; cargo build --release --features mpi,plot --bin autofocus-sharpness --bin fft-patch-looks --bin chip-report --bin doppler-notch --bin plot-lroc-compare --bin plot-patch-looks 2>&1 | tail -1"
sbatch --wait -J claude-afpoints -o "$out/autofocus.log" scripts/slurm-autofocus-points.sh $root "$out/phase.h5" "$prior" \
  --points "$before/plato-points.h5" --points "$before/pythagoras-points.h5" --half-km 0.75 --step-km 0.03 \
  --time-offset -0.5 --delay-bias 8.3e-6 > /dev/null
grep -E "regions|objective|span|autofocus:" "$out/autofocus.log" | grep -v iteration
for s in "plato Plato -9.38 51.62" "pythagoras Pythagoras -62.99 63.68"; do
  set -- $s
  PATCH_TITLE=$2 sbatch --wait --ntasks=64 --mem=200G -J claude-pfocus -o "$out/$1.log" scripts/slurm-fft-patch.sh $root "$out" $1 $3 $4 $law \
    --time-offset -0.5 --delay-bias 8.3e-6 --phase "$out/phase.h5" --chips "$before/$1-points.h5" > /dev/null
done
srun -n1 -c8 --mem=16G -t 60 -J claude-pfocus-report bash -c "source scripts/env-sanya.sh
for n in plato pythagoras; do echo == \$n after; target/release/chip-report $out/\$n.h5 | tail -1; echo == \$n before; target/release/chip-report $before/\$n.h5 | tail -1; done
scripts/compare-lroc.sh $out $lock $out/compare plato:Plato pythagoras:Pythagoras
for n in plato pythagoras; do target/release/plot-lroc-compare $out/\$n.h5 $lock/\$n-lroc.h5 $out/compare/\$n-unfiltered-mean.png \$n; done"
echo DONE
