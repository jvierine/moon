#!/usr/bin/env bash
# Full bias-corrected chain: time-tag offset, instrumental delay bias, constant Doppler phase,
# LROC check, sharpness autofocus for the ionosphere, final rendered images, LROC check.
# Usage (login node): scripts/bias-corrected.sh OUT DT DELAY_BIAS DOPPLER_ERROR_HZ
set -euo pipefail
out=${1:?output directory}; dt=${2:?time offset s}; db=${3:?delay bias s}; df=${4:?doppler error Hz}
root=/gpfs/pub/data_other/juha/lunar-20261127
law=/gpfs/pub/data_other/juha/moon/20261127/claude-tycho/inputs/scattering-law.h5
lock=/gpfs/pub/data_other/juha/moon/20261127/claude-fft/locked
export PATH=/opt/slurm/slurm-22.05.11/bin:$PATH
mkdir -p "$out/stage1" "$out/final"
sites=("tycho Tycho -11.36 -43.31 64" "plato Plato -9.38 51.62 64" "pythagoras Pythagoras -62.99 63.68 64" "schiller-zucchius Schiller-Zucchius -44.7 -55.7 32")
srun -n1 -c8 --mem=16G -t 20 -J claude-build bash -c "source scripts/env-sanya.sh; cargo build --release --features mpi,plot --bin fft-patch-looks --bin autofocus-sharpness --bin linear-phase --bin register-lroc --bin fit-bias-model --bin plot-patch-looks 2>&1 | tail -1; target/release/linear-phase $out/linear.h5 $df"
check() { # dir
  local d=$1 args=""
  for s in "${sites[@]}"; do set -- $s; args="$args $d/$1.h5=$d/$1-shifts.h5"; done
  srun -n1 -c8 --mem=24G -t 30 -J claude-check bash -c "source scripts/env-sanya.sh
  for s in tycho plato pythagoras schiller-zucchius; do echo == \$s; target/release/register-lroc $d/\$s.h5 $lock/\$s-lroc.h5 $d/\$s-shifts.h5 --max-shift 30 | awk 'NR==1||NR%5==2'; done
  target/release/fit-bias-model $root $args | head -4"
}
for s in "${sites[@]}"; do set -- $s
  NO_RENDER=1 sbatch --wait --ntasks=$5 --mem=200G -J claude-bias -o "$out/stage1/$1.log" scripts/slurm-fft-patch.sh $root "$out/stage1" $1 $3 $4 $law --time-offset $dt --delay-bias $db --phase "$out/linear.h5" > /dev/null
done
echo "=== stage 1: bias-corrected, no ionospheric phase"; check "$out/stage1"
sbatch --wait -J claude-autofocus -o "$out/autofocus.log" scripts/slurm-autofocus.sh $root "$out/phase.h5" "$out/linear.h5" \
  --region -44.7 -55.7 25 3 --region -44.7 -55.7 33 -35 --time-offset $dt --delay-bias $db > /dev/null
grep -E "^region|span|objective" "$out/autofocus.log" | grep -v iteration
for s in "${sites[@]}"; do set -- $s
  PATCH_TITLE=$2 sbatch --wait --ntasks=$5 --mem=200G -J claude-bias -o "$out/final/$1.log" scripts/slurm-fft-patch.sh $root "$out/final" $1 $3 $4 $law --time-offset $dt --delay-bias $db --phase "$out/phase.h5" > /dev/null
done
echo "=== final: bias-corrected and autofocused"; check "$out/final"
echo DONE
