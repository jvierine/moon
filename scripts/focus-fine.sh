#!/usr/bin/env bash
# Ionospheric phase refinement judged at 125 m. Starting from the current focusing phase, a
# common-phase sharpness autofocus on point targets from every 20th map-1 patch (the 12 fine
# test patches are not used) estimates a correction with 60-minute (or 30-minute) objective
# looks. Each result images the 12 fine test patches (four LROC sites and eight held-out
# centres; 125 m cells, 30 km) with 60- and 30-minute looks, scored against the current phase.
# Usage (login node): scripts/focus-fine.sh OUT PRIOR_PHASE_H5 FINE_DIR
#   FINE_DIR holds centres.h5 and the current-phase images look-1800/ and look-3600/.
set -euo pipefail
out=${1:?}; prior=${2:?}; fine=${3:?}
o=/gpfs/pub/data_other/juha/moon/20261127/claude-fft
root=/gpfs/pub/data_other/juha/lunar-20261127
law=/gpfs/pub/data_other/juha/moon/20261127/claude-tycho/inputs/scattering-law.h5
geo="--time-offset -0.230 --delay-bias 6.43e-6"
export PATH=/opt/slurm/slurm-22.05.11/bin:$PATH
mkdir -p "$out/points"
srun -n1 -c8 --mem=16G -t 60 -J claude-findpts bash -c "source scripts/env-sanya.sh
cargo build --release --features mpi,plot --bin find-points --bin autofocus-sharpness --bin fft-patch-looks --bin sharpness-report 2>&1 | tail -1
i=0
for p in \$(ls $o/map1/patches/patch-*.h5 | awk 'NR % 20 == 7'); do
  target/release/find-points \$p $out/points/site-\$(printf %03d \$i).h5 --n 3 --window -45 45 -45 45 --min-db 4 > /dev/null || true
  i=\$((i+1))
done"
args=()
for f in "$out"/points/site-*.h5; do args+=(--points "$f"); done
echo "$(( ${#args[@]} / 2 )) point files"
# Variants: name block_seconds lambda objective_look_seconds ranks memory
variants=("b10-l1e-3-L60 10 1e-3 3600 24 200G" "b20-l1e-4-L60 20 1e-4 3600 24 140G"
          "b30-l1e-4-L60 30 1e-4 3600 24 120G" "b10-l1e-3-L30 10 1e-3 1800 24 200G")
for v in "${variants[@]}"; do set -- $v
  sbatch --parsable --ntasks=$5 --mem=$6 -J claude-af-$1 -o "$out/af-$1.log" scripts/slurm-autofocus-points.sh $root "$out/phase-$1.h5" "$prior" \
    "${args[@]}" --half-km 0.5 --step-km 0.03 --block-seconds $2 --lambda $3 --look-seconds $4 $geo > /dev/null
done
while squeue -h -u "$USER" -o %j | grep -qE '^claude-af-b[0-9]+-l'; do sleep 60; done
for v in "${variants[@]}"; do set -- $v
  grep -E "regions|Hann looks|objective .*->|span|autofocus:" "$out/af-$1.log" | grep -v iteration | sed "s/^/$1: /"
  for L in 3600 1800; do
    sbatch --wait --ntasks=64 --mem=120G -J claude-ho-$1-$L -o "$out/ho-$1-$L.log" scripts/slurm-fft-batch.sh $root "$out/fine-$1-$L" "$fine/centres.h5" $law $geo \
      --phase "$out/phase-$1.h5" --cell-km 0.125 --sub 4 --look-seconds $L > /dev/null &
  done
done
wait
names=$(for k in $(seq 0 11); do printf 'patch-%05d ' $k; done)
srun -n1 -c2 --mem=8G -t 20 -J claude-sharp bash -c "source scripts/env-sanya.sh
for v in b10-l1e-3-L60 b20-l1e-4-L60 b30-l1e-4-L60 b10-l1e-3-L30; do for L in 3600 1800; do
  echo \"=== \$v vs current phase, \$L s looks\"; target/release/sharpness-report $fine/look-\$L $out/fine-\$v-\$L $names | tail -\$(( L == 3600 ? 9 : 17 ))
done; done"
echo DONE
