#!/usr/bin/env bash
# Larger autofocus boxes. A phase error of period T displaces energy by about 500 km s / T
# in cross-range here (1.6-2.8 mHz/km Doppler gradient), so a box of width W only constrains
# periods above roughly 1000 km s / W. Boxes of 6 and 12 km (sampled at 60 and 90 m, finer
# than the cross-range resolution) placed where the map-1 image has the most structure (highest
# box contrast: crater rims, walls, clusters of small craters), two per every 20th patch.
# Prior is the current phase; objective looks of 60 minutes. Scored like focus-fine.sh on the
# 12 fine test patches (not used for training). Ranks hold disjoint time ranges of the block
# sums, so memory is the total block-sum size plus per-rank geometry, not ranks x total.
# Usage (login node): scripts/focus-boxes.sh OUT PRIOR_PHASE_H5 FINE_DIR
set -euo pipefail
out=${1:?}; prior=${2:?}; fine=${3:?}
o=/gpfs/pub/data_other/juha/moon/20261127/claude-fft
root=/gpfs/pub/data_other/juha/lunar-20261127
law=/gpfs/pub/data_other/juha/moon/20261127/claude-tycho/inputs/scattering-law.h5
geo="--time-offset -0.230 --delay-bias 6.43e-6"
export PATH=/opt/slurm/slurm-22.05.11/bin:$PATH
mkdir -p "$out/points"
srun -n1 -c8 --mem=16G -t 60 -J claude-findpts bash -c "source scripts/env-sanya.sh
cargo build --release --features mpi,plot --bin find-boxes --bin autofocus-sharpness --bin fft-patch-looks --bin sharpness-report 2>&1 | tail -1
i=0
for p in \$(ls $o/map1/patches/patch-*.h5 | awk 'NR % 20 == 7'); do
  for w in 6 12; do
    target/release/find-boxes \$p $out/points/w\$w-\$(printf %03d \$i).h5 --width \$w --n 2 --window -45 45 -45 45 > /dev/null || true
  done
  i=\$((i+1))
done"
pts() { for f in "$out"/points/w$1-*.h5; do printf -- '--points %s ' "$f"; done; }
echo "$(ls "$out"/points/w6-*.h5 | wc -l) patches with boxes"
# Variants: name half_km step_km block_seconds lambda box_width ranks
variants=("w6-b30 3 0.06 30 1e-4 6 32" "w12-b30 6 0.09 30 1e-4 12 32" "w6-b15 3 0.06 15 1e-4 6 32")
for v in "${variants[@]}"; do set -- $v
  sbatch --parsable --ntasks=$7 --mem=80G -J claude-af-$1 -o "$out/af-$1.log" scripts/slurm-autofocus-points.sh $root "$out/phase-$1.h5" "$prior" \
    $(pts $6) --half-km $2 --step-km $3 --block-seconds $4 --lambda $5 --look-seconds 3600 $geo > /dev/null
done
while squeue -h -u "$USER" -o %j | grep -qE '^claude-af-w'; do sleep 60; done
for v in "${variants[@]}"; do set -- $v
  grep -E "regions|Hann looks|objective .*->|span|autofocus:" "$out/af-$1.log" | grep -v iteration | sed "s/^/$1: /"
  for L in 3600 1800; do
    sbatch --wait --ntasks=48 --mem=100G -J claude-ho-$1-$L -o "$out/ho-$1-$L.log" scripts/slurm-fft-batch.sh $root "$out/fine-$1-$L" "$fine/centres.h5" $law $geo \
      --phase "$out/phase-$1.h5" --cell-km 0.125 --sub 4 --look-seconds $L > /dev/null &
  done
done
wait
names=$(for k in $(seq 0 11); do printf 'patch-%05d ' $k; done)
srun -n1 -c2 --mem=8G -t 20 -J claude-sharp bash -c "source scripts/env-sanya.sh
for v in w6-b30 w12-b30 w6-b15; do for L in 3600 1800; do
  echo \"=== \$v vs current phase, \$L s looks\"; target/release/sharpness-report $fine/look-\$L $out/fine-\$v-\$L $names | tail -\$(( L == 3600 ? 9 : 17 ))
done; done"
echo DONE
