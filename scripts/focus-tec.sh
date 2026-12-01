#!/usr/bin/env bash
# Ionospheric phase for focusing with the adopted geometry (time tag -0.23 s, delay +6.43 us,
# no Doppler offset). Starting from the slow joint TEC fit alone, a common-phase sharpness
# autofocus on point targets from map patches spread over the disk and the four test sites is
# run for several block lengths and smoothing weights; every result is scored on the eight
# held-out tec-test patches against the slow fit alone and against the previous phase.
# Usage (login node): scripts/focus-tec.sh OUT JOINT_H5 PREVIOUS_PHASE_H5
set -euo pipefail
out=${1:?}; joint=${2:?}; previous=${3:?}
o=/gpfs/pub/data_other/juha/moon/20261127/claude-fft
root=/gpfs/pub/data_other/juha/lunar-20261127
law=/gpfs/pub/data_other/juha/moon/20261127/claude-tycho/inputs/scattering-law.h5
geo="--time-offset -0.230 --delay-bias 6.43e-6"
export PATH=/opt/slurm/slurm-22.05.11/bin:$PATH
mkdir -p "$out/points"
srun -n1 -c8 --mem=16G -t 60 -J claude-findpts bash -c "source scripts/env-sanya.sh
cargo build --release --features mpi,plot --bin tec-phase --bin find-points --bin autofocus-sharpness --bin fft-patch-looks --bin sharpness-report 2>&1 | tail -1
target/release/tec-phase $joint $out/slow.h5 1795737600 --slow
i=0
for p in \$(ls $o/map1/patches/patch-*.h5 | awk 'NR % 78 == 1') $o/adopted/tycho.h5 $o/adopted/plato.h5 $o/adopted/pythagoras.h5 $o/adopted/schiller-zucchius.h5; do
  target/release/find-points \$p $out/points/site-\$(printf %02d \$i).h5 --n 3 --window -45 45 -45 45 --min-db 4 | head -1
  i=\$((i+1))
done"
args=()
for f in "$out"/points/site-*.h5; do args+=(--points "$f"); done
echo "$(( ${#args[@]} / 2 )) point files"
# Variants: name block_seconds lambda
variants=("b10-l1e-4 10 1e-4" "b10-l1e-3 10 1e-3" "b5-l1e-4 5 1e-4" "b20-l1e-5 20 1e-5")
for v in "${variants[@]}"; do set -- $v
  sbatch --parsable -J claude-af-$1 -o "$out/af-$1.log" scripts/slurm-autofocus-points.sh $root "$out/phase-$1.h5" "$out/slow.h5" \
    "${args[@]}" --half-km 0.75 --step-km 0.03 --block-seconds $2 --lambda $3 $geo > /dev/null
done
sbatch --wait --ntasks=128 --mem=240G -J claude-ho-slow -o "$out/ho-slow.log" scripts/slurm-fft-batch.sh $root "$out/heldout-slow" $o/tec-test/centres.h5 $law $geo --phase "$out/slow.h5" > /dev/null &
sbatch --wait --ntasks=128 --mem=240G -J claude-ho-prev -o "$out/ho-prev.log" scripts/slurm-fft-batch.sh $root "$out/heldout-prev" $o/tec-test/centres.h5 $law $geo --phase "$previous" > /dev/null &
while squeue -h -u "$USER" -o %j | grep -q '^claude-af-'; do sleep 60; done
for v in "${variants[@]}"; do set -- $v
  grep -E "regions|objective .*->|span|autofocus:" "$out/af-$1.log" | grep -v iteration | sed "s/^/$1: /"
  sbatch --wait --ntasks=128 --mem=240G -J claude-ho-$1 -o "$out/ho-$1.log" scripts/slurm-fft-batch.sh $root "$out/heldout-$1" $o/tec-test/centres.h5 $law $geo --phase "$out/phase-$1.h5" > /dev/null &
done
wait
names="patch-00000 patch-00001 patch-00002 patch-00003 patch-00004 patch-00005 patch-00006 patch-00007"
srun -n1 -c2 --mem=8G -t 20 -J claude-sharp bash -c "source scripts/env-sanya.sh
echo '=== previous phase vs slow fit alone'; target/release/sharpness-report $out/heldout-slow $out/heldout-prev $names | tail -17
for v in b10-l1e-4 b10-l1e-3 b5-l1e-4 b20-l1e-5; do
  echo \"=== \$v vs slow fit alone\"; target/release/sharpness-report $out/heldout-slow $out/heldout-\$v $names | tail -17
  echo \"=== \$v vs previous phase\"; target/release/sharpness-report $out/heldout-prev $out/heldout-\$v $names | tail -17
done"
echo DONE
