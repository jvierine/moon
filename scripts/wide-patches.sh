#!/usr/bin/env bash
# 120 km patches with 125 m cells (960 x 960) at Tycho, Plato, Pythagoras and Sinus Iridum,
# with the adopted geometry and PHASE, for 60- and 30-minute looks, then rendered.
# One 64-core job at a time (shared name, Slurm singleton); one patch per job keeps the NUFFT
# grids of a 120 km patch within memory.
# Usage (login node): scripts/wide-patches.sh OUT PHASE_H5 [LOOK_SECONDS ...]
set -euo pipefail
out=${1:?}; phase=${2:?}; shift 2
looks=("$@"); [ ${#looks[@]} -gt 0 ] || looks=(3600 1800)
root=/gpfs/pub/data_other/juha/lunar-20261127
law=/gpfs/pub/data_other/juha/moon/20261127/claude-tycho/inputs/scattering-law.h5
geo="--time-offset -0.230 --delay-bias 6.43e-6"
export PATH=/opt/slurm/slurm-22.05.11/bin:$PATH
mkdir -p "$out/centres" "$out/logs"
names=(tycho plato pythagoras sinus-iridum)
titles=("Tycho" "Plato" "Pythagoras" "Sinus Iridum")
sites=("-11.36 -43.31" "-9.38 51.62" "-62.99 63.68" "-31.5 44.1")
srun -n1 -c8 --mem=16G -t 30 -J claude-md bash -c "source scripts/env-sanya.sh
cargo build --release --features mpi,plot --bin make-centres --bin fft-patch-looks --bin plot-patch-looks --bin plot-patch-mean 2>&1 | tail -1"
for k in 0 1 2 3; do
  srun -n1 -c1 --mem=4G -t 10 -J claude-md bash -c "source scripts/env-sanya.sh; target/release/make-centres $root $out/centres/${names[$k]}.h5 --site ${sites[$k]} > /dev/null"
done
for L in "${looks[@]}"; do for k in 0 1 2 3; do
  sbatch --parsable --ntasks=64 --mem=160G --dependency=singleton -J claude-md -o "$out/logs/${names[$k]}-$L.log" \
    scripts/slurm-fft-batch.sh $root "$out/${names[$k]}-$L" "$out/centres/${names[$k]}.h5" $law $geo \
    --phase "$phase" --cell-km 0.125 --cells 960 --sub 4 --look-seconds $L > /dev/null
done; done
while squeue -h -u "$USER" -o %j | grep -qx 'claude-md'; do sleep 30; done
srun -n1 -c4 --mem=32G -t 60 -J claude-md bash -c "source scripts/env-sanya.sh
for L in ${looks[*]}; do for k in 0 1 2 3; do
  n=(${names[*]}); t=(\"Tycho\" \"Plato\" \"Pythagoras\" \"Sinus Iridum\")
  target/release/plot-patch-looks $out/\${n[\$k]}-\$L/patch-00000.h5 $out/plots/\${n[\$k]}-\$L \"\${t[\$k]}\" --geometry $root/sector-states.h5 > /dev/null
  target/release/plot-patch-mean $out/plots/mean-\${n[\$k]}-\$L $out/\${n[\$k]}-\$L/patch-00000.h5 > /dev/null
done; done"
echo DONE
