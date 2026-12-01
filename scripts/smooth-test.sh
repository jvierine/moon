#!/usr/bin/env bash
# Is the short-period part of the focusing phase real? The phase is low-passed over several
# widths and the 12 fine test patches (125 m cells) are imaged with each, for 60- and 30-minute
# looks, and scored against the unsmoothed phase.
# Usage (login node): scripts/smooth-test.sh OUT PHASE_H5 FINE_DIR [WIDTH_S ...]
set -euo pipefail
out=${1:?}; phase=${2:?}; fine=${3:?}; shift 3
widths=("$@"); [ ${#widths[@]} -gt 0 ] || widths=(60 120 300 600)
root=/gpfs/pub/data_other/juha/lunar-20261127
law=/gpfs/pub/data_other/juha/moon/20261127/claude-tycho/inputs/scattering-law.h5
geo="--time-offset -0.230 --delay-bias 6.43e-6"
export PATH=/opt/slurm/slurm-22.05.11/bin:$PATH
mkdir -p "$out"
srun -n1 -c8 --mem=16G -t 30 -J claude-build bash -c "source scripts/env-sanya.sh
cargo build --release --features mpi,plot --bin smooth-phase --bin fft-patch-looks --bin sharpness-report 2>&1 | tail -1
for w in ${widths[*]}; do echo -n \"\$w s: \"; target/release/smooth-phase $phase $out/smooth-\$w.h5 \$w; done"
for w in "${widths[@]}"; do for L in 3600 1800; do
  sbatch --wait --ntasks=48 --mem=100G -J claude-sm-$w-$L -o "$out/sm-$w-$L.log" scripts/slurm-fft-batch.sh $root "$out/fine-$w-$L" "$fine/centres.h5" $law $geo \
    --phase "$out/smooth-$w.h5" --cell-km 0.125 --sub 4 --look-seconds $L > /dev/null &
done; done
wait
names=$(for k in $(seq 0 11); do printf 'patch-%05d ' $k; done)
srun -n1 -c2 --mem=8G -t 20 -J claude-sharp bash -c "source scripts/env-sanya.sh
for w in ${widths[*]}; do for L in 3600 1800; do
  echo \"=== smoothed \$w s vs unsmoothed, \$L s looks\"; target/release/sharpness-report $fine/look-\$L $out/fine-\$w-\$L $names | tail -\$(( L == 3600 ? 9 : 17 ))
done; done"
echo DONE
