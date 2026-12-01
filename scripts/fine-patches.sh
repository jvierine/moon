#!/usr/bin/env bash
# 125 m output cells (30 km patches, 240 cells) at the four LROC test sites and the eight
# held-out TEC test centres, with the adopted geometry and a common carrier phase. The image
# samples are 31 m apart (--sub 4); a 30-minute look resolves roughly 37 m in slant range and
# 0.2-0.3 km in cross-range, so 125 m cells keep most of the cross-range detail that the 500 m
# map averages away. 60-minute looks halve the cross-range width but need a better phase.
# These patches are the test set for finer ionospheric phase estimates.
# Usage (login node): scripts/fine-patches.sh OUT PHASE_H5 [LOOK_SECONDS ...]
set -euo pipefail
out=${1:?}; phase=${2:?}; shift 2
looks=("$@"); [ ${#looks[@]} -gt 0 ] || looks=(1800 3600)
root=/gpfs/pub/data_other/juha/lunar-20261127
law=/gpfs/pub/data_other/juha/moon/20261127/claude-tycho/inputs/scattering-law.h5
geo="--time-offset -0.230 --delay-bias 6.43e-6"
export PATH=/opt/slurm/slurm-22.05.11/bin:$PATH
mkdir -p "$out"
# Tycho, Plato, Pythagoras, Sinus Iridum (mare floor with small craters), then the eight held-out TEC test centres.
sites="-11.36 -43.31 -9.38 51.62 -62.99 63.68 -31.5 44.1 -47.4 23.7 -38 8.1 -29.2 23.3 16 16.3 46.8 16.1 26.4 -11.4 61.1 -8.9 -13.1 26.7"
srun -n1 -c8 --mem=16G -t 30 -J claude-build bash -c "source scripts/env-sanya.sh
cargo build --release --features mpi,plot --bin make-centres --bin fft-patch-looks 2>&1 | tail -1
set -- $sites; a=''; while [ \$# -gt 0 ]; do a=\"\$a --site \$1 \$2\"; shift 2; done
target/release/make-centres $root $out/centres.h5 \$a"
for L in "${looks[@]}"; do
  sbatch --parsable --ntasks=64 --mem=120G -J claude-fine-$L -o "$out/look-$L.log" \
    scripts/slurm-fft-batch.sh $root "$out/look-$L" "$out/centres.h5" $law $geo \
    --phase "$phase" --cell-km 0.125 --sub 4 --look-seconds $L
done
