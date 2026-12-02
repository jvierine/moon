#!/usr/bin/env bash
# Near-side map at 125 m: every map-1 patch centre (100 km spacing, incidence <= 89 deg all
# night) imaged as a 120 km patch with 960 x 960 cells of 125 m and 30-minute looks (15 looks,
# so that looks ambiguous near the Doppler equator can be dropped when the map is combined),
# with the adopted geometry and PHASE. 8 patches per pass over the echoes (16 exceeded 100 GB); one 64-core job at a
# time (shared name, Slurm singleton). Patches already written are skipped, so the run resumes.
# Usage (login node): scripts/map125.sh OUT PHASE_H5
set -euo pipefail
out=${1:?}; phase=${2:?}
root=/gpfs/pub/data_other/juha/lunar-20261127
law=/gpfs/pub/data_other/juha/moon/20261127/claude-tycho/inputs/scattering-law.h5
export PATH=/opt/slurm/slurm-22.05.11/bin:$PATH
mkdir -p "$out/centres" "$out/patches" "$out/logs"
per=8
srun -n1 -c4 --mem=8G -t 30 -J claude-md bash -c "source scripts/env-sanya.sh
cargo build --release --features mpi,plot --bin make-centres --bin fft-patch-looks 2>&1 | tail -1
n=\$(target/release/make-centres $root /dev/null --tile 100 --min-mu 0.0175 2>/dev/null | grep -o '^[0-9]*')
for k in \$(seq 0 \$(( (n + $per - 1) / $per - 1 ))); do
  target/release/make-centres $root $out/centres/chunk-\$(printf %03d \$k).h5 --tile 100 --min-mu 0.0175 --first \$((k * $per)) --count $per > /dev/null
done; echo \$n patches"
for f in "$out"/centres/chunk-*.h5; do
  sbatch --parsable --nodes=1 --ntasks=64 --mem=100G --time=03:00:00 --dependency=singleton -J claude-md -o "$out/logs/$(basename "$f" .h5).log" \
    scripts/slurm-fft-batch.sh $root "$out/patches" "$f" $law --time-offset -0.230 --delay-bias 6.43e-6 \
    --phase "$phase" --cell-km 0.125 --cells 960 --sub 4 --look-seconds 3600 > /dev/null
done
echo "submitted $(ls "$out"/centres/chunk-*.h5 | wc -l) jobs"
