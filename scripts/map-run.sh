#!/usr/bin/env bash
# Moon map 1.0: every near-side patch (100 km spacing, incidence <= 89 deg all night) imaged in
# batches of 8 with the bias-corrected geometry and a common phase, as three parallel chains.
# Usage (login node): scripts/map-run.sh OUT PHASE_H5
set -euo pipefail
out=${1:?}; phase=${2:?}
root=/gpfs/pub/data_other/juha/lunar-20261127
law=/gpfs/pub/data_other/juha/moon/20261127/claude-tycho/inputs/scattering-law.h5
export PATH=/opt/slurm/slurm-22.05.11/bin:$PATH
mkdir -p "$out/centres" "$out/patches" "$out/logs"
per=8
srun -n1 -c4 --mem=8G -t 30 -J claude-centres bash -c "source scripts/env-sanya.sh
target/release/make-centres $root $out/centres/all.h5 --tile 100 --min-mu 0.0175
n=\$(target/release/make-centres $root /dev/null --tile 100 --min-mu 0.0175 2>/dev/null | grep -o '^[0-9]*')
for k in \$(seq 0 \$(( (n + $per - 1) / $per - 1 ))); do
  target/release/make-centres $root $out/centres/chunk-\$(printf %03d \$k).h5 --tile 100 --min-mu 0.0175 --first \$((k * $per)) --count $per > /dev/null
done"
nodes=(node01 node02 node03)
ranks=(128 128 96)
i=0
for f in "$out"/centres/chunk-*.h5; do
  c=$((i % 3))
  sbatch --parsable -w ${nodes[$c]} --ntasks=${ranks[$c]} --mem=220G --dependency=singleton -J claude-map-$c \
    -o "$out/logs/$(basename "$f" .h5).log" scripts/slurm-fft-batch.sh $root "$out/patches" "$f" $law \
    --time-offset -0.5 --delay-bias 8.3e-6 --phase "$phase" > /dev/null
  i=$((i + 1))
done
echo "submitted $i batches"
