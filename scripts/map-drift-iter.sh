#!/usr/bin/env bash
# One map-drift iteration: image the disk patches (30-minute looks) and the 12 fine test patches
# (30- and 60-minute looks) with PHASE, measure the remaining look-to-look Doppler shifts and fit
# the next correction on top of PHASE.
# Usage (login node): scripts/map-drift-iter.sh OUT PHASE_H5 DISK_CENTRES_DIR FINE_DIR [MIN_QUALITY]
set -euo pipefail
# Cluster etiquette: one 64-core job at a time on one node (jobs share one name and run as a
# Slurm singleton).
out=${1:?}; phase=${2:?}; cdir=${3:?}; fine=${4:?}; minq=${5:-4}
root=/gpfs/pub/data_other/juha/lunar-20261127
law=/gpfs/pub/data_other/juha/moon/20261127/claude-tycho/inputs/scattering-law.h5
geo="--time-offset -0.230 --delay-bias 6.43e-6"
export PATH=/opt/slurm/slurm-22.05.11/bin:$PATH
repo=$(pwd)
mkdir -p "$out/logs"
srun -n1 -c8 --mem=16G -t 30 -J claude-build bash -c "source scripts/env-sanya.sh; cargo build --release --features mpi,plot --bin map-drift --bin fft-patch-looks --bin sharpness-report --bin plot-patch-looks --bin plot-patch-mean 2>&1 | tail -1"
for f in "$cdir"/chunk-*.h5; do
  sbatch --parsable --ntasks=64 --mem=120G --dependency=singleton -J claude-md -o "$out/logs/$(basename "$f" .h5).log" scripts/slurm-fft-batch.sh $root "$out/disk" "$f" $law $geo \
    --phase "$phase" --cell-km 0.125 --sub 4 --look-seconds 1800 > /dev/null
done
for L in 1800 3600; do
  sbatch --parsable --ntasks=64 --mem=100G --dependency=singleton -J claude-md -o "$out/logs/fine-$L.log" scripts/slurm-fft-batch.sh $root "$out/fine-$L" "$fine/centres.h5" $law $geo \
    --phase "$phase" --cell-km 0.125 --sub 4 --look-seconds $L > /dev/null
done
while squeue -h -u "$USER" -o %j | grep -qE '^claude-md-'; do sleep 30; done
srun -n1 -c4 --mem=16G -t 60 -J claude-md bash -c "source scripts/env-sanya.sh
cd $out
$repo/target/release/map-drift measure disk.h5 $root/sector-states.h5 disk/patch-*.h5 > logs/measure-disk.txt
$repo/target/release/map-drift measure fine.h5 $root/sector-states.h5 fine-1800/patch-*.h5
$repo/target/release/map-drift fit next-phase.h5 $phase 1 disk.h5 --min-quality $minq --knot-s 900 --lambda 1e-5"
echo DONE
