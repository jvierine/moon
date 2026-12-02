#!/usr/bin/env bash
# Map-drift, stage 1: calibration and measurement.
# (a) Calibration: the 12 fine test patches imaged with PRIOR plus a known Doppler ramp
#     (-1 to +1 mHz over the night); against the same patches imaged with PRIOR (BASE_DIR),
#     the change of each look's Doppler-direction shift gives the sign and scale.
# (b) Disk-wide 125 m patches (30 km, 30-minute looks) on a TILE_KM grid imaged with PRIOR, and
#     their look-to-look shifts measured.
# Usage (login node): scripts/map-drift.sh OUT PRIOR_PHASE_H5 FINE_DIR BASE_DIR [TILE_KM]
set -euo pipefail
# Cluster etiquette: one 64-core job at a time on one node (jobs share one name and run as a
# Slurm singleton).
out=${1:?}; prior=${2:?}; fine=${3:?}; base=${4:?}; tile=${5:-400}
root=/gpfs/pub/data_other/juha/lunar-20261127
law=/gpfs/pub/data_other/juha/moon/20261127/claude-tycho/inputs/scattering-law.h5
geo="--time-offset -0.230 --delay-bias 6.43e-6"
img="--cell-km 0.125 --sub 4 --look-seconds 1800"
export PATH=/opt/slurm/slurm-22.05.11/bin:$PATH
repo=$(pwd)
mkdir -p "$out/centres" "$out/disk" "$out/logs"
t0=1795805519   # 18:51:59 UT, middle of the night
srun -n1 -c8 --mem=16G -t 30 -J claude-build bash -c "source scripts/env-sanya.sh
cargo build --release --features mpi,plot --bin map-drift --bin inject-phase --bin make-centres --bin fft-patch-looks 2>&1 | tail -1
target/release/inject-phase $prior $out/calib-phase.h5 --doppler-slope 1.389e-7 $t0
target/release/make-centres $root $out/centres/all.h5 --tile $tile --min-mu 0.0175
n=\$(target/release/make-centres $root /dev/null --tile $tile --min-mu 0.0175 2>/dev/null | grep -o '^[0-9]*')
for k in \$(seq 0 \$(( (n + 23) / 24 - 1 ))); do
  target/release/make-centres $root $out/centres/chunk-\$k.h5 --tile $tile --min-mu 0.0175 --first \$((k * 24)) --count 24 > /dev/null
done; echo \$n disk patches"
sbatch --parsable --ntasks=64 --mem=100G --dependency=singleton -J claude-md -o "$out/logs/calib.log" scripts/slurm-fft-batch.sh $root "$out/calib" "$fine/centres.h5" $law $geo --phase "$out/calib-phase.h5" $img > /dev/null
for f in "$out"/centres/chunk-*.h5; do
  sbatch --parsable --ntasks=64 --mem=120G --dependency=singleton -J claude-md -o "$out/logs/$(basename "$f" .h5).log" scripts/slurm-fft-batch.sh $root "$out/disk" "$f" $law $geo --phase "$prior" $img > /dev/null
done
while squeue -h -u "$USER" -o %j | grep -qE '^claude-md-'; do sleep 30; done
names=$(for k in $(seq 0 11); do printf 'patch-%05d.h5 ' $k; done)
srun -n1 -c4 --mem=16G -t 60 -J claude-md bash -c "source scripts/env-sanya.sh
cd $out
$repo/target/release/map-drift measure base.h5 $root/sector-states.h5 \$(for f in $names; do echo $base/\$f; done) > /dev/null
$repo/target/release/map-drift measure calib.h5 $root/sector-states.h5 \$(for f in $names; do echo calib/\$f; done) > /dev/null
$repo/target/release/map-drift calibrate base.h5 calib.h5 1.389e-7 $t0
$repo/target/release/map-drift measure disk.h5 $root/sector-states.h5 disk/patch-*.h5 > logs/measure-disk.txt
wc -l < logs/measure-disk.txt"
echo DONE
