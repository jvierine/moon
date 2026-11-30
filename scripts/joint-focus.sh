#!/usr/bin/env bash
# Joint common-phase autofocus on point targets from many sites, scored on held-out sites.
# Usage (login node): scripts/joint-focus.sh OUT PRIOR_PHASE_H5 LAMBDA
set -euo pipefail
out=${1:?}; prior=${2:?}; lambda=${3:?}
o=/gpfs/pub/data_other/juha/moon/20261127/claude-fft
root=/gpfs/pub/data_other/juha/lunar-20261127
law=/gpfs/pub/data_other/juha/moon/20261127/claude-tycho/inputs/scattering-law.h5
export PATH=/opt/slurm/slurm-22.05.11/bin:$PATH
# Wait for the strip and the held-out test imaging.
while squeue -h -u "$USER" -n claude-strip1,claude-strip2,claude-tec-region,claude-tec-points | grep -q .; do sleep 30; done
mkdir -p "$out/points"
products=($o/features-af1/*[a-z].h5 $o/strip/pass1/*.h5 $o/strip/pass2/*.h5 $o/corrected/final/tycho.h5 $o/corrected/final/plato.h5 $o/corrected/final/pythagoras.h5 $o/corrected/final/schiller-zucchius.h5)
srun -n1 -c8 --mem=16G -t 60 -J claude-findpts bash -c "source scripts/env-sanya.sh
cargo build --release --features mpi --bin find-points --bin autofocus-sharpness --bin fft-patch-looks --bin sharpness-report 2>&1 | tail -1
i=0
for p in ${products[*]}; do
  case \$p in *.drift.h5|*-lroc.h5|*-shifts.h5|*-points.h5) continue;; esac
  target/release/find-points \$p $out/points/site-\$i.h5 --n 3 --window -45 45 -45 45 --min-db 4 | head -1
  i=\$((i+1))
done"
args=()
for f in "$out"/points/site-*.h5; do args+=(--points "$f"); done
echo "${#args[@]} point files (x2 args)"
sbatch --wait -J claude-afjoint -o "$out/autofocus.log" scripts/slurm-autofocus-points.sh $root "$out/phase.h5" "$prior" \
  "${args[@]}" --half-km 0.75 --step-km 0.03 --lambda "$lambda" --time-offset -0.5 --delay-bias 8.3e-6 > /dev/null
grep -E "regions|objective|span|autofocus:" "$out/autofocus.log" | grep -v iteration
sbatch --wait --ntasks=128 --mem=240G -J claude-tec-joint -o "$out/heldout.log" scripts/slurm-fft-batch.sh $root "$out/heldout" $o/tec-test/centres.h5 $law \
  --time-offset -0.5 --delay-bias 8.3e-6 --phase "$out/phase.h5" > /dev/null
names="patch-00000 patch-00001 patch-00002 patch-00003 patch-00004 patch-00005 patch-00006 patch-00007"
srun -n1 -c2 --mem=8G -t 20 -J claude-sharp bash -c "source scripts/env-sanya.sh
echo '=== joint vs region-contrast'; target/release/sharpness-report $o/tec-test/region $out/heldout $names | tail -17
echo '=== joint vs point-target'; target/release/sharpness-report $o/tec-test/points $out/heldout $names | tail -17"
echo DONE
