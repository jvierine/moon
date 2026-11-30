#!/usr/bin/env bash
# Iterative map-drift focusing with all sites contributing (no held-out sites).
# Each pass: image every site with short looks under the current common phase correction,
# measure the per-look drift, and add the mean Doppler increment to the correction.
# Finally image every site with 30-minute looks under the last correction, with videos.
# Usage (login node, runs sbatch --wait): scripts/focus-iterate.sh OUT FIRST_DIR BASE_PHASE PASSES
#   FIRST_DIR: an already imaged short-look pass made with BASE_PHASE (its jobs may be queued).
set -euo pipefail
out=${1:?output root}
first=${2:?first pass directory}
phase=${3:?phase used for the first pass}
passes=${4:?number of further passes}
root=/gpfs/pub/data_other/juha/lunar-20261127
law=/gpfs/pub/data_other/juha/moon/20261127/claude-tycho/inputs/scattering-law.h5
look=600
export PATH=/opt/slurm/slurm-22.05.11/bin:$PATH
sites=(
  "tycho Tycho -11.36 -43.31 64 0.5"
  "plato Plato -9.38 51.62 64 0.5"
  "pythagoras Pythagoras -62.99 63.68 64 0.5"
  "schiller-zucchius Schiller-Zucchius -44.7 -55.7 32 0.5"
)
while squeue -h -u "$USER" -n claude-fft-seq | grep -q .; do sleep 30; done
srun -n1 -c8 --mem=16G -t 20 -J claude-build bash -c "source scripts/env-sanya.sh; cargo build --release --features mpi,plot --bin fft-patch-looks --bin plot-patch-looks --bin look-drift --bin phase-from-drift 2>&1 | tail -1"
refine() { # dir base -> dir/phase.h5
  local dir=$1 base=$2 drifts=()
  for s in "${sites[@]}"; do set -- $s; drifts+=("$dir/drift-$1.h5"); done
  srun -n1 -c4 --mem=8G -t 20 -J claude-drift bash -c "source scripts/env-sanya.sh
    for s in ${sites[*]// /:}; do :; done
    for f in ${drifts[*]}; do n=\$(basename \$f .h5); n=\${n#drift-}; echo == \$n; target/release/look-drift $dir/\$n.h5 \$f | awk '{print \$1, \$2, \$6, \$8, \$9}'; done
    target/release/phase-from-drift $dir/phase.h5 --base $base ${drifts[*]} | tail -2"
}
refine "$first" "$phase"
phase=$first/phase.h5
for n in $(seq 2 $((passes + 1))); do
  dir=$out/short$n; mkdir -p "$dir"
  for s in "${sites[@]}"; do set -- $s
    NO_RENDER=1 sbatch --wait --ntasks=$5 --mem=200G -J claude-fft-iter -o "$dir/$1.log" \
      scripts/slurm-fft-patch.sh $root "$dir" $1 $3 $4 $law --phase "$phase" --look-seconds $look > /dev/null
  done
  refine "$dir" "$phase"
  phase=$dir/phase.h5
done
final=$out/final; mkdir -p "$final"
for s in "${sites[@]}" "schiller-zucchius-240km Schiller-Zucchius -44.7 -55.7 16 1.0"; do set -- $s
  PATCH_TITLE="$2" sbatch --wait --ntasks=$5 --mem=220G -J claude-fft-final -o "$final/$1.log" \
    scripts/slurm-fft-patch.sh $root "$final" $1 $3 $4 $law --phase "$phase" --cell-km $6 > /dev/null
done
echo "final phase $phase"
