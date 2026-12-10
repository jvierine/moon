#!/usr/bin/env bash
# Standard slant-TEC estimation for one lunar radar experiment (any carrier, bandwidth or IPP).
# Each iteration images disk-wide 30 km patches (125 m cells, 30-minute Hann looks) on a TILE_KM
# grid with the current phase, registers every look of every patch to the LROC WAC mosaic
# (absolute per-look shifts against a fixed external reference), fits the time-tag/delay/Doppler
# bias model as a geometry check, measures the look-to-look shifts as a relative check, and fits
# a smooth added Doppler to the per-look median LROC Doppler error. The integrated phase is added
# to the current phase for the next iteration.
# Usage (login node, from the repository): scripts/tec-pipeline.sh ROOT OUT PRIOR_PHASE_H5 ITERATIONS
#   [extra fft-patch-looks options, e.g. --pulse-mask MASK_H5]
# Environment: SITES (directory of select-sites chunk-*.h5; default a TILE_KM grid from
#   make-centres), TILE_KM (400), CELL_KM (0.125), CELLS (240), LOOK_S (1800), SUB (4 fine samples
#   per cell; 2 halves memory for coarse stages), MAX_SHIFT (48 cells),
#   GEO (geometry options; default the 27 November calibration), NODE (node02), KNOT_S (900),
#   MIN_NCC (0.1), LAMBDA (1e-5), LAW (scattering law H5; default the 27 November law).
# Cluster etiquette: one 64-core job at a time (Slurm singleton named claude-md).
set -euo pipefail
root=${1:?experiment root}; out=${2:?output directory}; phase=${3:?prior phase}; iters=${4:?iterations}; shift 4
extra=("$@")
tile=${TILE_KM:-400}; geo=${GEO:---time-offset -0.230 --delay-bias 6.43e-6}; node=${NODE:-node02}
law=${LAW:-/gpfs/pub/data_other/juha/moon/20261127/claude-tycho/inputs/scattering-law.h5}
export PATH=/opt/slurm/slurm-22.05.11/bin:$PATH
cell=${CELL_KM:-0.125}; cells=${CELLS:-240}; look=${LOOK_S:-1800}; sub=${SUB:-4}
export CELL_KM=$cell
mkdir -p "$out/centres" "$out/lroc"
if [ -n "${SITES:-}" ] && [ ! -f "$out/centres/chunk-0.h5" ]; then cp "$SITES"/chunk-*.h5 "$out/centres/"; fi
srun -w "$node" -n1 -c8 --mem=16G -t 60 -J claude-build bash -c "source scripts/env-sanya.sh
cargo build --release --features mpi,plot --bin fft-patch-looks --bin make-centres --bin lroc-patch --bin register-lroc --bin map-drift --bin fit-bias-model 2>&1 | tail -1
if [ ! -f $out/centres/chunk-0.h5 ]; then
  n=\$(target/release/make-centres $root $out/centres/all.h5 --tile $tile --min-mu 0.0175 | grep -o '^[0-9]*' | head -1)
  for k in \$(seq 0 \$(( (n + 23) / 24 - 1 ))); do
    target/release/make-centres $root $out/centres/chunk-\$k.h5 --tile $tile --min-mu 0.0175 --first \$((k * 24)) --count 24 > /dev/null
  done
  echo \$n disk patches
fi" < /dev/null
for i in $(seq 1 "$iters"); do
  it=$out/iter-$i; mkdir -p "$it/logs"
  if [ ! -f "$it/next-phase.h5" ]; then
    for f in "$out"/centres/chunk-*.h5; do
      sbatch --wait -w "$node" --ntasks=64 --mem=200G --time=03:00:00 --dependency=singleton -J claude-md -o "$it/logs/$(basename "$f" .h5).log" \
        scripts/slurm-fft-batch.sh "$root" "$it/disk" "$f" "$law" $geo --phase "$phase" "${extra[@]}" --cell-km "$cell" --cells "$cells" --sub "$sub" --look-seconds "$look" > /dev/null
      tail -1 "$it/logs/$(basename "$f" .h5).log"
    done
    srun -w "$node" -n1 -c16 --mem=60G -t 180 -J claude-lroc scripts/tec-pipeline-analyse.sh "$root" "$out" "$it" "$phase" < /dev/null
  fi
  echo "== iteration $i"; grep -E "patches per look|added phase span" "$it/fit.txt"
  phase=$it/next-phase.h5
done
echo DONE
