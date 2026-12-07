#!/usr/bin/env bash
# One tec-pipeline analysis step (inside an allocation): LROC cutouts (cached per patch), per-look
# LROC registration, bias-model check, relative look-to-look shifts and the LROC TEC fit.
# Usage: scripts/tec-pipeline-analyse.sh ROOT OUT ITER_DIR PHASE_H5
set -euo pipefail
root=${1:?}; out=${2:?}; it=${3:?}; phase=${4:?}
source scripts/env-sanya.sh
wac=/gpfs/pub/data_other/juha/moon/20261127/lroc/Lunar_LRO_LROC-WAC_Mosaic_global_100m_June2013.tif
# Search +- MAX_SHIFT cells (default 48); registrations at the limit are dropped. CELL_KM is the
# patch cell size (default 0.125 km).
ms=${MAX_SHIFT:-48}
mkdir -p "$it/shifts"
export out it wac ms
ls "$it"/disk/patch-*.h5 | xargs -P "${SLURM_CPUS_PER_TASK:-8}" -I{} bash -c '
  p={}; n=$(basename "$p" .h5)
  [ -f "$out/lroc/$n.h5" ] || target/release/lroc-patch "$wac" "$p" "$out/lroc/$n.h5" > /dev/null
  target/release/register-lroc "$p" "$out/lroc/$n.h5" "$it/shifts/$n.h5" --max-shift "$ms" > "$it/shifts/$n.txt"'
pairs=()
for p in "$it"/disk/patch-*.h5; do pairs+=("$p=$it/shifts/$(basename "$p")"); done
target/release/fit-bias-model "$root" "${pairs[@]}" > "$it/bias-model.txt" || echo "bias model failed" >> "$it/bias-model.txt"
target/release/map-drift measure "$it/relative.h5" "$root/sector-states.h5" "$it"/disk/patch-*.h5 > "$it/logs/measure.txt"
target/release/map-drift fit-lroc "$it/next-phase.h5" "$phase" "${pairs[@]}" --knot-s "${KNOT_S:-900}" --lambda "${LAMBDA:-1e-5}" \
  --min-ncc "${MIN_NCC:-0.1}" --max-shift-km "$(echo "($ms - 0.5) * ${CELL_KM:-0.125}" | bc -l)" > "$it/fit.txt"
