#!/usr/bin/env bash
#SBATCH -J FAST-focus
#SBATCH -p node
#SBATCH -N1
#SBATCH -n12
#SBATCH --mem=120G
#SBATCH -t 04:00:00
set -euo pipefail
: "${FAST_ROOT:?}" "${MOON_BIN:?}" "${RECORD:?}" "${FAST_WORK:?}"
read -r day dwell pol chunk < <(sed -n "$((${SLURM_ARRAY_TASK_ID:?}+1))p" "$RECORD/focus.txt")
case "$day" in
  20221020) start=0; end=6400; bias=-2.23e-6; phase=outline-phase.h5 ;;
  20221018)
    read -r _ start end < <(awk -v n="$dwell" '$1==n' "$RECORD/centres/20221018-one/windows.txt")
    bias=$(awk -v n="$dwell" '$1==n{print $2}' "$RECORD/delay-bias-20221018.txt")
    phase=reg-phase-s1.h5 ;;
  *) exit 2 ;;
esac
ref=$RECORD/root-$day
root=$FAST_ROOT/root-$day
cmp "$ref/sector-states.h5" "$root/sector-states.h5"
out=$FAST_WORK/$day/$pol/$dwell
mkdir -p "$out"
export LOLA_DEM_DIR="$FAST_ROOT/dem" OMP_NUM_THREADS=1
export LD_LIBRARY_PATH="$MOON_BIN:/opt/soft/Anaconda3/lib:${LD_LIBRARY_PATH:-}"
echo "$(date -u) $chunk $pol $start $end $bias"
"${MPIEXEC:-$MOON_BIN/mpiexec.hydra}" -launcher fork -n "${SLURM_NTASKS:?}" \
  "$MOON_BIN/fft-patch-looks" "$root" --centres "$RECORD/$chunk" --out "$out" \
  --law "$ref/scattering-law.h5" --phase "$ref/$phase" --window "$start" "$end" \
  --look-seconds "$((end-start))" --cell-km 0.25 --cells 400 --sub 4 \
  --echo-dataset "${pol}_echo" --delay-bias "${bias:?}" --patch-batch 2
echo "$(date -u) finished $chunk $pol"
