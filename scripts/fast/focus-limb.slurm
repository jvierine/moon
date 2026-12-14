#!/bin/bash
#SBATCH -J FAST-edge
#SBATCH -p node
#SBATCH -N1
#SBATCH -n32
#SBATCH --mem=120G
#SBATCH -t 04:00:00
#SBATCH --array=0-15%4
set -euo pipefail
: "${FAST_ROOT:?}" "${MOON_BIN:?}" "${FAST_WORK:?}" "${RECORD:?}"
export LD_LIBRARY_PATH="$MOON_BIN:/opt/soft/Anaconda3/lib:${LD_LIBRARY_PATH:-}"
export OMP_NUM_THREADS=1 LOLA_DEM_DIR="$FAST_ROOT/dem"
id=${SLURM_ARRAY_TASK_ID:?}
(( id >= 0 && id < 16 ))
printf -v chunk 'south-%03d' "$((30 + id/2))"
pol=oc
if ((id%2)); then pol=sc; fi
out=$FAST_WORK/patches/south/$pol
mkdir -p "$out"
"$MOON_BIN/mpiexec.hydra" -launcher fork -n "$SLURM_NTASKS" \
  "${FAST_FOCUSER:-$MOON_BIN/fft-patch-looks}" "$FAST_ROOT/continuous-v1/20221020" \
  --centres "$RECORD/gap/centres/$chunk.h5" --out "$out" \
  --law "$RECORD/gap/law-20221020.h5" --phase "$FAST_ROOT/root-20221020/outline-phase.h5" \
  --window 0 6400 --look-seconds 6400 --cell-km 0.25 --cells 512 --sub 4 \
  --patch-batch 2 --echo-dataset "${pol}_echo" --delay-bias -2.23e-6
