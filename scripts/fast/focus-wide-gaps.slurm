#!/bin/bash
#SBATCH -J FAST-gap
#SBATCH -p node
#SBATCH -N1
#SBATCH -n32
#SBATCH --mem=48G
#SBATCH -t 01:00:00
set -euo pipefail
: "${GAP_WORK:?}" "${FAST_ROOT:?}" "${MOON_BIN:?}"
export LD_LIBRARY_PATH=$MOON_BIN:/opt/soft/Anaconda3/lib OMP_NUM_THREADS=1 LOLA_DEM_DIR=$FAST_ROOT/dem
read -r file pol < <(sed -n "$((SLURM_ARRAY_TASK_ID+1))p" "$GAP_WORK/tasks.txt")
name=${file%-*}
if [[ $name == south ]]; then
  day=20221020
  start=0
  end=6400
  bias=-2.23e-6
  phase=outline-phase.h5
else
  day=20221018
  read -r _ start end < <(awk -v n="$name" '$1==n' "$GAP_WORK/windows.txt")
  bias=$(awk -v n="$name" '$1==n{print $2}' "$GAP_WORK/delay-bias-20221018.txt")
  phase=reg-phase-s1.h5
fi
root=$FAST_ROOT/continuous-v1/$day
out=$GAP_WORK/patches/$name/$pol
mkdir -p "$out"
echo "Starting $file $pol on $(hostname) with $SLURM_NTASKS MPI ranks"
"$MOON_BIN/mpiexec.hydra" -launcher fork -n "$SLURM_NTASKS" "$MOON_BIN/fft-patch-looks-27f9375" "$root" --centres "$GAP_WORK/centres/$file.h5" --out "$out" --law "$GAP_WORK/law-$day.h5" --phase "$FAST_ROOT/root-$day/$phase" --window "$start" "$end" --look-seconds "$((end-start))" --cell-km 1 --cells 128 --sub 2 --echo-dataset "${pol}_echo" --delay-bias "$bias"
