#!/usr/bin/env bash
#SBATCH --job-name=moon-fft-batch
#SBATCH --nodes=1
#SBATCH --ntasks=32
#SBATCH --mem=230G
#SBATCH --time=06:00:00
# Several NUFFT patches per pass over the echoes (no rendering).
# Usage: sbatch scripts/slurm-fft-batch.sh ROOT OUT CENTRES_H5 LAW [fft-patch-looks options]
set -euo pipefail
root=${1:?}; out=${2:?}; centres=${3:?}; law=${4:?}; shift 4
source scripts/env-sanya.sh
export LOLA_DEM_DIR=${LOLA_DEM_DIR:-/gpfs/pub/data_other/juha/moon/20261127/dem}
(cd "$LOLA_DEM_DIR" && sha256sum -c --quiet ldem_64.sha256)
mkdir -p "$out"
start=$(date +%s)
mpirun -launcher slurm -bind-to core -np "${SLURM_NTASKS:-32}" \
  target/release/fft-patch-looks "$root" --centres "$centres" --law "$law" --out "$out" "$@"
echo "batch $(basename "$centres"): $(( $(date +%s) - start )) s"
