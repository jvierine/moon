#!/usr/bin/env bash
#SBATCH --job-name=moon-autofocus-points
#SBATCH --nodes=1
#SBATCH --ntasks=24
#SBATCH --mem=220G
#SBATCH --time=04:00:00
# Sharpness autofocus on small boxes around point targets.
# Usage: sbatch scripts/slurm-autofocus-points.sh ROOT OUT_H5 PRIOR_PHASE_H5 [autofocus options]
set -euo pipefail
root=${1:?}; out=${2:?}; prior=${3:?}; shift 3
source scripts/env-sanya.sh
export LOLA_DEM_DIR=${LOLA_DEM_DIR:-/gpfs/pub/data_other/juha/moon/20261127/dem}
(cd "$LOLA_DEM_DIR" && sha256sum -c --quiet ldem_64.sha256)
start=$(date +%s)
mpirun -launcher slurm -bind-to core -np "${SLURM_NTASKS:-24}" \
  target/release/autofocus-sharpness "$root" "$out" --phase "$prior" "$@"
echo "autofocus: $(( $(date +%s) - start )) s"
