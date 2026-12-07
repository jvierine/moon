#!/usr/bin/env bash
#SBATCH --job-name=claude-edge
#SBATCH --nodes=1
#SBATCH --ntasks=8
#SBATCH --mem=60G
#SBATCH --time=03:00:00
# Leading-edge delay check of the geometry (time tag and delay bias) as a batch MPI job.
# Usage: sbatch scripts/slurm-leading-edge.sh ROOT OUT_H5 [leading-edge options]
set -euo pipefail
root=${1:?}; out=${2:?}; shift 2
source scripts/env-sanya.sh
export LOLA_DEM_DIR=${LOLA_DEM_DIR:-/gpfs/pub/data_other/juha/moon/20261127/dem}
mpirun -launcher slurm -bind-to core -np "${SLURM_NTASKS:-8}" target/release/leading-edge "$root" "$out" "$@"
