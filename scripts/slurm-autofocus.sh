#!/usr/bin/env bash
#SBATCH --job-name=moon-autofocus
#SBATCH --nodes=1
#SBATCH --ntasks=32
#SBATCH --mem=200G
#SBATCH --time=04:00:00
# Common-phase sharpness autofocus over structured regions of several sites.
# Usage: sbatch scripts/slurm-autofocus.sh ROOT OUT_H5 PRIOR_PHASE_H5 [autofocus options]
set -euo pipefail
root=${1:?product root}
out=${2:?output phase file}
prior=${3:?prior phase file}
shift 3
source scripts/env-sanya.sh
export LOLA_DEM_DIR=${LOLA_DEM_DIR:-/gpfs/pub/data_other/juha/moon/20261127/dem}
(cd "$LOLA_DEM_DIR" && sha256sum -c --quiet ldem_64.sha256)
start=$(date +%s)
mpirun -launcher slurm -bind-to core -np "${SLURM_NTASKS:-32}" \
  target/release/autofocus-sharpness "$root" "$out" --phase "$prior" \
  --region -11.36 -43.31 -4 0 --region -11.36 -43.31 -15 -33 \
  --region -9.38 51.62 -20 45 --region -9.38 51.62 0 0 \
  --region -62.99 63.68 5 -15 "$@"
echo "autofocus: $(( $(date +%s) - start )) s"
