#!/usr/bin/env bash
#SBATCH --job-name=claude-md
#SBATCH --nodes=1
#SBATCH --ntasks=64
#SBATCH --mem=60G
#SBATCH --time=01:00:00
# Per-experiment empirical scattering law from the decoded echo shards, then its plot.
# Usage: sbatch -w NODE scripts/slurm-native-law.sh ROOT REL_OUT_H5 PLOT_PNG [fit-native-law options]
# REL_OUT_H5 is relative to ROOT. Environment: COMPARE="LAW_H5 LABEL" overlays a second law.
set -euo pipefail
root=${1:?}; rel=${2:?}; png=${3:?}; shift 3
source scripts/env-sanya.sh
mkdir -p "$(dirname "$root/$rel")" "$(dirname "$png")"
start=$(date +%s)
mpirun -launcher slurm -bind-to core -np "${SLURM_NTASKS:-64}" target/release/fit-native-law "$root" --out "$rel" "$@"
echo "fit: $(( $(date +%s) - start )) s"
target/release/plot-native-law "$root/$rel" "$png" ${COMPARE:+--compare $COMPARE}
echo DONE
