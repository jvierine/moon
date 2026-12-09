#!/usr/bin/env bash
#SBATCH --job-name=claude-md
#SBATCH --nodes=1
#SBATCH --ntasks=34
#SBATCH --mem=150G
#SBATCH --time=04:00:00
# Sector-focused looks (27 November sector method on echo shards), then hemisphere map frames
# and an mp4. Usage: sbatch -w NODE [--ntasks N] scripts/slurm-sector-looks.sh ROOT OUT_DIR [sector-looks options]
set -euo pipefail
root=${1:?}; out=${2:?}; shift 2
source scripts/env-sanya.sh
start=$(date +%s)
mpirun -launcher slurm -bind-to core -np "${SLURM_NTASKS:-34}" target/release/sector-looks "$root" "$out/looks" "$@"
echo "looks: $(( $(date +%s) - start )) s"
target/release/plot-hemisphere-maps "$out/looks" "$out/hemi" --sector-focus
/opt/soft/source/ffmpeg-7.0.2-amd64-static/ffmpeg -hide_banner -loglevel error -y -framerate 4 -pattern_type glob -i "$out/hemi/hemi-*.png" \
  -vf 'pad=ceil(iw/2)*2:ceil(ih/2)*2,format=yuv420p' -c:v libx264 -preset fast -crf 18 -movflags +faststart "$out/sector-hemispheres.mp4"
echo "DONE $(( $(date +%s) - start )) s"
