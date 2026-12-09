#!/usr/bin/env bash
#SBATCH --job-name=claude-md
#SBATCH --nodes=1
#SBATCH --ntasks=64
#SBATCH --mem=120G
#SBATCH --time=03:00:00
# Whole-disc unfocused delay-Doppler looks, then PNG frames and mp4s of the disc map and of the
# unmapped range-Doppler image, and of the Moon-fixed north/south hemisphere maps.
# Usage: sbatch -w NODE scripts/slurm-disc-looks.sh ROOT OUT_DIR [disc-looks options]
# Environment: RANGE_DB (display range, default "-6 6").
set -euo pipefail
root=${1:?}; out=${2:?}; shift 2
source scripts/env-sanya.sh
start=$(date +%s)
mpirun -launcher slurm -bind-to core -np "${SLURM_NTASKS:-64}" target/release/disc-looks "$root" "$out/looks" "$@"
echo "looks: $(( $(date +%s) - start )) s"
target/release/plot-disc-frames "$out/looks" "$out/frames" --range-db ${RANGE_DB:--6 6}
target/release/plot-range-doppler "$out/looks" "$out/rd"
target/release/plot-hemisphere-maps "$out/looks" "$out/hemi"
/opt/soft/source/ffmpeg-7.0.2-amd64-static/ffmpeg -hide_banner -loglevel error -y -framerate 6 -pattern_type glob -i "$out/frames/look-*.png" \
  -vf 'pad=ceil(iw/2)*2:ceil(ih/2)*2,format=yuv420p' -c:v libx264 -preset fast -crf 18 -movflags +faststart "$out/disc.mp4"
/opt/soft/source/ffmpeg-7.0.2-amd64-static/ffmpeg -hide_banner -loglevel error -y -framerate 6 -pattern_type glob -i "$out/rd/rd-*.png" \
  -vf 'pad=ceil(iw/2)*2:ceil(ih/2)*2,format=yuv420p' -c:v libx264 -preset fast -crf 18 -movflags +faststart "$out/range-doppler.mp4"
/opt/soft/source/ffmpeg-7.0.2-amd64-static/ffmpeg -hide_banner -loglevel error -y -framerate 6 -pattern_type glob -i "$out/hemi/hemi-*.png" \
  -vf 'pad=ceil(iw/2)*2:ceil(ih/2)*2,format=yuv420p' -c:v libx264 -preset fast -crf 18 -movflags +faststart "$out/hemispheres.mp4"
echo "DONE $(( $(date +%s) - start )) s"
