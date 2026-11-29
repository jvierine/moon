#!/usr/bin/env bash
#SBATCH --job-name=moon-patch-looks
#SBATCH --nodes=1
#SBATCH --ntasks=64
#SBATCH --mem=140G
#SBATCH --time=04:00:00
# One centred patch with 15 retained 30-minute looks, then per-look frames and an MP4.
# 64 ranks read exactly two of the 128 one-gigabyte echo shards each; 96 ranks are no faster.
# Usage: sbatch [-w node] scripts/slurm-patch-looks.sh ROOT OUT NAME LON LAT LAW [--sphere]
set -euo pipefail
root=${1:?product root}
out=${2:?output directory}
name=${3:?patch name}
lon=${4:?centre longitude deg east}
lat=${5:?centre latitude deg}
law=${6:?scattering law HDF5}
shift 6
source scripts/env-sanya.sh
export LOLA_DEM_DIR=${LOLA_DEM_DIR:-/gpfs/pub/data_other/juha/moon/20261127/dem}
(cd "$LOLA_DEM_DIR" && sha256sum -c --quiet ldem_64.sha256)
mkdir -p "$out"
start=$(date +%s)
mpirun -launcher slurm -bind-to core -np "${SLURM_NTASKS:-64}" \
  target/release/focus-patch-looks "$root" --centre "$lon" "$lat" \
  --law "$law" --out "$out" --name "$name" "$@"
echo "focus $name: $(( $(date +%s) - start )) s"
frames="$out/$name-frames"
target/release/plot-patch-looks "$out/$name.h5" "$frames" "${PATCH_TITLE:-Tycho}" --geometry "$root/sector-states.h5"
/opt/soft/source/ffmpeg-7.0.2-amd64-static/ffmpeg -loglevel error -y -framerate 2 \
  -i "$frames/look-%02d.png" -vf "pad=ceil(iw/2)*2:ceil(ih/2)*2" \
  -c:v libx264 -pix_fmt yuv420p -crf 16 "$out/$name.mp4"
echo "done $name"
