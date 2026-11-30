#!/usr/bin/env bash
#SBATCH --job-name=moon-fft-patch
#SBATCH --nodes=1
#SBATCH --ntasks=64
#SBATCH --mem=120G
#SBATCH --time=02:00:00
# One centre-referenced NUFFT patch with 15 retained 30-minute looks, then frames and an MP4.
# Usage: sbatch [-w node] scripts/slurm-fft-patch.sh ROOT OUT NAME LON LAT LAW [fft-patch-looks options]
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
  target/release/fft-patch-looks "$root" --centre "$lon" "$lat" \
  --law "$law" --out "$out" --name "$name" "$@"
echo "image $name: $(( $(date +%s) - start )) s"
if [ -n "${NO_RENDER:-}" ]; then echo "done $name"; exit 0; fi
frames="$out/$name-frames"
rm -rf "$frames"
target/release/plot-patch-looks "$out/$name.h5" "$frames" "${PATCH_TITLE:-Patch}" --geometry "$root/sector-states.h5"
/opt/soft/source/ffmpeg-7.0.2-amd64-static/ffmpeg -loglevel error -y -framerate 2 \
  -i "$frames/look-%02d.png" -vf "pad=ceil(iw/2)*2:ceil(ih/2)*2" \
  -c:v libx264 -pix_fmt yuv420p -crf 16 "$out/$name.mp4"
echo "done $name"
