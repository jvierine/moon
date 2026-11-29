#!/usr/bin/env bash
#SBATCH --job-name=moon-lola-patch
#SBATCH --nodes=1
#SBATCH --ntasks=128
#SBATCH --mem=220G
#SBATCH --time=01:00:00
set -euo pipefail

root=${1:?pass the lunar observation root}
incidence=${2:-45}
azimuth=${3:-0}
source scripts/env-sanya.sh

test "$(wc -c < "$root/dem/ldem_64.img")" = 530841600
test -s "$root/dem/ldem_64.lbl"
tag=$(printf 'incidence-%02d-azimuth-%+03d' "$incidence" "$azimuth")
for model in sphere dem; do
  args=()
  if [[ $model == dem ]]; then args+=(--dem); fi
  dest="$root/regions-1h-fine-$model/$tag"
  if [[ $model == dem || ! -s "$dest/patches.h5" ]]; then
    mpirun -launcher slurm -bind-to core -np "${SLURM_NTASKS:-128}" \
      target/release/focus-regions "$root" "$incidence" "$azimuth" --hour --fine "${args[@]}"
  fi
  target/release/plot-regions "$dest"
done
