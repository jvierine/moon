#!/usr/bin/env bash
# Fine-cell (100 m, 24 km) patches at lunar pit (skylight) sites, map 1.0 geometry and phase,
# then LROC WAC on the same grid, a mean comparison and per-look frames.
# Usage (login node): scripts/pit-sites.sh OUT PHASE_H5
set -euo pipefail
out=${1:?}; phase=${2:?}
root=/gpfs/pub/data_other/juha/lunar-20261127
law=/gpfs/pub/data_other/juha/moon/20261127/claude-tycho/inputs/scattering-law.h5
geo=$root/sector-states.h5
wac=/gpfs/pub/data_other/juha/moon/20261127/lroc/Lunar_LRO_LROC-WAC_Mosaic_global_100m_June2013.tif
export PATH=/opt/slurm/slurm-22.05.11/bin:$PATH
mkdir -p "$out"
sites=("marius-hills-pit:Marius Hills pit:-56.738:14.100" "tranquillitatis-pit:Mare Tranquillitatis pit:33.222:8.336" "lacus-mortis-pit:Lacus Mortis pit:25.61:44.96")
for s in "${sites[@]}"; do
  IFS=: read -r n t lon lat <<< "$s"
  NO_RENDER=1 sbatch --wait -w node03 --ntasks=112 --mem=200G -J claude-pits -o "$out/$n.log" \
    scripts/slurm-fft-patch.sh $root "$out" "$n" "$lon" "$lat" $law \
    --cell-km 0.1 --sub 4 --time-offset -0.5 --delay-bias 8.3e-6 --phase "$phase" > /dev/null
  srun -n1 -c4 --mem=16G -t 20 -w node03 -J claude-pits bash -c "source scripts/env-sanya.sh
    target/release/lroc-patch $wac $out/$n.h5 $out/$n-lroc.h5
    target/release/plot-lroc-compare $out/$n.h5 $out/$n-lroc.h5 $out/$n-compare.png '$t'
    rm -rf $out/$n-frames; target/release/plot-patch-looks $out/$n.h5 $out/$n-frames '$t' --geometry $geo > /dev/null"
  echo "done $n"
done
