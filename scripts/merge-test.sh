#!/usr/bin/env bash
# Validation of the 125 m merge on two regions before any full-map run: Tycho (away from the
# Doppler equator: seams and registration) and 42-55 E, 14-4 S (inside the Doppler-equator band:
# leakage handling). Each is merged four ways at 240 pixels per degree: plain mean of the looks,
# a 100 km Doppler-equator cut, leakage weights d^2/(d^2+L^2) with L = 100 km, and a 25 km cut plus
# those weights. Small single-process jobs.
# Usage (login node): scripts/merge-test.sh OUT PATCH_DIR
set -euo pipefail
out=${1:?}; pdir=${2:?}
geo=/gpfs/pub/data_other/juha/lunar-20261127/sector-states.h5
export PATH=/opt/slurm/slurm-22.05.11/bin:$PATH
mkdir -p "$out"
srun -n1 -c4 --mem=48G -t 120 -J claude-merge bash -c "source scripts/env-sanya.sh
cargo build --release --features mpi,plot --bin mosaic 2>&1 | tail -1
for r in 'tycho -16 -6 -47 -40' 'band -42 -55 -14 -4'; do set -- \$r
  name=\$1; lon='\$2 \$3'
  [ \$name = band ] && lon='42 55'
  [ \$name = tycho ] && lon='-16 -6'
  for v in 'plain' 'cut100 --min-sep 100 --min-looks 2' 'leak100 --leak-km 100 --min-looks 1' 'cut25leak100 --min-sep 25 --min-looks 2 --leak-km 100'; do set -- \$v
    tag=\$1; shift
    echo \"=== \$name \$tag\"
    target/release/mosaic $pdir $out/\$name-\$tag.h5 --ppd 240 --lon-range \$lon --lat-range \$( [ \$name = band ] && echo '-14 -4' || echo '-47 -40') --geometry $geo \$@ --png $out/\$name-\$tag.png
  done
done"
echo DONE
