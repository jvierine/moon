#!/usr/bin/env bash
# Opposite-hemisphere leakage removal on test patches: for each patch, the box its mirror points
# sweep through is mapped from the finished 125 m patches (plain look mean, no area correction),
# the leakage of every look is modelled from that map and removed (hemi-leak), and before /
# model / after images are written. One 16-core job per patch, one at a time.
# Usage (login node): scripts/leak-test.sh OUT PATCH_DIR PATCH_NUMBER...
set -euo pipefail
out=${1:?}; pdir=${2:?}; shift 2
geo=/gpfs/pub/data_other/juha/lunar-20261127/sector-states.h5
export PATH=/opt/slurm/slurm-22.05.11/bin:$PATH
mkdir -p "$out"
srun -n1 -c8 --mem=16G -t 30 -J claude-leak bash -c "source scripts/env-sanya.sh; cargo build --release --features plot --bin hemi-leak --bin mosaic 2>&1 | tail -1"
for k in "$@"; do
  p=$pdir/patch-$(printf %05d $k).h5
  srun -n1 -c16 --mem=48G -t 120 -J claude-leak bash -c "source scripts/env-sanya.sh
  set -- \$(target/release/hemi-leak $geo $p --bounds)
  echo \"patch $k: mirror region lon \$1..\$2 lat \$3..\$4\"
  target/release/mosaic $pdir $out/mirror-$k.h5 --ppd 240 --lon-range \$1 \$2 --lat-range \$3 \$4 --no-area | tail -1
  target/release/hemi-leak $geo $p $out/mirror-$k.h5 $out/patch-$(printf %05d $k).h5 --png $out/p$k"
done
echo DONE
