#!/usr/bin/env bash
# Windowed feature tracking at many sites imaged with one common phase, then a median
# common-phase increment and per-site residuals.
# Usage: scripts/feature-drift.sh OUT_PHASE BASE_PHASE WINDOW_KM PATCH_H5...
set -euo pipefail
out=${1:?output phase}
base=${2:?phase used for the images}
w=${3:?half window km}
shift 3
export PATH=/opt/slurm/slurm-22.05.11/bin:$PATH
drifts=()
for p in "$@"; do drifts+=("${p%.h5}.drift.h5"); done
srun -n1 -c4 --mem=8G -t 30 -J claude-drift bash -c "
source scripts/env-sanya.sh
for p in $*; do
  echo == \$(basename \$p .h5)
  target/release/look-drift \$p \${p%.h5}.drift.h5 --window -$w $w -$w $w | awk '{printf \"%s %s %s %s\\n\", \$1, \$2, \$8, \$9}' | column -t
done
target/release/phase-from-drift $out --median --base $base ${drifts[*]}
"
