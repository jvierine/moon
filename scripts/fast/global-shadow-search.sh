#!/usr/bin/env bash
# Search all global LOLA elevation samples for direct modern sunlight.
set -euo pipefail
out=${1:?output directory}
kernels=${2:?DE440 and lunar orientation kernel directory}
lib=${3:?CSPICE shared library}
bin=${MOON_BIN:-target/release}
mkdir -p "$out"
base=https://pds-geosciences.wustl.edu/lro/lro-l-lola-3-rdr-v1/lrolol_1xxx/data/lola_gdr/cylindrical/img
for ext in lbl img; do
  if [[ ! -f "$out/ldem_64.$ext" ]]; then
    curl -fsSL --retry 3 "$base/ldem_64.$ext" -o "$out/ldem_64.$ext.part"
    mv "$out/ldem_64.$ext.part" "$out/ldem_64.$ext"
  fi
done
[[ $(wc -c < "$out/ldem_64.img") -eq 530841600 ]]
run_stage() {
  local product=$1
  shift
  [[ -f "$product" ]] && return 0
  local staging
  staging=$(mktemp -d "$out/.shadow.XXXXXXXX")
  if "$@" "$staging/result.h5"; then
    mv "$staging/result.h5" "$product"
    rmdir "$staging"
  else
    return 1
  fi
}
run_stage "$out/noon.h5" "$bin/lunar-noon-visibility" "$out/ldem_64.img"
run_stage "$out/witness.h5" "$bin/lunar-sun-witness" "$out/ldem_64.img" "$out/noon.h5" "$kernels" "$lib"
refine() {
  "$bin/lunar-sun-witness" "$out/ldem_64.img" "$out/noon.h5" "$kernels" "$lib" "$1" "$out/witness.h5"
}
run_stage "$out/witness-20yr.h5" refine
run_stage "$out/cert-20yr.h5" "$bin/lunar-shadow-bound" "$out/ldem_64.img" "$out/witness-20yr.h5"
