#!/usr/bin/env bash
# Rebuild the October FAST globe from the registered per-dwell power checkpoint.
set -euo pipefail
: "${FAST_DATA:?}" "${FAST_AUX:?}" "${FAST_OUT:?}" "${KERNELS:?}" "${CSPICE_LIB:?}"
b=$FAST_DATA s=$FAST_AUX out=$FAST_OUT
export PATH="${MOON_BIN:-$PWD/target/release}:$PATH"
windows=$b/centres/20221018-one/windows.txt
mkdir "$out"
wide(){
 fast-wide-mosaic "$b" "$s/explicit-rx.h5" "$s/explicit-relative.h5" "$s/south-tx.h5" "$s/expanded-sites-v2" "$windows" "$1" "$s/join-sparse" "$s/offecho" "$KERNELS" "$CSPICE_LIB" "${@:2}"
}
wide "$out/train.h5"
fast-pair-closure "$out/train.h5" "$b" "$windows" "$out/fold.h5"
wide "$out/wide.h5" "$out/train.h5" --fold-response "$out/fold.h5"
for phase in baseline release; do
  arg=""
  if [[ $phase == release ]]; then arg="$out/baseline-closure.h5"; fi
  fast-common-scale "$out/wide.h5" "$s/expanded-sites-v2" "$s/dwell-fit" "$s/south-reference" "$s/explicit-rx.h5" "$out/$phase" "$b" ${arg:+"$arg"}
  fast-specular-closure "$s/specular-samples" "$b" "$windows" "$(dirname "$0")/delay-bias-20221018.txt" "$s/explicit-rx.h5" "$s/explicit-relative.h5" "$out/$phase/wide.h5" "$out/$phase-closure.h5" "$out/$phase-closure.png"
done
fast-polar-native "$s/oct20-native.h5" "$out/release/wide.h5" "$b" "$s/offecho/20221020/controls/A" "$out/release/z-pole.h5"
fast-polar-texture "$out/release/z-pole.h5" "$out/fast-polar-v12.rgb"
fast-polar-relative "$s/oct20-native.h5" "$out/fast-relative.rgb"
unset FAST_RATIO_ONLY
fast-globe-tiles "$out/release" "$out/tiles" 7 -58 2 -58 2 -16 22 --packed
FAST_RATIO_ONLY=1 fast-globe-tiles "$out/release" "$out/ratio" 7 -58 2 -58 2 -16 22 --packed
mv "$out/tiles/fast-oc-sc" "$out/unsmoothed-ratio"
mv "$out/ratio/fast-oc-sc" "$out/tiles/"
# Apply the public display windows without changing the encoded data.
mkdir "$out/site"
for layer in fast-oc fast-sc fast-oc-sc; do
  case $layer in
    fast-oc) lo=-38; hi=-12; version=v11 ;;
    fast-sc) lo=-43; hi=-13; version=v11 ;;
    fast-oc-sc) lo=-4; hi=10; version=v12 ;;
  esac
  dest="$out/site/$layer-$version"
  mv "$out/tiles/$layer" "$dest"
  sed -E "s/\"display_lo\":[-0-9.]+/\"display_lo\":$lo/;s/\"display_hi\":[-0-9.]+/\"display_hi\":$hi/" "$dest/meta.json" | tr -d '\n' > "$dest/new.json"
  mv "$dest/new.json" "$dest/meta.json"
done
cp "$out"/fast-*.rgb "$out/site/"
