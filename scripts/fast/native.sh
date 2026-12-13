#!/usr/bin/env bash
# Add direct equal-area samples after replay.sh
set -euo pipefail
export LC_ALL=C PATH="${MOON_BIN:-$PWD/target/release}:$PATH"
b=${FAST_DATA:?} s=${FAST_AUX:?} out=${FAST_OUT:?}
p=$out/release d=$out/detail dest=$out/site/native16
here=$(cd "$(dirname "$0")" && pwd)
(cd "$s" && shasum -a 256 -c "$here/native-inputs.sha256")
mkdir "$d"
mkdir -p "$dest"
fast-focus-ties "$s/map20d.h5" "$s/oct20-native.h5" "$d/ties.h5"
fast-polar-native "$s/oct20-native.h5" "$p/wide.h5" "$b" "$s/offecho/20221020/controls/A" "$d/south.h5" "$s/map20d.h5" "$d/ties.h5"
fast-polar-texture "$d/south.h5" "$d/check.rgb" "$dest"
for name in p1-{A..F}; do
  fast-polar-native "$s/fields17/$name.h5" "$p/wide.h5" "$b" "$s/offecho/20221018/controls/$name" "$d/$name.h5" "$name"
done
n=64
for f in "$d"/p1-*.h5 "$p"/[02]*.h5; do
  fast-polar-texture "$f" field-$n "$dest"
  n=$((n+1))
done
[[ $n == 81 ]]
fast-polar-native "$s/limb.h5" "$p/wide.h5" "$b" "$s/offecho/20221020/controls/A" "$d/limb.h5"
fast-polar-native "$s/limb-primary.h5" "$p/wide.h5" "$b" "$s/offecho/20221020/controls/A" "$d/limb-primary.h5"
fast-polar-texture "$d/limb-primary.h5" field-81 "$d/primary"
fast-polar-texture "$d/limb.h5" field-81 "$dest" "$d/primary"
(cd "$dest" && shasum -a 256 -c "$here/native.sha256")
