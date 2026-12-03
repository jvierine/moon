#!/usr/bin/env bash
# Download the four LOLA LDEM_256 quadrant tiles (about 2.1 GB each) from the PDS Geosciences node
# in resumable byte ranges (16 parallel connections), then verify each tile's length.
# Usage: scripts/fetch-ldem256.sh OUT_DIR
set -uo pipefail
out=${1:?}; mkdir -p "$out"
base=https://pds-geosciences.wustl.edu/lro/lro-l-lola-3-rdr-v1/lrolol_1xxx/data/lola_gdr/cylindrical/img
for t in 00n_90n_000_180 00n_90n_180_360 90s_00s_000_180 90s_00s_180_360; do
  f=ldem_256_$t
  curl -sS --retry 5 -o "$out/$f.lbl" "$base/$f.lbl"
  size=$(curl -sSI "$base/$f.img" | awk 'tolower($1)=="content-length:" {print $2+0}')
  [ -s "$out/$f.img" ] && [ "$(stat -f %z "$out/$f.img")" = "$size" ] && { echo "$f done"; continue; }
  parts=64; step=$(( (size + parts - 1) / parts ))
  mkdir -p "$out/$f.parts"
  for i in $(seq 0 $((parts - 1))); do
    a=$((i * step)); b=$(( a + step - 1 )); [ $b -ge $size ] && b=$((size - 1))
    p="$out/$f.parts/$(printf %02d $i)"
    want=$((b - a + 1))
    have=$( [ -f "$p" ] && stat -f %z "$p" || echo 0 )
    [ "$have" = "$want" ] && continue
    echo "curl -sS --retry 20 --retry-delay 5 -C - -o '$p' -r $a-$b '$base/$f.img'"
  done | xargs -P 16 -I{} sh -c '{}'
  cat "$out/$f.parts"/* > "$out/$f.img"
  [ "$(stat -f %z "$out/$f.img")" = "$size" ] && rm -rf "$out/$f.parts" && echo "$f complete ($size bytes)" || echo "$f INCOMPLETE"
done
