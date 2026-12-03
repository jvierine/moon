#!/usr/bin/env bash
# Download the four LOLA LDEM_256 quadrant tiles (2,123,366,400 bytes each) from the PDS
# Geosciences node in resumable byte ranges (16 parallel connections), then verify each tile.
# A tile is only assembled when every part has exactly its expected length, and an existing tile
# of the right length is never touched. Usage: scripts/fetch-ldem256.sh OUT_DIR
set -uo pipefail
out=${1:?}; mkdir -p "$out"
base=https://pds-geosciences.wustl.edu/lro/lro-l-lola-3-rdr-v1/lrolol_1xxx/data/lola_gdr/cylindrical/img
size=2123366400
fsize() { [ -f "$1" ] && stat -f %z "$1" || echo 0; }
for t in 00n_90n_000_180 00n_90n_180_360 90s_00s_000_180 90s_00s_180_360; do
  f=ldem_256_$t
  [ -s "$out/$f.lbl" ] || curl -sS --retry 5 -o "$out/$f.lbl" "$base/$f.lbl"
  if [ "$(fsize "$out/$f.img")" = "$size" ]; then echo "$f done"; continue; fi
  parts=64; step=$(( (size + parts - 1) / parts ))
  mkdir -p "$out/$f.parts"
  for i in $(seq 0 $((parts - 1))); do
    a=$((i * step)); b=$(( a + step - 1 )); [ $b -ge $size ] && b=$((size - 1))
    p="$out/$f.parts/$(printf %02d $i)"
    [ "$(fsize "$p")" = "$((b - a + 1))" ] && continue
    echo "curl -sS --retry 20 --retry-delay 5 -C - -o '$p' -r $a-$b '$base/$f.img'"
  done | xargs -P 16 -I{} sh -c '{}'
  ok=1
  for i in $(seq 0 $((parts - 1))); do
    a=$((i * step)); b=$(( a + step - 1 )); [ $b -ge $size ] && b=$((size - 1))
    [ "$(fsize "$out/$f.parts/$(printf %02d $i)")" = "$((b - a + 1))" ] || { ok=0; echo "$f part $i incomplete"; }
  done
  if [ $ok = 1 ]; then
    cat "$out/$f.parts"/* > "$out/$f.img.tmp" && [ "$(fsize "$out/$f.img.tmp")" = "$size" ] \
      && mv "$out/$f.img.tmp" "$out/$f.img" && rm -rf "$out/$f.parts" && echo "$f complete ($size bytes)"
  else
    echo "$f INCOMPLETE (rerun to resume)"
  fi
done
