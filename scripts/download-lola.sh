#!/usr/bin/env bash
# Fetch the global LOLA LDEM_64 DEM for focus-regions --dem.
set -euo pipefail

out=${1:-local/dem}
mirror=${2:-pds}
case "$mirror" in
  pds)
    base=https://pds-geosciences.wustl.edu/lro/lro-l-lola-3-rdr-v1/lrolol_1xxx/data/lola_gdr/cylindrical/img
    label=ldem_64.lbl
    image=ldem_64.img
    ;;
  mit)
    base=https://imbrium.mit.edu/DATA/LOLA_GDR/CYLINDRICAL/IMG
    label=LDEM_64.LBL
    image=LDEM_64.IMG
    ;;
  *) echo "usage: $0 OUTPUT_DIRECTORY [pds|mit]" >&2; exit 2 ;;
esac

mkdir -p "$out"
cd "$out"
size() { wc -c < "$1" | tr -d '[:space:]'; }
curl --fail --location --silent --show-error --retry 3 --connect-timeout 20 \
  "$base/$label" -o "ldem_64.lbl.$mirror.part"
for token in LSB_INTEGER 11520 23040 'MEAN EARTH/POLAR AXIS OF DE421' 1737400; do
  grep -Fq "$token" "ldem_64.lbl.$mirror.part"
done
if [[ ! -f ldem_64.img || $(size ldem_64.img) != 530841600 ]]; then
  partial="ldem_64.img.$mirror.part"
jobs=${LOLA_JOBS:-1}
if [[ ! "$jobs" =~ ^([1-9]|1[0-6])$ ]]; then
  echo 'LOLA_JOBS must be between 1 and 16' >&2
  exit 2
fi
if [[ "$jobs" -gt 1 ]]; then
  export LOLA_RASTER_URL="$base/$image"
  export LOLA_PART_DIR="$PWD/ldem_64.img.$mirror.ranges"
  mkdir -p "$LOLA_PART_DIR"
  seq 0 15 | xargs -P "$jobs" -I '{}' bash -c '
    set -euo pipefail
    i=$1
    first=$((i * 33177600))
    last=$((first + 33177599))
    name=$(printf "%02d" "$i")
    part="$LOLA_PART_DIR/$name"
    if [[ -f "$part" && $(wc -c < "$part" | tr -d "[:space:]") == 33177600 ]]; then exit; fi
    curl --fail --location --silent --show-error --retry 3 --connect-timeout 20 \
      --range "$first-$last" -D "$part.headers" "$LOLA_RASTER_URL" -o "$part.part"
    grep -iq "content-range: bytes $first-$last/530841600" "$part.headers"
    test "$(wc -c < "$part.part" | tr -d "[:space:]")" = 33177600
    mv "$part.part" "$part"
  ' _ '{}'
  partial="$partial.assembled"
  for i in {00..15}; do cat "$LOLA_PART_DIR/$i"; done > "$partial"
elif [[ ! -f "$partial" || $(size "$partial") != 530841600 ]]; then
  curl --fail --location --show-error --retry 3 --connect-timeout 20 --continue-at - \
    "$base/$image" -o "$partial"
fi
  test "$(size "$partial")" = 530841600
  mv "$partial" ldem_64.img
fi
mv "ldem_64.lbl.$mirror.part" ldem_64.lbl
if command -v sha256sum >/dev/null; then
  sha256sum ldem_64.img ldem_64.lbl > ldem_64.sha256
else
  shasum -a 256 ldem_64.img ldem_64.lbl > ldem_64.sha256
fi
printf 'LOLA LDEM_64 ready in %s\n' "$PWD"
