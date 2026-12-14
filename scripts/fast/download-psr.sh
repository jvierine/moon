#!/usr/bin/env bash
# Build the two 160 m display textures from the 20 m LOLA permanent-shadow products.
set -euo pipefail
outdir=${1:?output directory}
mkdir -p "$outdir"
rustc -O "$(dirname "$0")/psr-texture.rs" -L "$(pkg-config --variable=libdir libtiff-4)" -o "$outdir/psr-texture"
for side in north south; do
  if [[ $side == north ]]; then path=LOLA_20mpp_NP/LPSR_80N_20MPP_ADJ.TIF; else path=LOLA_20mpp/LPSR_80S_20MPP_ADJ.TIF; fi
  if [[ ! -s "$outdir/$side.tif" ]]; then curl -fL --retry 3 "https://pgda.gsfc.nasa.gov/data/$path" -o "$outdir/$side.tif.part"; mv "$outdir/$side.tif.part" "$outdir/$side.tif"; fi
  "$outdir/psr-texture" "$outdir/$side.tif" "$outdir/$side.rle"
done
rustc -O "$(dirname "$0")/psr-wide.rs" -o "$outdir/psr-wide"
for side in n s; do
  file=lpsr_65${side}_240m_201608
  src=https://pds-geosciences.wustl.edu/lro/lro-l-lola-3-rdr-v1/lrolol_1xxx/extras/illumination/img
  curl -fsSL --retry 3 "$src/$file.lbl" -o "$outdir/$file.lbl"
  if [[ ! -f "$outdir/65$side.img" ]]; then
    curl -fsSL --retry 3 "$src/$file.img" -o "$outdir/65$side.img.part"
    mv "$outdir/65$side.img.part" "$outdir/65$side.img"
  fi
  name="65$side"
  if [[ $side == n ]]; then name=65n-complete; fi
  "$outdir/psr-wide" "$outdir/65$side.img" "$outdir/$name.rle.part"
  mv "$outdir/$name.rle.part" "$outdir/$name.rle"
done
