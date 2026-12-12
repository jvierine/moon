#!/usr/bin/env bash
# Build the globe viewer into OUT_DIR (index.html + pkg/); tiles go in OUT_DIR/tiles.
set -euo pipefail
out=${1:?usage: build.sh OUT_DIR}
cd "$(dirname "$0")"
# The wasm32 target lives in the rustup toolchain, which must take precedence over other Rust installs.
export PATH="$HOME/.cargo/bin:$PATH"
cargo build --release --lib --target wasm32-unknown-unknown
wasm-bindgen --target web --no-typescript --out-dir "$out/pkg" target/wasm32-unknown-unknown/release/globe.wasm
# Stamp the asset URLs so browsers do not combine a new page with cached old code.
sed "s/__BUILD__/$(date +%s)/" www/index.html > "$out/index.html"
# Label data: landing sites and hand edits. The IAU feature-name tables come from the Gazetteer's
# Moon point file: cargo run --release --bin nomenclature -- MOON_nomenclature_center_pts.dbf OUT_DIR
cp data/landing-sites.json data/label-edits.json "$out/"
# Label typeface: TeX Gyre Pagella (GUST Font License), from the TeX installation.
mkdir -p "$out/fonts"
for f in regular bold italic bolditalic; do cp "$(kpsewhich "texgyrepagella-$f.otf")" "$out/fonts/"; done
