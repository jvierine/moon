#!/usr/bin/env bash
# Build the globe viewer into OUT_DIR (index.html + pkg/); tiles go in OUT_DIR/tiles.
set -euo pipefail
out=${1:?usage: build.sh OUT_DIR}
cd "$(dirname "$0")"
# The wasm32 target lives in the rustup toolchain, which must take precedence over other Rust installs.
export PATH="$HOME/.cargo/bin:$PATH"
cargo build --release --target wasm32-unknown-unknown
wasm-bindgen --target web --no-typescript --out-dir "$out/pkg" target/wasm32-unknown-unknown/release/globe.wasm
# Stamp the asset URLs so browsers do not combine a new page with cached old code.
sed "s/__BUILD__/$(date +%s)/" www/index.html > "$out/index.html"
