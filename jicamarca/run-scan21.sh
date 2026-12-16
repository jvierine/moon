#!/bin/bash
# Reproduce the Jicamarca 2015 Pol scan from the calibrated v20 workspace.
set -euo pipefail
cd "$(dirname "$0")"
mkdir -p scan21
cargo build --release --locked --bins
bin="${CARGO_TARGET_DIR:-target}/release"
"$bin/scan21" | tee -a scan21.log
for model in smooth balanced; do
    count=$(find scan21 -name "*.$model.h5" | wc -l)
    test "$count" -eq 762 || exit 1
done
: >scan21.exclude
for attempt in 1 2 3 4; do
    "$bin/assemble21" >"assembly21-$attempt.log"
    "$bin/verify21" --exclude >"verify21-$attempt.log"
    tail -1 "verify21-$attempt.log"
    if grep -Eq '^evaluated 762 accepted [1-9][0-9]* .* flagged 0$' "verify21-$attempt.log"; then
        "$bin/inspect21"
        exit 0
    fi
done
echo 'Tile checks unresolved' >&2
exit 1
