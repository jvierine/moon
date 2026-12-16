set -eu
d=$HOME/src/moon-fast-codex/target/release/deps
rustc -C opt-level=3 -C target-cpu=native --edition=2021 -L dependency=$d -L native=/opt/homebrew/lib --extern rustfft=$(ls $d/librustfft-*.rlib|head -1) --extern rustplotlib=$(ls $d/librustplotlib-*.rlib|head -1) --extern hdf5=$(ls $d/libhdf5_metno-*.rlib|head -1) "$1.rs" -o "/tmp/$1"
