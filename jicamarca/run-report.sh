set -e
d=$HOME/src/moon-fast-codex/target/debug/deps
rustc --edition=2021 -L dependency=$d -L native=/opt/homebrew/lib --extern rustplotlib=$(ls $d/librustplotlib-*.rlib|head -1) --extern hdf5=$(ls $d/libhdf5_metno-*.rlib|head -1) report.rs -o /tmp/jro-report
/tmp/jro-report
for n in tec improvement;do sips -Z 560 $n.png --out /tmp/$n.png;done
