# Reproducing the October 2022 SYISR–FAST maps

Mingyuan, use the Moon checkout at the commit recorded in commit.txt. The
small archive contains the measured phase histories, time windows, delays,
station geometry, empirical power laws and patch centres. The observations,
LOLA terrain, SPICE kernels and registered power checkpoints stay external.
Run from the repository root with Bash, HDF5, MPICH, Rust and shasum installed.

    tar xf FAST-202210-replay.tar.xz
    export RECORD=$PWD/record
    (cd "$RECORD" && shasum -a 256 -c SHA256SUMS)
    git rev-parse HEAD
    cat "$RECORD/commit.txt"
    cargo build --release --features mpi,plot --bin fft-patch-looks --bin fast-mosaic \
      --bin fast-raw-echo --bin fast-wide-mosaic --bin fast-pair-closure \
      --bin fast-common-scale --bin fast-specular-closure --bin fast-polar-native \
      --bin fast-polar-texture --bin fast-polar-relative --bin fast-globe-tiles
    export MOON_BIN=$PWD/target/release

## Recreate the later o20d south-pole comparison from decoded echoes

On the Beijing system FAST_ROOT is /pub/data_other/juha/fast. It contains
dem and root-YYYYMMDD with sector-states.h5 and echoes/rank-NNN.h5.
Use shared absolute paths, the cluster MPICH launcher and a fresh work area.
Each line of focus.txt is one array task. The 12 ranks share a single node.
Two patches per batch bound memory at the cost of reading the echoes again.
Adjust the array concurrency to local allocation limits.

    export FAST_ROOT=/pub/data_other/juha/fast FAST_WORK=$PWD/october-focus
    export MPIEXEC=$HOME/opt/moon/mpiexec.hydra
    mkdir "$FAST_WORK"
    tasks=$(awk '$1==20221020{print NR-1}' "$RECORD/focus.txt" | paste -sd, -)
    sbatch --array="$tasks%4" scripts/fast/focus.slurm

Check sacct for every task before mosaicking. For both dates replace the
array selection above with 0-$(($(wc -l < "$RECORD/focus.txt")-1))%4.
Use only one submission per output directory. Read the phase file once per
run. The delay corrections are in seconds. The Oct 20 correction is −2.23 µs.
The two polarizations use identical timing. Each patch uses a single
Hann-weighted dwell. The 0.25 km cells pool 4 × 4 fine samples in power.

    p=$FAST_WORK/20221020
    "$MOON_BIN/fast-mosaic" "$p/full.h5" x 5.5181 -66.9198 820 0.25 "$p/oc/A" "$p/sc/A" --no-png
    "$MOON_BIN/fast-polar-relative" "$p/full.h5" "$p/fast-relative.rgb"

The archived full.h5 is o20d/pole/full.h5 under FAST_ROOT. The 300 km
square is centred 640 km south of the projection origin. Both channels
have 1,440,000 valid samples. Median OC and SC powers are about 36984.9
and 23193.8 in the original units. Check the texture against site.sha256.
The offline comparison uses ±15 dB relative to each median. This is a comparison of
focused power before gain transfer. The 20 overlapping 600 s looks are
a separate experiment in processing and are not used here.

## Rebuild the released globe from registered measurements

Obtain the two external input sets listed in data.sha256 and aux.sha256.
FAST_DATA is the extracted record with the twelve o18raw comparison
mosaics added. FAST_AUX holds the registered regional images, receive and
relative gain fits, south-tx, native October 20 mosaic (oct20-native.h5),
off-echo controls, sparse gap powers, dwell and south comparisons and
specular samples. Keep their relative paths. Set KERNELS to the experiment
kernel directory including de440s.bsp and CSPICE_LIB to the shared CSPICE
library file. FAST_OUT must not exist.

    export FAST_DATA=$RECORD FAST_AUX=/path/to/registered-inputs FAST_OUT=$PWD/rebuilt
    (cd "$FAST_DATA" && shasum -a 256 -c data.sha256)
    (cd "$FAST_AUX" && shasum -a 256 -c "$RECORD/aux.sha256")
    bash scripts/fast/replay.sh
    (cd "$FAST_OUT/site" && shasum -a 256 -c "$RECORD/site.sha256")

The script estimates the broad dwell transfer and fold correction, runs
two calibration passes, exports signed HDF5 powers and produces the FAST
assets for an existing Moon viewer. Compare packs before changing any
gain fit. The viewer also needs the other Moon layers and labels.
See README.md for units, control subtraction, registration and holdouts.
Regional offsets of order 1–3 dB remain. Avoid interpreting the Doppler
fold or outer beams as resolved absolute reflectivity.

## Starting again at the receiver

The release retained historical decoded echoes for the primary dwells.
Continuous decoding supplies gap measurements and noise controls.
To regenerate these, set FAST_RAW to the parent of the dated IQ directories,
FAST_DATA to the timing root containing shards/YYYYMMDD/shard-NNNN.h5,
DAY to YYYYMMDD, DELAY_MODEL to the measured delay model, LAST to the
last zero-based file number and FAST_DECODER to the fast-raw-echo binary.
Use paths on shared storage. Check the array exit codes after each stage.

    export FAST_RUN=$FAST_ROOT/continuous-v1/$DAY
    mkdir -p "$FAST_RUN"/{raw,echoes}
    export FAST_UNPACKED=$FAST_RUN/raw
    for stage in unpack decode off-echo; do
      if [[ $stage == off-echo ]]; then
        export FAST_RUN=$FAST_ROOT/control/$DAY
        mkdir -p "$FAST_RUN/echoes"
      fi
      STAGE=$stage sbatch --wait --array="0-$LAST%8" scripts/fast/continuous-echoes.slurm || exit 1
    done

Supply the matching sector-states.h5 in each new run root. Set GAP_WORK
to the extracted gap directory and run focus-wide-gaps.slurm as a zero-based
array over tasks.txt. Use the same phase files under FAST_ROOT as in the
archive. Refit optical registration, control powers and reference transfers
following README.md if replacing the historical inputs. The focused patches
alone cannot regenerate those external fits. The verified replay starts at
the registered checkpoint. A new raw reduction needs independent validation.

## Recover the detail shown on the globe

After replay.sh, keep the same environment and supply the nine additional
HDF5 files listed in native-inputs.sha256 under FAST_AUX. Copy the archived
map20d/mosaic-250m.h5 as map20d.h5. This earlier 6,400 s southern reduction
is an external checkpoint. The compact phase record alone cannot recreate
it. The later o20d comparison above uses a different delay and patch grid.

For the six October 18 fields use the archived fields17 files. To rebuild
from the corrected o18d patches instead, set FAST_ROOT to the shared tree
containing o18d and FAST_WORK to a fresh absolute directory. Run

    mkdir "$FAST_WORK"
    sbatch --wait --array=0-5%3 scripts/fast/fields.slurm

Copy the six p1-*.h5 outputs into FAST_AUX/fields17. HDF5 container bytes
may differ on regeneration. Investigate mismatches before updating hashes.
Use the archived checkpoints for an exact replay.

    cargo build --release --bin fast-focus-ties --bin fast-polar-native --bin fast-polar-texture
    bash scripts/fast/native.sh
    bash viewer/globe/build.sh "$FAST_OUT/viewer"

Serve the viewer with the existing globe assets and FAST_OUT/site/native16
alongside index.html. The script checks 246 binary textures. Field IDs 64–69
are the six 500 m fields. IDs 70–80 follow the sorted 250 m site filenames.
Tiles 0–63 cover the southern mosaic. The viewer reads equal-area samples
directly for both display and cursor values. Verify the grid in Chrome at
?layer=fast-oc&site=Plato+region and ?layer=fast-oc&site=Plato.

The early southern mosaic was shifted 1 km east and 0.25 km south relative
to its original grid using 395 matches to the later reduction. Median and
90th percentile residual distances were 0.25 and 0.79 km. Later data fill
missing coverage. The noise controls and gain transfer are inherited from
the later processing. Check faint returns independently. Agreement between
reductions measures relative registration. Grid spacing alone cannot
establish resolving power or absolute position accuracy.

## Southern limb extension

The southern supplement originally used 1 km cells. Reprocess the same
eight groups of centres (south-030 through south-037) at 250 m before
exporting the new footprint. On the cluster export FAST_ROOT, MOON_BIN,
RECORD and a fresh absolute FAST_WORK. FAST_FOCUSER can select the binary
with --patch-batch support (fft-patch-looks-27f9375 on Beijing).

    mkdir "$FAST_WORK"
    sbatch --wait scripts/fast/focus-limb.slurm && sbatch --wait scripts/fast/limb.slurm

Copy FAST_WORK/limb.h5 to FAST_AUX/limb.h5. Use the archived copy for
exact container checks. The 640 km square is centred at 86°S, 185.5181°E.
Field 81 fills gaps in the previous southern mosaic. Existing valid pixels
in that mosaic keep priority. At the edge, samples without positive power
or adequate calibration support may still fall back to the globe tiles.
The cursor distinguishes those tiles from direct equal-area samples.

To test display fidelity, capture the FAST OC Plato region in Chrome on a
square canvas after data loading. Hide the controls and turn off overlays.
Use the default range of −37 to −17 dB and a device pixel ratio of one.
Run the independent pixel comparison using Node and ImageMagick.

    node scripts/fast/check-plato.cjs "$FAST_OUT/site/native16" plato.png

This tests the selected source cell and grayscale mapping for the 500 m
field and its 250 m insets. It cannot establish the radar impulse response.

The second input FAST_AUX/limb-primary.h5 fills holes left in field 81
by the supplement. Generate it under FAST_ROOT from the primary patches
using the same projection and grid.

    "$MOON_BIN/fast-mosaic" "$FAST_WORK/limb-primary.h5" x 185.5181 -86 320 0.25 o20d/oc/A o20d/sc/A --no-png

Each ratio is computed independently before combining the two grids.
The 64 new patches per channel used 106403 pulses per patch. The median
absolute difference against the wide map on held-out blocks was 0.26 dB
in each channel. The 90th percentiles were 1.03 dB OC and 1.55 dB SC.
These comparisons do not test absolute gain.
