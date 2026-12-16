# Jicamarca lunar radar, 21–22 October 2015 UTC

Processing sources for the 49.92 MHz observation. The latest included Pol
map is v21. See [the scan notes](SCAN21.md) for the focus model, patch
geometry, checkpoint rules and acceptance checks.

## Build and run

Install Rust with Cargo and native HDF5 development libraries. From this
directory run `cargo check --locked --bins` to check the five entry points.

* `pass.rs` reads pass.h5 and prepares tracked.h5.
* `scan21.rs` fits separate phase histories for each member of 381 pairs.
* `assemble21.rs` combines the local results with earlier regional solutions.
* `verify21.rs` checks the assembled tiles and records exclusions.
* `inspect21.rs` renders diagnostic plots with Rustplotlib.

Run `bash run-scan21.sh` in a working copy populated with the calibrated
v20 inputs. It builds the programs and runs the scan through inspection.
It does not run the pass preparation step or publish tiles. Use a separate
copy for each experiment. The programs write fixed output names.

The checkout alone cannot reproduce the map from raw voltage. The pass
calibration, intermediate HDF5 products, ephemeris, and LOLA elevation grid
are external. The scan expects the elevation grid at
`$HOME/src/moon-fast-codex/local/fast-web/psr/ldem_64.img`.

The other Rust sources and include fragments preserve prior experiments,
calibration, regional fits, map versions and diagnostics. They are separate
programs, not a sequence to run in filename order. The historical shell
helpers assume a local macOS build cache. The Python and C++ references in
`legacy/` retain their original working-directory and data assumptions.
