# Native 300 kHz Tycho comparison

This bounded pilot adapts the running terrain patch focuser for 26 November 2026,
18:00–18:30 UTC: 300 kHz LFM, 400 kHz sampling, 440 MHz carrier, 2 ms pulse,
63 ms IPP. It rejects changed layouts and retains native-bandwidth complex echoes.
Other carriers and intervals need their own configuration and geometry.

Build with `cargo build --release --features mpi,plot` in this directory.
Supply an inventory as `PRODUCT_DIR/inventory-rust.json` and the standard kernel
set under `PRODUCT_DIR/kernels`. Set `CSPICE_LIBRARY` to the native CSPICE library.
Run `prepare-tycho300 PRODUCT_DIR --geometry-only` to generate and independently
validate the three ten-minute geometry blocks, then submit
`mpirun -np N prepare-tycho300 PRODUCT_DIR` through Slurm to decode the echoes.
Keep the same MPI rank count for focusing; the decoder writes one shard per rank.

Set `LOLA_DEM_DIR` to the complete, verified LDEM_64 product. Supply the reference
empirical angular law as `PRODUCT_DIR/scattering-law.h5` (`parameters`: 90 dB nodes).
Run `mpirun -np N focus-tycho300 PRODUCT_DIR --centre -11.36 -43.31 --out OUTPUT_DIR
--name tycho300`. The first comparison transfers the working 27 November law;
it does not claim an independently measured 26 November law. Both raw and corrected
complex sums and power are retained, with propagated squared noise weights.

The 200 km patch is evaluated at 250 m point spacing. Separate point powers are
averaged in 2×2 groups for the 500 m preview; complex voltages are never averaged
spatially or low-pass filtered to set that display scale. This is a spatially sampled
preview, not a convergence claim for cell-integrated power or the narrow Doppler
response. Native nominal slant-range resolution is about 500 m before taper
broadening; geographic resolution depends on projection and aperture.

`plot-tycho300 INPUT.h5 OUTPUT.png` renders the pooled corrected power;
set `MOON_RAW=1` for the raw-power comparison. `plot-profile300` renders the
mean decoded power profile from `decoded-profile.h5`. All products are HDF5.
Server access and storage details belong in private local instructions.
