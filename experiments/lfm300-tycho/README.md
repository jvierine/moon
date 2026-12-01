# Native 300 kHz Tycho comparison

This bounded pilot configures the shared terrain patch focuser for 26 November 2026,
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

Decoding, cached geometry, terrain backprojection, fractional-delay interpolation,
power pooling and empirical-law fitting are shared Rust library routines. The
4 MHz entry points are `decode-patch-echoes` and `focus-patch-looks`; the 300 kHz
entry points select a different `patch_focus::Config` rather than copying the math.

Run `mpirun -np N fit-scattering300 PRODUCT_DIR` on the native 300 kHz echoes.
This independently estimates the angular law using per-pulse off-Moon noise,
the stored native inverse-filter response, finite-distance annular area, range
attenuation and the existing assumed elevation gain. Signed estimates are retained.
Log-power smoothing uses a curvature penalty of 64 on the degree scale, with no imposed
limb tail or extrapolation. The central cap remains unsupported. Unknown antenna
and propagation effects are not independently calibrated by this relative law.

Use the resulting `scattering-law-native.h5` as `PRODUCT_DIR/scattering-law.h5`.
Set `LOLA_DEM_DIR` to the complete verified LDEM_64 product, then run
`mpirun -np N focus-tycho300 PRODUCT_DIR`. The result is written separately under
`tycho-native-law-1km/`; the earlier transferred-law comparison remains intact.
Both raw and corrected complex sums and power are retained, with propagated
squared noise weights. `plot-scattering300 PRODUCT_DIR` shows the measured law.

The 200 km patch is evaluated at 250 m point spacing. Separate point powers are
averaged in 4×4 groups for the 1 km preview; complex voltages are never averaged
spatially or low-pass filtered to set that display scale. This is a spatially sampled
preview, not a convergence claim for cell-integrated power or the narrow Doppler
response. Native nominal slant-range resolution is about 500 m before taper
broadening; geographic resolution depends on projection and aperture.

`plot-tycho300 INPUT.h5 OUTPUT.png` renders the pooled corrected power;
set `MOON_RAW=1` for the raw-power comparison. `plot-profile300` renders the
mean decoded power profile from `decoded-profile.h5`. All products are HDF5.
Server access and storage details belong in private local instructions.
