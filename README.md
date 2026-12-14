# Moon

Rust/MPI lunar radar imaging with CSPICE and HDF5 complex echo products.
The first study is Sanya ISR, 27 November 2026, 440 MHz, 4 MHz LFM,
2 ms pulses and 62 ms IPP. Recording header clocks are converted from UTC+8 to UTC.

## Pipeline

1. Inventory independently validated raw headers; retain changing gates, layouts and gaps.
2. Predict two-way delays with separate uplink/downlink light times, Earth orientation,
   lunar orientation and the moving station.
3. Invert the known transmit waveform using a recorded regularized inverse filter.
   Preserve complex voltage, sample timing, bulk phase corrections and the filter response.
4. Backproject the same echo product onto northern and southern surface hypotheses,
   interpolating fractional delays and correcting each surface point's carrier phase.
5. Compare full-hour coherent images, ten-minute subapertures and synthetic point targets.

The quick-look pipeline also provides 128-profile surveys and unfocused range–Doppler
maps. See [the pilot notes](docs/pilot.md). Its initial 1 km products are not the input to
native-bandwidth focusing.

## Shared native-bandwidth patch processing

The 4 MHz and 300 kHz LFM configurations share the native inverse filter,
SPICE geometry, terrain backprojection, fractional delays and power pooling.
Each experiment estimates its own flexible empirical scattering law from its
native decoded powers. Spatial averaging follows detection; display-cell size
never sets the complex-voltage bandwidth. See the [300 kHz comparison](experiments/lfm300-tycho/README.md)
for the configured 26 November pilot and shared entry points.

## Build and compute

Install Rust, MPI, HDF5 and libclang. Plotting additionally needs LaTeX and dvisvgm.
CSPICE is loaded dynamically at runtime. Rustplotlib is pinned to a Git revision.

```sh
cargo build --release --features mpi,plot --bins
cargo test --features mpi --lib --bin range-doppler
```

Use Slurm with a site-configured MPI environment. Keep host addresses, account
details, access instructions and private storage locations in local configuration.
Keep recordings, kernels and generated products outside Git; supply their locations
through the command-line product directory.

`focus-geometry PRODUCT_DIR` prepares the 19:00–20:00 UTC pilot's surface trajectories.
`mpirun -np 128 decode-hour PRODUCT_DIR` writes independent complex-voltage shards.
Subsequent focusing consumes these shards directly, without rereading raw recordings.
`mpirun -np 128 focus-hour PRODUCT_DIR` consumes those shards and writes the two
focused maps, six subaperture sums, coherence diagnostics and synthetic cross-branch
point responses. `plot-focused PRODUCT_DIR` renders the comparisons;
`audit-focused PRODUCT_DIR` checks pulse uniqueness/cadence and reports coherence
and synthetic cross-branch peak response.

The first product covers a broad limb strip, -320 to +50 km relative to the Moon-centre
slant range, at native signal bandwidth. Its 18.737 m sample spacing is twofold
oversampling; nominal range resolution is about 40 m after spectral tapering.

## Scientific conventions

Positive Doppler is approaching. Stored ranges are one-way slant ranges, never altitude.
Lunar coordinates use `MOON_ME`, east-positive longitude and the DE440 lunar-orientation
kernel. The focused pilot tests DE442 positions and a current high-precision Earth PCK.
Kernels, exact versions and validation errors are scientific-product metadata.

Initial focusing uses a 1737.4 km spherical surface with zero terrain elevation. Terrain,
station phase-centre position, transmitter/receiver coherence and ionospheric phase may
limit a one-hour coherent aperture. Northern and southern focused images are separate
surface hypotheses, not a completed ambiguity inversion or a validated topographic map.

## Historical work

Earlier EISCAT and Millstone Python reference scripts are preserved in `legacy/`; they
are not part of the production pipeline. Previously tracked 2022 Horizons exports are excluded from the current tree. Raw recordings and generated products
are not committed.

On Sanya, `scripts/env-sanya.sh` configures the installed native MPICH and HDF5
libraries. From the source checkout, submit `scripts/slurm-focus-hour.sh PRODUCT_DIR`
with `sbatch`; it requests 128 MPI ranks and writes reusable echo shards before focusing.
`plot-focus-geometry PRODUCT_DIR` shows the branch-dependent range, Doppler and phase
trajectories. The geometry holdout threshold is 0.1 rad at 440 MHz; the initial run's
maximum was 0.070 rad. This validates interpolation, not physical ephemeris/clock errors.

For the 19:20–19:40 UTC regional batch, `focus-geometry PRODUCT_DIR LIBCSPICE --patch200`
prepares two 203-by-203 grids at 1 km tangent-plane spacing, spanning 202 km on each
axis (over 201 km on the spherical surface). `pack-geometry INPUT OUTPUT` stores
already-quantized delay coefficients compactly without further precision loss.
`mpirun -np 128 focus-hour PRODUCT_DIR --patch200` reuses the hour's echo shards;
`plot-patches PRODUCT_DIR` renders separate northern and southern images with a
shared power scale. Products are under `patch-20m-200km/`. The 1 km output grid is
a preview sampling choice, not a claim that the native radar response has 1 km resolution.
Each pixel follows its own two-way delay and carrier phase; there is no single
centre-point phase correction applied across the entire patch.

## Full visible-disk twenty-minute batch

`decode-hour PRODUCT_DIR --full-20m` (128 MPI ranks) retains native complex echoes
across -1800 to +100 km and a separate 1 km nominal range-response voltage product.
The latter is low-pass filtered before resampling to 0.5 km spacing. Incomplete
receive support is NaN, never fabricated as zero signal.

`full-map-geometry PRODUCT_DIR` defines the finite-distance midpoint range/Doppler
coordinate system. Its experimental centre-facet correction is **not** used by the
production disk focuser: sampled within-facet differences reached 13.8 rad.
`export-surface-poses PRODUCT_DIR` instead caches second-order station, lunar-centre
and lunar-orientation kinematics around the two retarded centre epochs. Independent
CSPICE checks on 896 surface/time points gave <0.036 rad phase disagreement; another
768 checks of seven-node trajectory interpolation gave <0.031 rad.

`focus-disk PRODUCT_DIR` (128 MPI ranks, 220 GB allocation) backprojects every valid
output point separately, using its full two-way delay polynomial, carrier phase,
64-tap fractional-delay interpolation and a twenty-minute Hann aperture. Both
north/south branch hypotheses use the same input voltages; this is not ambiguity
inversion. It stores coherent power, two ten-minute subaperture power, their coherence
ratio and supported aperture weight in `full-20m/focused-disk.h5`. The midpoint
range/Doppler coordinate grid is 1 km by 0.005 Hz; geographic resolution varies.
`plot-disk PRODUCT_DIR` produces separate branch projections and range/Doppler images.
The projected overview uses power interpolation for display only. Latitude graticules
are spaced by 30 degrees. Terrain and autofocus remain outstanding.
Submit `scripts/slurm-focus-disk.sh PRODUCT_DIR` from the source checkout after
preparing the cached geometry and echo shards; append `--decode` to regenerate
those shards. The job runs the integrity/response audit and figures after focusing.
`audit-disk` writes ideal response curves, FWHM values in range, Doppler and surface
distance, and mirror-coordinate leakage to HDF5. These ideal responses omit terrain,
propagation errors and missing receive support. The overview's 0.005 Hz grid is a
coarse sampling of the coherent Doppler response, not a claim of physical resolution.

## Effective empirical scattering envelope

`mpirun -np 128 fit-scattering PRODUCT_DIR` estimates an off-Moon coherent noise floor
and uses the measured noise-subtracted angular profile from both branch products directly.
Shape-preserving cubic interpolation in log power passes through its measured positive
angular bins without smoothing or an imposed analytic tail.
The fit includes the finite-distance range/Doppler surface-area Jacobian and relative
range-to-the-fourth attenuation. Fitted quantities are effective, uncalibrated envelope
parameters: unknown beam gain, polarization, resolution area and unresolved opposite
branch contributions are not separately identified. They must not be interpreted as
surface roughness or absolute cross section. The fitted envelope is a starting scene
model for the joint inversion, not a correction to propagation phase.

The references for the earlier analytic comparison are the [JPL scattering-model discussion](https://ntrs.nasa.gov/api/citations/19700027910/downloads/19700027910.pdf),
[Hagfors' law revisited](https://doi.org/10.1029/2005JE002489), and the
[lunar specular/diffuse model](https://doi.org/10.1029/2009JE003368).

`plot-scattering PRODUCT_DIR` shows the empirical angular profile, fitted envelope and
predicted signal/noise. `plot-disk PRODUCT_DIR --normalized` displays measured power
relative to the fitted total mean, masking unsupported geometry and predicted
signal/noise below 3. Noise-subtracted relative backscatter remains signed in HDF5.
`plot-disk PRODUCT_DIR` retains the raw backprojection with a common 65 dB display span.
Power maps use black for low power and white for high power. This display normalization
does not sharpen phase focus or resolve the two branches.

The production profile replaces the rigid parametric approximation. It extends to the
last positive, supported measured angular bin near the limb and is undefined outside
its measured support. Eight Doppler sectors are withheld in turn to measure angular
profile transfer; their residuals include real regional variations. This is not an
independent-pixel confidence interval. The unresolvable central cap must remain an
explicit nuisance component in the full-Moon inverse problem, not be assigned zero
scattering merely because the displayed normalized map masks it.

For terrain-aware focusing, fetch the global LOLA LDEM_64 radar geometry
input with `scripts/download-lola.sh "$run_root/dem"`. The optional second
argument `mit` selects the LOLA Data Node mirror. The script keeps partial
downloads separate, checks the label and expected raster size, and records
local SHA-256 fingerprints. Keep downloaded products outside Git.
Use the same aperture and pixel grid with and without `--dem` for a matched
comparison. The terrain reader applies the radial elevations to the phase
and delay geometry.

The lunar sphere viewer is under `web/lunar`. Build its WebAssembly mesh
with `rustc --target wasm32-unknown-unknown --crate-type cdylib -O
web/lunar/sphere.rs -o web/lunar/sphere.wasm`. Serve the viewer alongside
a `power-db.bin` texture exported by the `export-pilot-sphere` experiment.
The texture is a display product and stays outside Git.
