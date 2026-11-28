# Experimental one-hour HEALPix pipeline

This standalone package preserves the independently developed 19:00–20:00 UTC pilot. Its HDF5 layout differs from the repository root pipeline; do not interchange decoded products without checking their phase and timing conventions. It is retained separately to avoid replacing the ongoing root processor.

The empirical smooth scattering law is applied as sqrt(S45/S(theta)) to complex voltage at every pulse and surface point before phase focusing. The normalized product records propagated noise gain separately; amplitude correction does not improve detection SNR. No north–south scattering inversion is implemented here.

The order-7 map is a sparse full-disc preview. Order-9 sampling and linear-power averaging into order-7 display cells are the next refinement, not a claim of native full-disc spatial resolution. Raw data, kernels and generated HDF5/figures stay outside Git.

# Sanya lunar SAR pilot

Native Rust raw decoding, NASA/JPL CSPICE geometry, and rustplotlib rendering.
The initial raw archive is `/gpfs/pub/data/L0/2026/20261127` on the Sanya cluster.
Read the cluster `~/README` and run reductions through Slurm, not on the login node.
Products stay outside Git under `/gpfs/pub/data_other/juha/lunar-20261127` and locally
under the ignored `local/lunar-20261127` directory. No raw data are vendored.

Build: `cargo build --release --features plot,mpi --bins`.
The optional rustplotlib dependency points to the existing local checkout;
use `/home/juha/src/rustplotlib` on Sanya. The cluster HDF5 installation is
`/opt/soft/anaconda3` (`HDF5_DIR` and its `lib` in `LD_LIBRARY_PATH`).

- `lunar inventory RAW_ROOT inventory-rust.json`: independently validate first
  and final headers of each raw file; file layouts may change internally.
- `geometry PRODUCT_DIR CSPICE_LIBRARY`: call CSPICE directly from Rust, generate
  the delay/Doppler time series and spherical lunar-coordinate mapping. The
  mapping stage reads central profile `064.h5` when available to choose its epoch;
  the initial time-series stage requires only the inventory.
- `lunar profile PRODUCT_DIR INDEX`: 32 pulses near one of 128 evenly spaced
  UTC targets, downchirp compression, 1 km power bins, and full folded-gate power.
- `mpirun -np 128 range-doppler PRODUCT_DIR`: 600 seconds centred on profile 64,
  Hann slow-time window, explicit complete-support range filtering, 149896.229 Hz
  total range bandwidth with a 10% cosine edge taper, Fourier resampling and
  64-tap Kaiser-sinc fractional-delay interpolation onto 1 km bins,
  bulk phase/range alignment, Fourier transform, approximately 0.02 Hz
  displayed power bins. This is unfocused; there is no surface-dependent phase
  focusing or autofocus.
- Add `--animation` for 24 successive ten-minute windows from the experiment
  start to 20:51:58 UTC. Eight MPI groups of 16 ranks share disjoint pulses and
  collectively reduce complex voltage. Reject duplicated pulse ownership and
  exclude range bins without complete support throughout each window.
- `mpirun -np 24 plot-lunar PRODUCT_DIR --mpi-animation`: render the 24 maps
  with fixed axes and colour scale. `encode-gif FRAME_DIR OUTPUT.gif` uses a
  single global palette, verifies the frame count/canvas, and loops indefinitely.
- `plot-lunar PRODUCT_DIR`: rustplotlib PNG figures, including any available
  sparse survey and range–Doppler products.

Waveform: the analytic downchirp in `jvierine/lfm_meteor`'s `matched_filter.py::lfm`,
inspected at commit `7329760`, with duration, sampling rate and bandwidth taken
from each raw header. Correlation here has an explicit pulse-start delay axis,
whereas that meteor script uses centred convolution indexing. References have
unit amplitude; matched-filter outputs are divided by pulse sample count.
No opposite-chirp calculation is retained. Carrier Doppler is removed before
compression, and positive Doppler means approaching.

Raw I/Q is little-endian signed int32 Q,I. Header clocks are UTC+8 and are
converted to UTC. The conversion is independently supported by agreement
between recorded pointing, predicted lunar direction and recorded receive gate.
The first long-IPP sequence uses 2 ms pulses, predominantly 4 MHz LFM at 440 MHz,
with brief changes to bandwidth and carrier. The later 390 us/1 MHz/10 ms IPP
sequence cannot contain the complete 11.6 ms lunar-surface delay span without
pulse overlap. Do not infer absence of the Moon from an unavailable off-Moon
normalization region: the full folded-gate plot uses uncalibrated ADC power.

Geometry uses DE440s, `moon_pa_de440_200625.bpc`, `moon_de440_250416.tf`,
`earth_latest_high_prec.bpc`, `pck00011.tpc` and `naif0012.tls` from NAIF.
Use the DE440 `MOON_ME` frame, east-positive longitude, and a 1737.4 km sphere.
The station is WGS84 18.3492 N, 109.6222 E, with an assumed ellipsoidal height
of 60 m; the user's GPX running loop confirms the horizontal position, not a
surveyed phase-centre height. Uplink and downlink light times are solved
separately with moving Earth/station and lunar orientation at reflection.
Stored range is one-way slant range, never altitude. No DEM or north–south
ambiguity inversion has yet been applied. Both surface branches remain in the
coordinate mapping. Power is uncalibrated; no negative estimated powers are
clipped. HDF5 metadata retain processing code and conventions.

Validation: `cargo test --features mpi --lib --bin range-doppler` verifies pulse-start delay,
Doppler-correction sign, normalized matched-filter amplitude, invalid-header
rejection, and cubic interpolation of the bulk phase reference. Actual reductions
also reject duplicated/misaligned pulses and insufficient 600-second support.

## One-hour focused limb pilot

`decode-hour` runs on 128 MPI ranks and writes `focused-hour/echoes/rank-000.h5`
through `rank-127.h5`. The pilot interval is 2026-11-27 19:00–20:00 UTC:
58,065 pulses, 2 ms duration, 4 MHz bandwidth, 440 MHz carrier, 62 ms IPP.
These roughly 32 GiB of complex float32 data are the reusable intermediate:
frequency-domain regularized LFM inverse filtering, with the raw slow-time
carrier phase retained. The removed fast-time Doppler, gate delay, original
file index and header byte offset are saved per pulse. No detected-power-only
or slow-time averaged product is substituted for these echoes. Rank 0 also
retains the inverse-filter coefficients and point response. The regularization
and taper are explicit in HDF5 metadata; the normalized point-response peak
has unit complex amplitude. Native delay sampling corresponds to 37.47 m
one-way range spacing; spatial map pixels are a separate choice.

`focus-geometry` uses DE442s translations and the published DE440 lunar PA/ME
orientation, with separate uplink/downlink light time and the receive-time /
IPP-alias condition solved at each point. The two spherical patches are near
85 degree incidence on the midpoint zero-Doppler meridian: northern centre
62.6162 N, 75.0828 E; southern centre 64.0768 S, 82.7460 W. Each patch has
81 x 161 pixels, 100 m along-Doppler and 50 m outward surface spacing, over
approximately 8 x 8 km. Coordinates are in MOON_ME. There is no DEM yet.
Chebyshev representations of the delay retain numerical holdout errors in
`geometry.h5`; this is a geometry-interpolation bound, not a measured data
coherence test.

`focus-hour` (128 MPI ranks, one saved echo shard per rank) applies 64-tap
Kaiser-sinc fractional delay sampling, restores the exact stored fast-time
Doppler factor, and applies predicted surface-specific carrier phase before
summing. The full hour and each of its six successive ten-minute apertures
have their own Hann windows. Focused powers are normalized by sum of squared
weights; the plotted background comes from off-Moon decoded-power samples.
No data coherence statistic, autofocus estimate, or coherence selection is
performed. All seven maps use the same fixed surface points.

`plot-focus` produces, in order, the four-second decoded power profile near
19:30 UTC, the two full-hour branch maps, and six subapertures for each branch.
`focused-maps.h5` retains linear focused power, support counts, surface XYZ,
latitude/longitude, map-grid coordinates, and the processing implementation.
These are exploratory spherical-surface maps. Topography, station survey
uncertainty and instrumental / ionospheric phase errors have not been inverted.

### Wider overview

`wide-geometry` and `focus-wide` expand the same two patch centres to 80 x 80 km
for the same 19:00–20:00 UTC interval, reusing the immutable complex echo shards.
The 81 x 161 grid now samples 1 km along-Doppler and 0.5 km outward. This is a
sparsely sampled overview of full-bandwidth focused power, not a new spatial
average of 1 km cells. Surface geometry, inverse filter, phase correction,
aperture weights and displayed power scale remain the same as the small pilot.
Products are isolated in `focused-wide-80km`; the original small maps remain.
`plot-focus PRODUCT_DIR --maps-only` derives plot extents from stored map-grid
coordinates and renders both the hour and the six subapertures per branch.
