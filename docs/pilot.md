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
