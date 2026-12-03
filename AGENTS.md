# Moon radar analysis

Use Rust for processing, CSPICE geometry, tests and figures; use rustplotlib's default style.
Prefer MPI for distributed scientific compute. Submit reductions to Slurm on the Sanya
cluster, normally 128 ranks on one node. Read the cluster ~/README before running jobs.
Keep raw recordings, kernels, ephemeris tables, decoded voltages, plots and other products
outside Git. Internal scientific products are HDF5, never CSV. Preserve complex voltages,
signed estimates, UTC timestamps, waveform/filter responses, units and processing metadata.
Do not render source-code names, paths or build credits in scientific figures or captions.
Never call an oversampled grid the physical resolution. Distinguish regularized inverse
filtering from matched filtering. Quantify phase interpolation, pulse support, synthetic
PSFs and coherence before interpreting a focused image. State the terrain/shape model.
Preserve historical reference scripts under legacy; production work is Rust.
Power-map colormaps must be grayscale: black is low power, white is high power.
Never use a latitude-longitude grid for anything on a sphere (maps, inversions, binning,
statistics); always use an equal-area grid.
Keep spatial display weights distinct from the temporal aperture and range-filter tapers.
