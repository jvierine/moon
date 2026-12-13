# October 2022 SYISR–FAST lunar observations

[October handover and reproducible runs](HANDOVER.md)

The FAST receiver sampled the 300 kHz chirp at 375 kS/s. The pulse duration was 2 ms and the pulse interval was 60 ms. The left-hand IQ channel is OC for this experiment and the right-hand channel is SC. The viewer shows OC/SC.

1. Run the unpack and decode stages of `continuous-echoes.slurm` for the complete input sequence. Decode reads adjacent files at frame boundaries. Run its off-echo stage against the same unpacked frames, using a separate output directory. The control gate starts 6,500 samples later. Each output carries the valid pulse mask and absolute gate delays. The per-pulse noise estimates are diagnostics.
2. Run `fft-patch-looks` on each polarization and the matching control with the same full dwell, time and phase corrections, LOLA patch centres, empirical angular law and fractional-delay focusing. Use `--patch-batch` to bound the Fourier grid memory allocated by each MPI rank. Apply the same aperture to the echo and the control.
3. Register both radar channels to the LROC WAC mosaic. For a patch with independent optical ties in both channels, use their common translation. Pass the signed east and north **radar offsets** in km to `fast-patch-calibration`. The output resamples both powers onto the optical coordinates. Inspect the independent shifts and their spatial variation before interpreting individual features.
4. Supply the PDS Level 2 polarized, depolarized and incidence images to `fast-patch-calibration`, including each detached label. The program restores the angular laws and subtracts the mean focused control power before estimating the channel scales on alternating 10 km blocks. The other blocks measure transfer errors. Signed outputs are normalized radar cross sections per unit lunar surface area (m²/m²). Multiply by cell area in square metres for integrated cell cross section. The archive estimates up to 3 dB uncertainty in its own absolute scale. Differences between reference quadrangles and directional gain errors can add to this uncertainty.
5. Run `fast-globe-tiles` on a directory of co-registered calibrated HDF5 maps. File order gives priority in overlaps. Coarser display levels sum signed OC and SC on common measured area before computing the ratio. A 250 m grid gives the sample spacing. Effective resolution depends on geometry, bandwidth and aperture.

`fast-gate-spectrum` tests the fractional-delay correction on a synthetic echo using actual gate histories. Compare real lunar gates and disjoint control gates separately. `fast-fit-receive` fits gain variation to reference tiles and tests transfer on held-out quadrangles.

For a cross-pointing check, run `fast-overlap-powers` with the reference tile directory and the fitted gain model. Feed the resulting paired observations and the same gain model to `fast-overlap-gain`. The latter fits the same terrain through different FAST pointings and withholds groups of 256 km blocks to test the additional correction. `plot-fast-gain-check` displays how the residual changes with distance from beam centre. The saved gain offsets and slopes constrain relative response. Their use as an absolute correction requires an external scale.

`fast-echo-envelope` reads one continuous echo shard in bounded HDF5 batches. It returns separate per-pulse power measurements for four interleaved lunar gate sets and the off-echo diagnostics. Comparing the independent gates during a background excursion tests whether the recorded lunar echo changed at the same time.

### Full nearside and power calibration

The October 18 array pointings and the October 20 polar dwell contribute signed paired powers. The common surface grid is Lambert azimuthal equal-area, centred at 0° E, 5° S. The illumination mask is the union of the simultaneous spherical station horizons at the available time samples. The 1 km grid and the 250 m polar and local grids specify sampling. They do not establish the resolving power of individual observations.

Use the two finite-bandwidth gap rounds and independent off-echo controls when building the full product. The following sequence uses the existing continuous voltages, focused patches, dwell windows, gain reference tiles and engineering records. The packaging step reads every contributing finite pair in linear power. Each new packed pyramid must have an empty destination.

1. Run `fast-tx-field` with the Sanya 30 s records, recorded steering, DE440 and Earth orientation. Compare the monostatic range gates with `fast-sanya-cal-check`. This tests the two-way response. One-way illumination in the bistatic map uses the logged steering with the 440 MHz phase reference, the received carrier, the east and north power beamwidths and the one-way elevation factor. `fast-fit-receive` accepts the transmit and bistatic path field after the maximum-offset argument. Fit the residual receive and dwell terms, then run `fast-overlap-powers` and `fast-overlap-gain` with the same model.
2. `fast-gap-centres`, `focus-wide-gaps.slurm` and `fast-gap-power` produce paired measured powers for the cells missing from all previous dwells. For a refinement round supply the previous round's coverage. Give `fast-gap-power` both raw patch directories as a colon-separated list and pass `--retain-overlap`. This preserves supplemental measurements on both sides of the original coverage boundary. Pass the combined sparse directory to `fast-wide-mosaic`. Same-dwell measurements share one aperture weight. The patch footprint and original coverage taper weight the signed powers across their overlap. The first pass writes the broad dwell-transfer fit. Run `fast-pair-closure` on it to estimate the shared polarization correction as a function of distance from the October 18 Doppler fold. Repeat the mosaic with the broad fit as the last positional argument and `--fold-response <fold-fit.h5>`. This correction uses repeats of the same terrain, with 192 km regions held out of the narrow fold fit. It cannot unmix the opposite-hemisphere power on its own.
3. Apply `fast-common-scale` to the wide product and the native footprints. Use `fast-patch-overlap` before adding the large polar HDF5 product to the output folder. `fast-polar-native` transfers the October 20 aperture to the common scale and `fast-polar-texture` exports its 300 km polar detail. `fast-globe-tiles` exports the wide, polar and locally focused estimates together. The native polar crop and its parent tiles must use the same encoding ranges and release version.
4. `fast-cell-area` compares the differential surface Jacobian with a finite delay–Doppler bin over a sphere, using both station ranges and the recorded dwell times. `fast-specular-closure` compares the first native delay gates with the forward-projected map. `fast-independent-reference` accepts additional Level 2 quadrangles excluded from calibration. These independent checks quantify residual error in the common absolute scale, the opposite-branch ambiguity and the low-incidence power. The data product retains signed values for both channels.

### October 2022 gain transfer for the globe

Run the two stages in separate, empty output directories. Use the same input wide mosaic in both runs.

```sh
fast-common-scale WIDE NATIVE_DIR DWELL_COMPARISONS SOUTH_COMPARISONS MODEL BASELINE DATA_ROOT
# Run fast-specular-closure with BASELINE/wide.h5 to produce BASELINE_CLOSURE.
fast-common-scale WIDE NATIVE_DIR DWELL_COMPARISONS SOUTH_COMPARISONS MODEL RELEASE DATA_ROOT BASELINE_CLOSURE
fast-boundary WIDE OLD_RELEASE/wide.h5 RELEASE/wide.h5 CUT.png
```

The model uses 5,915 almost complete 32 km blocks. Fit OC and SC offsets jointly with a robust weight on their combined residual. Each channel has seven coefficients. The inputs are incidence, position relative to the mean October 18 Doppler fold and the sum of the 12 nominal receiver weights. The fold predictor uses the smoothed absolute projection on the fold normal divided by the sine of incidence. The observed archive footprint determines which blocks enter the regression. Its boundary has no role in evaluation. The gain grid has 8 km spacing. Interpolate the gain in dB and multiply signed powers by the corresponding linear factors.

Inside 20 degrees the reference data do not constrain azimuthal variations. Use the azimuthal mean log gain at 28 degrees and transition smoothly to the full model by 36 degrees. The second run fits one additional amplitude per channel to first-pass range-profile residuals from 3 to 17 degrees. Its shape is the square of the positive part of 1 − (angle / 18°)². Keep the second pass out of this fit. The innermost gate is excluded. The 11 local maps each receive a constant per-channel transfer estimated on half the overlapping 20 km blocks. Their boundaries no longer change wide-map values. The last two columns of the local transfer table are corrections added to the local map in dB.

Across a western cut at x = −996 km, the OC change between northings 184 and 312 km fell from 7.05 to 0.31 dB. The comparison uses the same 32 × 16 km signed-power means. This checks continuity only. Median absolute residuals on 96 km blocks held out from the last fit increased from 0.33/0.43 dB to 0.71/0.92 dB for OC/SC. The previous local estimator could borrow nearby reference values. On two whole quadrangles excluded from fitting, the median FAST minus archive differences improved in both channels.

| Region | Previous OC (dB) | Revised OC (dB) | Previous SC (dB) | Revised SC (dB) |
| --- | ---: | ---: | ---: | ---: |
| Curie | −3.01 | −1.55 | −3.46 | −2.85 |
| Orientale | −2.84 | −1.88 | −1.37 | −1.03 |

These are empirical transfers for the October observations. Their remaining errors include angular response, reference-map differences and unresolved opposite-branch power. The fit cannot determine transmitter power and receiver gain separately.

### Permanent shadow


`scripts/fast/download-psr.sh OUT_DIR` builds textures from the NASA Goddard fine and regional LOLA shadow products. Catalogue markers give site centres. `scripts/fast/global-shadow-search.sh OUT_DIR KERNEL_DIR CSPICE_LIB` runs the global solar-transit exclusion, searches actual solar positions over a nodal cycle, then tests unresolved lower-latitude terrain against the continuous solar-disk envelope. The input samples are the vertices of the native PDS grid. Target lists store lunar coordinates. Render the search with `plot-shadow-search` on polar equal-area axes. The official higher-resolution polar maps retain priority over the coarse global exclusion test.

### FAST display revision 12

Keep the original OC and SC pyramids. Generate a separate OC/SC pyramid with
`FAST_RATIO_ONLY=1 fast-globe-tiles` and the same source and encoding arguments in
a fresh destination. Rebuild the polar RGB texture with `fast-polar-texture`.
On the native equal-area grid, average paired signed powers with the separable
Hann interior [1, 2, 1] / 4. Require half the nominal weight, a measured centre
and a signed sum exceeding half the weighted absolute sum in both channels.
Retry failures using the seven interior taps of a nine-point Hann. Omit failures
from the ratio. This is a cancellation check and does not measure thermal SNR.

The default display subtracts a smooth approximation to the central rise in
one-degree annular medians on the October 18 wide map. The central direction
is the normalized sum of the two station unit vectors over the sector states.
The OC and SC log-power terms are 11.8 and 5.8 dB times exp(−(angle/width)²),
with widths 15 and 10.5 degrees and a cubic taper from 22 to 32 degrees.
The unresolved central bin is excluded from the approximation. The checkbox
restores the observed-incidence display. HDF5 and OC/SC retain the physical
angular dependence.
