# Jicamarca 2015 local autofocus

Run `bash run-scan21.sh` from this calibrated v20 workspace. The command uses
Cargo and requires the HDF5 development libraries.
It generates a local candidate. Publication is a separate step.
Do not run two copies concurrently.

The inputs include tracked.h5, pass.h5, fold.h5, lunar elevation, the regional
phase products and the original v20 assembly inputs referenced in assemble21.rs.
The checkpoint names are specific to this observation and implementation.
Keep scan21/ for resuming. Use a fresh checkpoint directory if changing
the voltages, geometry, sampling, phase model or time bounds.

## Processing
* scan21.rs lays out 381 mirror pairs on the visible cap in Doppler coordinates.
  The central ambiguity band is masked. Each patch has its own 161 × 161
  orthographic grid at 1.5 km spacing. The two complex receiver streams are
  tracked over 4,080 slow-time samples with a terrain model and fractional range
  interpolation. Each hemisphere has a separate phase history and signed
  interferometric power estimate. The initial western screen applies to
  x < −0.55 and z < 0.38 in observer coordinates.
* scan_smooth.rs optimizes image concentration across the patch.
  scan_balanced.rs weights nine subregions separately. Both remove piston and
  linear phase from the residual and smooth updates in time. The phase arrays
  store additive corrections in radians at 4.992 s cadence. The six stored
  states correspond to iterations 0, 2, 4, 8, 16 and 32.
* assemble21.rs reproduces the prior map first. It checks both models at
  iterations 8, 16 and 32. Model 0 is smooth and model 1 is balanced.
  scan21-audit.h5 records the metrics by patch. The applied scale matches mean
  positive power on the common support. The stored source estimates remain
  signed. Candidate footprints taper at their edges.
* verify21.rs reopens the actual packed tiles and compares profiles through
  separated bright returns along the tangent to the local equal-delay contour.
  Equivalent width is integrated profile power divided by peak power in a
  fixed window. The scan compares the median of new / previous width ratios.
  scan21-delivered.h5 contains longitude and latitude in degrees, median width
  ratio, median absolute centroid shift in km, retained local power fraction
  capped per feature, and positive sample count ratio. A failed patch is
  excluded and the mosaic rebuilt. Overlapping neighbours may still contribute.
* inspect21.rs renders comparisons. Run `bash build-jro.sh coverage21 &&
  /tmp/coverage21` after the final checks to regenerate the coverage figure.

These are in-sample image checks. They cannot establish absolute resolution,
independent TEC, astrometric accuracy, or the physical origin of individual peaks.
Only the Pol tiles are intended for deployment. The color viewer shares Pol
brightness and uses the existing ratio. Cross-pol and ratio require separate
reprocessing for quantitative polarization comparisons.
