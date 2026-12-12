# Range-Doppler looks (rdlooks.py) with the full Doppler and delay calibration applied, for display.
# rdlooks.py removed the LO offset with the wrong sign, leaving a constant 2 LO - PRF; the disc-outline fit
# (fit_outline.py) measures the total remaining Doppler and delay offset of each 30 s look. Each look is
# shifted by its fitted Doppler (circular shift, the spectrum is periodic in the PRF; nearest bin) and its
# fitted delay, so the Moon centre sits at 0 Hz and the leading edge at 0 delay.
# Usage: rd_calibrated.py RD_H5 OUTLINE_H5 OUT_DIR STEP LABEL
import sys, os, h5py, numpy as np
rdp, op, outd, step, label = sys.argv[1], sys.argv[2], sys.argv[3], int(sys.argv[4]), sys.argv[5]
R, C = 1737.4, 299792.458
os.makedirs(outd, exist_ok=True)
h = h5py.File(rdp, "r"); p = h["rd_log10_power"]; dl = h["delay_from_model_edge_s"][:]; fr = h["doppler_hz"][:]; tm = h["utc_mid_s"][:]
fit = h5py.File(op, "r")["fit"][:]                     # utc, delay offset (us), Doppler offset (Hz), ...
df = fr[1] - fr[0]
for l in range(0, p.shape[0], step):
    k = np.argmin(abs(fit[:, 0] - tm[l])); ddel, dfr = fit[k, 1] * 1e-6, fit[k, 2]
    a = np.clip(p[l].astype(float), -5, 12)
    a = np.roll(a, -int(round(dfr / df)), axis=1)
    with h5py.File(f"{outd}/look-{l:03d}.h5", "w") as o:
        o["range_doppler_snr"] = (10 ** a - 1).astype(np.float32); o["range_doppler_doppler_hz"] = fr
        o["range_doppler_delay_from_centre_s"] = dl - ddel - 2 * R / C
        o["utc_look_start_end_s"] = np.array([tm[l] - 15, tm[l] + 15]); o["phase_correction_applied"] = np.array([1.])
        o.attrs["subtitle"] = f"{label}, 30 s look, calibrated: Doppler {-dfr:+.2f} Hz, delay {-fit[k, 1]:+.0f} us applied"
