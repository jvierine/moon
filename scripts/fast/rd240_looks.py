# Display files for the calibrated 4-minute range-Doppler looks (rdlooks.py with the calibrated focusing phase):
# Doppler is already centred by the phase; the leading-edge delay offset measured by the 30 s disc-outline fit
# (fit_outline.py, median over the look) is removed from the delay axis. Writes look-NNN.h5 for plot-range-doppler.
# Optional FD: average power over FD Doppler bins (display size).
# Usage: rd240_looks.py RD_H5 OUTLINE_H5 OUT_DIR LABEL [FD]
import sys, os, h5py, numpy as np
rdp, op, outd, label = sys.argv[1:5]; FD = int(sys.argv[5]) if len(sys.argv) > 5 else 1
R, C = 1737.4, 299792.458
os.makedirs(outd, exist_ok=True)
h = h5py.File(rdp, "r"); p = h["rd_log10_power"]; dl = h["delay_from_model_edge_s"][:]; fr = h["doppler_hz"][:]; tm = h["utc_mid_s"][:]
fit = h5py.File(op, "r")["fit"][:]
for l in range(p.shape[0]):
    m = abs(fit[:, 0] - tm[l]) < 120; ddel = np.median(fit[m, 1]) * 1e-6 if m.any() else 0.
    a = np.clip(p[l].astype(float), -5, 12); P = (10 ** a).reshape(a.shape[0], -1, FD).mean(axis=2); f = fr.reshape(-1, FD).mean(axis=1)
    with h5py.File(f"{outd}/look-{l:03d}.h5", "w") as o:
        o["range_doppler_snr"] = (P - 1).astype(np.float32); o["range_doppler_doppler_hz"] = f
        o["range_doppler_delay_from_centre_s"] = dl - ddel - 2 * R / C
        o["utc_look_start_end_s"] = np.array([tm[l] - 120, tm[l] + 120]); o["phase_correction_applied"] = np.array([1.])
        o.attrs["subtitle"] = f"{label}, coherent 240 s look, calibrated Doppler track, delay {ddel * 1e6:+.0f} us removed"
