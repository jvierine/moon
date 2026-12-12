# Short unfocused range-Doppler looks of a whole FAST day from the delay-tracked echo shards, for
# fitting the lunar disc outline. Shards start 200 samples before the modelled (ephemeris) leading edge,
# so delay is relative to the model. The Moon-centre Doppler predicted from the ephemeris (pred1s,
# integrated to phase) and the constant LO offset are removed coherently; Hann-weighted FFT over each
# look; power summed over DEC range samples; normalised by the receiver noise. The per-pulse noise estimate is
# itself noisy (~12% rms) and occasionally hit by interference (up to 7x); dividing each pulse by it amplitude-
# modulates the echo and spreads every range row across all Doppler bins. So the noise is a 201-pulse running
# median, and pulses whose noise exceeds 1.3x that median (interference) are set to zero.
# With PHASE_H5 (outline_phase.py / reg_phase.py output: phase_rad = -2 pi integral of (Doppler error + LO)) that
# calibrated phase replaces the LO file and is removed with the correct sign, so the Moon centre sits at 0 Hz;
# NF sets the FFT length (zero padding / Doppler bins over the 16.67 Hz PRF).
# Each shard window starts at an integer sample, so its true delay (gate_delay_s) drifts against the model by up
# to one sample in a ~1.5 s sawtooth; that periodic envelope shift modulates every range bin and puts ghost copies
# of the disc at harmonics of ~0.67 Hz. Each pulse is therefore shifted by its fractional residual (band-limited
# FFT shift, zero-padded) so window sample 200 is exactly the modelled leading edge.
# Usage: rdlooks.py ROOT PRED1S_H5 OUT_H5 POL LOOK_S [DEC] [PHASE_H5 NF]
import sys, glob, h5py, numpy as np
from scipy.ndimage import median_filter
root, predp, outp, pol, look = sys.argv[1], sys.argv[2], sys.argv[3], sys.argv[4], float(sys.argv[5])
dec = int(sys.argv[6]) if len(sys.argv) > 6 else 10
cal = sys.argv[7] if len(sys.argv) > 7 else None; NF = int(sys.argv[8]) if len(sys.argv) > 8 else 512
files = sorted(glob.glob(root + "/echoes/rank-*.h5"))
ut = []; idx = []
for i, f in enumerate(files):
    h = h5py.File(f, "r"); u = h["utc_s"][:]; v = h["valid"][:]
    for j in np.where(v > 0)[0]: ut.append(u[j]); idx.append((i, j))
ut = np.array(ut); o = np.argsort(ut); ut = ut[o]; idx = [idx[k] for k in o]
p = h5py.File(predp, "r"); pt = p["utc_s"][:]
# pred1s is computed at its own carrier_hz; scale to the fitted carrier the LO offset refers to (430.2193 MHz)
pf = p["centre_doppler_hz"][:] * 430.2193e6 / p["carrier_hz"][0]; le = p["leading_edge_delay_s"][:]
lo = h5py.File(root + "/lo-offset-phase.h5", "r"); lt, lp = lo["utc_s"][:], lo["phase_rad"][:]
if cal: c = h5py.File(cal, "r"); ct, cp = c["utc_s"][:], c["phase_rad"][:]
# centre phase: integral of the predicted centre Doppler (cycles) relative to the start of the day
cyc = np.concatenate([[0], np.cumsum(0.5 * (pf[1:] + pf[:-1]) * np.diff(pt))])
def centre_phase(t): return 2 * np.pi * np.interp(t, pt, cyc)
edges = np.arange(ut[0], ut[-1], look)
handles = {}
def get(i):
    if i not in handles: handles[i] = h5py.File(files[i], "r")
    return handles[i]
maps = []; tmid = []; npul = []
for t0 in edges:
    k = np.where((ut >= t0) & (ut < t0 + look))[0]
    if len(k) < 0.8 * look / 0.06: continue
    Z = np.empty((len(k), 4800), np.complex64); nz = np.empty(len(k))
    gd = np.empty(len(k))
    for r, kk in enumerate(k):
        i, j = idx[kk]; h = get(i); e = h[pol + "_echo"][j]; Z[r] = e[:, 0] + 1j * e[:, 1]; nz[r] = h[pol + "_noise_power"][j]; gd[r] = h["gate_delay_s"][j]
    sh = ((np.interp(ut[k], pt, le) - 200 / 375e3) - gd) * 375e3     # samples: z_new(n) = z(n + sh)
    NP = 8192; kf = np.fft.fftfreq(NP)
    for a in range(0, len(k), 500):
        b = min(a + 500, len(k)); Zp = np.fft.fft(Z[a:b], n=NP, axis=1)
        Zp *= np.exp(2j * np.pi * kf[None, :] * sh[a:b, None]); Z[a:b] = np.fft.ifft(Zp, axis=1)[:, :4800]
    tt = ut[k]
    ph = centre_phase(tt) - np.interp(tt, ct, cp) if cal else centre_phase(tt) + np.interp(tt, lt, lp)
    Z *= np.exp(-1j * ph)[:, None].astype(np.complex64)
    ns = median_filter(nz, size=201, mode='nearest'); bad = nz > 1.3 * ns
    Z /= np.sqrt(ns)[:, None]; Z[bad] = 0
    # regular pulse grid is assumed (60 ms IPP); gaps are rare and only smear
    w = np.hanning(len(k)).astype(np.float32)
    nf = NF; F = np.fft.fftshift(np.fft.fft(Z * w[:, None], n=nf, axis=0), axes=0)
    P = (np.abs(F) ** 2) / (w ** 2).sum()
    P = P[:, :4800 // dec * dec].reshape(nf, -1, dec).mean(axis=2)
    maps.append(P.T.astype(np.float32)); tmid.append(tt.mean()); npul.append(len(k))
    print("%.0f %d pulses, %d interference pulses zeroed" % (tt.mean(), len(k), bad.sum()), flush=True)
fr = np.fft.fftshift(np.fft.fftfreq(NF, 0.06))
with h5py.File(outp, "w") as out:
    out.create_dataset("rd_log10_power", data=np.log10(np.maximum(np.array(maps), 1e-6)).astype(np.float16), compression="gzip")
    out["utc_mid_s"] = np.array(tmid); out["pulses"] = np.array(npul); out["doppler_hz"] = fr
    out["delay_from_model_edge_s"] = ((np.arange(4800 // dec) * dec + (dec - 1) / 2) - 200) / 375e3
    calnote = " with calibrated phase " + cal if cal else ""
    out.attrs["description"] = f"{pol.upper()} range-Doppler looks of {look:.0f} s from delay-tracked shards; delay relative to the modelled leading edge; ephemeris Moon-centre Doppler and LO offset removed{calnote}; log10 of power over receiver noise, {dec}-sample range means"
