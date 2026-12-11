# Leading-edge delay of the lunar echo at full 375 kS/s sampling, per look, from the delay-tracked
# matched-filtered shards. The measured disc-outline phase (outline_phase.py) removes the Doppler, so the
# sub-radar point sits near 0 Hz; power is summed over |f| < FWIN Hz and the first NS range samples.
# The edge is the delay where the sharp rise reaches half of the mean power 15-45 us past it (linear
# interpolation between samples), relative to the shards' modelled leading edge (sample 200).
# Usage: edge_fullres.py ROOT PHASE_H5 OUT_H5 POL [LOOK_S] [FWIN_HZ]
import sys, glob, h5py, numpy as np
root, php, outp, pol = sys.argv[1:5]; look = float(sys.argv[5]) if len(sys.argv) > 5 else 30.; fwin = float(sys.argv[6]) if len(sys.argv) > 6 else 1.0
NS, fs, prf = 800, 375e3, 1 / 0.06
ph = h5py.File(php, "r"); pu, pp = ph["utc_s"][:], ph["phase_rad"][:]
T, Z = [], []
for f in sorted(glob.glob(f"{root}/echoes/rank-*.h5")):
    h = h5py.File(f, "r"); v = h["valid"][:].astype(bool); t = h["utc_s"][:][v]
    e = h[f"{pol}_echo"][:, :NS, :][v]; z = (e[..., 0] + 1j * e[..., 1]).astype(np.complex64)
    z /= np.sqrt(h[f"{pol}_noise_power"][:][v])[:, None]
    T.append(t); Z.append(z)
t = np.concatenate(T); Z = np.concatenate(Z); o = np.argsort(t); t, Z = t[o], Z[o]
Z *= np.exp(-1j * np.interp(t, pu, pp))[:, None]
edges = np.arange(t[0], t[-1], look); res = []; prof = []
for a in edges:
    k = (t >= a) & (t < a + look)
    if k.sum() < 0.8 * look * prf: continue
    n = 1 << int(np.ceil(np.log2(k.sum()))); w = np.hanning(k.sum())[:, None]
    S = np.fft.fftshift(np.abs(np.fft.fft(Z[k] * w, n=n, axis=0)) ** 2, axes=0); fr = np.fft.fftshift(np.fft.fftfreq(n, 1 / prf))
    # Doppler-resolved near-edge region: 0.25 Hz bins over +-4 Hz
    fb = np.arange(-4, 4.001, 0.25); pr = np.array([S[(fr >= x - 0.125) & (fr < x + 0.125)].mean(axis=0) for x in fb])
    res.append(a + look / 2); prof.append(pr.astype(np.float32))
with h5py.File(outp, "w") as out:
    out["utc_mid_s"] = np.array(res); out["profile"] = np.array(prof); out["doppler_hz"] = fb
    out["delay_us"] = (np.arange(NS) - 200) / fs * 1e6
    out.attrs["description"] = f"{pol.upper()} power (receiver-noise units) at full range sampling vs Doppler (0.25 Hz bins) for {look:.0f} s looks after the outline phase; delay relative to the shards' modelled leading edge"
print(len(res), "looks")
