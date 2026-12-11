# Fit the lunar disc outline in short unfocused range-Doppler looks (rdlooks.py) to the ephemeris.
# For each look, surface points of the 1737.4 km sphere visible from both Sanya and FAST are mapped to
# (delay from the modelled leading edge, Doppler from the modelled Moon centre) with CSPICE geometry
# at the look's mid time (430.2193 MHz), giving the predicted disc support on the look's grid. The
# offsets (delay, Doppler) maximising the normalised cross-correlation of the edge maps (gradient
# magnitude of smoothed log power vs of the smoothed support) are the model errors: the observed
# outline lies at predicted + offset. Parabolic sub-bin refinement.
# Usage: fit_outline.py RD_H5 PRED1S_H5 OUT_H5 [MAX_DELAY_US MAX_DOPPLER_HZ]
import sys, h5py, numpy as np, spiceypy as sp, datetime as dt
from scipy import ndimage
rdp, predp, outp = sys.argv[1:4]
mdt = float(sys.argv[4]) if len(sys.argv) > 4 else 400.; mdf = float(sys.argv[5]) if len(sys.argv) > 5 else 1.5
K = "/Users/jvi019/src/moon-claude/local/n30/kernels/"
for k in ["naif0012.tls", "pck00011.tpc", "de440s.bsp", "earth_latest_high_prec.bpc", "moon_pa_de440_200625.bpc", "moon_de440_250416.tf"]: sp.furnsh(K + k)
def site(la, lo, hk): return np.array(sp.georec(np.radians(lo), np.radians(la), hk, 6378.1366, (6378.1366 - 6356.7519) / 6378.1366))
TX = site(18.3492, 109.6222, 0.06); RX = site(25.652944, 106.855667, 1.11); R = 1737.4; C = 299792.458; FC = 430.2193e6
def frame(t):
    et = sp.str2et(dt.datetime.fromtimestamp(t, dt.timezone.utc).strftime("%Y-%m-%dT%H:%M:%S.%f"))
    mo = sp.spkpos("MOON", et, "ITRF93", "LT", "EARTH")[0]
    return mo, sp.pxform("MOON_ME", "ITRF93", et - np.linalg.norm(mo) / C)
n = 300000; i = np.arange(n) + 0.5; z = 1 - 2 * i / n; ph = np.pi * (1 + 5 ** 0.5) * i
X = np.c_[np.sqrt(1 - z * z) * np.cos(ph), np.sqrt(1 - z * z) * np.sin(ph), z]
def pts(t):
    mo, A = frame(t); P = mo + R * (X @ A.T); N = X @ A.T
    vis = (np.einsum("ij,ij->i", TX - P, N) > 0) & (np.einsum("ij,ij->i", RX - P, N) > 0)
    return np.linalg.norm(P - TX, axis=1) + np.linalg.norm(P - RX, axis=1), vis, np.linalg.norm(mo - TX) + np.linalg.norm(mo - RX)
r = h5py.File(rdp, "r"); LOG = "rd_log10_power" in r; RD = r["rd_log10_power"] if LOG else r["rd_power"]; tm = r["utc_mid_s"][:]; fr = r["doppler_hz"][:]; dl = r["delay_from_model_edge_s"][:]
p = h5py.File(predp, "r"); pt = p["utc_s"][:]; ple = p["leading_edge_delay_s"][:]
pfc = p["centre_doppler_hz"][:] * FC / p["carrier_hz"][0]
ddl = dl[1] - dl[0]; dfr = fr[1] - fr[0]
def edge(a, s): return ndimage.gaussian_gradient_magnitude(a, s)
only = set(int(x) for x in sys.argv[6].split(",")) if len(sys.argv) > 6 else None
MODE = __import__("os").environ.get("MODE", "edge")
rows = []
for l, t in enumerate(tm):
    if only and l not in only: continue
    S = 10 ** RD[l].astype(np.float64) if LOG else np.nan_to_num(RD[l].astype(np.float64), posinf=65504.)   # (delay, Doppler)
    p0, vis, c0 = pts(t); p1, _, c1 = pts(t + 1.)
    dop = -(p1 - p0) / C * FC                                     # Hz per point
    dcen = -(c1 - c0) / C * FC
    # the RD map removed the pred1s centre Doppler; this model's own centre Doppler should agree
    # outline relative to this model's own Moon-centre Doppler and leading edge, so the fitted offsets
    # are the errors of the shard reference (delay) and of the removed centre Doppler
    fx = dop[vis] - dcen
    tx = (p0[vis] - p0[vis].min()) / C
    M, _, _ = np.histogram2d(tx, fx, bins=[np.append(dl - ddl / 2, dl[-1] + ddl / 2), np.append(fr - dfr / 2, fr[-1] + dfr / 2)])
    L = np.log10(np.clip(ndimage.gaussian_filter(S, 1.0), 1e-3, None))
    if MODE == "signed":
        # signed limb template: +1 where the disc starts (lowest Doppler at each delay), -1 where it ends;
        # matched to the observed Doppler derivative of log power, so the edges of the beam footprint
        # inside the disc (which come in both signs) do not pull the fit
        T = np.zeros_like(M); occ = M > 0
        for jb in range(M.shape[0]):
            k = np.where(occ[jb])[0]
            if len(k): T[jb, k.min()] += 1; T[jb, k.max()] -= 1
        em = ndimage.gaussian_filter(T, 1.0); eo = ndimage.gaussian_filter1d(L, 1.5, axis=1, order=1)
    else:
        Ms = ndimage.gaussian_filter((M > 0).astype(float), 1.0)
        eo, em = edge(L, 1.5), edge(Ms, 1.5)
    nt, nf = int(mdt * 1e-6 / ddl), min(int(mdf / dfr), len(fr) // 2 - 1)
    a = eo - eo.mean(); b = em - em.mean(); pad = 2 * nt + 2
    A = np.fft.fft2(np.pad(a, ((0, pad), (0, 0)))); B = np.fft.fft2(np.pad(b, ((0, pad), (0, 0))))
    full = np.real(np.fft.ifft2(A * np.conj(B))) / np.sqrt((a * a).sum() * (b * b).sum())   # full[jt, jf]: b shifted by (jt, jf)
    cc = np.array([[full[jt % full.shape[0], jf % full.shape[1]] for jf in range(-nf, nf + 1)] for jt in range(-nt, nt + 1)])
    jt, jf = np.unravel_index(np.argmax(cc), cc.shape)
    def para(m, c, q): d = m - 2 * c + q; return 0. if d == 0 else 0.5 * (m - q) / d
    st = (jt - nt + (para(cc[jt - 1, jf], cc[jt, jf], cc[jt + 1, jf]) if 0 < jt < 2 * nt else 0)) * ddl
    sf = (jf - nf + (para(cc[jt, jf - 1], cc[jt, jf], cc[jt, jf + 1]) if 0 < jf < 2 * nf else 0)) * dfr
    rows.append([t, st * 1e6, sf, cc[jt, jf], cc[nt, nf], dcen - np.interp(t, pt, pfc)])
    print(f"{t:.0f}: delay offset {st*1e6:+7.1f} us, Doppler offset {sf*1e3:+7.1f} mHz, ncc {cc[jt,jf]:.3f} (at zero {cc[nt,nf]:.3f}); model-vs-pred1s centre Doppler {rows[-1][5]*1e3:+.1f} mHz", flush=True)
with h5py.File(outp, "w") as o:
    o["fit"] = np.array(rows)
    o.attrs["columns"] = "utc_mid_s, delay_offset_us, doppler_offset_hz, ncc_best, ncc_at_zero, centre_doppler_model_minus_pred1s_hz"
    o.attrs["description"] = "Disc-outline fit of short range-Doppler looks: the observed outline lies at the ephemeris prediction plus (delay_offset, doppler_offset)"
