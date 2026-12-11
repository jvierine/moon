# Register each 18 Oct dwell to LROC WAC along its Doppler direction only.
# The autofocus removes the linear part of each dwell's phase, i.e. a constant Doppler offset, so every
# dwell may be displaced along the local Doppler gradient by an unknown amount. For each dwell the
# Doppler gradient at the footprint centroid is mapped into the equal-area mosaic plane (direction u,
# rate Hz per km, CSPICE bistatic geometry Sanya -> Moon -> FAST, 430.2 MHz), and the radar OC map is
# shifted by s*u (s from -300 to +300 km) to maximise the normalised cross-correlation with WAC.
# Edge maps (smoothed gradient magnitude) and levels (dB vs DN) are both scored; s and the implied
# Doppler offset s*rate are written per dwell.
# Usage: register_doppler.py WAC_H5 GAIN_DIR OUT_H5 SQ_DWELL_H5...
import sys, h5py, numpy as np, spiceypy as sp, datetime as dt
from scipy import ndimage
wacp, gdir, outp, files = sys.argv[1], sys.argv[2], sys.argv[3], sys.argv[4:]
K = "/Users/jvi019/src/moon-claude/local/n30/kernels/"
for k in ["naif0012.tls", "pck00011.tpc", "de440s.bsp", "earth_latest_high_prec.bpc", "moon_pa_de440_200625.bpc", "moon_de440_250416.tf"]: sp.furnsh(K + k)
def site(la, lo, hk): return np.array(sp.georec(np.radians(lo), np.radians(la), hk, 6378.1366, (6378.1366 - 6356.7519) / 6378.1366))
TX = site(18.3492, 109.6222, 0.06); RX = site(25.652944, 106.855667, 1.11); R = 1737.4; LAM = 299792.458 / 430.2e6
def frame(t):
    et = sp.str2et(dt.datetime.fromtimestamp(t, dt.timezone.utc).strftime("%Y-%m-%dT%H:%M:%S.%f"))
    mo = sp.spkpos("MOON", et, "ITRF93", "LT", "EARTH")[0]
    return mo, sp.pxform("MOON_ME", "ITRF93", et - np.linalg.norm(mo) / 299792.458)
def path(x, t):
    mo, A = frame(t); p = mo + R * (A @ x); return np.linalg.norm(p - TX) + np.linalg.norm(p - RX)
def doppler(x, t): return -(path(x, t + 0.5) - path(x, t - 0.5)) / LAM     # Hz
def body(lon, lat):
    lon, lat = np.radians(lon), np.radians(lat); return np.array([np.cos(lat) * np.cos(lon), np.cos(lat) * np.sin(lon), np.sin(lat)])
L0, F0 = 0., np.radians(-5.)
def laea(x):
    lat = np.arcsin(x[2]); lon = np.arctan2(x[1], x[0]) - L0
    k = np.sqrt(2 / (1 + np.sin(F0) * np.sin(lat) + np.cos(F0) * np.cos(lat) * np.cos(lon)))
    return R * k * np.array([np.cos(lat) * np.sin(lon), np.cos(F0) * np.sin(lat) - np.sin(F0) * np.cos(lat) * np.cos(lon)])
w = h5py.File(wacp)["wac_dn"][:]; HALF = 1700.
def place(f):
    h = h5py.File(f); oc = h["oc_power"][:]; n = oc.shape[0]; half = h["half_width_km"][0]; cx, cy = h["crop_centre_km"][:]
    i0 = int(round(cx - half + HALF)); j0 = int(round(cy - half + HALF)); full = np.full(w.shape, np.nan, np.float32)
    a0, b0 = max(j0, 0), max(i0, 0); a1, b1 = min(j0 + n, w.shape[0]), min(i0 + n, w.shape[1])
    full[a0:a1, b0:b1] = oc[a0 - j0:a1 - j0, b0 - i0:b1 - i0]; return full
def edge(a, s): a = np.where(np.isfinite(a), a, np.nanmedian(a)); return ndimage.gaussian_gradient_magnitude(a, s)
def ncc(a, b, v):
    a = a[v] - a[v].mean(); b = b[v] - b[v].mean(); return (a * b).sum() / np.sqrt((a * a).sum() * (b * b).sum())
res = {}
for f in files:
    d = f.split("sq-")[-1][:-3]
    c = h5py.File(f"{gdir}/20221018-{d}.h5"); t0, t1 = c["utc_start_end_s"][:]; tm = 0.5 * (t0 + t1)
    lon, lat = c["lon_deg"][:], c["lat_deg"][:]
    X = np.array([body(a, b) for a, b in zip(lon, lat)]); xc = X.mean(axis=0); xc /= np.linalg.norm(xc)
    # tangent direction of steepest Doppler change at the centroid (numerical gradient on the sphere)
    e1 = np.cross([0, 0, 1.], xc); e1 /= np.linalg.norm(e1); e2 = np.cross(xc, e1); dd = 5. / R
    f0 = doppler(xc, tm); gr = np.array([(doppler(xc + dd * e, tm) - f0) / 5. for e in (e1, e2)])   # Hz per km
    tg = gr[0] * e1 + gr[1] * e2; tg /= np.linalg.norm(tg)
    p0 = laea(xc); p1 = laea((xc + dd * tg) / np.linalg.norm(xc + dd * tg)); u = (p1 - p0) / np.linalg.norm(p1 - p0)
    rate = np.linalg.norm(gr) * 5. / np.linalg.norm(p1 - p0)                                        # Hz per map km
    r = place(f); db = 10 * np.log10(np.where(r > 0, r, np.nan))
    V0 = ndimage.binary_erosion(np.isfinite(db) & np.isfinite(w), iterations=4)
    er, eo = edge(db, 1.5), edge(w, 1.5); lr = np.where(np.isfinite(db), db, 0); lo_ = np.where(np.isfinite(w), w, 0)
    out = []
    for s in np.arange(-300, 301, 2.):
        dx, dy = s * u
        # radar feature at WAC position p appears at p + s u: compare radar(p + s u) with WAC(p)
        sh = lambda a: ndimage.shift(a, (-dy, -dx), order=1, mode="constant", cval=np.nan)
        v = V0 & (sh(V0.astype(float)) > 0.99)
        if v.sum() < 2000: out.append((s, np.nan, np.nan)); continue
        out.append((s, ncc(sh(er), eo, v), ncc(sh(lr), lo_, v)))
    out = np.array(out); j = np.nanargmax(out[:, 1]); k = np.nanargmax(np.abs(out[:, 2]))
    print(f"{d}: Doppler direction in map ({u[0]:+.2f},{u[1]:+.2f}), {rate*1e3:.2f} mHz/km; "
          f"edge best s={out[j,0]:+.0f} km (ncc {out[j,1]:.3f}, at 0 {out[150,1]:.3f}); level best s={out[k,0]:+.0f} km (ncc {out[k,2]:+.3f}, at 0 {out[150,2]:+.3f}); "
          f"Doppler offset {out[j,0]*rate*1e3:+.1f} mHz", flush=True)
    res[d] = dict(u=u, rate=rate, scan=out, s_edge=out[j, 0], s_level=out[k, 0])
with h5py.File(outp, "w") as o:
    for d, v in res.items():
        for k, x in v.items(): o[f"{d}/{k}"] = x
    o.attrs["description"] = "1-D registration of each dwell to WAC along its Doppler gradient; scan columns: shift s (km, along u), edge NCC, level NCC; a WAC feature at p appears in the radar map at p + s u"
