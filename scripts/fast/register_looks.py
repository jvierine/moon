# Map-drift registration of every 60 s look of every 18 Oct dwell to LROC WAC.
# Each look mosaic (2 km equal-area pixels, from lookmosaic.py) and WAC block-averaged to the same
# pixels are reduced to smoothed gradient-magnitude edge maps; the 2-D shift maximising the masked
# normalised cross-correlation (Padfield's FFT form, skimage) is the look's displacement (a WAC
# feature at p appears in the radar look at p + shift). The shift is projected on the local Doppler
# and delay gradients (CSPICE bistatic geometry at the look time, footprint centroid), giving the
# Doppler error (Hz) and delay error (us) of each look. Writes one group per dwell.
# Usage: register_looks.py WAC_1KM_H5 CENTRES_DIR OUT_H5 LOOKS_H5...
import sys, h5py, numpy as np, spiceypy as sp, datetime as dt
from scipy import ndimage
from skimage.registration import phase_cross_correlation
wacp, cdir, outp, files = sys.argv[1], sys.argv[2], sys.argv[3], sys.argv[4:]
K = "/Users/jvi019/src/moon-claude/local/n30/kernels/"
for k in ["naif0012.tls", "pck00011.tpc", "de440s.bsp", "earth_latest_high_prec.bpc", "moon_pa_de440_200625.bpc", "moon_de440_250416.tf"]: sp.furnsh(K + k)
def site(la, lo, hk): return np.array(sp.georec(np.radians(lo), np.radians(la), hk, 6378.1366, (6378.1366 - 6356.7519) / 6378.1366))
TX = site(18.3492, 109.6222, 0.06); RX = site(25.652944, 106.855667, 1.11); R = 1737.4; LAM = 299792.458 / 430.2e6; C = 299792.458
def frame(t):
    et = sp.str2et(dt.datetime.fromtimestamp(t, dt.timezone.utc).strftime("%Y-%m-%dT%H:%M:%S.%f"))
    mo = sp.spkpos("MOON", et, "ITRF93", "LT", "EARTH")[0]
    return mo, sp.pxform("MOON_ME", "ITRF93", et - np.linalg.norm(mo) / C)
def path(x, t):
    mo, A = frame(t); p = mo + R * (A @ x); return np.linalg.norm(p - TX) + np.linalg.norm(p - RX)
def body(lon, lat):
    lon, lat = np.radians(lon), np.radians(lat); return np.array([np.cos(lat) * np.cos(lon), np.cos(lat) * np.sin(lon), np.sin(lat)])
F0 = np.radians(-5.)
def laea(x):
    lat = np.arcsin(np.clip(x[2], -1, 1)); lon = np.arctan2(x[1], x[0])
    k = np.sqrt(2 / (1 + np.sin(F0) * np.sin(lat) + np.cos(F0) * np.cos(lat) * np.cos(lon)))
    return R * k * np.array([np.cos(lat) * np.sin(lon), np.cos(F0) * np.sin(lat) - np.sin(F0) * np.cos(lat) * np.cos(lon)])
def jac(xc, t):
    # d(Doppler, delay)/d(map x, y) at xc: numerical, via two tangent steps mapped into the plane
    e1 = np.cross([0, 0, 1.], xc); e1 /= np.linalg.norm(e1); e2 = np.cross(xc, e1); h = 5. / R
    def fd(x): return np.array([-(path(x, t + 0.5) - path(x, t - 0.5)) / LAM, path(x, t) / C * 1e6])   # Hz, us
    p0, f0 = laea(xc), fd(xc); Jm, Jf = [], []
    for e in (e1, e2):
        x = (xc + h * e) / np.linalg.norm(xc + h * e); Jm.append(laea(x) - p0); Jf.append(fd(x) - f0)
    return np.array(Jf).T @ np.linalg.inv(np.array(Jm).T)        # 2x2: (Hz, us) per map km (x, y)
w1 = h5py.File(wacp)["wac_dn"][:]
def edge(a, s=1.2):
    m = np.isfinite(a); a = np.where(m, a, np.nanmedian(a)); return ndimage.gaussian_gradient_magnitude(a, s), m
res = {}
for f in files:
    d = f.split("looks-")[-1][:-3]; h = h5py.File(f)
    L = h["look_power"][:]; r0, c0 = h["row_col_start"][:]; px = h["pixel_km"][0]; k = int(round(px))
    ny, nx = L.shape[1:]
    Wb = w1[:(w1.shape[0] // k) * k, :(w1.shape[1] // k) * k].reshape(w1.shape[0] // k, k, -1, k).mean(axis=(1, 3))
    Wc = Wb[r0:r0 + ny, c0:c0 + nx]; eo, mo = edge(Wc)
    se = h["utc_look_start_end_s"][:]; tm = se.mean(axis=1)
    c = h5py.File(f"{cdir}/20221018-{d}.h5"); X = np.array([body(a, b) for a, b in zip(c["lon_deg"][:], c["lat_deg"][:])])
    xc = X.mean(axis=0); xc /= np.linalg.norm(xc)
    rows = []
    for l in range(L.shape[0]):
        db = 10 * np.log10(np.where(L[l] > 0, L[l], np.nan)); er, mr = edge(db)
        mr = ndimage.binary_erosion(mr, iterations=3); m2 = ndimage.binary_erosion(mo, iterations=3)
        sh, err, _ = phase_cross_correlation(eo, er, reference_mask=m2, moving_mask=mr, overlap_ratio=0.5)
        # skimage returns the shift to apply to the moving image to register it: radar feature at p + s, s = -sh
        s = -sh[::-1] * px                                     # (dx east, dy north) in km
        J = jac(xc, tm[l]); fd = J @ s
        # quality: NCC of the edge maps after alignment
        er_al = ndimage.shift(er, sh, order=1, mode="constant", cval=0); mm = ndimage.shift(mr.astype(float), sh, order=0) > 0.5
        v = mm & m2; a = er_al[v] - er_al[v].mean(); b = eo[v] - eo[v].mean(); q = (a * b).sum() / np.sqrt((a * a).sum() * (b * b).sum())
        a0 = er[mr & m2] - er[mr & m2].mean(); b0 = eo[mr & m2] - eo[mr & m2].mean(); q0 = (a0 * b0).sum() / np.sqrt((a0 * a0).sum() * (b0 * b0).sum())
        rows.append([tm[l], s[0], s[1], fd[0], fd[1], q, q0])
        print(f"{d} look {l:2d} t={tm[l]-tm[0]:5.0f}s: shift ({s[0]:+6.1f},{s[1]:+6.1f}) km -> Doppler {fd[0]*1e3:+7.1f} mHz, delay {fd[1]:+6.2f} us; ncc {q:.3f} (unshifted {q0:.3f})", flush=True)
    res[d] = np.array(rows)
with h5py.File(outp, "w") as o:
    for d, r in res.items(): o[d] = r
    o.attrs["columns"] = "utc_mid_s, shift_east_km, shift_north_km, doppler_error_hz, delay_error_us, ncc_aligned, ncc_unshifted"
    o.attrs["description"] = "Per-look map-drift registration to LROC WAC (edge maps, masked FFT NCC); a WAC feature at p appears in the radar look at p + shift; errors are model minus truth along the local Doppler and delay gradients"
