# Fit each 18 Oct dwell's FAST beam pointing from its focused OC patch medians.
# Model per dwell: 10 log10(median) - Sanya transmit gain - law residual = c + G_FAST(angle from shifted boresight),
# with the boresight moved by (east, north) km on the lunar surface from the assumed (centre-file) pointing.
# G_FAST is the tapered 300 m aperture pattern evaluated with CSPICE geometry at mid-look.
import h5py, numpy as np, spiceypy as sp, datetime as dt, sys
from scipy.special import jv
K = "/Users/jvi019/src/moon-claude/local/n30/kernels/"
for k in ["naif0012.tls", "pck00011.tpc", "de440s.bsp", "earth_latest_high_prec.bpc", "moon_pa_de440_200625.bpc", "moon_de440_250416.tf"]: sp.furnsh(K + k)
G = "/Users/jvi019/src/moon-claude/local/fast/"
RX = np.array(sp.georec(np.radians(106.855667), np.radians(25.652944), 1.11, 6378.1366, (6378.1366 - 6356.7519) / 6378.1366))
LAM = 299792.458e3 / 430.2e6
def beam_db(th):
    c = 10 ** (-11 / 20); u = np.pi * 300. * np.sin(np.maximum(th, 1e-12)) / LAM; e0 = c / 2 + (1 - c) / 4
    return 10 * np.log10(np.maximum(((c * jv(1, u) / u + (1 - c) * 2 * jv(2, u) / u ** 2) / e0) ** 2, 1e-6))
def body(lon, lat):
    lon, lat = np.radians(lon), np.radians(lat)
    return np.stack([np.cos(lat) * np.cos(lon), np.cos(lat) * np.sin(lon), np.sin(lat)], -1)
pm = h5py.File(G + "law/patch-medians.h5", "r"); pol = pm["pol"][:].astype(str); dw = pm["dwell"][:].astype(str)
gt = h5py.File(G + "gain/gain-table.h5", "r"); gk = gt["key"][:].astype(str); lut = {k: i for i, k in enumerate(gk)}
TX = gt["tx_gain_db"][:]; LC = gt["law_correction_db"][:]
out = {}
for d in sorted(set(dw)):
    s = (pol == "oc") & (dw == d)
    keys = [f"{d}-{i:05d}" for i in pm["index"][:][s]]; j = np.array([lut[k] for k in keys])
    y = 10 * np.log10(pm["median"][:][s]) - TX[j] + LC[j]
    x = body(pm["lon"][:][s], pm["lat"][:][s])
    c = h5py.File(G + f"gain/20221018-{d}.h5", "r"); bg = c["beam_gain_db"][:]
    bore = body(c["lon_deg"][:], c["lat_deg"][:])[bg > -0.5].sum(0); bore /= np.linalg.norm(bore)
    t = 0.5 * (pm["t0"][:][s][0] + pm["t1"][:][s][0])
    et = sp.str2et(dt.datetime.fromtimestamp(round(t), dt.timezone.utc).strftime("%Y-%m-%dT%H:%M:%S"))
    mo = sp.spkpos("MOON", et, "ITRF93", "LT", "EARTH")[0]; A = sp.pxform("MOON_ME", "ITRF93", et - np.linalg.norm(mo) / 299792.458)
    P = mo + 1737.4 * (x @ A.T); dP = (P - RX) / np.linalg.norm(P - RX, axis=1)[:, None]
    e_ = np.cross([0, 0, 1], bore); e_ /= np.linalg.norm(e_); n_ = np.cross(bore, e_)
    best = None; grid = np.arange(-240, 241, 10.)
    for dx in grid:
        for dy in grid:
            b = bore + (dx * e_ + dy * n_) / 1737.4; b /= np.linalg.norm(b)
            q = mo + 1737.4 * (A @ b); eb = (q - RX) / np.linalg.norm(q - RX)
            r = y - beam_db(np.arccos(np.clip(dP @ eb, -1, 1))); r -= np.median(r); sig = 1.4826 * np.median(np.abs(r))
            if best is None or sig < best[0]: best = (sig, dx, dy)
    r0 = y - beam_db(np.arccos(np.clip(dP @ ((mo + 1737.4 * (A @ bore) - RX) / np.linalg.norm(mo + 1737.4 * (A @ bore) - RX)), -1, 1))); r0 -= np.median(r0)
    out[d] = best
    print(f"{d}: {s.sum()} patches; assumed pointing sigma {1.4826 * np.median(np.abs(r0)):.2f} dB -> best shift east {best[1]:+.0f} km north {best[2]:+.0f} km, sigma {best[0]:.2f} dB", flush=True)
with h5py.File(G + "law/fast-pointing-fit.h5", "w") as o:
    o["dwell"] = np.array(list(out), dtype="S8"); o["shift_east_km"] = np.array([v[1] for v in out.values()]); o["shift_north_km"] = np.array([v[2] for v in out.values()]); o["sigma_db"] = np.array([v[0] for v in out.values()])
    o.attrs["model"] = "Boresight shift on the lunar surface (local east/north at the assumed boresight) minimizing robust scatter of OC patch medians after Sanya gain, law residual and FAST beam."
