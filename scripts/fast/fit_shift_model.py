# Explain the LROC registration shifts of the 18 Oct dwells by constant delay and Doppler errors.
# For each 300 km tile (register_dwells.py) the local Jacobian J of bistatic (delay, Doppler) with
# respect to (east, north) km on the equal-area grid is computed with CSPICE at the dwell's mid time
# (Moon-centre light time, Sanya and FAST sites in ITRF93, MOON_ME surface point on the 1737.4 km
# sphere). A delay error d_tau and Doppler error d_f move a feature by s = J^-1 [d_tau, d_f]
# (image formed with model delay/Doppler = observed). Fits d_tau, d_f per dwell and globally.
# Usage: fit_shift_model.py SHIFTS_H5 OUT_H5
import sys, h5py, numpy as np, spiceypy as sp, datetime as dt
K = "/Users/jvi019/src/moon-claude/local/n30/kernels/"
for k in ["naif0012.tls", "pck00011.tpc", "de440s.bsp", "earth_latest_high_prec.bpc", "moon_pa_de440_200625.bpc", "moon_de440_250416.tf"]: sp.furnsh(K + k)
G = "/Users/jvi019/src/moon-claude/local/fast/gain/"
C, F0, R = 299792.458, 430.2193e6, 1737.4
def site(la, lo, hk): return np.array(sp.georec(np.radians(lo), np.radians(la), hk, 6378.1366, (6378.1366 - 6356.7519) / 6378.1366))
TX = site(18.3492, 109.6222, 0.06); RX = site(25.652944, 106.855667, 1.11)
LON0, LAT0 = 0., np.radians(-5.)
def inv_laea(x, y):
    rho = np.hypot(x, y) / R; c = 2 * np.arcsin(np.clip(rho / 2, -1, 1))
    if rho == 0: return LON0, np.degrees(LAT0)
    lat = np.arcsin(np.cos(c) * np.sin(LAT0) + y / R * np.sin(c) * np.cos(LAT0) / rho)
    lon = np.arctan2(x / R * np.sin(c), rho * np.cos(LAT0) * np.cos(c) - y / R * np.sin(LAT0) * np.sin(c))
    return np.degrees(lon), np.degrees(lat)
def path(lon, lat, et):
    mo = sp.spkpos("MOON", et, "ITRF93", "NONE", "EARTH")[0]; lt = np.linalg.norm(mo) / C
    mo = sp.spkpos("MOON", et - lt, "ITRF93", "NONE", "EARTH")[0]; A = sp.pxform("MOON_ME", "ITRF93", et - lt)
    la, lo = np.radians(lat), np.radians(lon); p = mo + R * (A @ np.array([np.cos(la) * np.cos(lo), np.cos(la) * np.sin(lo), np.sin(la)]))
    return np.linalg.norm(p - TX) + np.linalg.norm(p - RX)
def tau_f(x, y, et):
    lon, lat = inv_laea(x, y); L0 = path(lon, lat, et)
    return L0 / C * 1e6, -(path(lon, lat, et + 0.5) - path(lon, lat, et - 0.5)) * 1e3 * F0 / 299792458.   # us, Hz
sh = h5py.File(sys.argv[1], "r"); rows = []; names = []
for d in sorted(sh.keys()):
    cf = G + "foot/20221018-%s.h5" % d; cf = cf if __import__("os").path.exists(cf) else G + "%s.h5" % d
    t0, t1 = h5py.File(cf, "r")["utc_start_end_s"][:]
    et = sp.str2et(dt.datetime.fromtimestamp(0.5 * (t0 + t1), dt.timezone.utc).strftime("%Y-%m-%dT%H:%M:%S.%f"))
    for x, y, se, sn, ncc, med in sh[d + "/tiles_x_y_shift_e_n_ncc_median"][:]:
        if ncc < 0.2 or ncc - med < 0.15: continue          # weak or ambiguous correlation peaks
        h = 5.; a = np.array(tau_f(x, y, et)); ex = (np.array(tau_f(x + h, y, et)) - np.array(tau_f(x - h, y, et))) / (2 * h)
        ny = (np.array(tau_f(x, y + h, et)) - np.array(tau_f(x, y - h, et))) / (2 * h)
        J = np.column_stack([ex, ny])                     # d(tau,f)/d(e,n): [[us/km, us/km],[Hz/km, Hz/km]]
        rows.append((d, x, y, se, sn, ncc - med, J)); names.append(d)
print(len(rows), "tiles used")
def fit(sel):
    A = []; b = []; w = []
    for r in sel:
        Ji = np.linalg.inv(r[6]); A += [Ji[0], Ji[1]]; b += [r[3], r[4]]; w += [r[5]] * 2
    A, b, w = np.array(A), np.array(b), np.array(w)
    w0 = w.copy()
    for it in range(5):                                   # iteratively down-weight > 3 km misfits (pairs of rows)
        p = np.linalg.lstsq(A * w[:, None], b * w, rcond=None)[0]; res = b - A @ p
        rr = np.repeat(np.hypot(res[0::2], res[1::2]), 2); w = w0 * np.minimum(1, 3. / np.maximum(rr, 1e-9))
    return p, np.sqrt(np.average(res ** 2, weights=w)), np.sqrt(np.average(b ** 2, weights=w))
p, r, r0 = fit(rows)
print("GLOBAL: delay error %+.2f us, Doppler error %+.3f Hz; shift rms %.1f km -> residual %.1f km" % (p[0], p[1], r0, r))
out = {}
for d in sorted(set(names)):
    sel = [x for x in rows if x[0] == d]
    if len(sel) < 2: continue
    q, rr, rr0 = fit(sel); out[d] = (q, rr, rr0, len(sel))
    print("%s (%2d tiles): delay %+6.2f us, Doppler %+6.3f Hz; rms %.1f -> %.1f km" % (d, len(sel), q[0], q[1], rr0, rr))
with h5py.File(sys.argv[2], "w") as o:
    o["global_delay_us_doppler_hz"] = p; o["global_rms_before_after_km"] = [r0, r]
    for d, (q, rr, rr0, n) in out.items(): o[d + "/delay_us_doppler_hz"] = q; o[d + "/rms_before_after_km"] = [rr0, rr]; o[d + "/n_tiles"] = n
    o.attrs["description"] = "Constant delay/Doppler errors fitted to LROC tile shifts via the CSPICE bistatic Jacobian"
