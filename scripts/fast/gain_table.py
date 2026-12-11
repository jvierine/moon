# Per-patch gain model for the SYISR-FAST lunar maps and the refitted FAST scattering law.
# Transmit (Sanya), one way: element gain sin(el)^1.37 (half the two-way 2.74 of the 2026 Sanya processing) times
# a horizontal-aperture Gaussian beam in direction-cosine space with the measured zenith half-power widths
# 1.07 deg east-west and 1.46 deg north-south (Yue et al. 2022), steered at the Moon centre with a phase table
# computed for 440 MHz and used at 430.2 MHz: the beam's direction cosines are 440/430.2 times the commanded ones.
# Sanya's own two-way lunar echo power on 18 and 20 Oct 2022 confirms this beam: full squint, measured widths
# and two-way exponent 2.74 fit to 0.28 and 0.22 dB rms; without squint an exponent of 17 would be needed.
# Receive (FAST): assumed 300 m aperture pattern at the patch centre (beam_gain_db of the centre files).
# Both averaged in linear power over the patch's look window in 60 s steps (CSPICE geometry, DE440s).
# Scattering: the applied (Sanya 30 Nov) law plus a smooth residual D(theta) in bistatic bisector incidence,
# refitted from 18 Oct focused-patch medians after removing both antenna gains (one offset per dwell).
# Output: gain table keyed by "<dwell>-<index>" with tx_gain_db, rx_gain_db, law_correction_db (= -D) and
# multiplier_db = law_correction_db - tx_gain_db - rx_gain_db, to be applied to normalized look power.
import h5py, numpy as np, spiceypy as sp, datetime as dt, glob, os, sys
K = "/Users/jvi019/src/moon-claude/local/n30/kernels/"
for k in ["naif0012.tls", "pck00011.tpc", "de440s.bsp", "earth_latest_high_prec.bpc", "moon_pa_de440_200625.bpc", "moon_de440_250416.tf"]: sp.furnsh(K + k)
G = "/Users/jvi019/src/moon-claude/local/fast/gain/"; L = "/Users/jvi019/src/moon-claude/local/fast/law/"
WU, WV, ELEM, KSTEER = 1.07, 1.46, 1.37, 440 / 430.2
def site(la, lo, hk): return np.array(sp.georec(np.radians(lo), np.radians(la), hk, 6378.1366, (6378.1366 - 6356.7519) / 6378.1366))
la, lo = np.radians(18.3492), np.radians(109.6222); TX = site(18.3492, 109.6222, 0.06); RX = site(25.652944, 106.855667, 1.11)
E_ = np.array([-np.sin(lo), np.cos(lo), 0]); N_ = np.array([-np.sin(la) * np.cos(lo), -np.sin(la) * np.sin(lo), np.cos(la)]); U_ = np.cross(E_, N_)
cache = {}
def frame(t):
    key = int(round(t))
    if key not in cache:
        et = sp.str2et(dt.datetime.fromtimestamp(key, dt.timezone.utc).strftime("%Y-%m-%dT%H:%M:%S"))
        mo = sp.spkpos("MOON", et, "ITRF93", "LT", "EARTH")[0]
        cache[key] = (mo, sp.pxform("MOON_ME", "ITRF93", et - np.linalg.norm(mo) / 299792.458))
    return cache[key]
def tx_gain_and_inc(lon, lat, t):
    mo, A = frame(t)
    n = A @ np.array([np.cos(np.radians(lat)) * np.cos(np.radians(lon)), np.cos(np.radians(lat)) * np.sin(np.radians(lon)), np.sin(np.radians(lat))])
    p = mo + 1737.4 * n
    d = (p - TX) / np.linalg.norm(p - TX)
    c = (mo - TX) / np.linalg.norm(mo - TX)                       # commanded: Moon centre
    ce, cn, cu = c @ E_, c @ N_, c @ U_
    dv = np.array([d @ E_, d @ N_, d @ U_])
    du, dn = (dv[0] - KSTEER * ce) / np.radians(WU), (dv[1] - KSTEER * cn) / np.radians(WV)   # actual beam: scaled cosines
    off = np.degrees(np.hypot(dv[0] - KSTEER * ce, dv[1] - KSTEER * cn))
    g = -12 * (du * du + dn * dn) + 10 * ELEM * np.log10(max(dv[2], 1e-3))
    a = -d; r = (RX - p) / np.linalg.norm(RX - p); bis = (a + r) / np.linalg.norm(a + r)
    return g, np.degrees(np.arccos(np.clip(n @ bis, -1, 1))), off
from scipy.special import jv
LAM = 299792.458e3 / 430.2e6
def fast_beam(theta):
    # Tapered 300 m circular aperture, -11 dB edge taper (as in the FAST beam-on-disc figures).
    c = 10 ** (-11 / 20); u = np.pi * 300. * np.sin(np.maximum(theta, 1e-12)) / LAM; e0 = c / 2 + (1 - c) / 4
    return ((c * jv(1, u) / u + (1 - c) * 2 * jv(2, u) / u ** 2) / e0) ** 2
def body(lon, lat):
    return np.array([np.cos(np.radians(lat)) * np.cos(np.radians(lon)), np.cos(np.radians(lat)) * np.sin(np.radians(lon)), np.sin(np.radians(lat))])
def delay_form(t):
    # Bistatic delay of body-fixed unit vector x is const + b(t).x (far field), b in the body frame.
    mo, A = frame(t)
    return A.T @ (1737.4 * ((mo - TX) / np.linalg.norm(mo - TX) + (mo - RX) / np.linalg.norm(mo - RX)))
def mirror(x, t):
    # Point with the same delay and Doppler: reflect across the plane spanned by b and db/dt.
    b = delay_form(t); g = (delay_form(t + 30) - delay_form(t - 30)) / 60
    m = np.cross(b, g); m /= np.linalg.norm(m)
    return x - 2 * (x @ m) * m, b
def fast_gain_db(x, t, bore):
    mo, A = frame(t); p = mo + 1737.4 * (A @ x); q = mo + 1737.4 * (A @ bore)
    d = (p - RX) / np.linalg.norm(p - RX); e = (q - RX) / np.linalg.norm(q - RX)
    return 10 * np.log10(max(fast_beam(np.arccos(np.clip(d @ e, -1, 1))), 1e-12))
rows = []; amb = {}
for f in sorted(glob.glob(G + "2022*-*.h5")):
    name = os.path.basename(f)[9:-3]                              # p1-A ... or A
    h = h5py.File(f, "r"); t0, t1 = h["utc_start_end_s"][:]
    ts = np.arange(t0 + 30, t1, 60.)
    bg = h["beam_gain_db"][:]; ww = np.where(bg > -0.5, 1.0, 0.0)
    bore = sum(wi * body(lo_, la_) for wi, lo_, la_ in zip(ww, h["lon_deg"][:], h["lat_deg"][:])); bore /= np.linalg.norm(bore)
    tm = 0.5 * (t0 + t1); chk = []
    for lon, lat, idx, rx in zip(h["lon_deg"][:], h["lat_deg"][:], h["index"][:], h["beam_gain_db"][:]):
        x = body(lon, lat); xm, b = mirror(x, tm)
        gp, gm = fast_gain_db(x, tm, bore), fast_gain_db(xm, tm, bore)
        if xm @ b > 0: gm = -120.                                 # mirror on the far side: no ambiguity
        amb[f"{name}-{int(idx):05d}"] = (gp - gm, gm); chk.append(gp - rx)
        gi = [tx_gain_and_inc(lon, lat, t) for t in ts]
        g = 10 * np.log10(np.mean([10 ** (x[0] / 10) for x in gi]))
        rows.append((f"{name}-{int(idx):05d}", g, rx, np.mean([x[1] for x in gi]), np.mean([x[2] for x in gi])))
    a = np.array([amb[f"{name}-{int(i):05d}"][0] for i in h["index"][:]])
    print(name, len(h["index"][:]), "patches; beam model minus centre-file gain %.2f +- %.2f dB; patch/mirror > 10 dB: %d" % (np.mean(chk), np.std(chk), (a > 10).sum()), flush=True)
key = np.array([r[0] for r in rows]); tx = np.array([r[1] for r in rows]); rx = np.array([r[2] for r in rows])
inc = np.array([r[3] for r in rows]); off = np.array([r[4] for r in rows])
# Refit the law residual with both gains removed (18 Oct OC patch medians, FAST beam > -6 dB).
ps = h5py.File(L + "patch-stats.h5", "r"); pd = ps["dwell"][:].astype(str); pp = ps["pol"][:].astype(str)
pk = np.array([f"{d}-{int(i):05d}" for d, i in zip(pd, ps["index"][:])]); lut = {k: j for j, k in enumerate(key)}
s = (pp == "oc") & (ps["beam_db"][:] > -6) & np.array([k in lut for k in pk])
j = np.array([lut[k] for k in pk[s]])
y = 10 * np.log10(ps["median"][:][s]) - rx[j] - tx[j]; th = inc[j]; dw = sorted(set(pd[s])); d = pd[s]
kn = np.arange(14, 90, 2.); nk = len(kn)
def hat(t):
    A = np.zeros((len(t), nk)); i = np.clip(np.searchsorted(kn, t) - 1, 0, nk - 2); fr = np.clip((t - kn[i]) / 2., 0, 1)
    A[np.arange(len(t)), i] = 1 - fr; A[np.arange(len(t)), i + 1] = fr; return A
Am = np.hstack([hat(th), np.eye(len(dw))[[dw.index(x) for x in d]]])
D2 = np.zeros((nk - 2, Am.shape[1]))
for i in range(nk - 2): D2[i, i:i + 3] = [1, -2, 1]
c45 = np.zeros((1, Am.shape[1])); c45[0, :nk] = hat(np.array([45.]))[0]
w = np.ones(len(y))
for it in range(4):
    M = np.vstack([Am * w[:, None], 30 * D2, 1e3 * c45]); r = np.concatenate([y * w, np.zeros(nk - 2), [0]])
    x = np.linalg.lstsq(M, r, rcond=None)[0]; e = y - Am @ x; s0 = 1.4826 * np.median(np.abs(e)); w = np.minimum(1, 2 * s0 / np.maximum(np.abs(e), 1e-9))
Dk = x[:nk]; off_dw = x[nk:]
print("law residual (dB) at", {int(a): round(b, 2) for a, b in zip(kn[::4], Dk[::4])})
print("dwell calibration offsets (dB):", {a: round(b - off_dw.mean(), 2) for a, b in zip(dw, off_dw)})
print("residual robust sigma %.2f dB" % s0)
D = np.interp(inc, kn, Dk)
with h5py.File(sys.argv[1], "w") as o:
    o["key"] = key.astype("S16"); o["tx_gain_db"] = tx; o["rx_gain_db"] = rx; o["incidence_deg"] = inc; o["tx_beam_offset_deg"] = off
    o["law_correction_db"] = -D; o["multiplier_db"] = -D - tx - rx
    o["mirror_suppression_db"] = np.array([amb[k][0] for k in key]); o["mirror_rx_gain_db"] = np.array([amb[k][1] for k in key])
    o["law_residual_knots_deg"] = kn; o["law_residual_db"] = Dk
    o["dwell"] = np.array(dw, dtype="S8"); o["dwell_offset_db"] = off_dw - off_dw.mean()
    o.attrs["model"] = (f"Transmit: sin(el)^{ELEM} element gain times Gaussian beam in direction cosines, zenith widths {WU} x {WV} deg (E-W x N-S), steered at the Moon centre "
        f"with in-plane direction cosines scaled by {KSTEER:.5f} (440 MHz phase table at 430.2 MHz, horizontal array assumed). "
        "Receive: assumed FAST 300 m aperture pattern at the patch centre. Gains averaged in linear power over the look window (60 s steps). "
        "Law: applied law plus a smooth residual in bistatic bisector incidence refitted from 18 Oct focused OC patch medians "
        "after removing both gains, one offset per dwell, residual 0 dB at 45 deg, held constant outside 14-88 deg. "
        "multiplier_db = law_correction_db - tx_gain_db - rx_gain_db is applied to normalized look power.")
print("wrote", len(key), "patches")
