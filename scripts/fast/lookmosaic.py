# Per-look mosaics of one dwell's coarse look images on the common equal-area grid.
# Each patch cell (azimuthal-equidistant east/north offsets about the patch centre, as fft-patch-looks
# writes them) is mapped to the Lambert azimuthal equal-area plane centred at (0 E, 5 S) on the
# 1737.4 km sphere and binned (mean of linear power) into PIX km pixels; the result is cropped to the
# dwell's footprint. Usage: lookmosaic.py PATCH_DIR OUT_H5 [PIX_KM]
import sys, glob, h5py, numpy as np
d, outp = sys.argv[1], sys.argv[2]; pix = float(sys.argv[3]) if len(sys.argv) > 3 else 2.
R = 1737.4; HALF = 1700.; n = int(2 * HALF / pix); F0 = np.radians(-5.)
gc = np.array([np.cos(F0), 0, np.sin(F0)]); ge = np.array([0, 1., 0]); gn = np.array([-np.sin(F0), 0, np.cos(F0)])
S = None; W = None; times = None
for f in sorted(glob.glob(d + "/patch-*.h5")):
    h = h5py.File(f, "r"); P = h["normalized_look_power"][:]; nl = P.shape[0]
    lo, la = np.radians(h["centre_lon_lat_deg"][:]); e = h["east_km"][:]
    c = np.array([np.cos(la) * np.cos(lo), np.cos(la) * np.sin(lo), np.sin(la)])
    pe = np.array([-np.sin(lo), np.cos(lo), 0]); pn = np.array([-np.sin(la) * np.cos(lo), -np.sin(la) * np.sin(lo), np.cos(la)])
    E, N = np.meshgrid(e, h["north_km"][:]); rl = np.hypot(E, N); th = rl / R
    ue, un = np.where(rl > 0, E / np.maximum(rl, 1e-9), 0), np.where(rl > 0, N / np.maximum(rl, 1e-9), 0)
    q = np.cos(th)[..., None] * c + np.sin(th)[..., None] * (ue[..., None] * pe + un[..., None] * pn)
    qc, qe, qn = q @ gc, q @ ge, q @ gn
    rho = 2 * R * np.sqrt(np.clip((1 - qc) / 2, 0, 1)); s = np.maximum(np.hypot(qe, qn), 1e-12)
    x, y = rho * qe / s, rho * qn / s
    ix = np.floor((x + HALF) / pix).astype(int); iy = np.floor((y + HALF) / pix).astype(int)
    ok = (ix >= 0) & (ix < n) & (iy >= 0) & (iy < n)
    if S is None:
        S = np.zeros((nl, n * n)); W = np.zeros(n * n)
        se = h["utc_look_start_end_s"][:].reshape(nl, 2); times = se
    k = (iy * n + ix)[ok]
    for l in range(nl):
        v = P[l][ok]; g = np.isfinite(v); np.add.at(S[l], k[g], v[g])
    np.add.at(W, k, 1.)
M = np.where(W > 0, S / np.maximum(W, 1), np.nan).reshape(-1, n, n)
r, cc = np.where(W.reshape(n, n) > 0); r0, r1, c0, c1 = r.min(), r.max() + 1, cc.min(), cc.max() + 1
with h5py.File(outp, "w") as o:
    o.create_dataset("look_power", data=M[:, r0:r1, c0:c1].astype(np.float32), compression="gzip")
    o["row_col_start"] = [r0, c0]; o["pixel_km"] = [pix]; o["half_width_km"] = [HALF]; o["centre_lon_lat_deg"] = [0., -5.]
    o["utc_look_start_end_s"] = times
    o.attrs["layout"] = "Lambert azimuthal equal-area grid (0 E, 5 S); full-grid row j, column i at x = -half + (i+0.5) px, y = -half + (j+0.5) px; cropped from row_col_start"
print(outp, M.shape, (r1 - r0, c1 - c0))
