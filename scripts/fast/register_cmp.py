# Tile-wise LROC registration of per-dwell FAST maps out to the limb, on crop_lroc.py files (radar OC and
# WAC DN on one LAEA grid). As register_dwells.py: smoothed gradient-magnitude (edge) maps, NCC over
# +-M px with parabolic sub-pixel peak; a WAC feature at p appears in the radar map at p + shift.
# Tiles are T km squares stepped by T/2 (overlapping), kept where >= 50 % of the tile has radar data.
# Output has the register_dwells.py layout (tile x, y in the global LAEA frame centred at 0E 5S).
# Usage: register_cmp.py OUT_H5 TILE_KM CMP_H5...
import sys, h5py, numpy as np
from scipy import ndimage
outp, T, files = sys.argv[1], int(sys.argv[2]), sys.argv[3:]
M = 30
def edges(a, s=1.5):
    a = np.where(np.isfinite(a), a, np.nanmedian(a)); return ndimage.gaussian_gradient_magnitude(a, s)
def ncc_shift(r, o, valid):
    ys, xs = np.where(valid); y0, y1, x0, x1 = ys.min() + M, ys.max() - M, xs.min() + M, xs.max() - M
    if y1 - y0 < 40 or x1 - x0 < 40: return None
    R = r[y0:y1, x0:x1]; V = valid[y0:y1, x0:x1]; a = R[V]; a = a - a.mean(); na = np.sqrt((a * a).sum())
    cc = np.full((2 * M + 1, 2 * M + 1), np.nan)
    for dy in range(-M, M + 1):
        for dx in range(-M, M + 1):
            b = o[y0 - dy:y1 - dy, x0 - dx:x1 - dx][V]; b = b - b.mean()
            cc[dy + M, dx + M] = (a * b).sum() / (na * np.sqrt((b * b).sum()))
    j, i = np.unravel_index(np.nanargmax(cc), cc.shape)
    def para(m, c, p): d = m - 2 * c + p; return 0. if d == 0 else 0.5 * (m - p) / d
    sy = j - M + (para(cc[j - 1, i], cc[j, i], cc[j + 1, i]) if 0 < j < 2 * M else 0)
    sx = i - M + (para(cc[j, i - 1], cc[j, i], cc[j, i + 1]) if 0 < i < 2 * M else 0)
    return sx, sy, cc[j, i], np.nanmedian(cc)
with h5py.File(outp, "w") as out:
    for f in files:
        name = f.split("cmp-")[-1][:-3]
        h = h5py.File(f, "r"); oc = h["oc_power"][:]; w = h["wac_dn"][:].astype(float)
        x0, y0, px = h["x0_km"][0], h["y0_km"][0], h["pixel_km"][0]; assert abs(px - 1) < 1e-9
        db = 10 * np.log10(np.where(oc > 0, oc, np.nan))
        valid = ndimage.binary_erosion(np.isfinite(db) & np.isfinite(w), iterations=6)
        er, eo = edges(db), edges(np.where(np.isfinite(w), w, np.nan))
        ys, xs = np.where(valid); rows = []
        for ty in range(max(ys.min() - T // 2, 0), ys.max(), T // 2):
            for tx in range(max(xs.min() - T // 2, 0), xs.max(), T // 2):
                v = np.zeros_like(valid); v[ty:ty + T, tx:tx + T] = valid[ty:ty + T, tx:tx + T]
                if v.sum() < T * T * 0.5: continue
                s = ncc_shift(er, eo, v)
                if s: rows.append([x0 + tx + T / 2, y0 + ty + T / 2, *s])
        rows = np.array(rows) if rows else np.zeros((0, 6))
        good = rows[(rows[:, 4] > 0.2) & (rows[:, 4] - rows[:, 5] > 0.15)] if len(rows) else rows
        print("%s: %d tiles, %d confident; median shift E %+.1f N %+.1f km" % (name, len(rows), len(good), *(np.median(good[:, 2:4], 0) if len(good) else (np.nan, np.nan))), flush=True)
        for r in good: print("   x %+6.0f y %+6.0f  shift %+5.1f %+5.1f  ncc %.2f/%.2f" % tuple(r), flush=True)
        out[name + "/tiles_x_y_shift_e_n_ncc_median"] = rows
    out.attrs["description"] = "Tile-wise edge-map NCC registration of per-dwell FAST OC maps to LROC WAC out to the limb; WAC feature at p appears in the radar map at p + shift"
