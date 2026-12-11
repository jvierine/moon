# Register each 18 Oct dwell map to LROC WAC on the common equal-area grid.
# Radar OC dB and WAC DN are reduced to smoothed gradient-magnitude (edge) maps (crater rims coincide
# even where radar and low-sun optical contrast differ). The integer shift maximising the normalised
# cross-correlation of the edge maps over the dwell footprint (parabolic sub-pixel refinement) is the
# dwell's displacement: a feature at WAC position p appears in the radar map at p + shift.
# Shifts are measured for the whole footprint and for 300 km tiles inside it.
# Usage: register_dwells.py WAC_H5 OUT_H5 SQ_DWELL_H5...
import sys, h5py, numpy as np
from scipy import ndimage
wacp, outp, files = sys.argv[1], sys.argv[2], sys.argv[3:]
w = h5py.File(wacp)["wac_dn"][:]; HALF = 1700.; PX = 1.
def edges(a, s=1.5):
    a = np.where(np.isfinite(a), a, np.nanmedian(a)); g = ndimage.gaussian_gradient_magnitude(a, s)
    return g
def ncc_shift(r, o, valid, M=40):
    # r radar edges, o optical edges, both on the same grid; shift of r relative to o within +-M px
    best = (-2, 0, 0); cc = np.full((2 * M + 1, 2 * M + 1), np.nan)
    ys, xs = np.where(valid); y0, y1, x0, x1 = ys.min() + M, ys.max() - M, xs.min() + M, xs.max() - M
    if y1 - y0 < 40 or x1 - x0 < 40: return None
    R = r[y0:y1, x0:x1]; V = valid[y0:y1, x0:x1]
    for dy in range(-M, M + 1):
        for dx in range(-M, M + 1):
            O = o[y0 - dy:y1 - dy, x0 - dx:x1 - dx]
            a = R[V]; b = O[V]; a = a - a.mean(); b = b - b.mean()
            cc[dy + M, dx + M] = (a * b).sum() / np.sqrt((a * a).sum() * (b * b).sum())
    j, i = np.unravel_index(np.nanargmax(cc), cc.shape)
    def para(m, c, p): d = m - 2 * c + p; return 0. if d == 0 else 0.5 * (m - p) / d
    sy = j - M + (para(cc[j - 1, i], cc[j, i], cc[j + 1, i]) if 0 < j < 2 * M else 0)
    sx = i - M + (para(cc[j, i - 1], cc[j, i], cc[j, i + 1]) if 0 < i < 2 * M else 0)
    return sx * PX, sy * PX, cc[j, i], np.nanmedian(cc)
out = {}
for f in files:
    name = f.split("sq-")[-1][:-3]
    h = h5py.File(f); oc = h["oc_power"][:]; n = oc.shape[0]; half = h["half_width_km"][0]; cx, cy = h["crop_centre_km"][:]
    i0 = int(round((cx - half + HALF) / PX)); j0 = int(round((cy - half + HALF) / PX))
    full = np.full(w.shape, np.nan, np.float32)
    a0, b0 = max(j0, 0), max(i0, 0); a1, b1 = min(j0 + n, w.shape[0]), min(i0 + n, w.shape[1])
    full[a0:a1, b0:b1] = oc[a0 - j0:a1 - j0, b0 - i0:b1 - i0]
    db = 10 * np.log10(np.where(full > 0, full, np.nan))
    valid = np.isfinite(db) & np.isfinite(w)
    valid = ndimage.binary_erosion(valid, iterations=6)
    er, eo = edges(db), edges(w)
    tot = ncc_shift(er, eo, valid)
    rows = []
    ys, xs = np.where(valid)
    for ty in range(ys.min(), ys.max(), 300):
        for tx in range(xs.min(), xs.max(), 300):
            v = np.zeros_like(valid); v[ty:ty + 300, tx:tx + 300] = valid[ty:ty + 300, tx:tx + 300]
            if v.sum() < 300 * 300 * 0.5: continue
            s = ncc_shift(er, eo, v)
            if s: rows.append([-HALF + tx + 150, -HALF + ty + 150, *s])
    rows = np.array(rows) if rows else np.zeros((0, 6))
    print("%s: whole-footprint shift east %+.1f km, north %+.1f km (peak NCC %.3f, median %.3f)" % ((name,) + tuple(tot)))
    for r in rows: print("   tile x %+6.0f y %+6.0f: shift %+5.1f %+5.1f  ncc %.3f/%.3f" % tuple(r))
    out[name] = (np.array(tot), rows)
with h5py.File(outp, "w") as o:
    for k, (t, r) in out.items():
        o[k + "/shift_east_north_km_ncc_median"] = t; o[k + "/tiles_x_y_shift_e_n_ncc_median"] = r
    o.attrs["description"] = "Edge-map NCC registration of each 18 Oct dwell OC map to LROC WAC; a WAC feature at p appears in the radar map at p + shift"
