# Outline of permanently shadowed regions (psr-map output) as polylines, with short hachure ticks
# pointing into the shadow every TICK_KM along each outline.
# Usage: psr_overlay.py PSR_H5 OUT_H5 [MIN_AREA_KM2] [TICK_KM] [TICK_LEN_KM]
# Coordinates are km on the psr-map LAEA grid (same centre as fast-mosaic; pixel edges at -half + k*pixel).
import sys, h5py, numpy as np
from skimage import measure
psr, out = sys.argv[1], sys.argv[2]
amin = float(sys.argv[3]) if len(sys.argv) > 3 else 1.0
tstep = float(sys.argv[4]) if len(sys.argv) > 4 else 2.5
tlen = float(sys.argv[5]) if len(sys.argv) > 5 else 1.2
h = h5py.File(psr); m = h["permanent_shadow"][:].astype(float); px = h["pixel_km"][0]; half = h["half_width_km"][0]
c0, r0 = h["first_column_row"][:]
x0 = -half + c0 * px; y0 = -half + r0 * px              # lower-left edge of the PSR box
X = lambda col: x0 + (col + 0.5) * px; Y = lambda row: y0 + (row + 0.5) * px
lab = measure.label(m > 0.5, connectivity=2)
keep = np.zeros_like(m)
for r in measure.regionprops(lab):
    if r.area * px * px >= amin: keep[lab == r.label] = 1
from scipy.ndimage import gaussian_filter
pad = gaussian_filter(np.pad(keep, 1), 1.0)              # close outlines at the box edge; 1-pixel smoothing removes staircases
cont, tick = [], []
for c in measure.find_contours(pad, 0.5):
    rr, cc = c[:, 0] - 1, c[:, 1] - 1
    xy = np.c_[X(cc), Y(rr)]
    cont.append(xy); cont.append([[np.nan, np.nan]])
    seg = np.r_[0, np.cumsum(np.hypot(*np.diff(xy, axis=0).T))]
    for s in np.arange(tstep / 2, seg[-1], tstep):
        k = min(np.searchsorted(seg, s), len(xy) - 1); k0 = max(k - 1, 0)
        p = xy[k]; d = xy[k] - xy[k0]
        if not np.any(d): continue
        n = np.array([-d[1], d[0]]) / np.hypot(*d)
        q = p + 0.5 * n                                  # pick the normal that lands inside the shadow
        i, j = int((q[1] - y0) / px), int((q[0] - x0) / px)
        inside = 0 <= i < keep.shape[0] and 0 <= j < keep.shape[1] and keep[i, j] > 0
        if not inside: n = -n
        tick += [p, p + tlen * n, [np.nan, np.nan]]
with h5py.File(out, "w") as o:
    o["outline_xy_km"] = np.vstack(cont); o["tick_xy_km"] = np.array(tick)
    o["min_area_km2"] = amin; o["tick_spacing_km"] = tstep; o["tick_length_km"] = tlen
    o.attrs["description"] = ("Permanently shadowed region outlines from LOLA terrain horizons and the CSPICE solar "
                              "envelope (psr-map); hachure ticks point into the shadow. NaN rows separate polylines.")
print("regions kept", int((np.unique(lab[keep > 0]) > 0).sum()), "outline points", sum(len(c) for c in cont), "ticks", len(tick) // 3)
