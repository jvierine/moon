# Crop a single-dwell mosaic to the bounding box of its finite OC pixels (plus margin).
import sys, h5py, numpy as np
src, dst = sys.argv[1:3]
h = h5py.File(src, "r"); oc = h["oc_power"][:]; sc = h["sc_power"][:]
r, c = np.where(np.isfinite(oc)); m = 20
r0, r1, c0, c1 = max(r.min()-m, 0), min(r.max()+m, oc.shape[0]), max(c.min()-m, 0), min(c.max()+m, oc.shape[1])
px = float(h["pixel_km"][0]); hw = float(h["half_width_km"][0]); n = oc.shape[0]
with h5py.File(dst, "w") as o:
    o.create_dataset("oc_power", data=oc[r0:r1, c0:c1], compression="gzip")
    o.create_dataset("sc_power", data=sc[r0:r1, c0:c1], compression="gzip")
    for k in h:
        if k not in ("oc_power", "sc_power"): o[k] = h[k][()]
    o["crop_row_col_start"] = np.array([r0, c0])
    for k, v in h.attrs.items(): o.attrs[k] = v
