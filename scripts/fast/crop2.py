# Crop a single-dwell mosaic to the finite-OC bounding box and pad it square (render-ready).
# SC is optional (OC-only test images).
import sys, h5py, numpy as np
src, dst = sys.argv[1:3]
h = h5py.File(src, "r"); oc = h["oc_power"][:]; sc = h["sc_power"][:] if "sc_power" in h else None
r, c = np.where(np.isfinite(oc)); m = 20
r0, r1, c0, c1 = max(r.min()-m, 0), min(r.max()+m, oc.shape[0]), max(c.min()-m, 0), min(c.max()+m, oc.shape[1])
px = float(h["pixel_km"][0]); hw0 = float(h["half_width_km"][0])
ny, nx = r1 - r0, c1 - c0; n = max(ny, nx); pr, pc = (n - ny) // 2, (n - nx) // 2
def pad(a):
    b = np.full((n, n), np.nan, np.float32); b[pr:pr+ny, pc:pc+nx] = a[r0:r1, c0:c1]; return b
cx = -hw0 + (c0 - pc + n / 2) * px; cy = -hw0 + (r0 - pr + n / 2) * px
with h5py.File(dst, "w") as o:
    o.create_dataset("oc_power", data=pad(oc), compression="gzip")
    if sc is not None: o.create_dataset("sc_power", data=pad(sc), compression="gzip")
    o["half_width_km"] = np.array([n * px / 2]); o["pixel_km"] = np.array([px])
    o["centre_lon_lat_deg"] = h["centre_lon_lat_deg"][:]; o["crop_centre_km"] = np.array([cx, cy])
    for k, v in h.attrs.items(): o.attrs[k] = v
