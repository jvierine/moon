# Turn a rectangular dwell crop (from cropdwell.py) into a square map that fast-mosaic render accepts:
# pad to the longer side with NaN, record the crop centre offset and the new half width.
import sys, h5py, numpy as np
src, dst = sys.argv[1:3]
h = h5py.File(src, "r"); oc = h["oc_power"][:]; sc = h["sc_power"][:]
r0, c0 = h["crop_row_col_start"][:]; px = float(h["pixel_km"][0]); hw0 = float(h["half_width_km"][0])
ny, nx = oc.shape; n = max(ny, nx); pr, pc = (n - ny) // 2, (n - nx) // 2
def pad(a):
    b = np.full((n, n), np.nan, np.float32); b[pr:pr+ny, pc:pc+nx] = a; return b
# centre of the square in full-grid km (x east from column, y north from row)
cx = -hw0 + (c0 - pc + n / 2) * px; cy = -hw0 + (r0 - pr + n / 2) * px
with h5py.File(dst, "w") as o:
    o.create_dataset("oc_power", data=pad(oc), compression="gzip")
    o.create_dataset("sc_power", data=pad(sc), compression="gzip")
    o["half_width_km"] = np.array([n * px / 2]); o["pixel_km"] = np.array([px])
    o["centre_lon_lat_deg"] = h["centre_lon_lat_deg"][:]; o["crop_centre_km"] = np.array([cx, cy])
    for k, v in h.attrs.items(): o.attrs[k] = v
