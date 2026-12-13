# Crop the 20 Oct comparison file (crop_lroc.py output) to the southern cap, square-padded for plot-fast-lroc.
# Usage: south20.py CMP_H5 OUT_H5
import sys, h5py, numpy as np
h = h5py.File(sys.argv[1]); x0 = h["x0_km"][0]; y0 = h["y0_km"][0]
ix0 = int(-1950 - x0); n = 3900
with h5py.File(sys.argv[2], "w") as o:
    for k in ["oc_power", "sc_power", "wac_dn"]:
        a = np.full((n, n), np.nan, np.float32); a[:1300] = h[k][:1300, ix0:ix0 + n]; o[k] = a
    o["pixel_km"] = h["pixel_km"][:]; o["x0_km"] = [x0 + ix0]; o["y0_km"] = [y0]
    o["centre_lon_lat_deg"] = h["centre_lon_lat_deg"][:]
