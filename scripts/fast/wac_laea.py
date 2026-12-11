# LROC WAC global morphologic mosaic (100 m, simple cylindrical from 180 W, 90 N) resampled onto the
# FAST mosaic grid: Lambert azimuthal equal-area on the 1737.4 km sphere, centre (lon0, lat0), pixel
# PIXEL_KM, half width HALF_KM; row j, column i at x = -half + (i+0.5) px (east), y = -half + (j+0.5) px
# (north). The mosaic is first block-averaged to 1 km (10 x 10), then sampled bilinearly.
# Usage: wac_laea.py WAC_TIF OUT_H5 LON0 LAT0 HALF_KM PIXEL_KM
import sys, numpy as np, h5py, tifffile
tif, out = sys.argv[1:3]; lon0, lat0, half, px = map(float, sys.argv[3:7])
R = 1737.4
t = tifffile.TiffFile(tif); p = t.pages[0]; H, W = p.shape; off = p.dataoffsets[0]
m = np.memmap(tif, dtype=np.uint8, mode="r", offset=off, shape=(H, W))
k = 10; h2, w2 = H // k, W // k
low = np.empty((h2, w2), np.float32)
for r in range(h2):
    low[r] = m[r * k:(r + 1) * k, :w2 * k].reshape(k, w2, k).mean(axis=(0, 2))
n = int(round(2 * half / px)); c = -half + (np.arange(n) + 0.5) * px
x, y = np.meshgrid(c, c); rho = np.hypot(x, y); cc = 2 * np.arcsin(np.clip(rho / (2 * R), 0, 1))
f0, l0 = np.radians(lat0), np.radians(lon0)
with np.errstate(invalid="ignore", divide="ignore"):
    lat = np.arcsin(np.cos(cc) * np.sin(f0) + np.where(rho > 0, y * np.sin(cc) * np.cos(f0) / rho, 0))
    lon = l0 + np.arctan2(x * np.sin(cc), rho * np.cos(f0) * np.cos(cc) - y * np.sin(f0) * np.sin(cc))
dpp = 360. / w2                                   # degrees per low-res pixel
col = ((np.degrees(lon) + 180.) % 360.) / dpp - 0.5; row = (90. - np.degrees(lat)) / dpp - 0.5
c0 = np.floor(col).astype(int); r0 = np.clip(np.floor(row).astype(int), 0, h2 - 2); fc = col - c0; fr = row - r0
c0 %= w2; c1 = (c0 + 1) % w2
v = (low[r0, c0] * (1 - fc) * (1 - fr) + low[r0, c1] * fc * (1 - fr) + low[r0 + 1, c0] * (1 - fc) * fr + low[r0 + 1, c1] * fc * fr)
v = np.where(rho <= R * np.sqrt(2), v, np.nan).astype(np.float32)
with h5py.File(out, "w") as o:
    o.create_dataset("wac_dn", data=v, compression="gzip")
    o["centre_lon_lat_deg"] = [lon0, lat0]; o["half_width_km"] = [half]; o["pixel_km"] = [px]
    o.attrs["source"] = "LROC WAC global morphologic mosaic, 100 m (June 2013), 10 x 10 block means then bilinear"
    o.attrs["layout"] = "Lambert azimuthal equal-area, same grid convention as the FAST mosaics"
