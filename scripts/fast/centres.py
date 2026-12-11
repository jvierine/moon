# Patch centres inside each FAST beam footprint (equal-area Fibonacci lattice on the lunar sphere).
#
# python centres.py KERNEL_DIR POINTING_DIR BEAM_H5 OUT_DIR [SPACING_KM] [MIN_GAIN_DB]
#
# For every field (18 October: two passes x six fields; 20 October: one field) the boresight is the
# commanded FAST track at the middle of the dwell, as a direction from the reflector-sphere centre.
# Lattice points facing FAST are kept where the assumed beam (BEAM_H5: beam_offset_arcmin,
# beam_power_db) exceeds MIN_GAIN_DB (default -6). Writes OUT_DIR/{field}.h5 with lon_deg, lat_deg,
# index, beam_gain_db, and the dwell window (utc_start_end_s).
# Environment: FACING (minimum cos of the emission angle towards FAST times R, default 0.05; 0 keeps
# points to the limb). EXTEND_FROM_DB: write only points at or below this gain (the ones an earlier
# run with MIN_GAIN_DB = EXTEND_FROM_DB left out), indexed from 10000, as {field}-ext.h5.
import sys, os, glob, numpy as np, h5py, spiceypy as sp, datetime as dt

kern, pdir, beam, out = sys.argv[1:5]
spacing = float(sys.argv[5]) if len(sys.argv) > 5 else 60.
gmin = float(sys.argv[6]) if len(sys.argv) > 6 else -6.
for k in glob.glob(os.path.join(kern, "*")):
    if k.endswith((".bsp", ".bpc", ".tls", ".tf", ".tpc")):
        sp.furnsh(k)
R = 1737.4
bh = h5py.File(beam, "r"); th, pw = bh["beam_offset_arcmin"][:], bh["beam_power_db"][:]
lat0, lon0, h0 = np.radians(25.652951816), np.radians(106.856666872), 1.110029
a, f = 6378.137, 1 / 298.257223563; e2 = f * (2 - f); N = a / np.sqrt(1 - e2 * np.sin(lat0) ** 2)
fast_itrf = np.array([(N + h0) * np.cos(lat0) * np.cos(lon0), (N + h0) * np.cos(lat0) * np.sin(lon0), (N * (1 - e2) + h0) * np.sin(lat0)])
E = np.array([-np.sin(lon0), np.cos(lon0), 0]); Nn = np.array([-np.sin(lat0) * np.cos(lon0), -np.sin(lat0) * np.sin(lon0), np.cos(lat0)]); U = fast_itrf / np.linalg.norm(fast_itrf)
U = np.array([np.cos(lat0) * np.cos(lon0), np.cos(lat0) * np.sin(lon0), np.sin(lat0)])
n = int(4 * np.pi * R * R / spacing ** 2)
i = np.arange(n) + 0.5
z = 1 - 2 * i / n; phi = np.pi * (1 + 5 ** 0.5) * i
lat_l = np.arcsin(z); lon_l = phi % (2 * np.pi)
P = R * np.c_[np.cos(lat_l) * np.cos(lon_l), np.cos(lat_l) * np.sin(lon_l), np.sin(lat_l)]


def utc(s):
    t = dt.datetime.strptime(s.strip().replace("OCT", "Oct"), "%Y %b %d %H:%M:%S.%f")
    return t.replace(tzinfo=dt.timezone(dt.timedelta(hours=8))).timestamp()


def fields(path):
    out = []
    for l in open(path):
        l = l.strip()
        if l.startswith("Moon Section "):
            name, rest = l[13:].split(":", 1)
            rest = rest.strip()
            if rest.startswith("from "):
                a_, b_ = rest[5:].split(" to ")
                out[-1][3:] = [utc(a_), utc(b_)]
            else:
                v = [float(x) for x in rest.replace(",", " ").replace("Lon", " ").replace("Lat", " ").split()[:2]]
                out.append([name.strip(), v[0], v[1], 0., 0.])
    return out


os.makedirs(out, exist_ok=True)
for day, passes in (("20221018", [("05-40LT", "p1"), ("07-10LT", "p2")]), ("20221020", [("06-25LT", "")])):
    for tag, pn in passes:
        tr = glob.glob(os.path.join(pdir, day, f"Beam Pointing*{tag}*"))[0]
        sub = glob.glob(os.path.join(pdir, day, f"Moon Subsections*{tag}*")) or glob.glob(os.path.join(pdir, day, "Moon Subsections Info.txt"))
        T = np.loadtxt(tr)
        tt = (T[:, 0] - 40587.) * 86400.
        for name, flon, flat, t0, t1 in fields(sub[0]):
            tm = 0.5 * (t0 + t1)
            et = sp.str2et(dt.datetime.fromtimestamp(tm, dt.timezone.utc).strftime("%Y-%m-%dT%H:%M:%S.%f"))
            az, el = np.radians(np.interp(tm, tt, T[:, 1])), np.radians(np.interp(tm, tt, T[:, 2]))
            b_itrf = E * np.sin(az) * np.cos(el) + Nn * np.cos(az) * np.cos(el) + U * np.sin(el)
            M = sp.pxform("ITRF93", "J2000", et)
            obs = sp.spkpos("EARTH", et, "J2000", "NONE", "SSB")[0] + M @ fast_itrf
            b = M @ b_itrf
            tb = et - 1.28
            for _ in range(3):
                moon = sp.spkpos("MOON", tb, "J2000", "NONE", "SSB")[0]
                tb = et - np.linalg.norm(moon - obs) / 299792.458
            Q = sp.pxform("MOON_ME", "J2000", tb)
            X = moon + P @ Q.T
            d = X - obs; dn = d / np.linalg.norm(d, axis=1)[:, None]
            facing = np.einsum("ij,ij->i", P @ Q.T, -dn) > float(os.environ.get("FACING", 0.05)) * R
            off = np.degrees(np.arccos(np.clip(dn @ b, -1, 1))) * 60
            g = np.interp(off, th, pw)
            ext = os.environ.get("EXTEND_FROM_DB")
            k = np.where(facing & (g > gmin) & ((g <= float(ext)) if ext else True))[0]
            fname = f"{day}{('-' + pn) if pn else ''}-{name}" + ("-ext" if ext else "")
            with h5py.File(os.path.join(out, fname + ".h5"), "w") as h:
                h["lon_deg"] = np.degrees(lon_l[k]); h["lat_deg"] = np.degrees(lat_l[k]); h["index"] = (np.arange(len(k)) + (10000 if ext else 0)).astype(float)
                h["beam_gain_db"] = g[k]; h["utc_start_end_s"] = np.array([t0, t1])
                h.attrs["spacing_km"] = spacing; h.attrs["min_gain_db"] = gmin
            print(fname, len(k), "centres; dwell %.0f s" % (t1 - t0))
