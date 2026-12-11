# Per-patch statistics of the focused 18 Oct footprint images for the FAST scattering-law refit:
# median and mean normalized power of each patch, its centre, beam gain and look interval.
import h5py, numpy as np, glob, os, sys
M = "/pub/data_other/juha/fast/map18"; C = "/pub/data_other/juha/fast/centres"
rows = {k: [] for k in ["dwell", "pol", "index", "lon", "lat", "beam_db", "median", "mean", "t0", "t1"]}
for pol in ["oc", "sc"]:
    for d in sorted(glob.glob(f"{M}/{pol}/p*")):
        n = os.path.basename(d); c = h5py.File(f"{C}/20221018-{n}.h5", "r")
        beam = dict(zip(c["index"][:].astype(int), c["beam_gain_db"][:]))
        for f in sorted(glob.glob(f"{d}/patch-*.h5")):
            i = int(os.path.basename(f)[6:11]); h = h5py.File(f, "r")
            p = h["normalized_look_power"][:]; p = p[np.isfinite(p)]
            if p.size < 100 or i not in beam: continue
            lo, la = h["centre_lon_lat_deg"][:]; t = h["utc_look_start_end_s"][:].ravel()
            for k, v in zip(rows, [n, pol, i, lo, la, beam[i], np.median(p), p.mean(), t[0], t[-1]]): rows[k].append(v)
with h5py.File(sys.argv[1], "w") as o:
    for k, v in rows.items():
        o[k] = np.array(v, dtype="S8") if k in ("dwell", "pol") else np.array(v, dtype=float)
    o.attrs["description"] = "Per-patch median/mean normalized power of the 18 Oct FAST footprint images (applied law: Sanya 30 Nov), patch centre, beam gain at the centre (dB) and look interval (UTC s)"
print(len(rows["index"]), "patches")
