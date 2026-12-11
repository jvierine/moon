import h5py, numpy as np, glob, os
M="/pub/data_other/juha/fast/map18/oc"; rows=[]
for d in sorted(os.listdir(M)):
    if not os.path.isdir(f"{M}/{d}") or d=="logs": continue
    for f in sorted(glob.glob(f"{M}/{d}/patch-*.h5")):
        h=h5py.File(f,"r"); rows.append((d,int(os.path.basename(f)[6:11]),float(h["doppler_rate_rad_per_km_s"][0]),float(h["fold_phase_rms_rad_at_10km"][0])))
with h5py.File("/pub/data_other/juha/fast/map18/patch-doppler-rate.h5","w") as o:
    o["dwell"]=np.array([r[0] for r in rows],dtype="S8"); o["index"]=np.array([r[1] for r in rows]); o["doppler_rate_rad_per_km_s"]=np.array([r[2] for r in rows]); o["fold_phase_rms_rad_at_10km"]=np.array([r[3] for r in rows])
print(len(rows))
