# Median normalized look power per focused patch for every 18 Oct dwell (OC and SC), with centre and look window.
import h5py, numpy as np, glob, os
M="/pub/data_other/juha/fast/map18"; rows=[]
for pol in ["oc","sc"]:
    for d in sorted(os.listdir(f"{M}/{pol}")):
        if d=="logs" or not os.path.isdir(f"{M}/{pol}/{d}"): continue
        for f in sorted(glob.glob(f"{M}/{pol}/{d}/patch-*.h5")):
            h=h5py.File(f,"r"); ll=h["centre_lon_lat_deg"][:]; t=h["utc_look_start_end_s"][:].ravel()
            rows.append((pol,d,int(os.path.basename(f)[6:11]),ll[0],ll[1],t[0],t[1],float(np.nanmedian(h["normalized_look_power"][:]))))
with h5py.File("/pub/data_other/juha/fast/map18/patch-medians.h5","w") as o:
    for j,n in enumerate(["pol","dwell","index","lon","lat","t0","t1","median"]):
        v=[r[j] for r in rows]; o[n]=np.array(v,dtype="S8") if isinstance(v[0],str) else np.array(v)
    o.attrs["description"]="Median normalized look power of each focused 18 Oct patch (one look per dwell), OC and SC"
print(len(rows))
