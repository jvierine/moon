#!/bin/bash
# Gain-corrected 18 Oct pass mosaics: 500 m equal-area grid at (0 E, 5 S), then 1 km block means.
export LD_LIBRARY_PATH=$HOME/opt/moon:/opt/soft/Anaconda3/lib
M=/pub/data_other/juha/fast/map18; G=/pub/data_other/juha/fast/gain-table.h5
for p in ${PASSES:-p1 p2}; do
  /opt/slurm/slurm-22.05.11/bin/srun -p node -w node03 -n1 -c4 --mem=150G -t 90 ~/opt/moon/fast-mosaic $M/gain-$p-500m.h5 x 0 -5 1700 0.5 $M/g-$p-oc $M/g-$p-sc --gain $G - --no-png 2>&1 | grep -v weak
done
cd $M && /opt/soft/Anaconda3/bin/python3 - <<"PY"
import h5py, numpy as np, os
for p in os.environ.get("PASSES","p1 p2").split():
    h=h5py.File(f"gain-{p}-500m.h5","r"); n=h["oc_power"].shape[0]; k=2; m=n//k
    def dec(a):
        b=a[:m*k,:m*k].reshape(m,k,m,k); c=np.isfinite(b).sum(axis=(1,3)); s=np.nansum(b,axis=(1,3))
        return np.where(c>=2,s/np.maximum(c,1),np.nan).astype(np.float32)
    with h5py.File(f"gain-{p}-1km.h5","w") as o:
        for d in ["oc_power","sc_power"]: o.create_dataset(d,data=dec(h[d][:]),compression="gzip")
        o["half_width_km"]=h["half_width_km"][:]; o["pixel_km"]=np.array([1.0]); o["centre_lon_lat_deg"]=h["centre_lon_lat_deg"][:]
        for k_,v in h.attrs.items(): o.attrs[k_]=v
PY
ls -la $M/gain-p*-1km.h5
