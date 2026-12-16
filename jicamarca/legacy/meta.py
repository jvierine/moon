import h5py, numpy as np
with h5py.File('result.h5','a') as o, h5py.File('cal.h5') as h,h5py.File('auto.h5') as a:
 o.attrs.update(source='10.5281/zenodo.25226524',frequency_Hz=49920000.,baseline_m=360.7,radius_km=1737.4,projection='Orthographic, selenographic east right and north up. Row and column coordinates both use ascending axis_km.',units='polarized and depolarized are signed noise-subtracted powers in instrument units. *_db are smoothed powers relative to individual radial medians. ratio is smoothed depolarized / polarized linear power.',method='Adaptive specular eigenbasis, phase and relative gain reference, pulse compression, spherical backprojection and Rogers-Ingalls inversion. No absolute gain calibration or terrain correction.',start_utc_unix=1445471851.5+70*64*.039,last_utc_unix=1445471851.5+(462*64-1)*.039,epoch_utc_unix=h['t'][1568],mask='abs(sin(half fringe separation)) > 0.14, z/R > 0.10. Additional low-signal mask for ratio.',projected_fringe_rad=0.441,phase_offsets_rad=[-.037,-.107])
 for k in ['q','gain','theta','phase','t']:o['calibration/'+k]=h[k][:]
 o['calibration/autofocus_rad']=(a['p'][:]+a['q'][:])/2
 o['calibration/block_mid_utc_unix']=h['t'][:].reshape(-1,8).mean(1)
 o['calibration/q'].attrs['description']='Dominant Jones vector second/first complex voltage, per block and station (N1,S16), in receiver basis'
