import h5py,numpy as np
from scipy.interpolate import CubicSpline
from scipy.ndimage import gaussian_filter
f=h5py.File('cal.h5');a=h5py.File('auto.h5');h=h5py.File('twelve.h5')
t=f['t'][:];idx=np.arange(len(t))
scale=299792458*49.92e6/(4*np.pi*40.3e16)
def interp(p):return CubicSpline(np.arange(196)*16+7.5,p.T,bc_type='natural')(idx)
plane=interp(h['plane'][:])
p=f['phase'][:]+(a['p'][:]+a['q'][:])/2-plane[:,0]
with h5py.File('report.h5','w') as o:
 o['utc_unix']=t;o['minutes']=(t-1445472000)/60
 o['tec']=(p-p[0])*scale
 o.attrs.update(method='Two-way phase equivalent, positive phase advance. Relative to first sample. Includes residual geometry and oscillator drift.',frequency_Hz=49920000.)
 print(t[[0,-1]],o['minutes'][:][[0,-1]],o['tec'][:].min(),o['tec'][:].max(),o['tec'][-1])
 for name in ['Harpalus','Plato','Moretus']:
  j=list(h['names'][:]).index(name.encode())
  x,y,z=h['centers'][j]
  v=-(plane[:,1]*x+plane[:,2]*y)*8/7-interp(h['residual'][j])
  o[name]=(v-np.mean(v))*scale*1000
  print(name,o[name][:].min(),o[name][:].max())
 for k,file in enumerate(['globe.h5','globe3.h5']):
  d=h5py.File(file)
  for name in ['Tycho','Copernicus']:
   p=d[name+'/pol'][:]
   a=gaussian_filter(np.nan_to_num(p),2.25)[115:486,115:486]
   if k==0:o[name+'ref']=np.median(a)
   o[name+str(k)]=10*np.log10(np.maximum(.001,a/o[name+'ref'][()]))
