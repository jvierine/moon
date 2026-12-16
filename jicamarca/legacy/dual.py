from map import *
from dem import coords
from kernels import table
from scipy.interpolate import CubicSpline
a=h5py.File('auto.h5');cor=(a['p'][:]+a['q'][:])/2
fun=ct.CDLL('./dual.so').bp;fun.restype=None
V=v*np.exp(-1j*cor[:,None]).astype('c8')
buf=np.ascontiguousarray(sig.resample(V,3072,axis=2).transpose(1,2,0),dtype='c8')
with h5py.File('demscreen.h5') as opt,h5py.File('dual.h5','w') as out,h5py.File('patchvolts.h5') as h:
 for title in ['Copernicus','Tycho','Pythagoras']:
  x=h[title]['x'][:];y=h[title]['y'][:]
  z=np.sqrt(np.maximum(0,1-x*x-y*y));mask=z>.1
  scale,r0,g=coords(title,x,y,z,r[i],R,D)
  dx=(x-x[300,300])*R/200000;dy=(y-y[300,300])*R/200000
  norm=np.maximum(1,np.hypot(dx,dy)/1.2)
  pix=np.ascontiguousarray(np.stack([scale*x,scale*y,scale*z,g,r0,dx/norm,dy/norm],-1)[mask],dtype='f')
  phase=np.concatenate([opt[title]['40_1'][:],opt[title]['40_3'][:]],axis=0)
  phase=np.ascontiguousarray(CubicSpline(np.arange(196)*16+7.5,phase.T,bc_type='natural')(np.arange(nt)))
  o=np.zeros((len(pix),8),'c8')
  fun(len(pix),nt,*[ct.c_void_p(m.ctypes.data) for m in (buf,par,pix,o)],0,ct.c_void_p(table.ctypes.data),ct.c_void_p(phase.ctypes.data))
  full=np.zeros((*mask.shape,8),'c8');full[mask]=o/np.sqrt(nt)
  d=out.create_group(title);d['voltage']=full;d['phase']=phase;out.flush()
  print(title,flush=True)
