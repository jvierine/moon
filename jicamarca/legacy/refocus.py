from map import *
from kernels import table
from scipy.interpolate import CubicSpline
a=h5py.File('auto.h5');cor=(a['p'][:]+a['q'][:])/2
fun=ct.CDLL('./sinc.so').bp;fun.restype=None
with h5py.File('ssharp.h5') as opt,h5py.File('sincvolts.h5','w') as out,h5py.File('patchvolts.h5') as h:
 for title in ['Copernicus','Tycho','Pythagoras']:
  x=h[title]['x'][:];y=h[title]['y'][:]
  z=np.sqrt(np.maximum(0,1-x*x-y*y));mask=z>.1
  r0=np.sqrt(1+(R/r[i])**2-2*z*R/r[i]);g=222+(R+r[i]*(r0-1))/D
  pix=np.ascontiguousarray(np.stack([x,y,z,g,r0],-1)[mask],dtype='f')
  phase=opt[title]['40.0' if title=='Pythagoras' else '10.0'][:]
  phase=CubicSpline(np.arange(196)*16+7.5,phase,bc_type='natural')(np.arange(nt))
  V=v*np.exp(1j*(phase-cor)[:,None]).astype('c8')
  buf=np.ascontiguousarray(sig.resample(V,3072,axis=2).transpose(1,2,0),dtype='c8')
  o=np.zeros((len(pix),4),'c8')
  fun(len(pix),nt,*[ct.c_void_p(m.ctypes.data) for m in (buf,par,pix,o)],0,ct.c_void_p(table.ctypes.data))
  full=np.zeros((*mask.shape,4),'c8');full[mask]=o/np.sqrt(nt)
  d=out.create_group(title);d['voltage']=full;d['phase']=phase;out.flush()
  print(title,flush=True)
