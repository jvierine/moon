from kernels import table
from map import *
from scipy.interpolate import CubicSpline
beta=h5py.File("more.h5")["0.2_3"][:]
screen=np.ascontiguousarray(CubicSpline(np.arange(196)*16+7.5,beta.T,bc_type="natural")(np.arange(nt)))
a=h5py.File("auto.h5");cor=(a["p"][:]+a["q"][:])/2
V=v*np.exp(-1j*cor[:,None]).astype('c8')
buf=np.ascontiguousarray(sig.resample(V,3072,axis=2).transpose(1,2,0),dtype='c8')
from dem import coords
fun=ct.CDLL('./screenbp.so').bp;fun.restype=None
with h5py.File('patch2.h5','w') as out,h5py.File('patchvolts.h5') as h:
 for title in h:
  x=h[title]['x'][:];y=h[title]['y'][:]
  z=np.sqrt(np.maximum(0,1-x*x-y*y));mask=(z>.1)&(np.hypot(x-x[300,300],y-y[300,300])*1737.4<275)
  scale,r0,g=coords(title,x,y,z,r[i],R,D)
  pix=np.ascontiguousarray(np.stack([scale*x,scale*y,scale*z,g,r0],-1)[mask],dtype='f')
  o=np.zeros((len(pix),4),'c8')
  fun(len(pix),nt,*[ct.c_void_p(m.ctypes.data) for m in (buf,par,pix,o)],0,ct.c_void_p(table.ctypes.data),ct.c_void_p(screen.ctypes.data))
  full=np.zeros((*mask.shape,4),'c8');full[mask]=o/np.sqrt(nt)
  d=out.create_group(title);d['voltage']=full;out.flush()
  print(title,flush=True)
