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
fun=ct.CDLL('./region.so').bp;fun.restype=None
with h5py.File('twelve.h5') as h:
 C=h['centers'][:];keep=h['keep'][:]
 screen=np.ascontiguousarray(CubicSpline(np.arange(196)*16+7.5,np.vstack([beta,h['residual'][:]]).T,bc_type='natural')(np.arange(nt)))
def update(x,y,scale,full,title):
 z=np.sqrt(np.maximum(0,1-x*x-y*y))
 mask=z>.10
 if title!='disk':mask&=np.hypot(x-x[300,300],y-y[300,300])*1737.4<275
 def dist(c):return np.sqrt(np.maximum(0,2-2*(x*c[0]+y*c[1]+z*c[2])))*1737.4
 near=np.zeros_like(mask)
 for c in C[keep]:near|=dist(c)<165
 mask&=near
 print(title,mask.sum(),flush=True)
 if not mask.any():return full
 x,y,z,scale=[v[mask] for v in [x,y,z,scale]]
 weights=np.clip(np.array([(165-dist(c))/60 for c in C]).T,0,1)*keep
 weights=weights**2*(3-2*weights)
 weights/=np.maximum(1,weights.sum(1,keepdims=True))
 r0=np.sqrt(1+(scale*R/r[i])**2-2*z*scale*R/r[i])
 g=222+(R+r[i]*(r0-1))/D
 pix=np.ascontiguousarray(np.column_stack([scale*x,scale*y,scale*z,g,r0,weights]),dtype='f')
 o=np.zeros((len(pix),4),'c8')
 fun(len(pix),nt,*[ct.c_void_p(m.ctypes.data) for m in (buf,par,pix,o)],0,ct.c_void_p(table.ctypes.data),ct.c_void_p(screen.ctypes.data))
 full[mask]=o/np.sqrt(nt)
 return full
axis=np.arange(-1738,1739,2)/1737.4
with h5py.File('disk3.h5','w') as out:
 out['voltage']=update(*np.meshgrid(axis,axis),1+h5py.File('diskelev.h5')['disk'][:].astype(float)/R,h5py.File('disk2.h5')['voltage'][:],'disk')
with h5py.File('patch3.h5','w') as out,h5py.File('patchvolts.h5') as h,h5py.File('patch2.h5') as prev:
 for title in h:
  out[title+'/voltage']=update(h[title]['x'][:],h[title]['y'][:],1+h5py.File('terrain.h5')[title][:]/R,prev[title]['voltage'][:],title)
