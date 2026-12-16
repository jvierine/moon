from dem import coords
from kernels import table
from map import *
a=h5py.File('auto.h5');p=(a['p'][:]+a['q'][:])/2
V=v*np.exp(-1j*p[:,None]).astype('c8')
buf=np.ascontiguousarray(sig.resample(V,3072,axis=2).transpose(1,2,0),dtype='c8')
fun=ct.CDLL('./sinc.so').bp;fun.restype=None
with h5py.File('demblocks.h5','w') as h,h5py.File('patchvolts.h5') as f:
 for title in f:
  d=f[title];x=d['x'][:];y=d['y'][:];z=np.sqrt(np.maximum(0,1-x*x-y*y))
  scale,r0,g=coords(title,x,y,z,r[i],R,D)
  X=x*vx+y*vy;Y=x*vy-y*vx
  half=Y*np.sqrt((2*np.pi*360.7*R/(r[i]*lam))**2-.441**2)/r0
  mask=(abs(np.sin(half))>.24)&(z>.17)&(np.hypot(x-x[300,300],y-y[300,300])<.14)
  choose=np.random.default_rng(123).choice(np.flatnonzero(mask),22000,replace=False)
  pix=np.ascontiguousarray(np.stack([scale*x,scale*y,scale*z,g,r0],-1).reshape(-1,5)[choose],dtype='f')
  o=np.zeros((len(pix),nt//16,4),'c8')
  fun(len(pix),nt,*[ct.c_void_p(m.ctypes.data) for m in (buf,par,pix,o)],2,ct.c_void_p(table.ctypes.data))
  b=h.create_group(title);b['range']=pix[:,3]
  print(title,scale.min(),flush=True)
  for k in range(2):
   phi=(.441*X/r0+[-.037,-.107][k]-half).flat[choose]
   w=(o[:,:,k]-o[:,:,k+2]*np.exp(1j*phi[:,None]))/(2*np.sin(half.flat[choose])[:,None])
   b[str(k)]=w.astype('c8')
