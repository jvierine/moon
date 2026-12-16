from map import *
from kernels import table
a=h5py.File('auto.h5');cor=(a['p'][:]+a['q'][:])/2
fun=ct.CDLL('./sinc.so').bp;fun.restype=None
axis=np.arange(-1738,1739,2)
x,y=np.meshgrid(axis/1737.4,axis/1737.4);z=np.sqrt(np.maximum(0,1-x*x-y*y))
scale=1+h5py.File('diskelev.h5')['disk'][:].astype(float)/R
mask=z>.1
r0=np.sqrt(1+(scale*R/r[i])**2-2*z*scale*R/r[i]);g=222+(R+r[i]*(r0-1))/D
pix=np.ascontiguousarray(np.stack([scale*x,scale*y,scale*z,g,r0],-1)[mask],dtype='f')
V=v*np.exp(-1j*cor[:,None]).astype('c8')
buf=np.ascontiguousarray(sig.resample(V,3072,axis=2).transpose(1,2,0),dtype='c8')
d=h5py.File('globe.h5')
p=np.zeros(mask.shape)
for k,key in enumerate(['pol','cross']):
 q=np.nan_to_num(d['disk'][key][:])/np.exp(np.interp(z,(np.arange(8,80)+.5)/80,d['log_laws'][k]))
 p+=np.maximum(q,0)
X=x*vx+y*vy;Y=x*vy-y*vx
half=Y*np.sqrt((2*np.pi*360.7*R/(r[i]*lam))**2-.441**2)/r0
ok=(abs(np.sin(half))>.21)&(z>.16)&(p>0)
rng=np.random.default_rng(137)
ix=np.flatnonzero(ok[mask])
choose=rng.choice(ix,135000,replace=False)
a=pix[choose]
o=np.zeros((len(a),196,4),'c8')
fun(len(a),nt,*[ct.c_void_p(m.ctypes.data) for m in (buf,par,a,o)],2,ct.c_void_p(table.ctypes.data))
with h5py.File('samples.h5','w') as h:
 h['pix']=a
 for k in range(2):
  phi=(.441*X/r0+[-.037,-.107][k]-half)[mask][choose]
  w=(o[:,:,k]-o[:,:,k+2]*np.exp(1j*phi[:,None]))/(2*np.sin(half[mask][choose])[:,None])
  h[str(k)]=w.astype('c8')
