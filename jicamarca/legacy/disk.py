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
o=np.zeros((len(pix),4),'c8')
for j in range(0,len(pix),100000):
 a=pix[j:j+100000];q=o[j:j+100000]
 fun(len(a),nt,*[ct.c_void_p(m.ctypes.data) for m in (buf,par,a,q)],0,ct.c_void_p(table.ctypes.data))
 print(j,len(pix),flush=True)
full=np.zeros((*mask.shape,4),'c8');full[mask]=o/np.sqrt(nt)
with h5py.File('disk.h5','w') as out:out['voltage']=full
