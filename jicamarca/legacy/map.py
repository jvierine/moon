from raw import *
import ctypes as ct, scipy.signal as sig,sys
from scipy.ndimage import gaussian_filter as blur
h=h5py.File('cal.h5')
v=h['v'][:];t=h['t'][:];nt=len(t)
R=1737400.;lam=299792458/49920000;D=1498.96229
r,l,b=geom(t);r*=1000;l,b=np.deg2rad([l,b]);i=nt//2
dl=l-l[i];u=np.array([np.cos(b)*np.sin(dl),np.sin(b-b[i])+np.sin(b[i])*np.cos(b)*(1-np.cos(dl)),np.cos(b-b[i])-np.cos(b[i])*np.cos(b)*(1-np.cos(dl))])
vx,vy=np.gradient(u,axis=1)[:2,i]/.312; mag=np.hypot(vx,vy);vx/=mag;vy/=mag
A=np.deg2rad([314.18,-13.23,269.987,65.036]);ra,dec,pr,pd=A
P=np.arctan2(np.cos(pd)*np.sin(pr-ra),np.sin(pd)*np.cos(dec)-np.cos(pd)*np.sin(dec)*np.cos(pr-ra))
print('angle',np.rad2deg(P),vx,vy,mag*R*2/lam)
w=1/r-1/r[i]
dt=t-t[i]
phase=h['phase'][:];dg=(phase-phase[i])*lam/(4*np.pi*D)
par=np.ascontiguousarray(np.array([-R*u[0],-R*u[1],-R*(u[2]-1),.5*R**2*w,-R*vx*mag*dt,-R*vy*mag*dt,dg]).T)
N=int(sys.argv[1]);axis=np.linspace(-1,1,N);x,y=np.meshgrid(axis,axis)
valid=x*x+y*y<.9999;z=np.sqrt(np.maximum(0,1-x*x-y*y))
r0=np.sqrt(1+(R/r[i])**2-2*z*R/r[i]);g=222.0+(R+r[i]*(r0-1))/D
pix=np.ascontiguousarray(np.stack([x,y,z,g,r0],-1)[valid],dtype='f')
def focus(V,mode):
 a=np.ascontiguousarray(sig.resample(V,3072,axis=2).transpose(1,2,0),dtype='c8')
 o=np.zeros((len(pix),4),'c8')
 fun=ct.CDLL('./focus.so').bp;fun.restype=None
 fun(len(pix),nt,*[ct.c_void_p(m.ctypes.data) for m in (a,par,pix,o)],mode)
 out=np.zeros((N,N,4),'c8');out[valid]=o/np.sqrt(nt)
 return out
def score(o):
 p=abs(o[:,:,0])**2+abs(o[:,:,2])**2
 for r1 in [.2,.45,.7]:
  m=valid&(z>r1)&(z<r1+.19)
  print(r1,np.mean(p[m]),np.percentile(p[m]/(blur(p,5)[m]+1.e-9),99),np.mean((p[m]/(blur(p,5)[m]+1.e-9))**2))
if __name__=='__main__':
 for mode in [0,1]:
  o=focus(v,mode);print(mode);score(o)
  with h5py.File('bp%d_%d.h5'%(N,mode),'w') as f:f['voltage']=o
