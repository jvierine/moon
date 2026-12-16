from map import *
a=h5py.File('auto.h5')
cor=(a['p'][:]+a['q'][:])/2
bins=np.arange(250,1200);rn=r[i]-R+(bins-222)*D;zz=(r[i]**2+R**2-rn**2)/(2*r[i]*R)
edge=2*mag*R/lam*np.sqrt(1-zz**2)*r[i]/rn
for k in range(2):
 curves=[]
 for ix in np.array_split(np.arange(nt),8):
  V=fft.fft(v[k::2,ix,:][:,:,bins]*np.exp(-1j*cor[ix,None]).astype('c8'),axis=1)
  f=fft.fftfreq(len(ix),.312)[:,None]
  cs=[]
  for sign in [-1,1]:
   mask=abs(f-sign*edge)<.009
   c=2*np.sum(mask*V[0]*V[1].conj(),axis=0)/np.sum(mask*(abs(V[0])**2+abs(V[1])**2),axis=0)
   cs.append(c*np.exp(-1j*(.441*sign*edge/(2*mag*R/lam)+[-.037,-.107][k])))
  curves.append([np.angle(np.mean(np.array(cs)[:,(bins//16)%2==j])) for j in range(2)])
 a=np.array(curves)
 print(k,np.round(a.T*180/np.pi,2),'rms before after deg',np.sqrt(np.mean(np.array([a[:,1],a[:,1]-a[:,0]])**2,axis=1))*180/np.pi)
 v[k+2]*=np.exp(1j*np.interp(np.arange(nt),np.arange(8)*392+195.5,a.mean(1)))[:,None]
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
extra=h5py.File('secfit.h5')
gain=extra['gain'][:]
keep2=(gain[:,0]>1.018)&(gain[:,1]>.995)
beta2=extra['phase'][:]*keep2[:,None]
new=CubicSpline(np.arange(196)*16+7.5,beta2.T,bc_type='natural')(np.arange(nt)).T
screen=np.ascontiguousarray(np.r_[screen.ravel(),new.ravel()])
fun=ct.CDLL('./sector.so').bp;fun.restype=None
az,el=np.meshgrid(np.arange(4864)*2*np.pi/4864,(556+np.arange(390)*1.5)/1737.4)
x=np.cos(el)*np.cos(az);y=np.cos(el)*np.sin(az);z=np.sin(el)
scale=1+h5py.File('innergrid.h5')['halfmetres'][:]*.5/R
mask=abs(x*vy-y*vx)>.065
pos=np.arctan2(y,x)*48/(2*np.pi)%48
j=pos.astype(int)%48;f=pos-np.floor(pos)
taper=np.clip((.47-z)/.12,0,1)
taper=taper**2*(3-2*taper)
lft=taper*(1-f);rgt=taper*f
mask&=((lft*keep2[j]+rgt*keep2[(j+1)%48])>0)
add=np.column_stack([j[mask],lft[mask],rgt[mask]])
full=h5py.File('inner.h5')['voltage'][:]
def dist(c):return np.sqrt(np.maximum(0,2-2*(x*c[0]+y*c[1]+z*c[2])))*1737.4
if True:
 x,y,z,scale=[v[mask] for v in [x,y,z,scale]]
 weights=np.clip(np.array([(165-dist(c))/60 for c in C]).T,0,1)*keep
 weights=weights**2*(3-2*weights)
 weights/=np.maximum(1,weights.sum(1,keepdims=True))
 r0=np.sqrt(1+(scale*R/r[i])**2-2*z*scale*R/r[i])
 g=222+(R+r[i]*(r0-1))/D
 pix=np.ascontiguousarray(np.column_stack([scale*x,scale*y,scale*z,g,r0,weights,add]),dtype='f')
 o=np.zeros((len(pix),4),'c8')
for j in range(0,len(pix),100000):
 a=pix[j:j+100000];q=o[j:j+100000]
 fun(len(a),nt,*[ct.c_void_p(m.ctypes.data) for m in (buf,par,a,q)],0,ct.c_void_p(table.ctypes.data),ct.c_void_p(screen.ctypes.data))
 print(j,len(pix),flush=True)
full[mask]=o/np.sqrt(nt)
with h5py.File('refinner.h5','w') as out:out['voltage']=full
