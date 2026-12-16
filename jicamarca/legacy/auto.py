from map import *
from scipy.ndimage import gaussian_filter1d as gf
bins=np.arange(250,1280);rn=r[i]-R+(bins-222)*D
zz=(r[i]**2+R**2-rn**2)/(2*r[i]*R)
rho=np.sqrt(1-zz**2)
def fit(part):
 E=0
 for sign in [-1,1]:
  dr=-R*(sign*rho[:,None]*(vx*u[0]+vy*u[1])+zz[:,None]*(u[2]-1))/(rn/r[i])[:,None]
  a=np.exp(4j*np.pi/lam*dr).astype('c8')
  m=v[:,:,:,][:,:,bins].transpose(0,2,1)*a
  m/=np.sqrt(np.mean(abs(m)**2,axis=-1,keepdims=True))
  m=m[:,part].reshape(-1,nt)
  E+=m.T@m.conj()
 lags=np.arange(1,75)
 p=np.zeros(nt)
 for outer in range(5):
  z=E*np.exp(-1j*(p[:,None]-p))
  w=np.zeros(nt,complex)
  for k in lags:
   a=np.diag(z,k).copy()
   a*=np.exp(-1j*np.angle(a.sum()))
   w[:-k]+=a;w[k:]+=a.conj()
  p+=gf(np.angle(w),3)
  p-=np.polyval(np.polyfit(dt,p,1),dt)
 return p
p=fit(bins%2==0);q=fit(bins%2==1)
print('agreement',np.std(p),np.std(q),np.corrcoef(p,q)[0,1])
def grade(v):
 V=fft.fft(v[:,:,bins[1::2]],axis=1)
 f=abs(fft.fftfreq(nt,.312))[:,None];df=f-2*mag*R/lam*rho[None,1::2]*r[i]/rn[None,1::2]
 s=np.sum(abs(V)**2,axis=0);s/=np.mean(s,axis=0)
 print('fold',np.mean(s[abs(df)<.003]),np.mean(s[(df>.006)&(df<.022)]))
for k in [0,.5,1,1.5,2]:grade(v*np.exp(-1j*k*p[:,None]).astype('c8'))
with h5py.File('auto.h5','w') as f:f['p']=p;f['q']=q
