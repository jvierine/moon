import numpy as np,h5py
from scipy.optimize import minimize
from scipy.linalg import null_space
n=196
L=null_space(np.stack([np.ones(n),np.linspace(-1,1,n)]))
D=np.diff(np.eye(n),2,axis=0)
def obj(x,B,grad=True):
 e=np.exp(1j*x).astype('c8')
 u=B@e; p=abs(u)**2
 a=p.mean();b=(p*p).mean()
 w=(4/len(p))*(p/b-1/a)*u.conj()
 return np.log(b/a**2),-np.imag((w@B)*e)
def fit(B,lam):
 def loss(xx):
  x=L@xx;z=D@x
  v,g=obj(x,B)
  return -v+lam*np.mean(z*z),L.T@(-g+2*lam/(n-2)*(z@D))
 y=minimize(loss,np.zeros(n-2),jac=True,method='L-BFGS-B',options=dict(maxiter=65,ftol=1e-8))
 return L@y.x
h=h5py.File('sectors.h5');groups=h['sector'][:]
r=h['pix'][:,3];train=(r%30)<16;test=(r%30>=19)&(r%30<27)
b=h['0'][:];c=h['1'][:]
for a in [b,c]:a/=np.linalg.norm(a,axis=1)[:,None]
phase=np.zeros((48,196));gain=np.zeros((48,2))
def score(a,x):
 p=abs(a@np.exp(1j*x).astype('c8'))**2
 return np.mean(p**2)/np.mean(p)**2
for j in range(48):
 sel=(abs((groups-j+24)%48-24)<=1)
 if (sel&test).sum()<300:continue
 B=np.vstack([b[sel&train],c[sel&train]])
 x=fit(B,2.)
 phase[j]=x
 gain[j]=[score(a[sel&test],x)/score(a[sel&test],0*x) for a in [b,c]]
 print(j,np.round(gain[j],3),np.std(x).round(2),flush=True)
with h5py.File('secfit.h5','w') as f:f['phase']=phase;f['gain']=gain
