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
with h5py.File('sblocks.h5') as h,h5py.File('ssharp.h5','w') as out:
 for name in h:
  d=h[name];r=d['range'][:];m=r%32
  blocks=[]
  for k in ['0','1']:
   B=d[k][:]
   for j in np.unique(r.astype(int)//25):
    sel=r.astype(int)//25==j
    B[sel]/=np.sqrt(np.mean(abs(B[sel])**2))
   blocks.append(B)
  train=np.concatenate([a[(m>=2)&(m<17)] for a in blocks])
  test=[a[(m>=21)&(m<30)] for a in blocks]
  for lam in [40.,10.,3.]:
   x=fit(train,lam)
   print(name,lam,x.std(),*[round(np.exp(obj(x,b)[0]-obj(x*0,b)[0]),4) for b in [train]+test],flush=True)
   out[name+'/'+str(lam)]=x
