import numpy as np,h5py
from scipy.optimize import minimize
from scipy.linalg import null_space
n=196
L=null_space(np.stack([np.ones(n),np.linspace(-1,1,n)]))
D=np.diff(np.eye(n),2,axis=0)
def obj(x,B,grad=True):
 e=np.exp(1j*x).astype('c8')
 u=np.einsum('ijk,ik->ij',B,e);p=abs(u)**2
 a=p.sum();b=(p*p).sum()
 w=4*(p/b-1/a)*u.conj()
 return np.log(b/a**2),-np.imag(np.einsum('ij,ijk->ik',w,B)*e)
beta=h5py.File('more.h5')['0.2_3'][:]
names=[];C=[];train=[];test=[];base=[]
for file in ['crater.h5','harpalus.h5']:
 h=h5py.File(file)
 xyz=h['xyz'][:];x,y,z,r,_=h['pix'][:].T
 W=np.stack([np.ones(len(x)),8*x/7,8*y/7],1)
 m=r%36
 B=np.stack([h[str(k)][:] for k in range(2)])
 B/=np.maximum(1e-9,np.linalg.norm(B,axis=2,keepdims=True))
 raw=B.copy()
 for j in range(0,len(x),2000):
  sl=slice(j,j+2000)
  B[:,sl]*=np.exp(1j*(W[sl]@beta))
 for name,c in zip(h['names'][:],h['centers'][:]):
  names.append(name.decode());C.append(c)
  sel=(xyz@c)>np.cos(165/1737.4)
  tr=sel&(m>=2)&(m<19);te=sel&(m>=23)&(m<34)
  assert min(tr.sum(),te.sum())>100
  train.append(B[:,tr]);test.append(B[:,te]);base.append(raw[:,te])
C=np.array(C)
M=np.exp(-np.sum((C[:,None]-C[None])**2,2)/.045)
lap=np.diag(M.sum(1))-M
def loss(a):
 p=a.reshape(-1,n-2)@L.T
 G=np.zeros_like(p);val=0
 for j,b in enumerate(train):
  for u in b:
   q,g=obj(p[j:j+1],u[None])
   val-=.5*q;G[j]-=.5*g[0]
 d=p@D.T
 val+=(2*(d*d).sum()+.04*(p*p).sum()+.02*np.sum(p*(lap@p)))/n
 G+=(4*d@D+.08*p+.04*lap@p)/n
 return val,(G@L).ravel()
fit=minimize(loss,np.zeros((n-2)*len(C)),jac=True,method='L-BFGS-B',options=dict(maxiter=45))
p=fit.x.reshape(-1,n-2)@L.T
def scores(b,a):
 d=abs(b@np.exp(1j*a))**2
 return np.mean(d**2,1)/np.mean(d,1)**2
with h5py.File('twelve.h5','w') as out:
 out['centers']=C;out['names']=np.array(names,dtype='S')
 out['residual']=p;out['plane']=beta
 keep=[]
 for j,name in enumerate(names):
  a=scores(base[j],p[j]*0);b=scores(test[j],p[j]*0);c=scores(test[j],p[j])
  k=np.mean(np.log(c/b))>.01 and min(c/b)>.98
  print(name,len(test[j][0]),(b/a).round(3),(c/b).round(3),k,flush=True)
  keep.append(k)
 out['keep']=keep
