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
def group(b,m):
 bins=np.unique(ids[m]);idx=[np.flatnonzero(m&(ids==k)) for k in bins]
 a=np.zeros((len(idx),max(map(len,idx)),n),'c8')
 for j,q in enumerate(idx):a[j,:len(q)]=b[q]
 return a,np.stack([np.ones(len(idx)),(bins%8-3.5)/3.5,(bins//8-3.5)/3.5],1)
def fit(train,reg,dim):
 def loss(xx):
  beta=xx.reshape(dim,-1)@L.T
  val=0;G=0
  for B,W in train:
   val1,g=obj(W[:,:dim]@beta,B);val+=.5*val1;G+=.5*W[:,:dim].T@g
  penalty=reg*np.array([1,1.7,1.7])[:dim,None]
  z=beta@D.T
  return -val+np.sum(penalty*z*z)/(n-2)+.008*np.sum(beta**2)/n,((-G+2*(penalty*z)@D/(n-2)+.016*beta/n)@L).ravel()
 y=minimize(loss,np.zeros(dim*(n-2)),jac=True,method='L-BFGS-B',options=dict(maxiter=65,ftol=1e-8))
 return y.x.reshape(dim,-1)@L.T
h=h5py.File('samples.h5')
x,y,z,r,_=h['pix'][:].T
ids=np.clip((4+4*x).astype(int),0,7)+8*np.clip((4+4*y).astype(int),0,7)
m=r%36
blocks=[]
for k in ['0','1']:
 b=h[k][:]
 b/=np.linalg.norm(b,axis=1)[:,None]
 blocks.append(b)
train=[group(a,(m>=2)&(m<19)) for a in blocks]
tests=[[group(a,(m>=23)&(m<34)&sel) for a in blocks] for sel in [z>0,z>.75,z<=.75]]
with h5py.File('scene.h5','w') as out:
 for reg,dim in [(10.,1),(10.,3),(1.,3),(40.,3)]:
  beta=fit(train,reg,dim)
  print(reg,dim,np.std(beta,1).round(3),*[round(np.exp(obj(W[:,:dim]@beta,b)[0]-obj(W[:,:dim]@beta*0,b)[0]),4) for b,W in train+sum(tests,[])],flush=True)
  out[str(int(reg))+'_'+str(dim)]=beta
