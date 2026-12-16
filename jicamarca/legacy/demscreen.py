from dem import coords
from map import *
range0=r[i];gate=D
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
 return a,np.stack([np.ones(len(idx)),bins%5/2-1,bins//5/2-1],1)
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
with h5py.File('demblocks.h5') as h,h5py.File('patchvolts.h5') as f,h5py.File('demscreen.h5','w') as out:
 for name in h:
  d=h[name];r=d['range'][:];m=r%32
  x=f[name]['x'][:];y=f[name]['y'][:];z=np.sqrt(np.maximum(0,1-x*x-y*y))
  scale,r0,g=coords(name,x,y,z,range0,R,gate)
  Y=x*vy-y*vx;half=Y*np.sqrt((2*np.pi*360.7*R/(range0*lam))**2-.441**2)/r0
  mask=(abs(np.sin(half))>.24)&(z>.17)&(np.hypot(x-x[300,300],y-y[300,300])<.14)
  choose=np.random.default_rng(123).choice(np.flatnonzero(mask),22000,replace=False)
  assert np.max(abs(g.flat[choose]-r))<.001
  yy,xx=np.unravel_index(choose,x.shape)
  ids=np.rint((xx-300)/100+2).astype(int)+5*np.rint((yy-300)/100+2).astype(int)
  blocks=[]
  for k in ['0','1']:
   B=d[k][:]
   for j in np.unique(r.astype(int)//25):
    sel=r.astype(int)//25==j
    B[sel]/=np.sqrt(np.mean(abs(B[sel])**2))
   blocks.append(B)
  train=[group(a,(m>=2)&(m<17)) for a in blocks]
  test=[group(a,(m>=21)&(m<30)) for a in blocks]
  for reg in [10.,40.]:
   for dim in [1,3]:
    beta=fit(train,reg,dim)
    print(name,reg,dim,np.std(beta,1).round(3),*[round(np.exp(obj(W[:,:dim]@beta,b)[0]-obj(W[:,:dim]@beta*0,b)[0]),4) for b,W in train+test],flush=True)
    out[name+'/'+str(int(reg))+'_'+str(dim)]=beta
