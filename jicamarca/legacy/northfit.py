from map import *
from scipy.ndimage import gaussian_filter,maximum_filter
h=h5py.File('north.h5')
x,y,z,g,rr=h['pix'][:,:5].T
s=np.arctan2(y,x)*48/(2*np.pi)
j=s.astype(int);w=s-j
q=h5py.File('secfit.h5');gain=q['gain'][:];p=q['phase'][:]*((gain[:,0]>1.018)&(gain[:,1]>.995))[:,None]
half=(x*vy-y*vx)*np.sqrt((2*np.pi*360.7*R/(r[i]*lam))**2-.441**2)/rr
phi=.441*(x*vx+y*vy)/rr-.037
V=h['blocks'][:]
ph=np.exp(1j*(p[j]*(1-w[:,None])+p[j+1]*w[:,None])).astype('c8')
def compute(E):
 A=np.sum(V[:,:,0]*E,1);B=np.sum(V[:,:,2]*E,1)
 ab=A*B.conj()*np.exp(-1j*phi);T=(abs(A)**2+abs(B)**2-.03025748)/2
 return (.5*((T+np.cos(half)*ab.real)/(1+np.cos(half)**2)+ab.imag/np.sin(half))).reshape(300,620)
a=compute(1);b=compute(ph)
with h5py.File('northscores.h5','w') as out:
 out['prior']=a;out['new']=b
def test(a,b):
 A=gaussian_filter(a,(.67,.85));B=gaussian_filter(b,(.67,.85))
 S=.5*(A+B);y,x=np.mgrid[:300,:620]
 m=(S==maximum_filter(S,15))&(x>30)&(x<590)&(y>35)&(y<270)
 idx=np.argsort(np.where(m,S,0).ravel())[-120:]
 y,x=np.unravel_index(idx,A.shape)
 for d in [A,B]:
  prof=d[y[:,None],x[:,None]+np.arange(-25,26)]
  avg=prof.mean(0);q=np.max(prof[:,23:28],1);tail=prof[:,abs(np.arange(-25,26))>7].mean(1)
  print('peak,wing,median ratio',np.median(q),np.median(tail),np.median(q/np.maximum(.001,tail)),avg[17:34].round(3))
test(a,b)
e=blur(np.mean(abs(v[0,:,700:900])**2,axis=1).reshape(196,-1).mean(1),4)
am=np.sqrt(e-.018)
for power in [.5,1.]:
 w=(am/am.mean())**(-power);w/=np.sqrt(np.mean(w*w))
 c=compute(ph*w.astype('f'))
 print(power,w.min(),w.max())
 test(b,c)
with h5py.File('northscores.h5','a') as o:o['weighted']=c
