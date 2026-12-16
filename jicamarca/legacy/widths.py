import numpy as np,h5py
from scipy.ndimage import gaussian_filter as blur,maximum_filter
f=h5py.File('northscores.h5')
def adaptive(p):
 a=blur(p,[.62,.50]);b=blur(p,[1.3,1.7])
 w=np.clip((b-.015)/.035,0,1)
 return a*w+(1-w)*b
A=blur(f['prior'][:],[.67,.85]);B=blur(f['new'][:],[.67,.85]);C=adaptive(f['new'][:])
S=(A+B)/2;y,x=np.mgrid[:300,:620]
m=(S==maximum_filter(S,15))&(x>30)&(x<590)&(y>35)&(y<270)
idx=np.argsort(np.where(m,S,0).ravel())[-120:]
y,x=np.unravel_index(idx,A.shape)
for d in [A,B,C]:
 prof=d[y[:,None],x[:,None]+np.arange(-25,26)]
 avg=prof.mean(0);q=np.max(prof[:,23:28],1);tail=prof[:,abs(np.arange(-25,26))>7].mean(1)
 half=.5*(avg[25]+tail.mean())
 def width(a):
  j=np.where(a<half)[0][0]
  return j-1+(a[j-1]-half)/(a[j-1]-a[j])
 print('dropout, ratio, width km',np.mean(d[35:270]<=0),np.median(q/np.maximum(.001,tail)),(width(avg[25:])+width(avg[25::-1]))*1.11)
