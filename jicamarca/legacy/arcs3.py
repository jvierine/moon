import numpy as np,h5py
from scipy.ndimage import map_coordinates,gaussian_filter,maximum_filter
y,x=np.mgrid[-1738:1739:2,-1738:1739:2];r=np.hypot(x,y);z=np.sqrt(np.maximum(0,1-(r/1737.4)**2))
def read(name):
 h=h5py.File(name)
 p=h['disk']['pol'][:]/np.exp(np.interp(z,(np.arange(8,80)+.5)/80,h['log_laws'][0]))
 return gaussian_filter(np.nan_to_num(p),1.125)
a=read('globe.h5');b=read('globe3.h5')
s=(a+b)/2
valid=(r>400)&(r<1650)&(np.abs(.98967*y-.14336*x)>245)
loc=np.where((maximum_filter(s,31)==s)&valid&(s>6))
x=x[loc];y=y[loc];r=r[loc]
def profile(p):
 values=[]
 for d in range(-35,36):
  c=np.cos(d/r);q=np.sin(d/r)
  values.append(map_coordinates(p,[869+(x*q+y*c)/2,869+(x*c-y*q)/2],order=1))
 return np.array(values)
A=profile(a);B=profile(b)
for cond in [r<2000,r<1100,r>=1100]:
 print('N',cond.sum())
 for p in (A[:,cond],B[:,cond]):
  peak=np.max(p[31:40],axis=0)
  wing=np.mean(p[np.abs(np.arange(-35,36))>=12],axis=0)
  print('peak',np.median(peak),'wing',np.median(wing),'ratio',np.median(peak/np.maximum(.1,wing)))
for j in np.argsort(A[35])[-8:]:print(x[j],y[j],A[35,j].round(1),B[35,j].round(1))
