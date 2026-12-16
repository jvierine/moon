import map as M
from map import *
a=h5py.File('auto.h5')
cor=(a['p'][:]+a['q'][:])/2
V=v*np.exp(-1j*cor[:,None]).astype('c8')
G=np.arange(N)-(N-1)/2
with h5py.File('patchvolts.h5','w') as out:
 for title,cx,cy in [('Copernicus',-410,434),('Tycho',-113,-1078),('Pythagoras',-648,1586)]:
  x,y=np.meshgrid((G+cx)*1000/R,(G+cy)*1000/R)
  z=np.sqrt(np.maximum(0,1-x*x-y*y));M.valid=z>.1
  r0=np.sqrt(1+(R/r[i])**2-2*z*R/r[i]);g=222+(R+r[i]*(r0-1))/D
  M.pix=np.ascontiguousarray(np.stack([x,y,z,g,r0],-1)[M.valid],dtype='f')
  d=out.create_group(title);d['x']=x;d['y']=y;d['voltage']=focus(V,0);out.flush()
  print(title,flush=True)
