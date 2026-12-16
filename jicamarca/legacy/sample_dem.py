import numpy as np,h5py,os
from scipy.ndimage import map_coordinates
d=np.memmap(os.path.expanduser('~/src/moon-fast-codex/local/fast-web/psr/ldem_64.img'),dtype='<i2',mode='r',shape=(11520,23040))
b=-.08719146821471138;l=6.174522024694838
with h5py.File('terrain.h5','w') as f,h5py.File('detail.h5') as h:
 for name in ['Copernicus','Pythagoras','Tycho']:
  cx,cy=h[name].attrs['center_km']
  x,y=np.meshgrid((np.arange(-300,301)+cx)/1737.4,(np.arange(-300,301)+cy)/1737.4)
  z=np.sqrt(np.maximum(0,1-x*x-y*y))
  lat=np.arcsin(np.clip(y*np.cos(b)+z*np.sin(b),-1,1))
  lon=l+np.arctan2(x,z*np.cos(b)-y*np.sin(b))
  a=map_coordinates(d,[(90-np.rad2deg(lat))*64-.5,(np.rad2deg(lon)%360)*64-.5],order=1,mode='nearest')*.5
  print(name,np.percentile(a[z>.1],[0,50,100]))
  f.create_dataset(name,data=a.astype('f'),compression='gzip')
