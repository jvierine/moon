import numpy as np,h5py,os
from scipy.ndimage import map_coordinates
d=np.memmap(os.path.expanduser('~/src/moon-fast-codex/local/fast-web/psr/ldem_64.img'),dtype='<i2',mode='r',shape=(11520,23040))
b=-.08719146821471138;l=6.174522024694838
az,el=np.meshgrid((np.arange(4864)+.5)*2*np.pi/4864,(1+np.arange(300)*1.5)/1737.4)
x=np.cos(el)*np.cos(az);y=np.cos(el)*np.sin(az);z=np.sin(el)
lat=np.arcsin(np.clip(y*np.cos(b)+z*np.sin(b),-1,1))
lon=l+np.arctan2(x,z*np.cos(b)-y*np.sin(b))
a=map_coordinates(d,[(90-np.rad2deg(lat))*64-.5,(np.rad2deg(lon)%360)*64-.5],order=1,mode='nearest')
with h5py.File('densegrid.h5','w') as h:h['halfmetres']=a
