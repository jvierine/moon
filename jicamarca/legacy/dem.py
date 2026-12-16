import numpy as np,h5py
def coords(title,x,y,z,range0,R,D):
 with h5py.File('terrain.h5') as dem:H=dem[title][:]
 a=1+H/R
 r0=np.sqrt(1+(a*R/range0)**2-2*z*a*R/range0)
 g=222+(R+range0*(r0-1))/D
 return a,r0,g
