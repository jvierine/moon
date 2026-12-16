from map import *
import os
# Select three independent crater sites using nominal catalogue coordinates.
for lon,lat in [(-20.08,9.62),(-11.36,-43.31),(-62.93,63.5)]:
 L,B=np.deg2rad([lon,lat])
 xx=np.cos(B)*np.sin(L-l[i]);yy=np.sin(B)*np.cos(b[i])-np.cos(B)*np.sin(b[i])*np.cos(L-l[i])
 print('site',lon,lat,xx*1737.4,yy*1737.4)
 with h5py.File('result.h5') as o:
  for key in ['polarized_db','depolarized_db']:
   d=o[key][:];rad=np.hypot(x-xx,y-yy)*1737.4
   print(key,np.nanmedian(d[rad<35]),np.nanmedian(d[(rad>75)&(rad<130)]))
# Synthetic, exact geometric paths in metres. Verify the phase model separately from the receiver and the ionosphere.
for a1,a2 in [(-.23,.25),(.22,-.64),(.72,.55)]:
 j=np.argmin((pix[:,0]-a1)**2+(pix[:,1]-a2)**2)
 ax,ay,az,rg,rr=pix[j].astype(float)
 L=np.sqrt(r*r+R*R-2*r*R*(ax*u[0]+ay*u[1]+az*u[2]))-r
 L-=L[i]
 model=(ax*par[:,0]+ay*par[:,1]+az*par[:,2]+par[:,3]*(1-az*az))/rr
 flat=(ax*par[:,4]+ay*par[:,5])/rr
 print('point',ax,ay,'rad RMS',np.std(L-model)*4*np.pi/lam,'coherent powers',*[abs(np.mean(np.exp(4j*np.pi*(L-m)/lam)))**2 for m in [model,flat]])
