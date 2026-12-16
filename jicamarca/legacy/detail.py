from map import *
from scipy.ndimage import map_coordinates, gaussian_filter1d
orig=h5py.File('old.h5');dop=orig['dop'][:]
old=h5py.File('patchvolts.h5');new=h5py.File('sincvolts.h5')
full=h5py.File('result.h5')
def smooth(p,mask,sig):
 return blur(np.where(mask,p,0),sig)/np.maximum(.001,blur(mask.astype(float),sig))
def law(p,m):
 a=smooth(p,m,1101/415)
 l=np.array([np.median(a[(z>=j/80)&(z<(j+1)/80)&m]) for j in range(8,80)])
 return gaussian_filter1d(np.log(l),1.25)
out=h5py.File('detail.h5','w');out['axis_km']=np.arange(-300,301)
out.attrs.update(source='10.5281/zenodo.25226524',projection='Orthographic offsets in km, east and north increasing. Nominal spherical surface. Not terrain corrected.',display_sigma_km=2.25,method='Time dependent Jones basis. Common and local phase autofocus. 24 tap Kaiser sinc on 2x oversampled range. Rogers-Ingalls signed power estimates in receiver units. Radial normalization only for display.',frequency_Hz=49920000.)
out['utc_unix']=t
for name in new:
 d=out.create_group(name)
 xx=old[name]['x'][:]; yy=old[name]['y'][:];zz=np.sqrt(np.maximum(0,1-xx*xx-yy*yy))
 d.attrs['center_km']=[xx[300,300]*1737.4, yy[300,300]*1737.4];d['phase_rad']=new[name]['phase'][:]
 rr=np.sqrt(1+(R/r[i])**2-2*zz*R/r[i]);X=xx*vx+yy*vy;Y=xx*vy-yy*vx
 half=Y*np.sqrt((2*np.pi*360.7*R/(r[i]*lam))**2-.441**2)/rr
 s=np.sin(half);c=np.cos(half);m=(zz>.10)&(abs(s)>.14)
 d['mask']=m
 def save(key,p):
  d[key]=np.where(m,p,np.nan).astype('f')
 def db(p):return 10*np.log10(np.maximum(1.e-5,p))
 f=2*mag*R/lam*X/rr
 q=(R+r[i]*(rr-1))/1500+222
 archive=orig['s' if name=='Tycho' else 'p'][:].real
 ar=map_coordinates(archive,[(f-dop[0])/(dop[1]-dop[0]),q],order=1,cval=np.nan)
 ok=np.isfinite(ar)&m
 av=smooth(ar,ok,2.25)
 save('archive_db',np.where(ok,db(av/np.median(av[ok])),np.nan))
 for k,key in enumerate(['polarized','depolarized']):
  bg=np.exp(np.interp(zz,(np.arange(8,80)+.5)/80,law(full[key][:],full['valid'][:])))
  for file,prefix,factor in [(old,'prior_',.88),(new,'',1.)]:
   a=file[name]['voltage'][:];A=a[:,:,k];B=a[:,:,k+2]
   ab=A*B.conj()*np.exp(-1j*(.441*X/rr+[-.037,-.107][k]))
   T=(abs(A)**2+abs(B)**2-factor*[.03025748,.03294609][k])/2
   p=.5*((T+c*ab.real)/(1+c*c)+ab.imag/np.where(m,s,1))
   if not prefix:save(key,p)
   save(prefix+key+'_db',db(smooth(p,m,2.25)/bg))
   if prefix:save('smooth_'+key+'_db',db(smooth(p,m,8.38)/bg))
  print(name,key,np.corrcoef(d[key+'_db'][:][ok],d['archive_db'][:][ok])[0,1])
out.close()
