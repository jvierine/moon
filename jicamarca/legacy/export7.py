from map import *
import json, pathlib
from scipy.ndimage import map_coordinates,gaussian_filter1d,convolve1d
out=h5py.File('globe7.h5','w')
out.attrs.update(source='10.5281/zenodo.25226524',frequency_Hz=49920000.,longitude_rad=l[i],latitude_rad=b[i],method='LOLA terrain, time-varying spatial phase plane, Kaiser sinc 24 taps, signed Rogers-Ingalls power in receiver units. Orthographic east and north in km. Display relative to radial medians. Ratio from matched linear powers.')
out['utc_unix']=t
print(t[[0,-1]],l[i],b[i])
def geomask(x,y,z):
 rr=np.sqrt(1+(R/r[i])**2-2*z*R/r[i])
 half=(x*vy-y*vx)*np.sqrt((2*np.pi*360.7*R/(r[i]*lam))**2-.441**2)/rr
 s=np.sin(half)
 return (z>.1)&(abs(s)>.14),s,np.cos(half),.441*(x*vx+y*vy)/rr
def smooth(p,m,sigma):
 return blur(np.where(m,p,0),sigma)/np.maximum(.001,blur(m.astype(float),sigma))
def hann(a):
 for n in [0,1]:a=convolve1d(a,np.hanning(5)/2,axis=n)
 return a
laws=[];sources=[]
def process(name,x,y,V,pitch):
 z=np.sqrt(np.maximum(0,1-x*x-y*y))
 m,s,c,ang=geomask(x,y,z)
 d=out.create_group(name);mid=len(x)//2
 cx=x[mid,mid]*1737.4;cy=y[mid,mid]*1737.4
 print(name,cx,cy,y[mid+1,mid]*1737.4-cy)
 assert np.isclose(y[mid+1,mid]*1737.4-cy,pitch,atol=.002)
 d.attrs.update(center_km=[cx,cy],pitch_km=pitch,phase="plane")
 planes=[]
 for k,key in enumerate(['pol','cross']):
  A=V[:,:,k];B=V[:,:,k+2]
  ab=A*B.conj()*np.exp(-1j*(ang+[-.037,-.107][k]))
  T=(abs(A)**2+abs(B)**2-[.03025748,.03294609][k])/2
  p=.5*((T+c*ab.real)/(1+c*c)+ab.imag/np.where(m,s,1))
  d[key]=np.where(m,p,np.nan).astype('f')
  if name=='disk':
   a=smooth(p,m,4.2)
   q=np.array([np.median(a[(z>=j/80)&(z<(j+1)/80)&m]) for j in range(8,80)])
   print(key,q.min(),q.max());assert np.all(q>0)
   laws.append(gaussian_filter1d(np.log(q),1.25))
  planes.extend([smooth(p,m,1.65/pitch),hann(smooth(p,m,5/pitch))])
 sources.append((cx,cy,mid,pitch,np.array(planes,dtype='f')))
axis=np.arange(-1738,1739,2)/1737.4
def ring(dense=False):
 n=9728 if dense else 4864
 az,el=np.meshgrid(np.arange(n)*2*np.pi/n,(1+np.arange(300 if dense else 760)*1.5)/1737.4)
 x=np.cos(el)*np.cos(az);y=np.cos(el)*np.sin(az);z=np.sin(el)
 _,s,c,ang=geomask(x,y,z);m=abs(s)>.14
 if dense:
  V=np.empty((300,9728,4),'c8')
  V[:,::2]=np.concatenate([h5py.File("refedge.h5")["voltage"][:],h5py.File("reflimb.h5")["voltage"][:250]])
  V[:,1::2]=h5py.File('refdense.h5')['voltage'][:]
  m&=abs(y)>.78
 else:
  V=np.concatenate([h5py.File('ref'+k+".h5")["voltage"][:] for k in ["edge","limb","inner"]])
 m&=z>R/r[i]
 planes=[]
 d=out.create_group('dense' if dense else 'limb')
 d.attrs.update(radial_origin_km=1.,samples_per_turn=n,radial_spacing_km=1.5,azimuth='east toward north, uniform azimuth',interferometry='8 time segments, two fold edges, complex phase offset interpolated in time')
 def smooth_ring(p,sigma):
  mode=['nearest','wrap']
  return blur(np.where(m,p,0),sigma,mode=mode)/np.maximum(.001,blur(m.astype(float),sigma,mode=mode))
 for k,key in enumerate(['pol','cross']):
  A=V[:,:,k];B=V[:,:,k+2]
  ab=A*B.conj()*np.exp(-1j*(ang+[-.037,-.107][k]))
  T=(abs(A)**2+abs(B)**2-[.03025748,.03294609][k])/2
  p=.5*((T+c*ab.real)/(1+c*c)+ab.imag/np.where(m,s,1))
  d[key]=np.where(m,p,np.nan).astype('f')
  for j in [.012,.025,.04,.06,.10,.15,.20,.25]:
   a=p[(abs(z-j)<.008)&m]
   print(key,j,np.mean(a),np.mean(a<0))
  # Keep full-resolution signed power above. Select display bandwidth by local signal.
  fine_power=smooth_ring(p,[.62,.50 if dense else .43])
  mean_power=smooth_ring(p,[1.3,1.7 if dense else .91])
  w=np.clip((mean_power-.015)/.035,0,1)
  adaptive=w*fine_power+(1-w)*mean_power
  radial=np.clip((.57-z)/.10,0,1)
  original=smooth_ring(p,[.67,.85 if dense else .62])
  planes.extend([adaptive*radial+original*(1-radial),hann(smooth_ring(p,[3.33,4.5 if dense else 2.25]))])
 return np.pad(np.array(planes,dtype='f'),((0,0),(0,0),(2,2)),mode='wrap')
rim=ring();fine=ring(True)
process('disk',*np.meshgrid(axis,axis),h5py.File('disk3.h5')['voltage'][:],2)
with h5py.File('patch3.h5') as dual,h5py.File('patchvolts.h5') as grid:
 for name in dual:
  j=0
  process(name,grid[name]['x'][:],grid[name]['y'][:],dual[name]['voltage'][:,:,j:j+4],1)
out["phase_coefficients_rad"]=h5py.File("more.h5")["0.2_3"][:];out.attrs["basis"]="1, 8x/7, 8y/7 in lunar radii, cubic spline at 16 pulse block centers";out["log_laws"]=laws;out.attrs["local"]="12-crater residual fit; tapered 105-165 km";out.close()
dirs=[pathlib.Path('jro-'+k+'-v6') for k in ['pol','cross','ratio']]
for d in dirs:d.mkdir(exist_ok=True)
idx={}
def project(lat,lon):
 dl=lon-l[i]
 x=np.cos(lat)*np.sin(dl)
 y=np.sin(lat)*np.cos(b[i])-np.cos(lat)*np.sin(b[i])*np.cos(dl)
 z=np.sin(lat)*np.sin(b[i])+np.cos(lat)*np.cos(b[i])*np.cos(dl)
 mask=(z>R/r[i])&(abs(geomask(x,y,z)[1])>.14)
 x,y=x*1737.4,y*1737.4
 for cx,cy,mid,pitch,planes in sources:
  dist=np.hypot(x-cx,y-cy)
  sel=mask if pitch==2 else mask&(dist<245)
  if pitch==2:a=np.zeros((4,*x.shape),'f')
  if not sel.any():continue
  xy=[mid+(y[sel]-cy)/pitch,mid+(x[sel]-cx)/pitch]
  w=np.clip((245-dist[sel])/60,0,1) if pitch==1 else 1
  w=w*w*(3-2*w)
  for h,p in enumerate(planes):a[h,sel]+=w*(map_coordinates(p,xy,order=1)-a[h,sel])
 sel=mask&(z<.59)
 if sel.any():
  xy=[(np.arcsin(z[sel])*1737.4-1)/1.5,2+np.mod(np.arctan2(y[sel],x[sel])*(4864/(2*np.pi)),4864)]
  w=np.clip((.59-z[sel])/.18,0,1)
  w=w*w*(3-2*w)
  for h,p in enumerate(rim):a[h,sel]+=w*(map_coordinates(p,xy,order=1)-a[h,sel])
 sel=mask&(z<.25)&(abs(y)>1400)
 if sel.any():
  xy=[(np.arcsin(z[sel])*1737.4-1)/1.5,2+np.mod(np.arctan2(y[sel],x[sel])*(9728/(2*np.pi)),9728)]
  w=np.clip((.25-z[sel])/.045,0,1)*np.clip((abs(y[sel])-1400)/90,0,1)
  w=w*w*(3-2*w)
  for h,p in enumerate(fine):a[h,sel]+=w*(map_coordinates(p,xy,order=1)-a[h,sel])
 for k in [0,1]:a[2*k,mask]/=np.exp(np.interp(z[mask],(np.arange(8,80)+.5)/80,laws[k]))
 return np.concatenate([a,mask[None]])
N=32
a=np.empty((5,180*N,360*N),'f')
lon=np.deg2rad((np.arange(360*N)+.5)/N-180)[None,:]
for row in range(0,180*N,60):
 a[:,row:row+60]=project(np.deg2rad(90-(row+np.arange(60)+.5)/N)[:,None],lon)
for level in reversed(range(6)):
 idx[level]=[]
 files=[(d/f'level-{level}.pack').open('wb') for d in dirs]
 for y in range(1<<level):
  for x in range(2<<level):
   p,u,q,w,m=a[:,180*y:180*y+180,180*x:180*x+180]
   if not m.any():continue
   idx[level].append(f'{x}_{y}')
   for k,(num,den) in enumerate([(p,m),(q,m),(u,w)]):
    low,high=(-16,22) if k==2 else (-24,24)
    good=(num>0)&(den>0)&(m>0)
    db=10*np.log10(num[good]/den[good])
    tile=np.zeros(m.shape,'u1')
    tile[good]=1+np.rint(254*np.clip((db-low)/(high-low),0,1))
    files[k].write(tile.tobytes())
 for f in files:f.close()
 print(level,len(idx[level]))
 if level:a=a[:,::2,::2]+a[:,1::2,::2]+a[:,::2,1::2]+a[:,1::2,1::2]
for k,d in enumerate(dirs):
 lo,hi,dl,dh=(-16,22,-2,12) if k==2 else (-24,24,-8,10)
 (d/'index.json').write_text(json.dumps(idx))
 (d/'meta.json').write_text(json.dumps(dict(tile=180,max_level=5,db_lo=lo,db_hi=hi,display_lo=dl,display_hi=dh,packed_level_files=1,unit='dB')))
