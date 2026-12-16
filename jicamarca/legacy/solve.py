from map import *
from scipy.ndimage import gaussian_filter1d as gf
X=x*vx+y*vy; Y=x*vy-y*vx
phi=2*np.pi*360.7*R/(r[i]*lam*r0)
mid=X*0.441/r0;half=Y*np.sqrt(phi**2-(0.441/r0)**2)
s=np.sin(half);c=np.cos(half)
def avg(a,sigma=2.0):return blur(a,sigma)
def solve(o,k):
 A=o[:,:,k];B=o[:,:,k+2]
 no=(abs(fft.fft(v[[k,k+2]],axis=1))**2/nt)[:,abs(fft.fftfreq(nt,.312))>1.05,270:1340].mean((1,2))
 ab=(A*B.conj()*np.exp(-1j*(mid+[-.037,-.107][k])))
 total=.5*(abs(A)**2+abs(B)**2-no.sum()*.88)
 summ=(total+c*ab.real)/(1+c*c)
 diff=ab.imag/np.where(abs(s)>.04,s,np.nan)
 diff[np.isnan(diff)]=0
 print(k,no)
 return .5*(summ+diff)
o=h5py.File('bp%d_0.h5'%N)['voltage'][:]
m=valid&(abs(s)>.14)&(z>.10)
with h5py.File('result.h5','w') as out:
 out['axis_km']=axis*R/1000;out['sin_half_phase']=s.astype('f');out['valid']=m
 a=[]
 for k,name in enumerate(['polarized','depolarized']):
  p=solve(o,k);out[name]=np.where(m,p,np.nan).astype('f')
  u=avg(p*m,N/415)/np.maximum(.001,avg(m.astype(float),N/415));a.append(u)
  law=np.array([np.nanmedian(u[(z>=j/80)&(z<(j+1)/80)&m]) for j in range(80)])
  sel=np.isfinite(law)&(law>0);print(law[::10])
  bg=np.interp(z,(np.arange(80)[sel]+.5)/80,gf(np.log(law[sel]),1.25))
  db=10*np.log10(np.maximum(1e-4,u/np.exp(bg)))
  out[name+'_db']=np.where(m,db,np.nan).astype('f')
 ratio=avg(a[1]*m,N/210)/np.maximum(.00001,avg(a[0]*m,N/210))
 out['ratio']=np.where(m&(a[0]>.018)&(a[1]>0),ratio,np.nan).astype('f')
