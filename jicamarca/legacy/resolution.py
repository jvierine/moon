from map import *
from scipy.optimize import brentq
f=h5py.File('twelve.h5')
w=np.mean(abs(v[0,:,222:235])**2,axis=1)
w=blur(np.sqrt(w),40)
with h5py.File('resolution.h5','w') as out:
 out.attrs.update(method='Ideal constant-radius point, exact phase, rectangular and specular amplitude proxy weighting. No terrain, noise or ionosphere. Range column is projected gate spacing only.')
 for name,(cx,cy,cz) in zip(f['names'][:],f['centers'][:]):
  rho=np.hypot(cx,cy)
  def dr(d):
   a=d*1000/(rho*R)
   return np.sqrt(r*r+R**2-2*r*R*((cx*np.cos(a)-cy*np.sin(a))*u[0]+(cy*np.cos(a)+cx*np.sin(a))*u[1]+cz*u[2]))-r
  d0=dr(0)
  def width(weight):
   def fwhm(d):return abs(np.average(np.exp(4j*np.pi/lam*(dr(d)-d0)),weights=weight))**2-.5
   return brentq(fwhm,0,40)-brentq(fwhm,-40,0)
  vals=[D/1000/rho,width(None),width(w)]
  out[name.decode()]=vals
  print(name,np.round(vals,2))
