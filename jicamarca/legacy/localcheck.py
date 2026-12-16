import h5py,numpy as np
beta=h5py.File('more.h5')['0.2_3'][:]
with h5py.File('demblocks.h5') as f,h5py.File('patchvolts.h5') as h,h5py.File('demscreen.h5') as old:
 for name in f:
  x=h[name]['x'][:];y=h[name]['y'][:];z=np.sqrt(np.maximum(0,1-x*x-y*y))
  Y=x*(-.1433650683)+y*.9896698728
  r=367175000.;R=1737400.;lam=299792458/49920000
  rr=np.sqrt(1+(R/r)**2-2*z*R/r)
  half=Y*np.sqrt((2*np.pi*360.7*R/(r*lam))**2-.441**2)/rr
  mask=(abs(np.sin(half))>.24)&(z>.17)&(np.hypot(x-x[300,300],y-y[300,300])<.14)
  choose=np.random.default_rng(123).choice(np.flatnonzero(mask),22000,replace=False)
  m=f[name]['range'][:]%32;sel=(m>=21)&(m<30)
  a=x.flat[choose][sel,None];b=y.flat[choose][sel,None]
  new=beta[0]+8/7*(a*beta[1]+b*beta[2])
  prev=old[name]['40_3' if name=='Pythagoras' else '40_1'][:]
  prior=prev[0] if len(prev)==1 else prev[0]+1737.4/200*((a-x[300,300])*prev[1]+(b-y[300,300])*prev[2])
  for k in ['0','1']:
   B=f[name][k][:][sel];B/=np.linalg.norm(B,axis=1)[:,None]
   def score(ph):
    p=abs(np.sum(B*np.exp(1j*ph),axis=1))**2
    return np.mean(p*p)/np.mean(p)**2
   print(name,k,score(new)/score(prior))
