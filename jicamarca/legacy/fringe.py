from map import *
a=h5py.File('auto.h5')
cor=(a['p'][:]+a['q'][:])/2
V=fft.fft(v*np.exp(-1j*cor[:,None]).astype('c8'),axis=1)
bins=np.arange(250,1200);rn=r[i]-R+(bins-222)*D;zz=(r[i]**2+R**2-rn**2)/(2*r[i]*R)
edge=2*mag*R/lam*np.sqrt(1-zz**2)*r[i]/rn
df=fft.fftfreq(nt,.312)
for k in range(2):
 a,b1=V[k][:,bins],V[k+2][:,bins]
 for sign in [-1,1]:
  mask=abs(df[:,None]-sign*edge)<.003
  c=np.sum(mask*a*b1.conj(),0)/np.sum(mask*(abs(a)**2+abs(b1)**2),0)*2
  print(k,sign,np.angle([np.mean(i) for i in np.array_split(c,6)]).round(2),np.abs(c).mean())
  if sign<0: cm=c
 print(np.polyfit(np.r_[-edge,edge]/(2*mag*R/lam),np.angle(np.r_[cm,c]),1))
print('expected',2*np.pi*360.7*R/(r[i]*lam)*(vx*np.sin(P)+vy*np.cos(P)))
