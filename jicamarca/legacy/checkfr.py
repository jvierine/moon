from map import *
a=h5py.File('auto.h5')
cor=(a['p'][:]+a['q'][:])/2
bins=np.arange(250,1200);rn=r[i]-R+(bins-222)*D;zz=(r[i]**2+R**2-rn**2)/(2*r[i]*R)
edge=2*mag*R/lam*np.sqrt(1-zz**2)*r[i]/rn
for k in range(2):
 curves=[]
 for ix in np.array_split(np.arange(nt),8):
  V=fft.fft(v[k::2,ix,:][:,:,bins]*np.exp(-1j*cor[ix,None]).astype('c8'),axis=1)
  f=fft.fftfreq(len(ix),.312)[:,None]
  cs=[]
  for sign in [-1,1]:
   mask=abs(f-sign*edge)<.009
   c=2*np.sum(mask*V[0]*V[1].conj(),axis=0)/np.sum(mask*(abs(V[0])**2+abs(V[1])**2),axis=0)
   cs.append(c*np.exp(-1j*(.441*sign*edge/(2*mag*R/lam)+[-.037,-.107][k])))
  curves.append([np.angle(np.mean(np.array(cs)[:,(bins//16)%2==j])) for j in range(2)])
 a=np.array(curves)
 print(k,np.round(a.T*180/np.pi,2),'rms before after deg',np.sqrt(np.mean(np.array([a[:,1],a[:,1]-a[:,0]])**2,axis=1))*180/np.pi)
