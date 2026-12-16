from raw import *
from scipy.ndimage import gaussian_filter1d as gf
h=h5py.File('linear.h5')
lo,hi=70,462
B=hi-lo
t=h['utc'][64*lo:64*hi]
v=h['v'][lo:hi].reshape(B,2,2,64,-1)
def sm(x,s):return gf(x.real,s,axis=0)+1j*gf(x.imag,s,axis=0)
def cov(v):
 a=v.reshape(B,2,2,-1)
 return (a@a.conj().swapaxes(-1,-2))/a.shape[-1]
noise=cov(v[...,1440:1510])
c=cov(v[...,222:235])-noise
train=(np.arange(B)%5!=2)
def basis(mat):
 e,u=np.linalg.eigh(mat)
 q=u[...,1,1]/u[...,0,1]
 return q
q=basis(sm(c*train[:,None,None,None],1.6));q0=basis(c[train].mean(0))
def rotate(x,q):
 q=q[...,None,None];d=np.sqrt(1+abs(q)**2)
 return np.stack([(x[:,:,0]+q.conj()*x[:,:,1])/d,(x[:,:,1]-q*x[:,:,0])/d],2)
for a in [q0,q]:
 y=rotate(v[...,222:235],a)
 p=np.mean(abs(y[~train])**2,(0,3,4));print('null dB',10*np.log10(p[:,1]/p[:,0]))
print('q',q[::60],q0)
y=rotate(v,q).astype('c8');del v
z=y[:,:,0,:,222:231]
g=(abs(z)**2).mean((2,3))
gain=np.sqrt(sm(g,5).real[:,0]/sm(g,5).real[:,1])
y[:,1]*=gain[:,None,None,None]
y[:,1,1]*=np.exp(1j*np.angle(q0[0]/q0[1]))
z=y[:,:,0,:,222:230].copy()
a=sm((z[:,0]*z[:,1].conj()).sum((1,2)),1.0)
theta=np.unwrap(np.angle(a))
idx=np.arange(len(t))/64-.5
Y=y.transpose(1,2,0,3,4).reshape(4,len(t),-1)
Y[2:]*=np.exp(1j*np.interp(idx,np.arange(B),theta))[:,None]
Z=Y[0,:,222:230]+Y[2,:,222:230]
lag=8
f=np.angle(sm((Z[lag:]*Z[:-lag].conj()).sum(1),22))/(lag*.039*2*np.pi)
phase=np.cumsum(np.pad(f,(4,4),mode='edge'))*.039*2*np.pi
print('phase',phase[::2048].round(2), 'theta',theta[::40].round(2),'freq',f[::2048].round(3))
Y*=np.exp(-1j*phase)[:,None]
m=Y.reshape(4,-1,8,1536).mean(2)
p=abs(fft.fft(m[0]+m[2],axis=0))**2
d=fft.fftfreq(len(p),.039*8)
for i in [224,240,400,800,1250,1470]:
 s=p[:,i:i+5].mean(1); print(i,d[s.argmax()],s.max()/np.median(s),np.average(d,weights=s),s[abs(d)<.6].mean()/s[abs(d)>1].mean())
print('edge',np.mean(abs(m[0,:,:250])**2,0)[214:232])
with h5py.File('cal.h5','w') as o:
 for k,x in dict(v=m,t=t.reshape(-1,8).mean(1),q=q,theta=theta,gain=gain,phase=phase.reshape(-1,8).mean(1),noise=noise).items():o[k]=x
