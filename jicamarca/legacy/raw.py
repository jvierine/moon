import numpy as np, h5py,scipy.fft as fft
from datetime import datetime,timezone
def geom(t):
 rows=[s.split(',') for s in open('horizons_results.txt') if s.startswith(' 2015-Oct-')]
 tt=np.array([datetime.strptime(r[0].strip(),'%Y-%b-%d %H:%M:%S.%f').replace(tzinfo=timezone.utc).timestamp() for r in rows])-1445472600
 return [np.polynomial.Polynomial.fit(tt,np.array([r[i] for r in rows],float),d)(t-1445472600) for i,d in [(9,8),(7,5),(8,5)]]
if __name__=='__main__':
 f=open('../../see/josh/jicamarca_moon_sar.tar','rb')
 code=h5py.File('b169.h5')['code'][:].flatten()[::-1]
 T=fft.fft(code,2048);print(len(code),abs(T).min())
 t=1445471851.5+np.arange(44800)*.039
 r=geom(t)[0]*1000; lam=299792458/49.92e6
 a=r/149.896229%39000-14000;print(a[::5000])
 h=h5py.File('linear.h5','w');h['utc']=t
 out=h.create_dataset('v',(700,4,64,1536),dtype='c8')
 for b in range(700):
  j=b*64; s=slice(j,j+64)
  off=1536+b//100*((7983925836+511)//512*512+512)+260+b%100*79839256
  f.seek(off)
  x=np.fromfile(f,'<i2',64*38984*16).reshape(64,38984,8,2)
  k=int(a[j]);v=x[:,k:k+20480,[0,1,4,5],:].transpose(2,0,1,3).astype('f').view('complex64')[...,0]
  v=v.reshape(4,64,2048,10).mean(-1)
  v-=v.mean(-1,keepdims=True)
  ph=np.exp(4j*np.pi*(r[s]-r[0])/lam)*(-1.)**np.arange(64)
  w=fft.fft(v,workers=3)*((ph[:,None]/T)*np.exp(2j*np.pi*(a[s,None]-k)/10*fft.fftfreq(2048))).astype('c8')
  y=fft.ifft(w,workers=3)[...,:1536]
  out[b]=y
  if b%25==0:
   p=np.mean(abs(y)**2,(0,1)); print(b,p.argmax(),p.max(),np.median(p));h.flush()
 h.close()
