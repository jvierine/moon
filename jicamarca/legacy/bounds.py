from map import *
for name,xx,yy in [('Copernicus',-410,434),('Tycho',-113,-1078),('Pythagoras',-648,1586)]:
 X=xx/1737.4;Y=yy/1737.4;Z=np.sqrt(1-X*X-Y*Y)
 J=np.array([[X/Z,Y/Z],[vx,vy]])
 ps=np.linalg.inv(J)@np.diag([D/1000,lam/2/mag/(nt*.312)/1000])
 print(name, np.linalg.norm(ps,axis=0),np.linalg.svd(ps,compute_uv=False))
w=np.sqrt(np.mean(abs(v[0,:,222:250])**2,1))
for amp in [np.ones(nt),w]:
 f=np.linspace(0,.003,3001)
 ps=abs(np.exp(2j*np.pi*np.outer(f,dt))@amp/amp.sum())**2
 print('Doppler FWHM, km',2*f[np.nonzero(ps<.5)[0][0]]*lam/2/mag/1000)
