from map import *
a=h5py.File('auto.h5')
cor=(a['p'][:]+a['q'][:])/2
def build():
 o=focus(v*np.exp(-1j*cor[:,None]).astype('c8'),0)
 with h5py.File('bp%d_0.h5'%N,'w') as f:f['voltage']=o
 score(o)
build()
