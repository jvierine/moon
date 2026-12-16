import numpy as np
f=np.arange(4097)[:,None]/4096
offset=np.arange(-11,13)-f
table=np.sinc(offset)*np.i0(10*np.sqrt(np.maximum(0,1-(offset/12)**2)))/np.i0(10)
table=np.ascontiguousarray(table/table.sum(axis=1,keepdims=True),'f')
if __name__=='__main__':
 r=abs(table@np.exp(2j*np.pi*np.outer(np.arange(-11,13),np.linspace(0,.25,201))))
 print('gain',r.min(),r.max())
