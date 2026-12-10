# Index FAST IQmtr files: time span, pulse count and echo extent of the pulse-compressed OC power.
import scipy.io as sio, numpy as np, h5py, sys, glob, os
from multiprocessing import Pool
fs=375e3; T=2e-3; B=300e3; n=int(T*fs); NS=22500
t=np.arange(n)/fs-T/2
H=np.conj(np.fft.fft(np.exp(-1j*np.pi*B/T*t**2),NS))   # down-chirp replica
def one(f):
    d=sio.loadmat(f,variable_names=["IQmtr_left","time_code"])
    X=d["IQmtr_left"]; X=X-X.mean(1,keepdims=True)
    Y=np.fft.ifft(np.fft.fft(X,axis=0)*H[:,None],axis=0)
    p=(np.abs(Y)**2).mean(1); med=np.median(p)
    s=np.convolve(p,np.ones(25)/25,"same"); idx=np.where(s>3*med)[0]
    tc=d["time_code"].ravel()
    return f,tc[0],tc[-1],len(tc),idx.min() if len(idx) else -1,idx.max() if len(idx) else -1,p.argmax(),p.max()/med
if __name__=="__main__":
    day=sys.argv[1]; files=sorted(glob.glob(f"/pub/data_other/LMYdata/{day}SYISRFASTMoon/*IQmtr_filenum*.mat"),key=lambda s:int(s.split("filenum")[1].split("-")[0]))
    with Pool(int(os.environ.get("SLURM_CPUS_PER_TASK","8"))) as P: r=P.map(one,files)
    with h5py.File(sys.argv[2],"w") as h:
        h["file"]=np.array([os.path.basename(x[0]) for x in r],dtype="S")
        for i,k in enumerate(["t_first_s","t_last_s","pulses","echo_first","echo_last","peak_sample","peak_over_median"],1): h[k]=np.array([x[i] for x in r],dtype=float)
        h.attrs["time_reference"]="seconds since Beijing midnight (UTC+8)"
    for x in r: print(os.path.basename(x[0])[-22:],"%.2f %.2f %d %d %d %d %.0f"%x[1:])
