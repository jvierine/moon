# Unfocused 5-minute range-Doppler looks of the SYISR->FAST lunar echoes (OC = left, SC = right
# receive). Pulse compression with the 2 ms, 300 kHz down-chirp replica; Hann-weighted Doppler FFT
# over the look; Doppler centred on the OC echo centroid (empirical, no ephemeris compensation);
# power over the noise of each delay bin (|f| >= 6.5 Hz), averaged over 5 delay bins x 5 Doppler cells.
import scipy.io as sio, numpy as np, h5py, sys, os, datetime as dt
fs=375e3; T=2e-3; B=300e3; n=int(T*fs); NS=22500; PRI=0.06; C=299792.458; R=1737.4
t=np.arange(n)/fs-T/2
H=np.conj(np.fft.fft(np.exp(-1j*np.pi*B/T*t**2),NS))
day,t0,t1,label,out=sys.argv[1],float(sys.argv[2]),float(sys.argv[3]),sys.argv[4],sys.argv[5]
ix=h5py.File(f"{out}/../index-{day}.h5","r")
# The recording window is not delay-tracked: fit the echo onset (sample) against time over the day
# (degree-4 polynomial, outliers beyond 20 samples rejected) and remove it per pulse.
tm=0.5*(ix["t_first_s"][:]+ix["t_last_s"][:]); e=ix["echo_first"][:]; ok=e>0
for _ in range(4):
    c=np.polyfit(tm[ok]-tm.mean(),e[ok],4); ok&=np.abs(np.polyval(c,tm-tm.mean())-e)<20
onset=lambda x: np.polyval(c,x-tm.mean())
lead=int(round(onset(0.5*(t0+t1))))
kf=np.fft.fftfreq(NS)*NS
files=[f.decode() for f,a,b in zip(ix["file"][:],ix["t_first_s"][:],ix["t_last_s"][:]) if b>=t0 and a<t1]
k0=lead-300; NK=5500
cube={"oc":[],"sc":[]}; tt=[]
for f in files:
    d=sio.loadmat(f"/pub/data_other/LMYdata/{day}SYISRFASTMoon/{f}")
    tc=d["time_code"].ravel(); m=(tc>=t0)&(tc<t1)
    if not m.any(): continue
    tt.append(tc[m])
    for pol,key in (("oc","IQmtr_left"),("sc","IQmtr_right")):
        X=d[key][:,m]; X=X-X.mean(1,keepdims=True)
        dl=onset(tc[m])-lead          # samples to advance each pulse
        Y=np.fft.ifft(np.fft.fft(X,axis=0)*H[:,None]*np.exp(2j*np.pi*kf[:,None]*dl[None,:]/NS),axis=0)[k0:k0+NK]
        cube[pol].append(Y.astype(np.complex64))
tt=np.concatenate(tt); NP=len(tt)
w=np.hanning(NP).astype(np.float32)
fr=np.fft.fftshift(np.fft.fftfreq(NP,PRI))
Y={pol:np.concatenate(cube[pol],axis=1) for pol in cube}
# Residual Moon-centre Doppler: circular centroid of the OC leading-edge spectrum (first ~16 km of
# the echo, where the sub-radar region gives the centre Doppler) in 1-minute blocks with half
# overlap; a quadratic fit over the look is removed coherently from both polarizations.
blk=1000; tb=[]; fb=[]
for b0 in range(0,NP-blk+1,blk//2):
    z=Y["oc"][300:340,b0:b0+blk]*np.hanning(blk)[None,:]
    p=(np.abs(np.fft.fft(z,8*blk,axis=1))**2).sum(0); p-=np.median(p)
    f=np.fft.fftfreq(8*blk,PRI)
    tb.append(tt[b0+blk//2]-tt[0]); fb.append(np.angle((np.clip(p,0,None)*np.exp(2j*np.pi*f*PRI)).sum())/(2*np.pi*PRI))
tb=np.array(tb); fb=np.unwrap(np.array(fb)*2*np.pi*PRI)/(2*np.pi*PRI)
cf=np.polyfit(tb,fb,2 if len(tb)>4 else 1)
ci=np.polyint(cf); ph=2*np.pi*np.polyval(ci,tt-tt[0])
P={}
for pol in Y:
    Z=Y[pol]*np.exp(-1j*ph)[None,:].astype(np.complex64)
    P[pol]=np.abs(np.fft.fftshift(np.fft.fft(Z*w[None,:],axis=1),axes=1))**2
fc=float(np.mean(np.polyval(cf,tt-tt[0])))
epoch=dt.datetime(int(day[:4]),int(day[4:6]),int(day[6:]),tzinfo=dt.timezone(dt.timedelta(hours=8))).timestamp()
for pol in P:
    Q=P[pol]
    # Receiver noise from delays outside the echo (before the onset and beyond the far limb).
    nz=np.mean(np.concatenate([Q[20:260],Q[4750:]]))
    s=(Q/nz).astype(np.float32)
    nr,nd=NK//5,NP//5
    s=s[:nr*5,:nd*5].reshape(nr,5,nd,5).mean((1,3))
    km_bins=np.arange(nr)*5+2-300
    os.makedirs(f"{out}/{pol}",exist_ok=True)
    with h5py.File(f"{out}/{pol}/look-{sys.argv[6]}.h5","w") as h:
        h["range_doppler_snr"]=s
        h["range_doppler_doppler_hz"]=fr[:nd*5].reshape(nd,5).mean(1)
        h["range_doppler_delay_from_centre_s"]=km_bins/fs-2*R/C
        h["utc_look_start_end_s"]=np.array([epoch+tt[0],epoch+tt[-1]+PRI])
        h["phase_correction_applied"]=np.array([0.])
        h["doppler_centre_removed_hz"]=np.array([fc])
        h["doppler_track_block_time_s"]=tb; h["doppler_track_block_hz"]=fb; h["doppler_track_poly"]=cf
        h["pulses"]=np.array([NP])
        h["echo_onset_sample_at_mid"]=np.array([lead])
        h.attrs["subtitle"]=f"{pol.upper()} power, FAST field {label}; unfocused 5-minute look, echo-onset drift removed, Moon-centre Doppler tracked on the leading edge; no ionospheric correction"
        h.attrs["polarization"]="OC (left receive)" if pol=="oc" else "SC (right receive)"
print(sys.argv[6],label,NP,"pulses, mean removed Doppler %.3f Hz, blocks %.2f..%.2f Hz"%(fc,fb.min(),fb.max()))
