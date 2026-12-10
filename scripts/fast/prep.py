# Pulse-compressed, delay-windowed FAST echo shards for focusing (one shard per IQmtr file).
#
# python3 prep.py DAY FILE_INDEX OUTDIR
#
# The raw recording is a continuous stream of 22500-sample frames (one per 60 ms pulse) at
# 375 kHz complex sampling. Each frame is pulse-compressed with the untapered 2 ms, 300 kHz
# down-chirp (matched filter; output sample n holds an echo whose leading chirp sample arrived
# at n). For every pulse a 4800-sample window is cut from the continuous stream so that it starts
# 200 samples before the leading edge given by the calibrated delay model
#   L(u) = (tau_lead(u) mod 0.06 s) fs + offset + drift (u - t0) / 3600   (modulo 22500),
# with tau_lead the Sanya->Moon->FAST ephemeris leading-edge delay (surveyed FAST sphere centre)
# and u = Beijing-midnight epoch + time_code. gate_delay_s is the two-way delay that maps to
# window sample 0: a scatterer with ephemeris delay tau sits at sample (tau - gate_delay_s) fs.
# Per-sample means over the file's pulses are removed before compression (receiver DC).
# Noise power per pulse is the median compressed power over 10000 samples away from the echo.
import scipy.io as sio, numpy as np, h5py, sys, glob, os, datetime as dt

fs = 375e3; T = 2e-3; B = 300e3; NS = 22500; PRI = 0.06; NW = 4800; PRE = 200
day, fi, outdir = sys.argv[1], int(sys.argv[2]), sys.argv[3]
t = np.arange(int(T * fs)) / fs - T / 2
H = np.conj(np.fft.fft(np.exp(-1j * np.pi * B / T * t ** 2), NS))
epoch = dt.datetime(int(day[:4]), int(day[4:6]), int(day[6:]), tzinfo=dt.timezone(dt.timedelta(hours=8))).timestamp()
pr = h5py.File(os.path.expanduser(f"~/fast/pred1s-sc-{day}.h5"), "r")
tp, lead = pr["utc_s"][:], pr["leading_edge_delay_s"][:]
dm = h5py.File(os.path.expanduser("~/fast/delay-model.h5"), "r")[day]
off, drift, t0 = dm["offset_samples"][()], dm["drift_samples_per_hour"][()], dm["t0_utc_s"][()]
files = sorted(glob.glob(f"/pub/data_other/LMYdata/{day}SYISRFASTMoon/*IQmtr_filenum*.mat"), key=lambda s: int(s.split("filenum")[1].split("-")[0]))


def load(k):
    if k < 0 or k >= len(files):
        return None
    d = sio.loadmat(files[k], variable_names=["IQmtr_left", "IQmtr_right", "time_code"])
    out = {"tc": d["time_code"].ravel().astype(float)}
    for pol, name in (("oc", "IQmtr_left"), ("sc", "IQmtr_right")):
        X = d[name]
        X = X - X.mean(1, keepdims=True)
        Y = np.fft.ifft(np.fft.fft(X, axis=0) * H[:, None], axis=0)
        out[pol] = Y.T.astype(np.complex64)  # [pulse, sample]
    return out


cur = load(fi)
prev, nxt = load(fi - 1), load(fi + 1)
npul = len(cur["tc"])
u = epoch + cur["tc"]
L = ((np.interp(u, tp, lead) % PRI) * fs + off + drift * (u - t0) / 3600.) % NS
s = np.floor(L).astype(int) - PRE
gate = np.interp(u, tp, lead) - (L - s) / fs
res = {}
for pol in ("oc", "sc"):
    # Continuous stream: last pulse of the previous file, this file, first two of the next.
    pieces = [prev[pol][-1:] if prev is not None else np.zeros((1, NS), np.complex64), cur[pol],
              nxt[pol][:2] if nxt is not None else np.zeros((2, NS), np.complex64)]
    stream = np.concatenate(pieces).ravel()
    W = np.empty((npul, NW), np.complex64)
    noise = np.empty(npul)
    for r in range(npul):
        g0 = (r + 1) * NS + s[r]
        W[r] = stream[g0:g0 + NW]
        q = np.abs(stream[g0 + NW + 1000:g0 + NW + 11000]) ** 2 if g0 + NW + 11000 <= len(stream) else np.abs(stream[g0 - 11000:g0 - 1000]) ** 2
        noise[r] = np.median(q) / np.log(2.)  # median of exponential power -> mean
    res[pol] = (W, noise)
# Pulses whose window reaches outside the available stream (missing neighbour file) are flagged.
valid = np.ones(npul, bool)
if prev is None:
    valid &= (s >= 0) | (np.arange(npul) > 0)
if nxt is None:
    valid &= (np.arange(npul) + 1) * NS + s + NW + 11000 <= (npul + 1) * NS + NS
os.makedirs(outdir, exist_ok=True)
tmp = os.path.join(outdir, f"shard-{fi:04d}.tmp.h5")
with h5py.File(tmp, "w") as h:
    h["utc_s"] = u
    h["gate_delay_s"] = gate
    h["valid"] = valid.astype(np.int8)
    for pol in ("oc", "sc"):
        W, noise = res[pol]
        h.create_dataset(f"{pol}_echo", data=W.view(np.float32).reshape(npul, NW, 2), chunks=(64, NW, 2))
        h[f"{pol}_noise_power"] = noise
    h.attrs["sample_rate_hz"] = fs
    h.attrs["nominal_carrier_hz"] = 430e6
    h.attrs["source_file"] = os.path.basename(files[fi])
    h.attrs["compression"] = "matched filter, untapered 2 ms 300 kHz down-chirp; per-sample file mean removed"
    h.attrs["window"] = f"{NW} samples starting {PRE} before the modelled leading edge"
    h.attrs["polarizations"] = "oc = left-hand receive (opposite sense), sc = right-hand receive (same sense)"
os.replace(tmp, os.path.join(outdir, f"shard-{fi:04d}.h5"))
print(fi, npul, "pulses", files[fi][-30:])
