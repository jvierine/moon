# Leading-edge delay of the SYISR->FAST OC echo against the bistatic ephemeris, in 1-minute blocks.
# Each pulse is pulse-compressed (2 ms, 300 kHz down-chirp) and circularly shifted (FFT phase ramp)
# so that the predicted leading edge (ephemeris, modulo the 60 ms PRI) falls at sample REF. Power is
# summed incoherently over 1000-pulse blocks; the leading edge is the earliest strong rise of the
# profile (Hann-weighted replica against range sidelobes). Output: observed - predicted delay per block.
import scipy.io as sio, numpy as np, h5py, sys, glob, os, datetime as dt
from multiprocessing import Pool
fs = 375e3; T = 2e-3; B = 300e3; NS = 22500; PRI = 0.06; REF = 2000; BLK = 1000
t = np.arange(int(T * fs)) / fs - T / 2
# Hann-weighted replica: range sidelobes of the bright specular return fall to about -31 dB.
H = np.conj(np.fft.fft(np.hanning(len(t)) * np.exp(-1j * np.pi * B / T * t ** 2), NS))
kf = np.fft.fftfreq(NS) * NS
day = sys.argv[1]
epoch = dt.datetime(int(day[:4]), int(day[4:6]), int(day[6:]), tzinfo=dt.timezone(dt.timedelta(hours=8))).timestamp()
pr = h5py.File(os.path.expanduser(f"~/fast/pred1s-{day}.h5"), "r")
tp, lead = pr["utc_s"][:], pr["leading_edge_delay_s"][:]


def one(f):
    d = sio.loadmat(f, variable_names=["IQmtr_left", "time_code"])
    X = d["IQmtr_left"]; X = X - X.mean(1, keepdims=True)
    tc = d["time_code"].ravel(); u = epoch + tc
    pk = (np.interp(u, tp, lead) % PRI) * fs           # predicted leading-edge sample in the frame
    sh = pk - REF                                       # advance each pulse by this many samples
    Y = np.fft.ifft(np.fft.fft(X, axis=0) * H[:, None] * np.exp(2j * np.pi * kf[:, None] * sh[None, :] / NS), axis=0)
    P = np.abs(Y) ** 2
    out = []
    for b0 in range(0, P.shape[1] - BLK // 2, BLK // 2):
        b1 = min(b0 + BLK, P.shape[1])
        if b1 - b0 < BLK // 2:
            continue
        p = P[:, b0:b1].mean(1)
        # Leading edge: roll the profile so the echo maximum sits mid-frame; among the local maxima
        # of the rise rate (3-sample smoothed power) within 4500 samples before the maximum that
        # reach 20 % of the largest rise rate there, take the earliest (parabolic interpolation).
        s3 = np.convolve(np.r_[p[-1:], p, p[:1]], np.ones(3) / 3, "valid")
        roll = NS // 2 - int(np.argmax(s3))
        q = np.roll(s3, roll)
        g = np.diff(q)
        w = g[NS // 2 - 4500:NS // 2 + 5]
        cand = [i for i in range(1, len(w) - 1) if w[i] >= w[i - 1] and w[i] > w[i + 1] and w[i] > 0.2 * w.max()]
        i = cand[0]
        den = w[i - 1] - 2 * w[i] + w[i + 1]
        frac = 0.5 * (w[i - 1] - w[i + 1]) / den if den != 0 else 0.
        edge = NS // 2 - 4500 + i + 0.5 + frac - roll
        off = (edge - REF + NS / 2) % NS - NS / 2
        mu = np.median(q); sd = 1.4826 * np.median(np.abs(q - mu))
        contrast = w[i] / (sd + 1e-30)
        out.append((u[(b0 + b1) // 2], off, contrast, float(np.interp(u[(b0 + b1) // 2], tp, lead))))
    return out


if __name__ == "__main__":
    files = sorted(glob.glob(f"/pub/data_other/LMYdata/{day}SYISRFASTMoon/*IQmtr_filenum*.mat"), key=lambda s: int(s.split("filenum")[1].split("-")[0]))
    with Pool(int(os.environ.get("SLURM_CPUS_PER_TASK", "8"))) as P:
        r = sum(P.map(one, files), [])
    r = np.array(sorted(r))
    with h5py.File(sys.argv[2], "w") as h:
        h["utc_s"] = r[:, 0]; h["edge_minus_predicted_samples"] = r[:, 1]; h["edge_contrast"] = r[:, 2]
        h["predicted_leading_edge_delay_s"] = r[:, 3]
        h.attrs["method"] = "earliest strong rise (>= 20 % of the largest rise rate) of Hann-weighted compressed 1000-pulse incoherent OC power after alignment on ephemeris leading-edge delay modulo 60 ms; sample 2.6667 us"
    print(len(r), "blocks; offset median %.1f samples" % np.median(r[:, 1]))
