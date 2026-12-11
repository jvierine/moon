# Sanya monostatic lunar echo energy vs time, Oct 2022 lunar sessions (SYISR raw .dat, 1024-byte headers,
# int32 Q,I). Per pulse: power in 1 ms sub-windows of the recorded 8005-sample (20 ms) window, no pulse
# compression (energy is preserved). 30 s means. Header az/el retained.
import numpy as np, struct, glob, os, sys, datetime as dt, h5py
SENT = struct.pack("<I", 0xaaaa5555)
def frames(path):
    with open(path, "rb") as f: buf = f.read()
    i = buf.find(SENT)
    while 0 <= i and i + 1024 <= len(buf):
        b = buf[i:i + 1024]
        if struct.unpack_from("<I", b, 1020)[0] != 0xaa5555aa: i = buf.find(SENT, i + 4); continue
        ns = struct.unpack_from("<I", b, 768)[0]
        end = i + 1024 + 8 * ns
        if end > len(buf): break
        if ns == 8005 and (b[36] & 15) == 3 and struct.unpack_from("<H", b, 980)[0] == 60000:
            t = dt.datetime(2000 + b[13], b[12], b[15], b[14], b[17], b[16], tzinfo=dt.timezone(dt.timedelta(hours=8))).timestamp() + struct.unpack_from("<H", b, 18)[0] * 25e-6
            x = np.frombuffer(buf, dtype="<i4", count=2 * ns, offset=i + 1024).astype(np.float64)
            p = (x[0::2] ** 2 + x[1::2] ** 2)[:8000].reshape(20, 400).mean(1)
            yield t, p, struct.unpack_from("<H", b, 856)[0] * 360 / 65536, struct.unpack_from("<H", b, 858)[0] * 360 / 65536, struct.unpack_from("<H", b, 766)[0]
        j = buf.find(SENT, end); i = j
out = h5py.File(sys.argv[1], "w")
for day in sys.argv[2:]:
    T, P, AZ, EL, G = [], [], [], [], []
    for f in sorted(glob.glob(f"/gpfs/pub/data/L0/2022/LP_AC/{day}/p2/*.dat1-1-*"), key=lambda x: (x.rsplit("-", 1)[0], int(x.rsplit("-", 1)[1]))):
        for t, p, az, el, g in frames(f): T.append(t); P.append(p); AZ.append(az); EL.append(el); G.append(g)
        print(day, os.path.basename(f), len(T), flush=True)
    T = np.array(T); P = np.array(P); o = np.argsort(T); T, P = T[o], P[o]; AZ = np.array(AZ)[o]; EL = np.array(EL)[o]; G = np.array(G)[o]
    e = np.arange(np.floor(T[0] / 30) * 30, T[-1] + 30, 30); k = np.digitize(T, e) - 1; nb = len(e) - 1
    cnt = np.bincount(k, minlength=nb)
    g = out.create_group(day)
    g["utc_s"] = 0.5 * (e[:-1] + e[1:]); g["pulses"] = cnt
    g["power_1ms"] = np.array([np.bincount(k, P[:, j], minlength=nb) for j in range(20)]).T / np.maximum(cnt, 1)[:, None]
    g["az_deg"] = np.bincount(k, AZ, minlength=nb) / np.maximum(cnt, 1); g["el_deg"] = np.bincount(k, EL, minlength=nb) / np.maximum(cnt, 1)
    g["gate_front_us"] = np.bincount(k, G, minlength=nb) / np.maximum(cnt, 1)
    g.attrs["description"] = "30 s means of per-pulse raw power (counts^2) in twenty 1 ms sub-windows of the recorded window (400 kHz, 8000 of 8005 samples), header commanded az/el and gate front"
out.close()
