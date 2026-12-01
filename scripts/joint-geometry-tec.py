# Joint geometry/TEC fit: leading-edge delay (minute bins) + LROC Doppler (per look, mean over sites).
import h5py, numpy as np, sys
edge, perlook = sys.argv[1], sys.argv[2]
KG = 0.013880   # us per TECU, two-way group delay at 440 MHz
KP = 6.1100     # Hz per (TECU/s), two-way carrier phase
h = h5py.File(edge, 'r')
t = h['utc_s'][:]; s = h['delay_error_s'][:]*1e6; td = h['tdot'][:]*1e6
ok = np.isfinite(s); t, s, td = t[ok], s[ok], td[ok]
# Reject bins more than 5 robust sigma from a running median (isolated interference or dropouts).
med = np.array([np.median(s[max(0, i-7):i+8]) for i in range(len(s))])
mad = 1.4826*np.median(np.abs(s - med)); keep = np.abs(s - med) < 5*mad
print(f'leading edge: {len(s)} bins, {np.sum(~keep)} rejected (robust sigma {mad:.3f} us)')
t, s, td = t[keep], s[keep], td[keep]
mid = 1795798318.95225 + 7200.  # 18:51:58.95 UTC, observation midpoint
tau = (t - mid)/3600.
r = [l.split() for l in open(perlook)]
import datetime
def hours(hms):
    hh, mm, ss = map(int, hms.split(':')); return (hh*3600+mm*60+ss - (mid % 86400))/3600.
looks = {}
for x in r:
    looks.setdefault(x[0], []).append((float(x[3]), float(x[4])*1e-3))
lk_tau = np.array([hours(k) for k in looks]); lk_A = np.array([np.mean([a for a, _ in v]) for v in looks.values()])
lk_y = np.array([np.mean([d for _, d in v]) for v in looks.values()])
def solve(cf_free, order, se=0.15, sd=1.5e-3):
    # parameters: c (us), dt (s), T1..Torder (TECU/h^k), [c_f Hz]
    rows, y, w = [], [], []
    for i in range(len(s)):
        row = [1., td[i]] + [KG*tau[i]**k for k in range(1, order+1)] + ([0.] if cf_free else [])
        rows.append(row); y.append(s[i]); w.append(1/se)
    for k in range(len(lk_y)):
        row = [0., -lk_A[k]] + [KP*k_*lk_tau[k]**(k_-1)/3600. for k_ in range(1, order+1)] + ([1.] if cf_free else [])
        rows.append(row); y.append(lk_y[k] + lk_A[k]*(-0.5)*(-1)); w.append(1/sd)
    A = np.array(rows)*np.array(w)[:, None]; b = np.array(y)*np.array(w)
    p, *_ = np.linalg.lstsq(A, b, rcond=None)
    res = b - A@p; dof = len(b)-len(p); chi = res@res/dof
    cov = np.linalg.inv(A.T@A)*chi
    ne = len(s); re = res[:ne]*se; rd = res[ne:]*sd
    return p, np.sqrt(np.diag(cov)), re.std(), rd.std()*1e3
# Doppler data were measured with geometry at header-0.5 s: true df = -A*(dt+0.5) + iono (+c_f).
# In solve(): y = df_meas, model -A*dt ... add the 0.5 explicitly:
for cf_free in (False, True):
    for order in (1, 2, 3):
        p, e, re, rd = solve(cf_free, order)
        tec = ', '.join(f'T{k}={p[1+k]:+.2f}±{e[1+k]:.2f}' for k in range(1, order+1))
        cf = f'  c_f={p[-1]*1e3:+.1f}±{e[-1]*1e3:.1f} mHz' if cf_free else ''
        print(f'c_f {"free " if cf_free else "=0   "} TEC order {order}: dt={p[1]:+.3f}±{e[1]:.3f} s  c={p[0]:.3f} us  {tec} (TECU/h^k){cf}  rms edge {re:.3f} us, Doppler {rd:.2f} mHz')

# Best model: c_f = 0, quadratic TEC. Write curves for plotting.
if len(sys.argv) > 4:
    pts_h5, lin_h5, out = sys.argv[3], sys.argv[4], sys.argv[5]
    se, sd = 0.15, 1.5e-3
    rows, y, w = [], [], []
    for i in range(len(s)):
        rows.append([1., td[i], KG*tau[i], KG*tau[i]**2]); y.append(s[i]); w.append(1/se)
    for k in range(len(lk_y)):
        rows.append([0., -lk_A[k], KP/3600., KP*2*lk_tau[k]/3600.]); y.append(lk_y[k] + 0.5*lk_A[k]); w.append(1/sd)
    A = np.array(rows)*np.array(w)[:, None]; b = np.array(y)*np.array(w)
    p, *_ = np.linalg.lstsq(A, b, rcond=None); res = b - A@p
    cov = np.linalg.inv(A.T@A)*(res@res/(len(b)-4))
    c, dt, T1, T2 = p
    # Phase-derived fast variation (point-target autofocus), slow quadratic removed.
    P = h5py.File(pts_h5, 'r'); L = h5py.File(lin_h5, 'r')
    pt = P['utc_s'][:]; psi = P['phase_rad'][:] - np.interp(pt, L['utc_s'][:], L['phase_rad'][:])
    d = np.diff(psi); psi = np.r_[psi[0], psi[0] + np.cumsum(d - 2*np.pi*np.round(d/(2*np.pi)))]
    fast = -psi/(2*np.pi*KP)
    pt_tau = (pt - mid)/3600.
    fast -= np.polyval(np.polyfit(pt_tau, fast, 2), pt_tau)
    g = np.linspace(tau.min(), tau.max(), 400)
    J = np.c_[g, g**2]; sig = np.sqrt(np.einsum('ij,jk,ik->i', J, cov[2:, 2:], J))
    with h5py.File(out, 'w') as f:
        f['edge_hours_ut'] = t % 86400/3600.; f['edge_residual_us'] = s - c
        f['edge_model_us'] = td*dt + KG*(T1*tau + T2*tau**2)
        f['edge_timetag_us'] = td*dt
        f['look_hours_ut'] = (mid % 86400)/3600. + lk_tau
        f['look_doppler_mhz'] = (lk_y + 0.5*lk_A)*1e3
        f['look_model_mhz'] = (-lk_A*dt + KP*(T1 + 2*T2*lk_tau)/3600.)*1e3
        f['tec_hours_ut'] = (mid % 86400)/3600. + g; f['tec_slow_tecu'] = T1*g + T2*g**2; f['tec_slow_sigma_tecu'] = sig
        f['fast_hours_ut'] = pt % 86400/3600.; f['tec_total_tecu'] = T1*pt_tau + T2*pt_tau**2 + fast
        f['parameters'] = p; f['covariance'] = cov
        f.attrs['parameters'] = 'delay constant c (us), time-tag offset dt (s), TEC rate T1 (TECU/h) and curvature T2 (TECU/h^2) about 18:51:59 UTC'
        f.attrs['model'] = ('Leading-edge delay error s = c + tdot*dt + 13.88 ns/TECU * dTEC; LROC Doppler per look df = -fc*tddot*dt + 6.11 Hz/(TECU/s) * dTEC/dt; '
                            'no constant Doppler offset; dTEC = T1*tau + T2*tau^2. Fast part: point-target autofocus phase, 2 pi slips removed, quadratic removed.')
    print(f'written {out}: dt={dt:+.4f} s c={c:.3f} us T1={T1:+.3f} T2={T2:+.3f}')
