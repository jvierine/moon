# Add per-dwell Doppler corrections (LROC registration, fit_shift_model.py) to the disc-outline phase.
# Inside each dwell window the Doppler error track becomes f_err + SIGN * d_f(dwell); the phase is
# re-integrated as phase = 2 pi int -(f_err + LO) dt (constant offsets between dwells are irrelevant:
# each dwell is focused on its own window).
# Usage: reg_phase.py OUTLINE_PHASE_H5 SHIFT_MODEL_H5 CENTRES_DIR LO_HZ SIGN OUT_H5
import sys, h5py, numpy as np
ph, sm, cdir, lo, sign, outp = sys.argv[1], sys.argv[2], sys.argv[3], float(sys.argv[4]), float(sys.argv[5]), sys.argv[6]
h = h5py.File(ph, "r"); u = h["utc_s"][:]; fe = h["doppler_error_hz"][:].copy()
m = h5py.File(sm, "r"); corr = {}
for d in m:
    if d.startswith("global"): continue
    t0, t1 = h5py.File(f"{cdir}/20221018-{d}.h5", "r")["utc_start_end_s"][:]
    df = m[d + "/delay_us_doppler_hz"][1]; sel = (u >= t0 - 60) & (u <= t1 + 60); fe[sel] += sign * df; corr[d] = df
fd = -(fe + lo); dt = np.diff(u)
phase = 2 * np.pi * np.concatenate([[0.], np.cumsum(0.5 * (fd[1:] + fd[:-1]) * dt)])
with h5py.File(outp, "w") as o:
    o["utc_s"] = u; o["phase_rad"] = phase; o["doppler_error_hz"] = fe
    for k in ["look_utc_s", "look_doppler_error_hz"]:
        if k in h: o[k] = h[k][:]
    o["dwell"] = np.array(sorted(corr), dtype="S8"); o["dwell_doppler_correction_hz"] = np.array([corr[k] for k in sorted(corr)])
    o.attrs["description"] = f"Disc-outline Doppler track plus SIGN={sign:+.0f} x per-dwell LROC Doppler error inside each dwell window; phase = 2 pi int -(f_err + LO) dt, LO = {lo} Hz"
print({k: round(v, 3) for k, v in corr.items()})
