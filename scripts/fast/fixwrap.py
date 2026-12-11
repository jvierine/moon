# Unwrap the per-look autofocus phases across looks, remove the linear part, rewrite caf-phase.h5.
import h5py, numpy as np, os
os.chdir("/pub/data_other/juha/fast/cf18")
for n in sorted(d for d in os.listdir(".") if os.path.isdir(d)):
    f = f"{n}/caf-phase.h5"; w = f"{n}/caf-phase-wrapped.h5"
    if not os.path.exists(w): os.rename(f, w)
    g = h5py.File(w, "r"); tm = g["look_mid_utc_s"][:]; pr = g["look_phase_rad"][:]
    rate = np.angle(np.exp(1j * np.diff(pr)).sum()) / np.median(np.diff(tm))  # mean phase rate, modulo 2 pi per look step
    u = np.unwrap(pr - rate * (tm - tm[0])) + rate * (tm - tm[0]); lin = np.polyfit(tm - tm.mean(), u, 1); res = u - np.polyval(lin, tm - tm.mean())
    ut = g["utc_s"][:]; ph0 = g["phase_rad"][:] - np.interp(ut, tm, pr)
    with h5py.File(f, "w") as o:
        o["utc_s"] = ut; o["phase_rad"] = ph0 + np.interp(ut, tm, res)
        o["look_mid_utc_s"] = tm; o["look_phase_rad"] = res
        o["look_doppler_correction_hz"] = np.gradient(res, tm) / (2 * np.pi)
        o["removed_doppler_hz"] = [g["removed_doppler_hz"][0] + lin[0] / (2 * np.pi)]
        o["sharpness_start_end"] = g["sharpness_start_end"][:]
        for k in g:
            if k.startswith("image_"): o[k] = g[k][:]
        o.attrs["description"] = "Coherent sharpness autofocus of one dwell; phase_rad = start phase + per-look correction, unwrapped across looks, linear part removed"
    print(n, "wraps fixed:", (np.abs(np.diff(pr)) > np.pi).sum(), "max step now %.2f rad" % np.abs(np.diff(res)).max(), "rms Doppler corr %.3f Hz" % (np.gradient(res, tm) / (2 * np.pi)).std())
