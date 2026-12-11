# Coherent sharpness autofocus of one dwell over several patches spread across the beam footprint.
# Same estimator as cafocus.py (complex half-overlapping short looks I = sum_k exp(i phi_k) z_k, Fienup
# sharpness, tent-Doppler knots 120 s, 40 s, then free per-look phases), but the objective is the mean
# of the per-patch normalised sharpness, so featureless patches are carried by textured ones and the
# correction is the one common to the whole field. Per-look phases are unwrapped across looks before
# the linear part (a constant Doppler offset, an image shift fixed later by registration) is removed.
# Usage: cafocus_multi.py START_PHASE_H5 OUT_H5 PATCH_H5 [PATCH_H5 ...]
import sys, h5py, numpy as np
from scipy.optimize import minimize
from scipy import ndimage
sp, outp, patches = sys.argv[1], sys.argv[2], sys.argv[3:]
P = []; tm = None
for p in patches:
    h = h5py.File(p, "r")
    if "look_field_re_im" not in h: continue
    Z = h["look_field_re_im"][:]; Z = (Z[..., 0] + 1j * Z[..., 1]).astype(np.complex64)
    X = h["look_plane_x_km"][:]; k0 = h["look_k0_rad_per_km"][:]
    Z = (Z * np.exp(1j * k0[:, None, None] * np.where(np.isfinite(X), X, 0))).astype(np.complex64); del X
    nl = Z.shape[0]; se = h["utc_look_start_end_s"][:].reshape(nl, 2); t = se.mean(axis=1)
    if tm is None: tm = t
    if len(t) != len(tm) or np.abs(t - tm).max() > 1e-3: print("skip", p, "(look times differ)"); continue
    ok = np.all(np.isfinite(Z), axis=0); Z[:, ~ok] = 0
    P0 = np.abs(Z.sum(axis=0)) ** 2; med = np.median(P0[ok])
    mask = ok & ~ndimage.binary_dilation(P0 > 30 * med, iterations=8)
    if mask.sum() < 1000: continue
    P.append(dict(Z=Z, Zm=Z[:, mask], name=p))
    print("patch %s: looks %d, pixels %d" % (p, nl, mask.sum()), flush=True)
nl = len(tm)
def sharp(phi):
    e = np.exp(1j * phi).astype(np.complex64); S = 0.; g = np.zeros(nl)
    for q in P:
        Zm = q["Zm"]; I = e @ Zm; A = np.abs(I) ** 2; s2 = A.sum(); s4 = (A * A).sum(); n = A.size
        G = (np.conj(I)[None, :] * (1j * e[:, None] * Zm)).real
        S += n * s4 / s2 ** 2; g += n * ((4 * (G @ A) / s2 ** 2) - (4 * s4 / s2 ** 3) * G.sum(axis=1))
    return S / len(P), g / len(P)
def basis(knot_s):
    t0, t1 = tm[0], tm[-1]; n = max(2, int(round((t1 - t0) / knot_s)) + 1)
    kn = np.linspace(t0, t1, n); B = np.zeros((nl, n)); tt = np.linspace(t0, t1, 4000)
    for j in range(n):
        f = np.interp(tt, kn, np.eye(n)[j])
        ph = 2 * np.pi * np.concatenate([[0], np.cumsum(0.5 * (f[1:] + f[:-1]) * np.diff(tt))])
        B[:, j] = np.interp(tm, tt, ph)
    return B
def img(q, ph):
    I = np.tensordot(np.exp(1j * ph).astype(np.complex64), q["Z"], axes=1); A = np.abs(I) ** 2
    ny, nx = A.shape
    return A.reshape(ny // 2, 2, nx // 2, 2).mean(axis=(1, 3)).astype(np.float32)
phi = np.zeros(nl); S0 = sharp(phi)[0]; stages = {"start": phi.copy()}
for knot in [120., 40.]:
    B = basis(knot)
    r = minimize(lambda c: tuple(-v for v in (lambda s: (s[0], B.T @ s[1]))(sharp(phi + B @ c))), np.zeros(B.shape[1]), jac=True, method="L-BFGS-B", options={"maxiter": 300})
    phi = phi + B @ r.x; print("knots %.0f s: sharpness %.4f -> %.4f" % (knot, S0, -r.fun), flush=True); stages["knots%.0f" % knot] = phi.copy()
r = minimize(lambda x: tuple(-v for v in sharp(x)), phi, jac=True, method="L-BFGS-B", options={"maxiter": 300})
# Per-look phases are defined modulo 2 pi. The 40 s knot solution is continuous by construction, so only
# the free-stage refinement relative to it is wrapped to (-pi, pi] and added back; it is small per look.
print("free stage sharpness %.4f" % -r.fun, flush=True)
phi = phi + np.angle(np.exp(1j * (r.x - phi)))
lin = np.polyfit(tm - tm.mean(), phi, 1); phi_res = phi - np.polyval(lin, tm - tm.mean()); stages["free"] = phi_res
S1 = sharp(phi_res)[0]
print("free looks: sharpness %.4f (start %.4f); removed constant Doppler %.4f Hz; max look step %.2f rad" % (S1, S0, lin[0] / (2 * np.pi), np.abs(np.diff(phi_res)).max()), flush=True)
g = h5py.File(sp, "r"); ut = g["utc_s"][:]; ph0 = g["phase_rad"][:]
with h5py.File(outp, "w") as o:
    o["utc_s"] = ut; o["phase_rad"] = ph0 + np.interp(ut, tm, phi_res)
    o["look_mid_utc_s"] = tm; o["look_phase_rad"] = phi_res
    o["look_doppler_correction_hz"] = np.gradient(phi_res, tm) / (2 * np.pi)
    o["sharpness_start_end"] = [S0, S1]; o["removed_doppler_hz"] = [lin[0] / (2 * np.pi)]
    for k, v in stages.items():
        o["look_phase_" + k] = v
        for j, q in enumerate(P):
            o.create_dataset("image_%s_%d" % (k, j), data=img(q, v), compression="gzip")
    o.attrs["description"] = "Coherent sharpness autofocus of one dwell over %d footprint patches; phase_rad = start phase + per-look correction (unwrapped, linear part removed)" % len(P)
