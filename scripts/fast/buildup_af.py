# Build-up autofocus of one dwell from short looks (phase-difference autofocus, then sharpness).
# The 20 s half-overlapping complex looks of several footprint patches are each well focused on their
# own; a slowly varying phase error only offsets each look's phase. Adjacent looks image the same
# scene, so the phase of their pixel cross-product (summed over all patches and pixels, each patch
# normalised by its power) measures the look-to-look phase error. Lags 1..L are combined by weighted
# least squares on the wrapped residuals, starting from the cumulative lag-1 solution, so the phase is
# built up from the shortest integration to the full dwell without a global search. A final free
# per-look sharpness refinement (wrapped, relative to the build-up solution) follows.
# Usage: buildup_af.py START_PHASE_H5 OUT_H5 PATCH_H5 [PATCH_H5 ...]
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
    if len(t) != len(tm) or np.abs(t - tm).max() > 1e-3: continue
    ok = np.all(np.isfinite(Z), axis=0); Z[:, ~ok] = 0
    P0 = (np.abs(Z) ** 2).mean(axis=0); med = np.median(P0[ok])
    mask = ok & ~ndimage.binary_dilation(P0 > 30 * med, iterations=8)
    if mask.sum() < 1000: continue
    Zm = Z[:, mask]; Zm = Zm / np.sqrt((np.abs(Zm) ** 2).mean())
    P.append(dict(Z=Z, Zm=Zm.astype(np.complex64), name=p))
    print("patch %s: looks %d, pixels %d" % (p, nl, mask.sum()), flush=True)
nl = len(tm)
def xcorr(lag):
    c = np.zeros(nl - lag, complex); n = 0.
    for q in P:
        Zm = q["Zm"]; c += np.einsum("kp,kp->k", np.conj(Zm[:-lag]), Zm[lag:]); n += Zm.shape[1]
    return c / n          # normalised: |c| is the look-to-look coherence
def sharp(phi):
    e = np.exp(1j * phi).astype(np.complex64); S = 0.; g = np.zeros(nl)
    for q in P:
        Zm = q["Zm"]; I = e @ Zm; A = np.abs(I) ** 2; s2 = A.sum(); s4 = (A * A).sum(); n = A.size
        G = (np.conj(I)[None, :] * (1j * e[:, None] * Zm)).real
        S += n * s4 / s2 ** 2; g += n * ((4 * (G @ A) / s2 ** 2) - (4 * s4 / s2 ** 3) * G.sum(axis=1))
    return S / len(P), g / len(P)
S0 = sharp(np.zeros(nl))[0]
L = 6; C = {l: xcorr(l) for l in range(1, L + 1)}
for l in range(1, L + 1):
    print("lag %d (%.0f s): median coherence %.3f, min %.3f" % (l, l * np.median(np.diff(tm)), np.median(np.abs(C[l])), np.abs(C[l]).min()), flush=True)
phi = np.concatenate([[0.], np.cumsum(-np.angle(C[1]))])
print("lag-1 build-up: sharpness %.4f -> %.4f" % (S0, sharp(phi)[0]), flush=True)
for it in range(4):
    rows, rhs, w = [], [], []
    for l in range(1, L + 1):
        r = np.angle(np.exp(1j * (-np.angle(C[l]) - (phi[l:] - phi[:-l]))))
        for k in range(nl - l):
            a = np.zeros(nl); a[k + l] = 1; a[k] = -1; rows.append(a); rhs.append(r[k]); w.append(np.abs(C[l][k]))
    A = np.array(rows) * np.array(w)[:, None]; b = np.array(rhs) * np.array(w)
    A = np.vstack([A, np.eye(nl)[0] * 10]); b = np.append(b, 0)
    d = np.linalg.lstsq(A, b, rcond=None)[0]; phi = phi + d
    print("lags 1-%d iteration %d: correction rms %.3f rad, sharpness %.4f" % (L, it, np.sqrt(np.mean(d ** 2)), sharp(phi)[0]), flush=True)
stages = {"start": np.zeros(nl), "buildup": phi.copy()}
r = minimize(lambda x: tuple(-v for v in sharp(x)), phi, jac=True, method="L-BFGS-B", options={"maxiter": 300})
phi = phi + np.angle(np.exp(1j * (r.x - phi)))
lin = np.polyfit(tm - tm.mean(), phi, 1); phi_res = phi - np.polyval(lin, tm - tm.mean()); stages["free"] = phi_res
S1 = sharp(phi_res)[0]
print("free looks: sharpness %.4f (start %.4f); removed constant Doppler %.4f Hz; max look step %.2f rad" % (S1, S0, lin[0] / (2 * np.pi), np.abs(np.diff(phi_res)).max()), flush=True)
def img(q, ph):
    I = np.tensordot(np.exp(1j * ph).astype(np.complex64), q["Z"], axes=1); A = np.abs(I) ** 2
    ny, nx = A.shape
    return A.reshape(ny // 2, 2, nx // 2, 2).mean(axis=(1, 3)).astype(np.float32)
g = h5py.File(sp, "r"); ut = g["utc_s"][:]; ph0 = g["phase_rad"][:]
with h5py.File(outp, "w") as o:
    o["utc_s"] = ut; o["phase_rad"] = ph0 + np.interp(ut, tm, phi_res)
    o["look_mid_utc_s"] = tm; o["look_phase_rad"] = phi_res
    o["look_doppler_correction_hz"] = np.gradient(phi_res, tm) / (2 * np.pi)
    o["sharpness_start_end"] = [S0, S1]; o["removed_doppler_hz"] = [lin[0] / (2 * np.pi)]
    for l in range(1, L + 1): o["coherence_lag%d" % l] = np.abs(C[l])
    for k, v in stages.items():
        o["look_phase_" + k] = v
        for j, q in enumerate(P):
            o.create_dataset("image_%s_%d" % (k, j), data=img(q, v), compression="gzip")
    o.attrs["description"] = "Build-up autofocus of one dwell over %d footprint patches: look-to-look phase from coherent cross-products of 20 s looks (lags 1-%d, weighted least squares), then free per-look sharpness refinement; phase_rad = start phase + per-look correction (linear part removed)" % (len(P), L)
