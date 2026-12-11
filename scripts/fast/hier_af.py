# Hierarchical build-up autofocus of one dwell from its 20 s complex looks over several footprint patches.
# Non-overlapping sub-aperture images of a distributed lunar scene are uncorrelated, so look-to-look
# phase cannot be read from cross-products; it is found by image sharpness instead, built up from the
# shortest integration: start with blocks of single looks (each focused on its own), merge adjacent
# blocks pairwise with a global 1-D search over their relative phase (sharpness of the merged image,
# mean over patches, 72-point grid plus a local refinement), and repeat until one block spans the dwell.
# Every merge is a global search, so large or rapidly varying phase errors are not trapped in a local
# optimum. A final free per-look sharpness refinement (wrapped relative to the build-up) follows.
# Looks overlap by half, so merges use every other look (even looks first, odd looks fitted afterwards).
# Usage: hier_af.py START_PHASE_H5 OUT_H5 PATCH_H5 [PATCH_H5 ...]
import sys, h5py, numpy as np
from scipy.optimize import minimize, minimize_scalar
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
def S_of(images):          # mean normalised sharpness of a list of per-patch complex images
    s = 0.
    for I in images:
        A = np.abs(I) ** 2; s += A.size * (A * A).sum() / A.sum() ** 2
    return s / len(images)
def sharp(phi):
    e = np.exp(1j * phi).astype(np.complex64); S = 0.; g = np.zeros(nl)
    for q in P:
        Zm = q["Zm"]; I = e @ Zm; A = np.abs(I) ** 2; s2 = A.sum(); s4 = (A * A).sum(); n = A.size
        G = (np.conj(I)[None, :] * (1j * e[:, None] * Zm)).real
        S += n * s4 / s2 ** 2; g += n * ((4 * (G @ A) / s2 ** 2) - (4 * s4 / s2 ** 3) * G.sum(axis=1))
    return S / len(P), g / len(P)
S0 = sharp(np.zeros(nl))[0]
phi = np.zeros(nl)
def build(idx):
    # blocks: list of (look indices, per-patch block images); phases written into phi
    blocks = [([k], [q["Zm"][k] for q in P]) for k in idx]
    level = 0
    while len(blocks) > 1:
        nb = []
        for j in range(0, len(blocks) - 1, 2):
            (ka, Ia), (kb, Ib) = blocks[j], blocks[j + 1]
            th = np.linspace(-np.pi, np.pi, 72, endpoint=False)
            v = [S_of([a + np.exp(1j * t) * b for a, b in zip(Ia, Ib)]) for t in th]
            t0 = th[int(np.argmax(v))]
            r = minimize_scalar(lambda t: -S_of([a + np.exp(1j * t) * b for a, b in zip(Ia, Ib)]), bounds=(t0 - 0.1, t0 + 0.1), method="bounded")
            t = r.x; phi[kb] += t
            nb.append((ka + kb, [a + np.exp(1j * t) * b for a, b in zip(Ia, Ib)]))
        if len(blocks) % 2: nb.append(blocks[-1])
        blocks = nb; level += 1
        print("  level %d: %d blocks, sharpness of block images %.3f" % (level, len(blocks), np.mean([S_of(b[1]) for b in blocks])), flush=True)
    return blocks[0][1]
even = list(range(0, nl, 2)); odd = list(range(1, nl, 2))
print("even looks (%d, non-overlapping):" % len(even), flush=True)
Ie = build(even)
# odd looks: each one's phase by a global 1-D search against the focused even-look image
for k in odd:
    th = np.linspace(-np.pi, np.pi, 72, endpoint=False)
    v = [S_of([a + np.exp(1j * t) * q["Zm"][k] for a, q in zip(Ie, P)]) for t in th]
    phi[k] = th[int(np.argmax(v))]
print("build-up: sharpness %.4f -> %.4f" % (S0, sharp(phi)[0]), flush=True)
stages = {"start": np.zeros(nl), "buildup": phi.copy()}
r = minimize(lambda x: tuple(-v for v in sharp(x)), phi, jac=True, method="L-BFGS-B", options={"maxiter": 300})
phi = phi + np.angle(np.exp(1j * (r.x - phi)))
# continuous version for interpolation: unwrap the detrended per-look phase
lin = np.polyfit(tm - tm.mean(), np.unwrap(phi), 1); phi_res = np.unwrap(phi) - np.polyval(lin, tm - tm.mean()); stages["free"] = phi_res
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
    for k, v in stages.items():
        o["look_phase_" + k] = v
        for j, q in enumerate(P):
            o.create_dataset("image_%s_%d" % (k, j), data=img(q, v), compression="gzip")
    o.attrs["description"] = "Hierarchical build-up autofocus of one dwell over %d footprint patches: pairwise merges of 20 s look blocks with global relative-phase search on image sharpness, then free per-look refinement; phase_rad = start phase + per-look correction (linear part removed)" % len(P)
