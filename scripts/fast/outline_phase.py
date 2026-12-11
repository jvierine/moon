# Focusing phase for a whole FAST day from the disc-outline Doppler track (fit_outline.py).
# The measured 30 s outline Doppler errors are used directly (linear interpolation, no model). The (my range-Doppler looks removed the LO offset with the wrong sign,
# a constant 2 x LO - PRF that is taken out here) are
# integrated: phase_rad(t) = -2 pi * integral (f_err(t) + LO) dt, the same convention and LO content as
# the per-dwell start phases (whose residual against the outline track is -LO when an image registers
# with LROC). One file serves every dwell of the day.
# Usage: outline_phase.py OUTLINE_H5 LO_HZ OUT_H5
import sys, h5py, numpy as np
op, lo, outp = sys.argv[1], float(sys.argv[2]), sys.argv[3]
b = h5py.File(op)["fit"][:]; t = b[:, 0]; f = b[:, 2] - (2 * lo - 50 / 3)
u = np.arange(np.floor(t[0] - 120), np.ceil(t[-1] + 120) + 1, 1.0)
fu = np.interp(u, t, f); fd = -(fu + lo)
ph = 2 * np.pi * np.concatenate([[0], np.cumsum(0.5 * (fd[1:] + fd[:-1]) * np.diff(u))])
with h5py.File(outp, "w") as o:
    o["utc_s"] = u; o["phase_rad"] = ph; o["doppler_error_hz"] = fu; o["look_utc_s"] = t; o["look_doppler_error_hz"] = f
    o.attrs["description"] = "Focusing phase from the measured disc-outline Doppler track of 30 s range-Doppler looks (linear interpolation, no model), integrated with the %.3f Hz LO offset included" % lo
