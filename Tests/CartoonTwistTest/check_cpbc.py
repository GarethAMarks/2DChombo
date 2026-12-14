"""Compares the C++ boundary right-hand side (test_cpbc) with the Python
model Docs/cpbc/ccz4_pointwise.py on the exact test data.
usage: check_cpbc.py DATAFILE CPP_OUTPUT covariantZ4 shift_mode
                     lapse_tangential sommerfeld_A [tolerance]"""
import os
import sys
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)),
                                "..", "..", "Docs", "cpbc"))
import ccz4_pointwise as M


def read(fn):
    toks = []
    for line in open(fn):
        if not line.startswith('#'):
            toks += line.split()
    npts = int(toks[1])
    a = np.array(toks[2:], float).reshape(npts, 2 + 29 * 13)
    for row in a:
        b = row[2:].reshape(29, 13)
        yield b[:, 0].copy(), b[:, 1:4].copy(), b[:, 4:].reshape(29, 3, 3).copy()


data, cpp, cov, sm, lt, sa = sys.argv[1:7]
tol = float(sys.argv[7]) if len(sys.argv) > 7 else 1e-11
p = dict(M.DEFAULT_PARAMS, kappa1=0.13, kappa2=-0.2, kappa3=0.8,
         covariantZ4=bool(int(cov)), lapse_advec_coeff=1.,
         shift_advec_coeff=0.5, eta=0.7, lapse_power=1.3, G_Newton=1.0,
         phi4_coeff=0.7, cpbc_shift_mode=int(sm),
         cpbc_lapse_tangential=float(lt), cpbc_sommerfeld_A=int(sa),
         cpbc_theta_falloff=0.9, cpbc_z_falloff=1.1, cpbc_matter_speed=0.8)
N = np.array([0.6, -0.7, 0.3])
ref = np.atleast_2d(np.loadtxt(cpp))
worst = 0.
for (u, d1, d2), r in zip(read(data), ref):
    out = M.cpbc_rhs(u, d1, d2, N, 7.3, p)
    err = np.abs(out - r) / (1. + np.abs(r))
    worst = max(worst, err.max())
    for i in np.where(err > tol)[0]:
        print("  mismatch %s: python %.15e C++ %.15e" % (M.NAMES[i], out[i], r[i]))
print("max relative difference %.2e (%s)" % (worst, "OK" if worst < tol else "FAIL"))
sys.exit(0 if worst < tol else 1)
