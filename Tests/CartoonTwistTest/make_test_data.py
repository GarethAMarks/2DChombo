#!/usr/bin/env python3
"""
Generate exact test data for the twist-compatible cartoon unit tests.

Every grid variable of Source/CartoonTwist/CCZ4CartoonTwistUserVariables.hpp
is built as a genuinely 3D, axisymmetric (but twisting) field in Cartesian
(x, y, z), x = axis, from arbitrary smooth "frame" functions of (x, rho):

    scalar      s(x, y, z)   = s(x, rho)
    vector      V(x, y, z)   = R(p) Vbar(x, rho)
    sym tensor  T(x, y, z)   = R(p) Tbar(x, rho) R(p)^T
    charged     Phi(x, y, z) = exp(i m p) F(x, rho)

with cos p = y/rho, sin p = z/rho.  The full 3D fields are evaluated in
100-digit arithmetic (mpmath) and differentiated by central differences with
tiny steps, which is exact to far below double precision.  At points on the
plane z = 0 the script writes the value, the three first and the nine second
derivatives of every variable.  The 2D code only uses the x, y ones; the
z-derivatives are the 3D reference.

With consistent = 1 the data also obey the identities of the conformal
decomposition everywhere: det h = 1, h^ij A_ij = 0 and
Gamma^i = h^jk Gamma^i_jk = -d_j h^ij (as fields, so their derivatives are
consistent as well).

Usage: make_test_data.py OUTFILE m twist(0/1) [npoints] [consistent(0/1)]
"""
import sys
import numpy as np
import mpmath as mp

mp.mp.dps = 100
out, m, twist = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
npts = int(sys.argv[4]) if len(sys.argv) > 4 else 6
consistent = int(sys.argv[5]) if len(sys.argv) > 5 else 0
rng = np.random.default_rng(12345 + 7 * m + twist + 100 * consistent)


def make_frame(base=0.0, amp=0.3, zero=False):
    """an arbitrary smooth function of (x, rho^2)"""
    a = [mp.mpf(int(v * 1000)) / 1000 for v in rng.uniform(-1, 1, 6)]
    base, amp = mp.mpf(base), mp.mpf(amp)
    if zero:
        return lambda x, r2: mp.mpf(0)

    def f(x, r2):
        return (base + amp * a[0] * mp.exp(-(mp.mpf(1) / 5 + a[1]**2 / 5) * (x - a[2])**2
                                           - (mp.mpf(1) / 6 + a[3]**2 / 6) * r2)
                * (1 + a[4] * x + a[5] * r2 / 4) + amp * a[1] / 10 * x * mp.exp(-r2 / 8))
    return f


def sym_frames(diag_base):
    F = [[None] * 3 for _ in range(3)]
    for i in range(3):
        for j in range(i, 3):
            off_twist = (not twist) and (i, j) in [(0, 2), (1, 2)]
            F[i][j] = F[j][i] = make_frame(diag_base if i == j else 0.0, 0.2, off_twist)
    return F


def vec_frames():
    return [make_frame(0.0, 0.2), make_frame(0.0, 0.2), make_frame(0.0, 0.2, not twist)]


chi_f, K_f, Th_f, lapse_f = make_frame(0.8, 0.2), make_frame(0, 0.3), make_frame(0, 0.1), make_frame(0.9, 0.2)
hF, AF = sym_frames(1.0), sym_frames(0.0)
GF, bF, BF = vec_frames(), vec_frames(), vec_frames()
Fre, Fim, Pre, Pim = (make_frame(0, 0.3) for _ in range(4))


def rot(y, z):
    rho = mp.sqrt(y * y + z * z)
    c, s = y / rho, z / rho
    return mp.matrix([[1, 0, 0], [0, c, -s], [0, s, c]]), c, s


def frame_mat(F, x, r2):
    return mp.matrix([[F[i][j](x, r2) for j in range(3)] for i in range(3)])


def h_and_A_frames(x, r2):
    hb = frame_mat(hF, x, r2)
    Ab = frame_mat(AF, x, r2)
    if consistent:
        hb[2, 2] = 0
        rest = mp.det(hb)
        minor = hb[0, 0] * hb[1, 1] - hb[0, 1]**2
        hb[2, 2] = (1 - rest) / minor            # det hb = 1
        hbinv = hb**-1
        Ab[2, 2] = 0
        rest = sum(hbinv[i, j] * Ab[i, j] for i in range(3) for j in range(3))
        Ab[2, 2] = -rest / hbinv[2, 2]           # hb^ij Ab_ij = 0
    return hb, Ab


def h_inv(x, y, z):
    R, _, _ = rot(y, z)
    hb, _ = h_and_A_frames(x, y * y + z * z)
    return R * hb**-1 * R.T


def fields(x, y, z):
    """all 29 grid variables at a 3D point"""
    r2 = y * y + z * z
    R, c, s = rot(y, z)
    hb, Ab = h_and_A_frames(x, r2)
    h = R * hb * R.T
    A = R * Ab * R.T
    vec = lambda F: R * mp.matrix([F[k](x, r2) for k in range(3)])
    if consistent:
        eps = mp.mpf('1e-30')
        G = mp.matrix(3, 1)
        X = [x, y, z]
        for j in range(3):
            Xp, Xm = list(X), list(X)
            Xp[j] += eps
            Xm[j] -= eps
            dhinv = (h_inv(*Xp) - h_inv(*Xm)) / (2 * eps)
            for i in range(3):
                G[i] -= dhinv[i, j]
    else:
        G = vec(GF)
    b, B = vec(bF), vec(BF)
    e = (c + 1j * s)**m
    Phi = e * (Fre(x, r2) + 1j * Fim(x, r2))
    Pi = e * (Pre(x, r2) + 1j * Pim(x, r2))
    sym = lambda T: [T[0, 0], T[0, 1], T[0, 2], T[1, 1], T[1, 2], T[2, 2]]
    return ([chi_f(x, r2)] + sym(h) + [K_f(x, r2)] + sym(A) + [Th_f(x, r2)] + list(G)
            + [lapse_f(x, r2)] + list(b) + list(B)
            + [mp.re(Phi), mp.im(Phi), mp.re(Pi), mp.im(Pi)])


def derivs(px, py):
    X = [mp.mpf(px), mp.mpf(py), mp.mpf(0)]
    H = mp.mpf('1e-20')

    def at(dx):
        return fields(*[X[i] + dx[i] for i in range(3)])
    f0 = at([0, 0, 0])
    unit = lambda k, s: [s * H if i == k else 0 for i in range(3)]
    fp = [at(unit(k, 1)) for k in range(3)]
    fm = [at(unit(k, -1)) for k in range(3)]
    d1 = [[(fp[k][n] - fm[k][n]) / (2 * H) for k in range(3)] for n in range(29)]
    d2 = [[[None] * 3 for _ in range(3)] for _ in range(29)]
    for k in range(3):
        for n in range(29):
            d2[n][k][k] = (fp[k][n] - 2 * f0[n] + fm[k][n]) / H**2
        for l in range(k + 1, 3):
            pp = at([unit(k, 1)[i] + unit(l, 1)[i] for i in range(3)])
            pm = at([unit(k, 1)[i] + unit(l, -1)[i] for i in range(3)])
            mp_ = at([unit(k, -1)[i] + unit(l, 1)[i] for i in range(3)])
            mm = at([unit(k, -1)[i] + unit(l, -1)[i] for i in range(3)])
            for n in range(29):
                d2[n][k][l] = d2[n][l][k] = (pp[n] - pm[n] - mp_[n] + mm[n]) / (4 * H**2)
    return f0, d1, d2


pts = np.column_stack([rng.uniform(-2, 2, npts), rng.uniform(0.3, 2.5, npts)])
with open(out, 'w') as fh:
    fh.write(f'# m={m} twist={twist} consistent={consistent} npts={npts} nvars=29\n')
    fh.write('# per point: x y, then per var: v d1x d1y d1z d2xx d2xy d2xz d2yx d2yy d2yz d2zx d2zy d2zz\n')
    fh.write(f'{m} {npts}\n')
    for (px, py) in pts:
        px, py = float(px), float(py)
        f0, d1, d2 = derivs(px, py)
        fh.write(f'{px:.17e} {py:.17e}\n')
        for n in range(29):
            row = [f0[n]] + d1[n] + [d2[n][k][l] for k in range(3) for l in range(3)]
            fh.write(' '.join(f'{float(v):.17e}' for v in row) + '\n')
print(f'wrote {out}: m={m} twist={twist} consistent={consistent} npts={npts}')
