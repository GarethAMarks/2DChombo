"""Semi-discrete stability analysis of the boundary treatment about flat space.

The linearised system is discretised exactly as in the code in the direction
x normal to a plane boundary (cell-centred points, fourth-order centred
stencils, ghost cells filled by polynomial extrapolation, boundary right-hand
side in the outermost cell, Kreiss-Oliger dissipation) on a strip with a
boundary at both ends, and Fourier transformed along the boundary (wave
number k along y, with the symbols of the discrete stencils).  The
eigenvalues of the resulting matrix are the growth rates of the method of
lines: max Re > 0 means an instability of the semi-discrete problem.

    python3 semidiscrete.py            table for the default conditions
"""
import sys
import numpy as np
import ccz4_pointwise as M
import linear_analysis as LA

NG = LA.NG


def extension(n, order, ng=3):
    """(n + 2 ng) x n matrix: interior values -> values with ghosts."""
    E = np.zeros((n + 2 * ng, n))
    E[ng:ng + n] = np.eye(n)
    for g in range(1, ng + 1):
        # Lagrange weights at position -g from points 0..order-1
        w = np.zeros(order)
        for a in range(order):
            w[a] = np.prod([(-g - b) / (a - b) for b in range(order)
                            if b != a])
        E[ng - g, :order] = w
        E[ng + n - 1 + g, n - order:] = w[::-1]
    return E


def stencil(n, coeffs, ng=3):
    """n x (n + 2 ng) matrix applying the centred stencil coeffs[-3..3]."""
    S = np.zeros((n, n + 2 * ng))
    for i in range(n):
        for o, c in zip(range(-3, 4), coeffs):
            S[i, i + ng + o] = c
    return S


D1C = np.array([0, 1, -8, 0, 8, -1, 0]) / 12.
D2C = np.array([0, -1, 16, -30, 16, -1, 0]) / 12.
KOC = np.array([1, -6, 15, -20, 15, -6, 1]) / 64.


def operators(n, dx, order):
    E = extension(n, order)
    return (stencil(n, D1C) @ E / dx, stencil(n, D2C) @ E / dx ** 2,
            stencil(n, KOC) @ E / dx)


def tangential_symbols(k, dx, discrete=True):
    th = k * dx
    if not discrete:
        return 1j * k, -k * k, 0.
    d1 = 1j * (8 * np.sin(th) - np.sin(2 * th)) / (6 * dx)
    d2 = (-30 + 32 * np.cos(th) - 2 * np.cos(2 * th)) / (12 * dx ** 2)
    ko = (2 * np.cos(3 * th) - 12 * np.cos(2 * th) + 30 * np.cos(th)
          - 20) / (64 * dx)
    return d1, d2, ko


def block(J, Dx, Dxx, dy, dyy, rows):
    """Rows `rows` (grid indices) of the operator built from Jacobians J."""
    J0, J1, J2 = (j[:, :NG] for j in J)
    n = Dx.shape[0]
    I = np.eye(n)
    out = np.zeros((NG, len(rows), NG, n), dtype=complex)
    # zeroth order, first derivatives (z derivative = 0)
    out += np.einsum('ab,rn->arbn', J0, I[rows])
    out += np.einsum('ab,rn->arbn', J1[:, :, 0], Dx[rows])
    out += np.einsum('ab,rn->arbn', J1[:, :, 1], dy * I[rows])
    out += np.einsum('ab,rn->arbn', J2[:, :, 0, 0], Dxx[rows])
    out += np.einsum('ab,rn->arbn', J2[:, :, 0, 1] + J2[:, :, 1, 0],
                     dy * Dx[rows])
    out += np.einsum('ab,rn->arbn', J2[:, :, 1, 1], dyy * I[rows])
    return out


def matrix(Jbulk, Jlo, Jhi, k, n=24, dx=1., order=4, sigma=0.3,
           discrete=True, bdiss2=0., bdiss4=0., bvars=None, blayers=1):
    """bdiss2, bdiss4: coefficients of extra second and fourth order
    dissipation along the boundary, c2 dx d_T^2 - c4 dx^3 d_T^4, on the
    variables bvars (default A_ij) in the outermost blayers cells."""
    Dx, Dxx, KO = operators(n, dx, order)
    dy, dyy, koy = tangential_symbols(k, dx, discrete)
    L = np.zeros((NG, n, NG, n), dtype=complex)
    L[:, 1:n - 1] = block(Jbulk, Dx, Dxx, dy, dyy, list(range(1, n - 1)))
    L[:, [0]] = block(Jlo, Dx, Dxx, dy, dyy, [0])
    L[:, [n - 1]] = block(Jhi, Dx, Dxx, dy, dyy, [n - 1])
    diss = sigma * (KO + koy * np.eye(n))
    for a in range(NG):
        L[a, :, a, :] += diss
    th = k * dx
    extra = (-bdiss2 * (2 - 2 * np.cos(th))
             - bdiss4 * (6 - 8 * np.cos(th) + 2 * np.cos(2 * th))) / dx
    if bvars is None:
        bvars = range(M.c_A, M.c_A + 6)
    for a in bvars:
        for i in list(range(blayers)) + list(range(n - blayers, n)):
            L[a, i, a, i] += extra
    return L.reshape(NG * n, NG * n)


def mix_jac(Jfull, Jsom, mode):
    """Hybrid A_ij conditions for the boundary with normal along x.
    mode 1: A11, A12, A13 from Jsom; mode 2: A22 - A33, A23 from Jsom."""
    out = tuple(j.copy() for j in Jfull)
    A = M.c_A
    for jo, js in zip(out, Jsom):
        if mode == 1:
            d11 = js[A + 0] - jo[A + 0]
            for c in (0, 1, 2):
                jo[A + c] = js[A + c]
            jo[A + 3] -= 0.5 * d11       # keep the trace zero
            jo[A + 5] -= 0.5 * d11
        else:
            dm = 0.5 * ((js[A + 3] - js[A + 5]) - (jo[A + 3] - jo[A + 5]))
            jo[A + 3] += dm
            jo[A + 5] -= dm
            jo[A + 4] = js[A + 4]
    return out


def growth(p, ks, mix=0, **kw):
    Jb = LA.bulk_jac(p)
    Jlo, Jhi = LA.bc_jac(p, (-1., 0., 0.)), LA.bc_jac(p, (1., 0., 0.))
    if mix:
        ps = dict(p, cpbc_sommerfeld_A=1)
        Jlo = mix_jac(Jlo, LA.bc_jac(ps, (-1., 0., 0.)), mix)
        Jhi = mix_jac(Jhi, LA.bc_jac(ps, (1., 0., 0.)), mix)
    res = []
    for k in ks:
        w, v = np.linalg.eig(matrix(Jb, Jlo, Jhi, k, **kw))
        i = np.argmax(w.real)
        res.append((k, w[i], v[:, i]))
    return res


if __name__ == "__main__":
    ks = np.pi * np.array([0, 1 / 32, 1 / 16, 1 / 8, 1 / 4, 3 / 8, 1 / 2,
                           5 / 8, 3 / 4, 7 / 8, 1])
    cases = [("full", {}, 0),
             ("outgoing A_ij", dict(cpbc_sommerfeld_A=1), 0),
             ("mix 1", {}, 1), ("mix 2", {}, 2),
             ("no Psi0", dict(cpbc_psi0=0.), 0),
             ("no constraint part", dict(cpbc_constraints=0.), 0)]
    print("max Re(eigenvalue) against k dx / pi")
    print("%-20s" % "" + " ".join("%7.3f" % (k / np.pi) for k in ks))
    for name, kw, mix in cases:
        p = LA.params(cpbc_shift_mode=1, **kw)
        r = growth(p, ks, mix)
        print("%-20s" % name + " ".join("%7.4f" % w.real for _, w, _ in r))
