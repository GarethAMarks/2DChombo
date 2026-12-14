"""Linear analysis of the evolution system and of the boundary conditions
about flat space (plan steps A2 to A5).  Run: python3 linear_analysis.py

1. characteristic speeds and mode count of the bulk system
2. closure of the constraint subsystem (Theta, Z_i, H, M_i)
3. structure of the boundary right-hand side (no second normal derivatives)
4. Fourier-Laplace analysis on the half space x < 0: number of modes the
   boundary has to fix, the boundary determinant condition (smallest
   singular value over Re s >= 0), reflection coefficients
"""
import sys
import numpy as np
import scipy.linalg as sl
import ccz4_pointwise as M

np.set_printoptions(linewidth=200, precision=4, suppress=True)
NG = 25                                   # gravity variables (no scalar)
ORDER1 = [M.c_K] + list(range(M.c_A, M.c_A + 6)) + [M.c_Theta] + \
    list(range(M.c_Gamma, M.c_Gamma + 3)) + list(range(M.c_B, M.c_B + 3))
BC_ROWS = ORDER1                          # rows replaced at the boundary


def params(**kw):
    p = dict(M.DEFAULT_PARAMS, G_Newton=0.)
    p.update(kw)
    return p


def symbol(J, lam):
    """Matrix of the operator for u = uhat exp(lam . x): lam[k] complex."""
    J0, J1, J2 = J
    return (J0 + np.einsum('abk,k->ab', J1, lam)
            + np.einsum('abkl,k,l->ab', J2, lam, lam))[:, :NG]


def bulk_jac(p):
    J = M.jacobians(lambda u, d1, d2: M.rhs3(u, d1, d2, p))
    return tuple(j[:NG] for j in J)


def bc_jac(p, N=(1., 0., 0.)):
    N = np.array(N)
    J = M.jacobians(lambda u, d1, d2: M.cpbc_rhs(u, d1, d2, N, 1e300, p))
    return tuple(j[:NG] for j in J)


def constraint_jac(p):
    def f(u, d1, d2):
        Ham, Mom, Z, dZ = M.constraint_quantities(u, d1, d2, p)
        return np.concatenate([[u[M.c_Theta]], Z, [Ham], Mom])
    return M.jacobians(f)


# ---------------------------------------------------------------- 1
def speeds(p):
    J = bulk_jac(p)
    k = np.array([0.3, -0.5, 0.81])
    k /= np.linalg.norm(k)
    w = np.linalg.eigvals(symbol(J, 1j * k))
    v = np.sort(np.round(w.imag, 6))
    vals, counts = np.unique(np.abs(v), return_counts=True)
    print("1. characteristic speeds |v| (multiplicity over both signs):")
    for a, c in zip(vals, counts):
        print("     %.6f  x %d" % (a, c))
    print("   max |Re| of the eigenvalues (0 = no growth): %.1e"
          % np.abs(w.real).max())
    n_in = int(np.sum(v > 1e-6))
    print("   modes entering through a boundary: %d" % n_in)
    return n_in


# ---------------------------------------------------------------- 2
def trace_free_basis():
    """Basis of the states with tr h = tr A = 0 (linearised det h = 1)."""
    T = np.eye(NG)
    for c in (M.c_h, M.c_A):
        T[c + 0, c + 3] = -1.          # replace 22 by 22 - 11 etc.
        T[c + 0, c + 5] = -1.
    keep = [i for i in range(NG) if i not in (M.c_h, M.c_A)]
    return T[:, keep]


def constraint_closure(p):
    J = bulk_jac(p)
    JC = constraint_jac(p)
    T = trace_free_basis()
    rng = np.random.default_rng(1)
    worst = worst2 = 0.
    for _ in range(5):
        k = rng.normal(size=3)
        Mk = symbol(J, 1j * k)
        C = symbol(JC, 1j * k)                    # 8 x 25
        CM = C @ Mk @ T
        CT = C @ T
        Q = CM @ np.linalg.pinv(CT)               # C M = Q C on the subspace
        worst = max(worst, np.abs(CM - Q @ CT).max() / np.abs(CM).max())
        w = np.linalg.eigvals(Q)
        lhs = C[1:4] @ Mk @ T
        rhs = (C[5:8] + 1j * np.outer(k, C[0]) - p['kappa1'] * C[1:4]) @ T
        worst2 = max(worst2, np.abs(lhs - rhs).max())
    print("2. constraint subsystem (Theta, Z_i, Ham, Mom_i): closure "
          "residual %.1e" % worst)
    kn = np.linalg.norm(k)
    print("   its eigenvalues / |k| at |k| = %.2f (real = damping, imag = "
          "speed):" % kn)
    print("    ", np.sort_complex(np.round(w / kn, 4)))
    print("   d_t Z_i = Mom_i + d_i Theta - kappa1 Z_i: residual %.1e"
          % worst2)


# ---------------------------------------------------------------- 3
def bc_structure(p):
    Jb = bc_jac(p)
    J = bulk_jac(p)
    print("3. boundary right-hand side, normal = x:")
    print("   max |coefficient of d_x d_x| in the boundary rows: %.1e "
          "(bulk rows: %.1e)" % (np.abs(Jb[2][BC_ROWS][:, :, 0, 0]).max(),
                                 np.abs(J[2][BC_ROWS][:, :, 0, 0]).max()))
    rest = [i for i in range(NG) if i not in BC_ROWS]
    print("   other rows identical to the bulk: %s"
          % all(np.abs(a[rest] - b[rest]).max() == 0 for a, b in zip(J, Jb)))
    # coefficient of d_x (same variable) in each boundary row = -speed
    print("   outgoing advection speeds -d(rhs)/d(d_x same variable):")
    for i in BC_ROWS:
        print("     %-7s %.4f" % (M.NAMES[i], -Jb[1][i, i, 0]))


# ---------------------------------------------------------------- 4
def modes(J, s, om):
    """Solutions uhat exp(s t + lam x + i om y) of the bulk system."""
    J0, J1, J2 = [j[:, :NG] for j in J]
    n = NG
    A = -J2[:, :, 0, 0].astype(complex)
    B = -(J1[:, :, 0] + 2j * om * J2[:, :, 0, 1])
    C = s * np.eye(n) - J0 - 1j * om * J1[:, :, 1] + om ** 2 * J2[:, :, 1, 1]
    Z, I = np.zeros((n, n)), np.eye(n)
    lam, vec = sl.eig(np.block([[Z, I], [-C, -B]]), np.block([[I, Z], [Z, A]]))
    ok = np.isfinite(lam) & (np.abs(lam) < 1e6)
    lam, vec = lam[ok], vec[:n, ok]
    vec = vec / np.linalg.norm(vec, axis=0)
    return lam, vec


def bc_matrix(Jb, s, om, lam, vec):
    cols = []
    for l, u in zip(lam, vec.T):
        L = s * np.eye(NG) - symbol(Jb, np.array([l, 1j * om, 0.]))
        cols.append((L @ u)[BC_ROWS])
    return np.array(cols).T


def kreiss_scan(p, label, nth=41, nom=41):
    J, Jb = bulk_jac(p), bc_jac(p)
    worst = (np.inf, None)
    counts = set()
    for th in np.linspace(-np.pi / 2, np.pi / 2, nth):
        for psi in np.linspace(0., np.pi / 2, nom):
            # |s|^2 + om^2 = 1, Re s >= 0 (a small positive real part
            # separates the two families on the imaginary axis)
            s = np.cos(psi) * np.exp(1j * th) + 1e-7
            om = np.sin(psi)
            lam, vec = modes(J, s, om)
            sel = lam.real > 0
            counts.add(int(sel.sum()))
            Mb = bc_matrix(Jb, s, om, lam[sel], vec[:, sel])
            sv = np.linalg.svd(Mb, compute_uv=False)
            if sv[-1] < worst[0]:
                worst = (sv[-1], (s, om))
    print("   %-28s modes to fix: %s; smallest singular value of the "
          "boundary matrix over Re s >= 0: %.2e at s = %.3f%+.3fi, omega = "
          "%.3f" % (label, sorted(counts), worst[0], worst[1][0].real,
                    worst[1][0].imag, worst[1][1]))


def weyl_jac():
    return M.jacobians(lambda u, d1, d2: M.metric_ricci(u, d1, d2))


FAMILIES = (("lapse gauge", np.sqrt(2.)), ("light speed", 1.),
            ("shift transverse", np.sqrt(0.75)))


def outgoing_basis(J, JC, JE, s, om, v):
    """Outgoing waves of speed v, split into constraint-violating, physical
    (non-zero linearised Weyl tensor) and pure-gauge waves."""
    lam, vec = modes(J, s, om)
    lx = np.sqrt(complex((s / v) ** 2 + om ** 2))
    lx = -lx if lx.real > 0 else lx
    U = vec[:, np.abs(lam - lx) < 1e-5]
    if U.shape[1] == 0:
        return lam, vec, lx, {}
    L3 = np.array([lx, 1j * om, 0.])
    CU = (symbol(JC, L3) @ U)[:4]
    out = {}
    u_, sv, vh = np.linalg.svd(CU)
    rank = int(np.sum(sv > 1e-8))
    if rank:
        out["constraint-violating"] = U @ vh[:rank].conj().T
    N = U @ vh[rank:].conj().T
    if N.shape[1]:
        EN = symbol(JE, L3) @ N
        u_, sv, vh = np.linalg.svd(EN)
        r2 = int(np.sum(sv > 1e-8))
        if r2:
            out["gravitational wave"] = N @ vh[:r2].conj().T
        if N.shape[1] > r2:
            out["gauge"] = N @ vh[r2:].conj().T
    return lam, vec, lx, out


def reflection(p, label, angles=(0, 15, 30, 45, 60), quiet=False):
    """Reflected fields for unit outgoing plane waves at angle `angles` to
    the normal.  Columns: norm of the reflected first-order variables (K, A,
    Theta, Gamma, B) / that of the outgoing wave; constraints (Theta, Z_i)
    carried by the reflected field / the same norm; Weyl tensor of the
    reflected field / Weyl tensor of the outgoing wave (physical waves) or
    / the norm (others)."""
    J, Jb, JC, JE = bulk_jac(p), bc_jac(p), constraint_jac(p), weyl_jac()
    rows = {}
    for ang in angles:
        s = 1j + 1e-6
        for name, v in FAMILIES:
            om = np.sin(np.radians(ang)) / v
            lam, vec, lx, basis = outgoing_basis(J, JC, JE, s, om, v)
            sel = lam.real > 0
            lin, Uin = lam[sel], vec[:, sel]
            Mb = bc_matrix(Jb, s, om, lin, Uin)
            for kind, Ub in basis.items():
                worst = np.zeros(4)
                for u in Ub.T:
                    L3 = np.array([lx, 1j * om, 0.])
                    rhs = -((s * np.eye(NG) - symbol(Jb, L3)) @ u)[BC_ROWS]
                    c, *_ = np.linalg.lstsq(Mb, rhs, rcond=None)
                    resid = np.abs(Mb @ c - rhs).max()
                    amp = np.linalg.norm(u[ORDER1])
                    E_out = np.linalg.norm(symbol(JE, L3) @ u)
                    refl = Uin @ c
                    cons = np.zeros(4, complex)
                    E = np.zeros(6, complex)
                    for ck, lk, uk in zip(c, lin, Uin.T):
                        Lk = np.array([lk, 1j * om, 0.])
                        cons += ck * (symbol(JC, Lk) @ uk)[:4]
                        E += ck * (symbol(JE, Lk) @ uk)
                    val = [np.linalg.norm(refl[ORDER1]) / amp,
                           np.abs(cons).max() / amp,
                           np.linalg.norm(E) / (E_out if kind ==
                                                "gravitational wave" else amp),
                           resid]
                    worst = np.maximum(worst, val)
                rows[(ang, name, kind)] = worst
    if not quiet:
        print("   %s" % label)
        print("     angle  outgoing wave                           "
              "reflected: all     constraints  Weyl")
        for (ang, name, kind), w in rows.items():
            print("     %3d    %-17s %-21s %.2e   %.2e     %.2e  %s"
                  % (ang, name, kind, w[0], w[1], w[2],
                     "" if w[3] < 1e-7 else "(inconsistent %.0e)" % w[3]))
    return rows


if __name__ == "__main__":
    p0 = params(kappa1=0., eta=0.)            # principal part only
    n_in = speeds(p0)
    constraint_closure(params())
    bc_structure(p0)
    print("4. Fourier-Laplace analysis on x < 0 (principal part)")
    variants = [("constraint preserving, basic", {}),
                ("constraint preserving, shift driven by lapse wave",
                 dict(cpbc_shift_mode=1)),
                ("  and lapse tangential 1/2",
                 dict(cpbc_shift_mode=1, cpbc_lapse_tangential=.5)),
                ("outgoing condition on all A_ij (not constraint preserving)",
                 dict(cpbc_sommerfeld_A=1))]
    if "--quick" not in sys.argv:
        for label, kw in variants:
            kreiss_scan(params(kappa1=0., eta=0., **kw), label)
    for label, kw in variants:
        reflection(params(kappa1=0., eta=0., **kw), label)
