"""Semi-discrete stability of the boundary treatment on a small square box
(flat space, Cartesian, no dependence on z): all four faces and corners use
the constraint-preserving conditions, discretised as in the code.  Used to
design the treatment of the corners.  max Re(eigenvalue) > 0: unstable.
"""
import numpy as np
import ccz4_pointwise as M
import linear_analysis as LA
import semidiscrete as S

NG = LA.NG


def box_matrix(p, n=12, dx=1., order=4, sigma=0.3, c2=0.6, corner="diag",
               bc=None, face_jac=None, corner_jac=None, extra=None):
    """corner: 'diag' diagonal normal, 'x'/'y' normal of one of the faces.
    face_jac(N), corner_jac(N): override the Jacobians of the boundary
    right-hand side (default LA.bc_jac(p, N))."""
    fj = face_jac or (lambda N: LA.bc_jac(p, N))
    cj = corner_jac or fj
    D1, D2, KO = S.operators(n, dx, order)
    I = np.eye(n)
    Dx, Dy = np.kron(D1, I), np.kron(I, D1)
    Dxx, Dyy, Dxy = np.kron(D2, I), np.kron(I, D2), np.kron(D1, D1)
    nc = n * n
    Ic = np.eye(nc)
    ii, jj = np.divmod(np.arange(nc), n)
    fx = np.where(ii == 0, -1, np.where(ii == n - 1, 1, 0))
    fy = np.where(jj == 0, -1, np.where(jj == n - 1, 1, 0))

    def op(J):
        J0, J1, J2 = (j[:, :NG] for j in J)
        return (np.kron(J0, Ic) + np.kron(J1[:, :, 0], Dx)
                + np.kron(J1[:, :, 1], Dy) + np.kron(J2[:, :, 0, 0], Dxx)
                + np.kron(J2[:, :, 1, 1], Dyy)
                + np.kron(J2[:, :, 0, 1] + J2[:, :, 1, 0], Dxy))

    L = np.zeros((NG * nc, NG * nc))
    for sx in (-1, 0, 1):
        for sy in (-1, 0, 1):
            cells = np.where((fx == sx) & (fy == sy))[0]
            if sx == 0 and sy == 0:
                J = LA.bulk_jac(p)
            elif sx != 0 and sy != 0:
                N = {"diag": (sx, sy, 0.), "x": (sx, 0., 0.),
                     "y": (0., sy, 0.)}[corner]
                J = cj(np.array(N, dtype=float))
            else:
                J = fj(np.array((sx, sy, 0.), dtype=float))
            T = op(J)
            rows = (np.arange(NG)[:, None] * nc + cells[None, :]).ravel()
            L[rows] = T[rows]
    diss = sigma * (np.kron(KO, I) + np.kron(I, KO))
    # second-order dissipation of A_ij along the faces
    T2 = np.zeros((nc, nc))
    lap1 = S.stencil(n, np.array([0, 0, 1, -2, 1, 0, 0.])) @ \
        S.extension(n, order) / dx
    Ty, Tx = np.kron(I, lap1), np.kron(lap1, I)
    # (not in the corner cells: the one-sided stencil is anti-diffusive)
    T2[(fx != 0) & (fy == 0)] += c2 * Ty[(fx != 0) & (fy == 0)]
    T2[(fy != 0) & (fx == 0)] += c2 * Tx[(fy != 0) & (fx == 0)]
    for a in range(NG):
        sl = slice(a * nc, (a + 1) * nc)
        L[sl, sl] += diss
        if M.c_A <= a < M.c_A + 6:
            L[sl, sl] += T2
    if extra is not None:
        L = extra(L, fx, fy, nc, dict(Dx=Dx, Dy=Dy, Tx=Tx, Ty=Ty))
    return L


def max_growth(L, nshow=1):
    w, v = np.linalg.eig(L)
    i = np.argsort(-w.real)[:nshow]
    return w[i], v[:, i]


if __name__ == "__main__":
    p = LA.params(cpbc_shift_mode=1)
    for corner in ("diag", "x"):
        w, v = max_growth(box_matrix(p, corner=corner), 3)
        print(corner, w)
