"""Point-wise Python model of the twist code's 3D right-hand side and of the
constraint-preserving boundary right-hand side.

rhs3() is a transcription of CartoonTwist::rhs3 (CCZ4CartoonTwistCore.hpp) and
cpbc_rhs() of CartoonTwist::cpbc_rhs3 (CPBoundaryRHS.hpp).  Both act on the
values u[NV], first derivatives d1[NV, 3] and second derivatives d2[NV, 3, 3]
of the 29 grid variables at one point, as the C++ does on the lifted structs.
Only numpy operations that are analytic in their arguments are used, so the
functions accept complex arrays: that gives exact Jacobians by the complex
step (see jacobians()).  The C++ is checked against this file by
Tests/CartoonTwistTest/test_cpbc (check_cpp.py).
"""
import numpy as np

# variable order of CCZ4CartoonTwistUserVariables.hpp
NAMES = ["chi", "h11", "h12", "h13", "h22", "h23", "h33", "K",
         "A11", "A12", "A13", "A22", "A23", "A33", "Theta",
         "Gamma1", "Gamma2", "Gamma3", "lapse", "shift1", "shift2", "shift3",
         "B1", "B2", "B3", "phi", "phi_Im", "Pi", "Pi_Im"]
NV = len(NAMES)
IDX = {n: i for i, n in enumerate(NAMES)}
SYM = [[0, 1, 2], [1, 3, 4], [2, 4, 5]]  # symmetric index pairs -> offset
c_chi, c_h, c_K, c_A, c_Theta, c_Gamma, c_lapse, c_shift, c_B, c_phi, \
    c_phi_Im, c_Pi, c_Pi_Im = 0, 1, 7, 8, 14, 15, 18, 19, 22, 25, 26, 27, 28

DEFAULT_PARAMS = dict(
    kappa1=0.1, kappa2=0., kappa3=1., covariantZ4=True,
    lapse_advec_coeff=1., lapse_power=1., lapse_coeff=2.,
    shift_Gamma_coeff=0.75, shift_advec_coeff=0., eta=1.,
    G_Newton=1., scalar_mass=1., phi4_coeff=0.,
    # boundary options (see cpbc_rhs)
    cpbc_lapse_tangential=0., cpbc_shift_mode=0, cpbc_theta_falloff=1.,
    cpbc_z_falloff=1., cpbc_psi0=1., cpbc_constraints=1.,
    cpbc_matter_speed=1.)


class Fields:
    """Tensor views of the flat arrays (any trailing derivative indices)."""

    def __init__(self, a):
        self.a = a
        self.chi = a[c_chi]
        self.K = a[c_K]
        self.Theta = a[c_Theta]
        self.lapse = a[c_lapse]
        self.h = np.array([[a[c_h + SYM[i][j]] for j in range(3)]
                           for i in range(3)])
        self.A = np.array([[a[c_A + SYM[i][j]] for j in range(3)]
                           for i in range(3)])
        self.Gamma = np.array([a[c_Gamma + i] for i in range(3)])
        self.shift = np.array([a[c_shift + i] for i in range(3)])
        self.B = np.array([a[c_B + i] for i in range(3)])
        self.phi, self.phi_Im = a[c_phi], a[c_phi_Im]
        self.Pi, self.Pi_Im = a[c_Pi], a[c_Pi_Im]


def flatten(dt, chi, h, K, A, Theta, Gamma, lapse, shift, B, phi, phi_Im, Pi,
            Pi_Im):
    out = np.zeros(NV, dtype=dt)
    out[c_chi], out[c_K], out[c_Theta], out[c_lapse] = chi, K, Theta, lapse
    for i in range(3):
        for j in range(i, 3):
            out[c_h + SYM[i][j]] = h[i][j]
            out[c_A + SYM[i][j]] = A[i][j]
        out[c_Gamma + i], out[c_shift + i], out[c_B + i] = \
            Gamma[i], shift[i], B[i]
    out[c_phi], out[c_phi_Im], out[c_Pi], out[c_Pi_Im] = phi, phi_Im, Pi, Pi_Im
    return out


def inv3(h):
    det = (h[0][0] * (h[1][1] * h[2][2] - h[1][2] * h[2][1])
           - h[0][1] * (h[2][2] * h[1][0] - h[1][2] * h[2][0])
           + h[0][2] * (h[1][0] * h[2][1] - h[1][1] * h[2][0]))
    hu = np.empty((3, 3), dtype=np.result_type(h, float))
    hu[0][0] = (h[1][1] * h[2][2] - h[1][2] * h[1][2]) / det
    hu[0][1] = (h[0][2] * h[1][2] - h[0][1] * h[2][2]) / det
    hu[0][2] = (h[0][1] * h[1][2] - h[0][2] * h[1][1]) / det
    hu[1][1] = (h[0][0] * h[2][2] - h[0][2] * h[0][2]) / det
    hu[1][2] = (h[0][1] * h[0][2] - h[0][0] * h[1][2]) / det
    hu[2][2] = (h[0][0] * h[1][1] - h[0][1] * h[0][1]) / det
    hu[1][0], hu[2][0], hu[2][1] = hu[0][1], hu[0][2], hu[1][2]
    return hu


def christoffel(d1h, hUU):
    # d1h[i][j][k] = d_k h_ij
    LLL = 0.5 * (np.einsum('jik->ijk', d1h) + np.einsum('kij->ijk', d1h)
                 - np.einsum('jki->ijk', d1h))
    ULL = np.einsum('il,ljk->ijk', hUU, LLL)
    contracted = np.einsum('jk,ijk->i', hUU, ULL)
    return LLL, ULL, contracted


def ricci(v, d, dd, hUU, LLL, ULL, Z_over_chi, Gamma, d1Gamma):
    """compute_ricci_Z; Gamma, d1Gamma are the connection functions used in
    the conformal Ricci tensor (the evolved ones in the evolution)."""
    covd2chi = dd.chi - np.einsum('mkl,m->kl', ULL, d.chi)
    boxchi = np.einsum('ij,ij->', covd2chi, hUU)
    dchi2 = np.einsum('i,j,ij->', d.chi, d.chi, hUU)
    LLU = np.einsum('kl,ijl->ijk', hUU, LLL)
    hat = (0.5 * (np.einsum('ki,kj->ij', v.h, d1Gamma)
                  + np.einsum('kj,ki->ij', v.h, d1Gamma))
           + 0.5 * np.einsum('k,ijk->ij', Gamma, d.h)
           - 0.5 * np.einsum('kl,ijkl->ij', hUU, dd.h)
           + np.einsum('kli,jkl->ij', ULL, LLU)
           + np.einsum('klj,ikl->ij', ULL, LLU)
           + np.einsum('kil,kjl->ij', ULL, LLU))
    rchi = 0.5 * (covd2chi + v.h * boxchi
                  - (np.outer(d.chi, d.chi) + 3. * v.h * dchi2)
                  / (2. * v.chi))
    zt = (np.einsum('k,ik,j->ij', Z_over_chi, v.h, d.chi)
          + np.einsum('k,jk,i->ij', Z_over_chi, v.h, d.chi)
          - v.h * np.einsum('k,k->', Z_over_chi, d.chi))
    R = (rchi + v.chi * hat + zt) / v.chi
    return R, v.chi * np.einsum('ij,ij->', R, hUU)


def emtensor(v, d, hUU, p):
    m2 = p['scalar_mass'] ** 2
    lam = p.get('phi4_coeff', 0.)
    p2 = v.phi ** 2 + v.phi_Im ** 2
    V = m2 * p2 + 0.5 * lam * p2 * p2
    dV = m2 + lam * p2
    Pi2 = v.Pi ** 2 + v.Pi_Im ** 2
    dphi2 = v.chi * np.einsum('ij,i,j->', hUU, d.phi, d.phi) + \
        v.chi * np.einsum('ij,i,j->', hUU, d.phi_Im, d.phi_Im)
    Sij = (np.outer(d.phi, d.phi) + np.outer(d.phi_Im, d.phi_Im)
           - 0.5 * v.h * (dphi2 - Pi2) / v.chi - 0.5 * v.h * V / v.chi)
    Si = v.Pi * d.phi + v.Pi_Im * d.phi_Im
    rho = 0.5 * (Pi2 + dphi2) + 0.5 * V
    S = v.chi * np.einsum('ij,ij->', Sij, hUU)
    return Sij, Si, S, rho, dV


def tf(T, h, hUU):
    return T - h * np.einsum('ij,ij->', T, hUU) / 3.


def rhs3(u, d1, d2, p):
    """Bulk right-hand side (CartoonTwist::rhs3), no dissipation; the
    advection terms are beta^i d_i (the code upwinds them)."""
    dt = np.result_type(u, d1, d2, float)
    v, d, dd = Fields(u), Fields(d1), Fields(d2)
    advec = Fields(np.einsum('ak,k->a', d1, v.shift))
    D = 3.
    G = p['G_Newton']
    hUU = inv3(v.h)
    LLL, ULL, chris = christoffel(d.h, hUU)
    Zoc = 0.5 * (v.Gamma - chris)
    Z = v.chi * Zoc
    R, Rs = ricci(v, d, dd, hUU, LLL, ULL, Zoc, v.Gamma, d.Gamma)
    divshift = np.einsum('ii->', d.shift)
    Zdl = Z @ d.lapse
    dldchi = np.einsum('ij,i,j->', hUU, d.lapse, d.chi)
    covd2lapse = (v.chi * (dd.lapse - np.einsum('mkl,m->kl', ULL, d.lapse))
                  + 0.5 * (np.outer(d.lapse, d.chi) + np.outer(d.chi, d.lapse)
                           - v.h * dldchi))
    tr_covd2lapse = (-(D / 2.) * dldchi - v.chi * chris @ d.lapse
                     + np.einsum('ij,ij->', hUU, v.chi * dd.lapse
                                 + np.outer(d.lapse, d.chi)))
    AUU = np.einsum('ik,jl,kl->ij', hUU, hUU, v.A)
    trA2 = np.einsum('ij,ij->', v.A, AUU)

    r_chi = advec.chi + (2. / D) * v.chi * (v.lapse * v.K - divshift)
    r_h = (advec.h - 2. * v.lapse * v.A - (2. / D) * v.h * divshift
           + np.einsum('ki,kj->ij', v.h, d.shift)
           + np.einsum('kj,ki->ij', v.h, d.shift))
    Adot = tf(-covd2lapse + v.chi * v.lapse * R, v.h, hUU)
    r_A = (advec.A + Adot
           + v.A * (v.lapse * (v.K - 2 * v.Theta) - (2. / D) * divshift)
           + np.einsum('ki,kj->ij', v.A, d.shift)
           + np.einsum('kj,ki->ij', v.A, d.shift)
           - 2 * v.lapse * np.einsum('kl,ik,lj->ij', hUU, v.A, v.A))
    k1 = p['kappa1'] if p['covariantZ4'] else p['kappa1'] * v.lapse
    k2, k3 = p['kappa2'], p['kappa3']
    r_Theta = (advec.Theta
               + 0.5 * v.lapse * (Rs - trA2 + ((D - 1.) / D) * v.K ** 2
                                  - 2 * v.Theta * v.K)
               - 0.5 * v.Theta * k1 * ((D + 1) + k2 * (D - 1)) - Zdl)
    r_K = (advec.K + v.lapse * (Rs + v.K * (v.K - 2 * v.Theta))
           - k1 * D * (1 + k2) * v.Theta - tr_covd2lapse)
    Gdot = ((2. / D) * (divshift * (chris + 2 * k3 * Zoc)
                        - 2 * v.lapse * v.K * Zoc) - 2 * k1 * Zoc
            + 2 * hUU @ (v.lapse * d.Theta - v.Theta * d.lapse)
            - 2 * AUU @ d.lapse
            - v.lapse * ((2 * (D - 1.) / D) * hUU @ d.K
                         + D * AUU @ d.chi / v.chi)
            - d.shift @ (chris + 2 * k3 * Zoc)
            + 2 * v.lapse * np.einsum('ijk,jk->i', ULL, AUU)
            + np.einsum('jk,ijk->i', hUU, dd.shift)
            + ((D - 2.) / D) * np.einsum('ij,kjk->i', hUU, dd.shift))
    r_Gamma = advec.Gamma + Gdot
    r_lapse = (p['lapse_advec_coeff'] * advec.lapse
               - p['lapse_coeff'] * v.lapse ** p['lapse_power']
               * (v.K - 2. * v.Theta))
    sa = p['shift_advec_coeff']
    r_shift = sa * advec.shift + p['shift_Gamma_coeff'] * v.B
    r_B = sa * advec.B - sa * advec.Gamma + r_Gamma - p['eta'] * v.B

    Sij, Si, S, rho, dV = emtensor(v, d, hUU, p)
    r_K = r_K + 4. * np.pi * G * v.lapse * (S - 3 * rho)
    r_Theta = r_Theta - 8. * np.pi * G * v.lapse * rho
    r_A = r_A - 8. * np.pi * G * v.chi * v.lapse * tf(Sij, v.h, hUU)
    mt = -16. * np.pi * G * v.lapse * hUU @ Si
    r_Gamma = r_Gamma + mt
    r_B = r_B + mt

    def scalar(phi, Pi, dphi, ddphi, aphi, aPi):
        r_phi = aphi - v.lapse * Pi
        r_Pi = (aPi + v.lapse * Pi * v.K
                + v.lapse * v.chi * chris @ dphi
                + np.einsum('kl,kl->', hUU,
                            -v.chi * np.outer(d.lapse, dphi)
                            + v.lapse * (0.5 * np.outer(d.chi, dphi)
                                         - v.chi * ddphi))
                + v.lapse * dV * phi)
        return r_phi, r_Pi
    r_phi, r_Pi = scalar(v.phi, v.Pi, d.phi, dd.phi, advec.phi, advec.Pi)
    r_phi_Im, r_Pi_Im = scalar(v.phi_Im, v.Pi_Im, d.phi_Im, dd.phi_Im,
                               advec.phi_Im, advec.Pi_Im)
    return flatten(dt, r_chi, r_h, r_K, r_A, r_Theta, r_Gamma, r_lapse,
                   r_shift, r_B, r_phi, r_phi_Im, r_Pi, r_Pi_Im)


def d_contracted_chris(v, d, dd, hUU, LLL):
    """d_k of Gamma~^i = h^lm h^in Gamma_nlm computed from the metric:
    out[i][k]."""
    dhUU = -np.einsum('ac,bd,cdk->abk', hUU, hUU, d.h)
    dLLL = 0.5 * (np.einsum('nmlk->nlmk', dd.h) + np.einsum('nlmk->nlmk', dd.h)
                  - np.einsum('lmnk->nlmk', dd.h))
    return (np.einsum('lmk,in,nlm->ik', dhUU, hUU, LLL)
            + np.einsum('lm,ink,nlm->ik', hUU, dhUU, LLL)
            + np.einsum('lm,in,nlmk->ik', hUU, hUU, dLLL))


def constraint_quantities(u, d1, d2, p):
    """Ham, Mom_i (as constraints3) and Z_i = h_ij (Gamma^j - Gamma~^j)/2,
    d_k Z_i."""
    v, d, dd = Fields(u), Fields(d1), Fields(d2)
    G = p['G_Newton']
    hUU = inv3(v.h)
    LLL, ULL, chris = christoffel(d.h, hUU)
    R, Rs = ricci(v, d, dd, hUU, LLL, ULL, np.zeros(3), v.Gamma, d.Gamma)
    AUU = np.einsum('ik,jl,kl->ij', hUU, hUU, v.A)
    Sij, Si, S, rho, dV = emtensor(v, d, hUU, p)
    Ham = Rs + v.K ** 2 * 2. / 3. - np.einsum('ij,ij->', v.A, AUU) \
        - 16. * np.pi * G * rho
    covdA = (d.A - np.einsum('lik,lj->ijk', ULL, v.A)
             - np.einsum('ljk,il->ijk', ULL, v.A))
    Mom = (-(2. / 3.) * d.K + np.einsum('jk,ijk->i', hUU, covdA)
           - 1.5 * np.einsum('jk,ij,k->i', hUU, v.A, d.chi) / v.chi
           - 8. * np.pi * G * Si)
    dchris = d_contracted_chris(v, d, dd, hUU, LLL)
    Z = 0.5 * v.h @ (v.Gamma - chris)
    dZ = 0.5 * (np.einsum('ijk,j->ik', d.h, v.Gamma - chris)
                + np.einsum('ij,jk->ik', v.h, d.Gamma - dchris))
    return Ham, Mom, Z, dZ


def metric_ricci(u, d1, d2):
    """Ricci tensor of the physical metric from chi and h alone (the
    connection functions are computed from h): 6 components."""
    v, d, dd = Fields(u), Fields(d1), Fields(d2)
    hUU = inv3(v.h)
    LLL, ULL, chris = christoffel(d.h, hUU)
    dchris = d_contracted_chris(v, d, dd, hUU, LLL)
    R, Rs = ricci(v, d, dd, hUU, LLL, ULL, np.zeros(3), chris, dchris)
    return np.array([R[0][0], R[0][1], R[0][2], R[1][1], R[1][2], R[2][2]])


def cpbc_rhs(u, d1, d2, N, r, p, parts=False):
    """Constraint-preserving boundary right-hand side at one point.

    N[i]: covector along the outward direction used as the boundary normal
    (any length), r: radius of the 1/r terms.  Returns the full right-hand
    side: bulk values for chi, h, lapse, shift, phi; boundary conditions for
    Theta, K, A_ij, Gamma^i, B^i, Pi.
    """
    out = rhs3(u, d1, d2, p).copy()
    bulk = Fields(out.copy())
    v, d, dd = Fields(u), Fields(d1), Fields(d2)
    G = p['G_Newton']
    hUU = inv3(v.h)
    LLL, ULL, chris = christoffel(d.h, hUU)
    gUU = v.chi * hUU
    g = v.h / v.chi
    s_lo = N / np.sqrt(np.einsum('ij,i,j->', gUU, N, N))
    s_up = gUU @ s_lo
    q_lo = g - np.outer(s_lo, s_lo)
    q_mix = np.eye(3) - np.outer(s_up, s_lo)        # q^i_j
    q_up = gUU - np.outer(s_up, s_up)
    adv = lambda f1: f1 @ v.shift
    ds = lambda f1: f1 @ s_up

    # --- Theta: advected out along s at the speed of light
    k1 = p['kappa1'] if p['covariantZ4'] else p['kappa1'] * v.lapse
    r_Theta = (adv(d.Theta)
               - v.lapse * (ds(d.Theta) + p['cpbc_theta_falloff'] * v.Theta / r)
               - p.get('cpbc_theta_damping', 1.) * 0.5 * v.Theta * k1
               * (4. + 2. * p['kappa2']))
    W_Theta = (bulk.Theta - r_Theta) / v.lapse

    # --- K: K - 2 Theta leaves at the lapse gauge speed
    vlapse = np.sqrt(p['lapse_coeff'] * v.lapse ** p['lapse_power'])
    Khat = v.K - 2. * v.Theta
    dKhat = d.K - 2. * d.Theta
    covd2lapse = (dd.lapse - np.einsum('mkl,m->kl', ULL, d.lapse)
                  + 0.5 * (np.outer(d.lapse, d.chi) + np.outer(d.chi, d.lapse)
                           - v.h * np.einsum('ij,i,j->', hUU, d.lapse, d.chi))
                  / v.chi)                              # D_k D_l lapse
    lap_T = np.einsum('ij,ij->', q_up, covd2lapse)
    r_Khat = (adv(dKhat) - vlapse * (ds(dKhat) + Khat / r)
              - p['cpbc_lapse_tangential'] * lap_T)
    r_K = r_Khat + 2. * r_Theta

    # --- A_ij: bulk equation minus (derivatives of) the incoming fields
    Ham, Mom, Z, dZ = constraint_quantities(u, d1, d2, p)
    W = (Mom + d.Theta + dZ @ s_up + p['cpbc_z_falloff'] * Z / r
         - p.get('cpbc_z_damping', 0.) * (k1 / v.lapse) * Z)
    c_ss = W @ s_up + W_Theta / 3.
    w = W @ q_mix
    C = (c_ss * (np.outer(s_lo, s_lo) - 0.5 * q_lo)
         + np.outer(s_lo, w) + np.outer(w, s_lo)) * p['cpbc_constraints']
    # incoming gravitational radiation, Psi_0: tangential trace-free part of
    # E_ij + s^k (D_k K_ij - D_(i K_j)k)
    Kij = (v.A + v.h * v.K / 3.) / v.chi
    dK = ((d.A + d.h * v.K / 3. + np.einsum('ij,k->ijk', v.h, d.K) / 3.)
          / v.chi - np.einsum('ij,k->ijk', Kij, d.chi) / v.chi)
    hd = hUU @ d.chi
    chrisP = ULL - 0.5 / v.chi * (np.einsum('ki,j->kij', np.eye(3), d.chi)
                                  + np.einsum('kj,i->kij', np.eye(3), d.chi)
                                  - np.einsum('ij,k->kij', v.h, hd))
    DK = (dK - np.einsum('lik,lj->ijk', chrisP, Kij)
          - np.einsum('ljk,il->ijk', chrisP, Kij))
    X = (np.einsum('ijk,k->ij', DK, s_up)
         - 0.5 * (np.einsum('kji,k->ij', DK, s_up)
                  + np.einsum('kij,k->ij', DK, s_up)))
    dchris = d_contracted_chris(v, d, dd, hUU, LLL)
    R, Rs = ricci(v, d, dd, hUU, LLL, ULL, np.zeros(3), chris, dchris)
    Sij, Si, S, rho, dV = emtensor(v, d, hUU, p)
    E = (R + v.K * Kij - np.einsum('ik,kl,lj->ij', Kij, gUU, Kij)
         - 4. * np.pi * G * Sij)
    T = E + X
    PT = np.einsum('ki,lj,kl->ij', q_mix, q_mix, T)
    PT = PT - 0.5 * q_lo * np.einsum('ij,ij->', q_up, T)
    C = C + p['cpbc_psi0'] * PT
    r_A = bulk.A - v.lapse * v.chi * C
    if p.get('cpbc_sommerfeld_A', 0):
        # comparison only: plain outgoing condition on every A_ij
        r_A = adv(d.A) - v.lapse * (ds(d.A) + v.A / r)

    # --- Gamma^i and B^i: shift gauge modes leave along s
    mu = p['shift_Gamma_coeff']
    vL = np.sqrt(4. * mu / (3. * v.chi))
    vT = np.sqrt(mu / v.chi)
    sa = p['shift_advec_coeff']
    Y = d.B @ s_up + v.B / r
    r_B = sa * adv(d.B) - vL * s_up * (s_lo @ Y) - vT * (q_mix @ Y)
    if p['cpbc_shift_mode'] == 1:
        # the outgoing lapse wave drives the longitudinal shift through the
        # -4/3 alpha d^i K term of d_t Gamma^i; that part moves at the lapse
        # speed, not at vL.  Sommerfeld for the rest only.
        r_B = r_B - s_up * (4. * v.lapse / (3. * v.chi) * vlapse
                            / (vlapse + vL) * (ds(dKhat) + Khat / r))
    r_Gamma = r_B + p['eta'] * v.B - sa * (adv(d.B) - adv(d.Gamma))

    # --- scalar field momentum: outgoing
    c = p['cpbc_matter_speed']
    r_Pi = adv(d.Pi) - c * v.lapse * (ds(d.Pi) + v.Pi / r)
    r_Pi_Im = adv(d.Pi_Im) - c * v.lapse * (ds(d.Pi_Im) + v.Pi_Im / r)

    res = flatten(out.dtype, bulk.chi, bulk.h, r_K, r_A, r_Theta, r_Gamma,
                  bulk.lapse, bulk.shift, r_B, bulk.phi, bulk.phi_Im, r_Pi,
                  r_Pi_Im)
    if parts:
        return res, dict(W_Theta=W_Theta, W=W, Ham=Ham, Mom=Mom, Z=Z, dZ=dZ,
                         PT=PT, s_up=s_up, s_lo=s_lo)
    return res


def flat_state():
    u = np.zeros(NV)
    u[c_chi] = 1.
    u[c_h + 0] = u[c_h + 3] = u[c_h + 5] = 1.
    u[c_lapse] = 1.
    return u


def jacobians(f, u0=None, eps=1e-30):
    """Complex-step Jacobians of f(u, d1, d2) at (u0, 0, 0):
    J0[a, b] = df_a/du_b, J1[a, b, k] = df_a/d(d_k u_b),
    J2[a, b, k, l] = df_a/d(d_k d_l u_b) (per ordered pair, k and l summed
    over all 9 entries reproduce the operator)."""
    if u0 is None:
        u0 = flat_state()
    z1 = np.zeros((NV, 3), dtype=complex)
    z2 = np.zeros((NV, 3, 3), dtype=complex)
    n = len(f(u0.astype(complex), z1, z2))
    J0 = np.zeros((n, NV))
    J1 = np.zeros((n, NV, 3))
    J2 = np.zeros((n, NV, 3, 3))
    for b in range(NV):
        uu = u0.astype(complex)
        uu[b] += 1j * eps
        J0[:, b] = f(uu, z1, z2).imag / eps
        for k in range(3):
            dd = z1.copy()
            dd[b, k] = 1j * eps
            J1[:, b, k] = f(u0.astype(complex), dd, z2).imag / eps
            for l in range(k, 3):
                d2 = z2.copy()
                d2[b, k, l] = d2[b, l, k] = 1j * eps
                val = f(u0.astype(complex), z1, d2).imag / eps
                if k == l:
                    J2[:, b, k, l] = val
                else:
                    J2[:, b, k, l] = J2[:, b, l, k] = 0.5 * val
    return J0, J1, J2
