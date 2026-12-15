/* GRChombo
 * Copyright 2012 The GRChombo collaboration.
 * Please refer to LICENSE in GRChombo's root directory.
 */

#ifndef CPBOUNDARYRHS_HPP_
#define CPBOUNDARYRHS_HPP_

// Constraint-preserving, radiation-controlling outer boundary conditions for
// CCZ4 with the moving-puncture gauge, on the lifted 3D variables of the
// twist-compatible cartoon.  See Docs/cpbc/README.md for the derivation and
// Docs/cpbc/ccz4_pointwise.py for the Python model this file is tested
// against (Tests/CartoonTwistTest/test_cpbc.cpp).
//
// At a boundary point the bulk right-hand side is kept for chi, h_ij, the
// lapse, the shift and the scalar fields; it is replaced for
//   Theta     : advected out along the normal s at the speed of light
//   K         : K - 2 Theta leaves at the speed of the lapse gauge wave
//   A_ij      : bulk equation minus the incoming fields
//                 ss, sA  : the incoming constraint fields
//                           (d_t + alpha d_s) Z_i and (d_t + alpha d_s) Theta
//                 AB (TF) : the Weyl scalar Psi_0 (no incoming radiation)
//               which removes all second normal derivatives of the metric
//   Gamma^i,
//   B^i       : the shift gauge waves leave along s (conditions on B^i, with
//               d_t Gamma^i = d_t B^i + eta B^i as in the bulk)
//   Pi        : outgoing condition
// These are the conditions of Ruiz, Hilditch & Bernuzzi (2011) and Hilditch
// et al. (2013) for Z4c, adapted to CCZ4 and to the Gamma driver with the
// B^i variable.  Ten conditions for the ten incoming modes.

#include "CCZ4CartoonTwistCore.hpp"
#include <array>
#include <unordered_map>
#include <vector>

namespace CartoonTwist
{

struct cpbc_params_t
{
    /// 1: the normal of the face (sum of both in a corner cell); 0: the
    /// radial direction from the centre on all faces (exact for spherical
    /// waves, but a normal oblique to the face is numerically unstable)
    int normal_mode = 1;
    /// 1: the cells within corner_width cells of two faces use a plain
    /// outgoing condition on all variables (needed for stability); 0: they
    /// use the same conditions as the faces
    int corner_mode = 1;
    int corner_width = 2;
    /// 1: the longitudinal shift condition accounts for the part of the
    /// shift that is driven by the outgoing lapse wave (recommended);
    /// 0: plain outgoing condition
    int shift_mode = 1;
    /// coefficient of the tangential Laplacian of the lapse in the K
    /// condition (0: first order condition, 0.5: second order absorbing)
    double lapse_tangential = 0.;
    /// multiply the 1/r terms of the Theta and Z_i conditions
    double theta_falloff = 1.;
    double z_falloff = 1.;
    /// factor of the kappa1 damping term of Z_i in the incoming constraint
    /// field.  1 would match the damped evolution of Z_i in the bulk, but
    /// it makes box-scale static gauge modes grow at a rate ~ kappa1^2
    /// that does not converge away (Docs/cpbc/README.md); 0 by default
    double z_damping = 0.;
    /// weights of the constraint and Psi_0 terms of the A_ij condition
    /// (1 = on; 0 = that part of A_ij keeps the bulk equation: tests only)
    double constraints = 1.;
    double psi0 = 1.;
    /// comparison only: plain outgoing condition on every A_ij instead
    bool sommerfeld_A = false;
    /// speed of the outgoing condition on the scalar field momentum
    double matter_speed = 1.;
    int debug_A_mix = 0;
    /// coefficient c of the dissipation c dx d_T^2 A_ij along the boundary
    /// (applied by the compute class CPBoundaryRHS); needed for stability,
    /// see Docs/cpbc/README.md
    double tangential_dissipation = 0.6;
    /// Mass M of the central object.  The condition Psi_0 = 0 is replaced
    /// by Psi_0 = its value for the static field of M, E_ij = M / R^3
    /// (gamma_ij - 3 r_i r_j) (R the areal radius, r_i the unit radial
    /// covector), which does not vanish when the normal of the face is not
    /// the radial direction.  0: no subtraction.
    double background_mass = 0.;
    /// apply it to the shift as well: 0 no, 1 all components, 2 the
    /// components in the plane of the grid only (not the azimuthal one,
    /// whose background value in a rotating spacetime would be diffused)
    int tangential_dissipation_shift = 2;
};

/// Values of the initial data kept per boundary cell (key: cell index):
/// the six components of the incoming field C_ij of the A_ij condition
/// (member psi0), and A_ij (6) and the shift (3) for the boundary dissipation.
struct cpbc_background_t
{
    std::unordered_map<long, std::array<double, 6>> psi0;
    std::unordered_map<long, std::array<double, 9>> state;
    /// initial value of the outgoing right-hand side in the corner cells
    std::unordered_map<long, std::vector<double>> corner;
    static long key(int i, int j) { return (long(i) + 4096) * 1048576 + (j + 4096); }
};

/// d_k of Gamma~^i = h^lm h^in Gamma_nlm computed from the metric
template <class data_t, class d2_t>
inline void d_contracted_chris3(Tensor<2, data_t, 3> &out,
                                const Vars3<Tensor<1, data_t, 3>> &d1,
                                const d2_t &d2,
                                const Tensor<2, data_t, 3> &h_UU,
                                const chris3_t<data_t> &chris)
{
    // d_k h^ab = - h^ac h^bd d_k h_cd
    Tensor<3, data_t, 3> dhUU;
    FOR3D3(a, b, k)
    {
        dhUU[a][b][k] = 0.;
        FOR3D2(c, d) dhUU[a][b][k] -= h_UU[a][c] * h_UU[b][d] * d1.h[c][d][k];
    }
    FOR3D2(i, k)
    {
        out[i][k] = 0.;
        FOR3D3(n, l, m)
        {
            const data_t dLLL = 0.5 * (d2.h[n][m][l][k] + d2.h[n][l][m][k] -
                                       d2.h[l][m][n][k]);
            out[i][k] += (dhUU[l][m][k] * h_UU[i][n] +
                          h_UU[l][m] * dhUU[i][n][k]) *
                             chris.LLL[n][l][m] +
                         h_UU[l][m] * h_UU[i][n] * dLLL;
        }
    }
}

/// Boundary right-hand side.  rhs: on entry the bulk right-hand side (rhs3,
/// without dissipation), on exit the boundary one.  N: covector along the
/// outward direction used as the normal (any length); r: radius of the 1/r
/// terms.  advec as for rhs3.
template <class data_t, class potential_t, class d2_t>
inline void cpbc_rhs3(Vars3<data_t> &rhs, const Vars3<data_t> &vars,
                      const Vars3<Tensor<1, data_t, 3>> &d1, const d2_t &d2,
                      const Vars3<data_t> &advec,
                      const Tensor<1, data_t, 3> &N, const double r,
                      const params_t &p, const cpbc_params_t &bp,
                      const potential_t &potential,
                      const Tensor<1, data_t, 3> *radial = nullptr,
                      const Tensor<2, data_t, 3> *psi0_background = nullptr,
                      Tensor<2, data_t, 3> *psi0_out = nullptr)
{
    using std::pow;
    using std::sqrt;
    const auto h_UU = inverse_sym3(vars.h);
    const auto chris = christoffel3(d1.h, h_UU);
    const double G = p.G_Newton;

    // unit normal of the physical metric gamma_ij = h_ij / chi, projector
    data_t N2 = 0.;
    FOR3D2(i, j) N2 += vars.chi * h_UU[i][j] * N[i] * N[j];
    const data_t one_over_N = 1. / sqrt(N2);
    Tensor<1, data_t, 3> s_lo, s_up;
    FOR3D1(i) s_lo[i] = N[i] * one_over_N;
    FOR3D1(i)
    {
        s_up[i] = 0.;
        FOR3D1(j) s_up[i] += vars.chi * h_UU[i][j] * s_lo[j];
    }
    Tensor<2, data_t, 3> q_lo, q_mix, q_up; // q_ij, q^i_j, q^ij
    FOR3D2(i, j)
    {
        q_lo[i][j] = vars.h[i][j] / vars.chi - s_lo[i] * s_lo[j];
        q_mix[i][j] = ((i == j) ? 1. : 0.) - s_up[i] * s_lo[j];
        q_up[i][j] = vars.chi * h_UU[i][j] - s_up[i] * s_up[j];
    }
    auto ds = [&](const Tensor<1, data_t, 3> &f1) {
        data_t out = 0.;
        FOR3D1(k) out += s_up[k] * f1[k];
        return out;
    };

    // --- Theta
    const data_t kappa1_times_lapse =
        p.covariantZ4 ? data_t(p.kappa1) : data_t(p.kappa1 * vars.lapse);
    const data_t rhs_Theta =
        advec.Theta -
        vars.lapse * (ds(d1.Theta) + bp.theta_falloff * vars.Theta / r) -
        0.5 * vars.Theta * kappa1_times_lapse * (4. + 2. * p.kappa2);
    const data_t W_Theta = (rhs.Theta - rhs_Theta) / vars.lapse;

    // --- K
    const data_t lapse_to_power = (p.lapse_power == 1.)
                                      ? vars.lapse
                                      : data_t(pow(vars.lapse, p.lapse_power));
    const data_t v_lapse = sqrt(p.lapse_coeff * lapse_to_power);
    const data_t Khat = vars.K - 2. * vars.Theta;
    Tensor<1, data_t, 3> dKhat;
    FOR3D1(i) dKhat[i] = d1.K[i] - 2. * d1.Theta[i];
    data_t lap_T = 0.; // q^ij D_i D_j lapse
    if (bp.lapse_tangential != 0.)
    {
        data_t dlapse_dot_dchi = 0.;
        FOR3D2(i, j) dlapse_dot_dchi += h_UU[i][j] * d1.lapse[i] * d1.chi[j];
        FOR3D2(k, l)
        {
            data_t covd2lapse = d2.lapse[k][l];
            FOR3D1(m) covd2lapse -= chris.ULL[m][k][l] * d1.lapse[m];
            covd2lapse += 0.5 *
                          (d1.lapse[k] * d1.chi[l] + d1.chi[k] * d1.lapse[l] -
                           vars.h[k][l] * dlapse_dot_dchi) /
                          vars.chi;
            lap_T += q_up[k][l] * covd2lapse;
        }
    }
    const data_t rhs_Khat = advec.K - 2. * advec.Theta -
                            v_lapse * (ds(dKhat) + Khat / r) -
                            bp.lapse_tangential * lap_T;
    const data_t rhs_K = rhs_Khat + 2. * rhs_Theta;

    // --- A_ij
    Tensor<2, data_t, 3> rhs_A;
    if (bp.sommerfeld_A)
    {
        FOR3D2(i, j)
        {
            rhs_A[i][j] = advec.A[i][j] - vars.lapse * vars.A[i][j] / r;
            FOR3D1(k) rhs_A[i][j] -= vars.lapse * s_up[k] * d1.A[i][j][k];
        }
    }
    else
    {
        // the momentum constraint, Z_i = h_ij (Gamma^j - Gamma~^j) / 2 and
        // its normal derivative
        const auto em_dummy_dV = [&]() {
            data_t dV;
            return emtensor3(dV, vars, d1, h_UU, potential);
        };
        const auto em = em_dummy_dV();
        Tensor<2, data_t, 3> A_UU;
        FOR3D2(i, j)
        {
            A_UU[i][j] = 0.;
            FOR3D2(k, l) A_UU[i][j] += h_UU[i][k] * h_UU[j][l] * vars.A[k][l];
        }
        Tensor<1, data_t, 3> Mom;
        FOR3D1(i)
        {
            Mom[i] = -(2. / 3.) * d1.K[i] - 8.0 * M_PI * G * em.Si[i];
            FOR3D2(j, k)
            {
                data_t covd_A = d1.A[i][j][k];
                FOR3D1(l)
                {
                    covd_A += -chris.ULL[l][i][k] * vars.A[l][j] -
                              chris.ULL[l][j][k] * vars.A[i][l];
                }
                Mom[i] += h_UU[j][k] *
                          (covd_A - 1.5 * vars.A[i][j] * d1.chi[k] / vars.chi);
            }
        }
        Tensor<2, data_t, 3> dchris;
        d_contracted_chris3(dchris, d1, d2, h_UU, chris);
        Tensor<1, data_t, 3> Z, dsZ, W;
        FOR3D1(i)
        {
            Z[i] = 0.;
            dsZ[i] = 0.;
            FOR3D1(j)
            {
                const data_t two_Zoc = vars.Gamma[j] - chris.contracted[j];
                Z[i] += 0.5 * vars.h[i][j] * two_Zoc;
                FOR3D1(k)
                {
                    dsZ[i] += 0.5 * s_up[k] *
                              (d1.h[i][j][k] * two_Zoc +
                               vars.h[i][j] * (d1.Gamma[j][k] - dchris[j][k]));
                }
            }
            W[i] = Mom[i] + d1.Theta[i] + dsZ[i] + bp.z_falloff * Z[i] / r -
                   bp.z_damping * kappa1_times_lapse / vars.lapse * Z[i];
        }
        data_t c_ss = W_Theta / 3.;
        FOR3D1(i) c_ss += W[i] * s_up[i];
        Tensor<1, data_t, 3> w;
        FOR3D1(i)
        {
            w[i] = 0.;
            FOR3D1(j) w[i] += W[j] * q_mix[j][i];
        }
        Tensor<2, data_t, 3> C;
        FOR3D2(i, j)
        {
            C[i][j] = bp.constraints *
                      (c_ss * (s_lo[i] * s_lo[j] - 0.5 * q_lo[i][j]) +
                       s_lo[i] * w[j] + w[i] * s_lo[j]);
        }

        // Psi_0: tangential trace-free part of
        // E_ij + s^k (D_k K_ij - D_(i K_j)k), E_ij the electric part of the
        // Weyl tensor, K_ij = (A_ij + h_ij K / 3) / chi
        if (bp.psi0 != 0.)
        {
            Tensor<2, data_t, 3> Kij;
            Tensor<3, data_t, 3> DK; // DK[i][j][k] = D_k K_ij
            FOR3D2(i, j)
            Kij[i][j] = (vars.A[i][j] + vars.h[i][j] * vars.K / 3.) / vars.chi;
            Tensor<1, data_t, 3> hd; // h^kl d_l chi
            FOR3D1(k)
            {
                hd[k] = 0.;
                FOR3D1(l) hd[k] += h_UU[k][l] * d1.chi[l];
            }
            Tensor<3, data_t, 3> chrisP; // physical Christoffel symbols
            FOR3D3(k, i, j)
            {
                chrisP[k][i][j] =
                    chris.ULL[k][i][j] -
                    0.5 / vars.chi *
                        (((k == i) ? 1. : 0.) * d1.chi[j] +
                         ((k == j) ? 1. : 0.) * d1.chi[i] -
                         vars.h[i][j] * hd[k]);
            }
            FOR3D3(i, j, k)
            {
                DK[i][j][k] =
                    (d1.A[i][j][k] + d1.h[i][j][k] * vars.K / 3. +
                     vars.h[i][j] * d1.K[k] / 3.) /
                        vars.chi -
                    Kij[i][j] * d1.chi[k] / vars.chi;
                FOR3D1(l)
                {
                    DK[i][j][k] += -chrisP[l][i][k] * Kij[l][j] -
                                   chrisP[l][j][k] * Kij[i][l];
                }
            }
            // Ricci tensor of the metric alone: connection functions and
            // their derivatives computed from h_ij, no Z terms
            Vars3<data_t> vars_m = vars;
            Vars3<Tensor<1, data_t, 3>> d1_m = d1;
            FOR3D1(i)
            {
                vars_m.Gamma[i] = chris.contracted[i];
                FOR3D1(k) d1_m.Gamma[i][k] = dchris[i][k];
            }
            Tensor<1, data_t, 3> Z0;
            FOR3D1(i) Z0[i] = 0.;
            Tensor<2, data_t, 3> ricci_LL;
            data_t ricci_scalar;
            ricci3(ricci_LL, ricci_scalar, vars_m, d1_m, d2, h_UU, chris, Z0);
            Tensor<2, data_t, 3> T;
            FOR3D2(i, j)
            {
                T[i][j] = ricci_LL[i][j] + vars.K * Kij[i][j] -
                          4.0 * M_PI * G * em.Sij[i][j];
                FOR3D2(k, l)
                T[i][j] -= Kij[i][k] * vars.chi * h_UU[k][l] * Kij[l][j];
                FOR3D1(k)
                {
                    T[i][j] += s_up[k] * (DK[i][j][k] -
                                          0.5 * (DK[k][j][i] + DK[k][i][j]));
                }
            }
            if (bp.background_mass != 0. && radial != nullptr)
            {
                // static tidal field of the central mass
                data_t R2 = 0.;
                FOR3D2(i, j)
                R2 += vars.chi * h_UU[i][j] * (*radial)[i] * (*radial)[j];
                // (*radial) = r d_i r in the coordinates: |.|^2 = r^2 chi,
                // unit covector = (*radial) / sqrt(R2), areal radius
                // R = r / sqrt(chi)
                const data_t areal = r / sqrt(vars.chi);
                const data_t coeff =
                    bp.background_mass / (areal * areal * areal);
                FOR3D2(i, j)
                T[i][j] -= coeff * (vars.h[i][j] / vars.chi -
                                    3. * (*radial)[i] * (*radial)[j] / R2);
            }
            data_t trT = 0.;
            FOR3D2(i, j) trT += q_up[i][j] * T[i][j];
            FOR3D2(i, j)
            {
                data_t PT = -0.5 * q_lo[i][j] * trT;
                FOR3D2(k, l) PT += q_mix[k][i] * q_mix[l][j] * T[k][l];
                C[i][j] += bp.psi0 * PT;
            }
        }
        // Freezing condition: the incoming fields (constraint fields and
        // Psi_0) keep the values they have in the initial data.  Those
        // vanish for exact stationary data up to the static tidal field
        // seen by a normal that is not radial, and up to the truncation
        // error of the one-sided boundary stencils, which would otherwise
        // act as a static source of constraint violation.
        FOR3D2(i, j)
        {
            if (psi0_out != nullptr)
                (*psi0_out)[i][j] = C[i][j];
            if (psi0_background != nullptr)
                C[i][j] -= (*psi0_background)[i][j];
        }
        FOR3D2(i, j)
        rhs_A[i][j] = rhs.A[i][j] - vars.lapse * vars.chi * C[i][j];
    }
    if (bp.debug_A_mix != 0)
    {
        // diagnostic hybrids: 1 = ss, sA parts from the plain outgoing
        // condition, 2 = tangential trace-free part from it
        Tensor<2, data_t, 3> S, D;
        FOR3D2(i, j)
        {
            S[i][j] = advec.A[i][j] - vars.lapse * vars.A[i][j] / r;
            FOR3D1(k) S[i][j] -= vars.lapse * s_up[k] * d1.A[i][j][k];
            D[i][j] = S[i][j] - rhs_A[i][j];
        }
        data_t trD = 0.;
        FOR3D2(i, j) trD += q_up[i][j] * D[i][j];
        FOR3D2(i, j)
        {
            data_t PT = -0.5 * q_lo[i][j] * trD; // tangential TF part of D
            FOR3D2(k, l) PT += q_mix[k][i] * q_mix[l][j] * D[k][l];
            data_t TFD = D[i][j];
            // (D is trace free up to tr(S), remove it with the normal part)
            if (bp.debug_A_mix == 2)
                rhs_A[i][j] += PT;
            else
                rhs_A[i][j] += TFD - PT;
        }
    }

    // --- Gamma^i and B^i
    const double mu = p.shift_Gamma_coeff;
    const data_t v_L = sqrt(4. * mu / (3. * vars.chi));
    const data_t v_T = sqrt(mu / vars.chi);
    Tensor<1, data_t, 3> Y; // d_s B^i + B^i / r
    data_t Ys = 0.;
    FOR3D1(i)
    {
        Y[i] = ds(d1.B[i]) + vars.B[i] / r;
        Ys += s_lo[i] * Y[i];
    }
    data_t driven = 0.;
    if (bp.shift_mode == 1)
    {
        driven = 4. * vars.lapse / (3. * vars.chi) * v_lapse /
                 (v_lapse + v_L) * (ds(dKhat) + Khat / r);
    }
    Tensor<1, data_t, 3> rhs_B, rhs_Gamma;
    FOR3D1(i)
    {
        data_t YT = 0.;
        FOR3D1(j) YT += q_mix[i][j] * Y[j];
        rhs_B[i] = p.shift_advec_coeff * advec.B[i] - v_L * s_up[i] * Ys -
                   v_T * YT - s_up[i] * driven;
        rhs_Gamma[i] = rhs_B[i] + p.eta * vars.B[i] -
                       p.shift_advec_coeff * (advec.B[i] - advec.Gamma[i]);
    }

    // --- scalar field momentum
    const data_t c = bp.matter_speed * vars.lapse;
    rhs.Pi = advec.Pi - c * (ds(d1.Pi) + vars.Pi / r);
    rhs.Pi_Im = advec.Pi_Im - c * (ds(d1.Pi_Im) + vars.Pi_Im / r);
#ifdef CARTOONTWIST_RSF
    rhs.rsf_Pi = advec.rsf_Pi - vars.lapse * (ds(d1.rsf_Pi) + vars.rsf_Pi / r);
#endif

    rhs.Theta = rhs_Theta;
    rhs.K = rhs_K;
    FOR3D2(i, j) rhs.A[i][j] = rhs_A[i][j];
    FOR3D1(i)
    {
        rhs.Gamma[i] = rhs_Gamma[i];
        rhs.B[i] = rhs_B[i];
    }
}

} // namespace CartoonTwist

#endif /* CPBOUNDARYRHS_HPP_ */
