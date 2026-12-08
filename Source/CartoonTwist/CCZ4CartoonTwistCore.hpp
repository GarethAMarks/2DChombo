/* GRChombo
 * Copyright 2012 The GRChombo collaboration.
 * Please refer to LICENSE in GRChombo's root directory.
 */

#ifndef CCZ4CARTOONTWISTCORE_HPP_
#define CCZ4CARTOONTWISTCORE_HPP_

// Point-wise 3D CCZ4 + complex scalar field right-hand side.
//
// This is a dimension-3 transcription of GRChombo's CCZ4RHS::rhs_equation,
// CCZ4Geometry::compute_ricci_Z, MovingPunctureGauge::rhs_gauge,
// MatterCCZ4RHS::add_emtensor_rhs and ComplexScalarField (with the 2DChombo
// potential convention V(|phi|^2)).  It acts on full 3D values and full 3D
// derivatives, which the twist-compatible cartoon supplies on the z = 0 plane
// (CartoonTwistLift.hpp).  It is independent of Chombo so that it can be
// unit-tested against GRChombo's own 3D classes
// (Tests/CartoonTwistTest).

#include "Tensor.hpp"
#include <cmath>

// The Ricci tensor and the right-hand side are forced inline into the
// compute classes (the compiler does not do it on its own for functions of
// this size, and they are called once per grid point).
#if defined(__GNUC__)
#define CARTOONTWIST_INLINE inline __attribute__((always_inline))
#else
#define CARTOONTWIST_INLINE inline
#endif

namespace CartoonTwist
{

/// All evolution variables as 3D objects.  T is data_t for values,
/// Tensor<1, data_t, 3> for first and Tensor<2, data_t, 3> for second
/// derivatives (last index/indices = derivative direction).
template <class T> struct Vars3
{
    T chi;
    Tensor<2, T, 3> h;
    T K;
    Tensor<2, T, 3> A;
    T Theta;
    Tensor<1, T, 3> Gamma;
    T lapse;
    Tensor<1, T, 3> shift;
    Tensor<1, T, 3> B;
    T phi, phi_Im, Pi, Pi_Im;
#ifdef CARTOONTWIST_RSF
    T rsf, rsf_Pi; // massless real scalar field (CARTOONTWIST_RSF)
#endif
};

/// The variables whose second derivatives enter the equations (as in
/// GRChombo's Diff2Vars): chi, h, lapse, shift and the scalar field.  The
/// right-hand side and the constraints only read these members of their d2
/// argument, so they accept either this struct or a full Vars3.
template <class T> struct Diff2Vars3
{
    T chi;
    Tensor<2, T, 3> h;
    T lapse;
    Tensor<1, T, 3> shift;
    T phi, phi_Im;
#ifdef CARTOONTWIST_RSF
    T rsf;
#endif
};

/// Call f(a_member, b_member) for every scalar slot of two Vars3 objects
template <class A, class B, class F>
inline void zip(Vars3<A> &a, const Vars3<B> &b, F f)
{
    f(a.chi, b.chi);
    f(a.K, b.K);
    f(a.Theta, b.Theta);
    f(a.lapse, b.lapse);
    for (int i = 0; i < 3; ++i)
    {
        for (int j = 0; j < 3; ++j)
        {
            f(a.h[i][j], b.h[i][j]);
            f(a.A[i][j], b.A[i][j]);
        }
        f(a.Gamma[i], b.Gamma[i]);
        f(a.shift[i], b.shift[i]);
        f(a.B[i], b.B[i]);
    }
    f(a.phi, b.phi);
    f(a.phi_Im, b.phi_Im);
    f(a.Pi, b.Pi);
    f(a.Pi_Im, b.Pi_Im);
#ifdef CARTOONTWIST_RSF
    f(a.rsf, b.rsf);
    f(a.rsf_Pi, b.rsf_Pi);
#endif
}

template <class data_t>
inline void set_component(Vars3<Tensor<1, data_t, 3>> &d,
                          const Vars3<data_t> &src, int k)
{
    zip(d, src, [k](Tensor<1, data_t, 3> &out, const data_t &in) {
        out[k] = in;
    });
}

template <class data_t>
inline void set_component(Vars3<Tensor<2, data_t, 3>> &d,
                          const Vars3<data_t> &src, int k, int l)
{
    zip(d, src, [k, l](Tensor<2, data_t, 3> &out, const data_t &in) {
        out[k][l] = in;
    });
}

struct params_t
{
    // CCZ4
    double kappa1 = 0.1;
    double kappa2 = 0.;
    double kappa3 = 1.;
    bool covariantZ4 = true;
    int formulation = 0; // 0 = CCZ4, 1 = BSSN
    double cosmological_constant = 0.;
    // moving puncture gauge
    double lapse_advec_coeff = 0.;
    double lapse_power = 1.;
    double lapse_coeff = 2.;
    double shift_Gamma_coeff = 0.75;
    double shift_advec_coeff = 0.;
    double eta = 1.;
    // matter
    double G_Newton = 1.;
};

template <class data_t> struct emtensor3_t
{
    Tensor<2, data_t, 3> Sij;
    Tensor<1, data_t, 3> Si;
    data_t S;
    data_t rho;
};

template <class data_t> struct chris3_t
{
    Tensor<3, data_t, 3> LLL;
    Tensor<3, data_t, 3> ULL;
    Tensor<1, data_t, 3> contracted;
};

#define FOR3D1(i) for (int i = 0; i < 3; ++i)
#define FOR3D2(i, j) FOR3D1(i) FOR3D1(j)
#define FOR3D3(i, j, k) FOR3D2(i, j) FOR3D1(k)
#define FOR3D4(i, j, k, l) FOR3D2(i, j) FOR3D2(k, l)

template <class data_t>
inline data_t det_sym3(const Tensor<2, data_t, 3> &h)
{
    return h[0][0] * (h[1][1] * h[2][2] - h[1][2] * h[2][1]) -
           h[0][1] * (h[2][2] * h[1][0] - h[1][2] * h[2][0]) +
           h[0][2] * (h[1][0] * h[2][1] - h[1][1] * h[2][0]);
}

/// true if a < b (false for NaN); overloaded for vector types in
/// CCZ4CartoonTwist.hpp
inline bool all_below(const double &a, const double b) { return a < b; }

/// d^(-1/3), for the enforcement of det h = 1.  pow is a scalar library call
/// for every grid point, and the enforcement runs several times per
/// Runge-Kutta step on all cells, where det h differs from 1 only by the
/// error of one substep.  Near 1, Newton's iteration x -> x (4 - d x^3) / 3
/// from x = 1 is used instead: its error e obeys e -> 2 e^2, so from
/// |d - 1| < 0.1 (e < 0.036) four iterations reach 1e-18, i.e. the result is
/// correct to rounding (it can differ from pow in the last bit).  Other
/// values (and NaN) go to pow.
template <class data_t> inline data_t inverse_cbrt(const data_t &d)
{
    using std::abs;
    using std::pow;
    if (!all_below(data_t(abs(d - 1.)), 0.1))
        return pow(d, -1. / 3.);
    data_t x = 1.;
    for (int iter = 0; iter < 4; ++iter)
        x = x * (4. - d * x * x * x) * (1. / 3.);
    return x;
}

template <class data_t>
inline Tensor<2, data_t, 3> inverse_sym3(const Tensor<2, data_t, 3> &h)
{
    const data_t one_over_det = 1. / det_sym3(h);
    Tensor<2, data_t, 3> hu;
    hu[0][0] = (h[1][1] * h[2][2] - h[1][2] * h[1][2]) * one_over_det;
    hu[0][1] = (h[0][2] * h[1][2] - h[0][1] * h[2][2]) * one_over_det;
    hu[0][2] = (h[0][1] * h[1][2] - h[0][2] * h[1][1]) * one_over_det;
    hu[1][1] = (h[0][0] * h[2][2] - h[0][2] * h[0][2]) * one_over_det;
    hu[1][2] = (h[0][1] * h[0][2] - h[0][0] * h[1][2]) * one_over_det;
    hu[2][2] = (h[0][0] * h[1][1] - h[0][1] * h[0][1]) * one_over_det;
    hu[1][0] = hu[0][1];
    hu[2][0] = hu[0][2];
    hu[2][1] = hu[1][2];
    return hu;
}

template <class data_t>
inline chris3_t<data_t>
christoffel3(const Tensor<2, Tensor<1, data_t, 3>, 3> &d1h,
             const Tensor<2, data_t, 3> &h_UU)
{
    chris3_t<data_t> out;
    FOR3D3(i, j, k)
    {
        out.LLL[i][j][k] =
            0.5 * (d1h[j][i][k] + d1h[k][i][j] - d1h[j][k][i]);
    }
    FOR3D3(i, j, k)
    {
        out.ULL[i][j][k] = 0.;
        FOR3D1(l) { out.ULL[i][j][k] += h_UU[i][l] * out.LLL[l][j][k]; }
    }
    FOR3D1(i)
    {
        out.contracted[i] = 0.;
        FOR3D2(j, k) { out.contracted[i] += h_UU[j][k] * out.ULL[i][j][k]; }
    }
    return out;
}

template <class data_t>
inline data_t trace3(const Tensor<2, data_t, 3> &T,
                     const Tensor<2, data_t, 3> &h_UU)
{
    data_t tr = 0.;
    FOR3D2(i, j) tr += h_UU[i][j] * T[i][j];
    return tr;
}

template <class data_t>
inline void make_trace_free3(Tensor<2, data_t, 3> &T,
                             const Tensor<2, data_t, 3> &h,
                             const Tensor<2, data_t, 3> &h_UU)
{
    const data_t tr = trace3(T, h_UU);
    FOR3D2(i, j) T[i][j] -= h[i][j] * tr / 3.;
}

/// Ricci tensor (and scalar) of the physical metric, with the CCZ4 Z terms;
/// transcription of CCZ4Geometry::compute_ricci_Z for GR_SPACEDIM = 3.
template <class data_t, class d2_t>
CARTOONTWIST_INLINE void ricci3(Tensor<2, data_t, 3> &ricci_LL,
                                data_t &ricci_scalar,
                                const Vars3<data_t> &vars,
                   const Vars3<Tensor<1, data_t, 3>> &d1, const d2_t &d2,
                   const Tensor<2, data_t, 3> &h_UU,
                   const chris3_t<data_t> &chris,
                   const Tensor<1, data_t, 3> &Z_over_chi)
{
    const double D = 3.;
    Tensor<2, data_t, 3> covdtilde2chi;
    FOR3D2(k, l)
    {
        covdtilde2chi[k][l] = d2.chi[k][l];
        FOR3D1(m) covdtilde2chi[k][l] -= chris.ULL[m][k][l] * d1.chi[m];
    }
    Tensor<3, data_t, 3> chris_LLU;
    FOR3D3(i, j, k) chris_LLU[i][j][k] = 0.;
    data_t boxtildechi = 0.;
    data_t dchi_dot_dchi = 0.;
    FOR3D2(i, j)
    {
        boxtildechi += covdtilde2chi[i][j] * h_UU[i][j];
        dchi_dot_dchi += d1.chi[i] * d1.chi[j] * h_UU[i][j];
        FOR3D2(k, l) chris_LLU[i][j][k] += h_UU[k][l] * chris.LLL[i][j][l];
    }
    FOR3D2(i, j)
    {
        data_t ricci_hat = 0.;
        FOR3D1(k)
        {
            ricci_hat += 0.5 * (vars.h[k][i] * d1.Gamma[k][j] +
                                vars.h[k][j] * d1.Gamma[k][i]);
            ricci_hat += 0.5 * vars.Gamma[k] * d1.h[i][j][k];
            FOR3D1(l)
            {
                ricci_hat += -0.5 * h_UU[k][l] * d2.h[i][j][k][l] +
                             (chris.ULL[k][l][i] * chris_LLU[j][k][l] +
                              chris.ULL[k][l][j] * chris_LLU[i][k][l] +
                              chris.ULL[k][i][l] * chris_LLU[k][j][l]);
            }
        }
        const data_t ricci_chi =
            0.5 * ((D - 2.) * covdtilde2chi[i][j] +
                   vars.h[i][j] * boxtildechi -
                   ((D - 2.) * d1.chi[i] * d1.chi[j] +
                    D * vars.h[i][j] * dchi_dot_dchi) /
                       (2. * vars.chi));
        data_t z_terms = 0.;
        FOR3D1(k)
        {
            z_terms += Z_over_chi[k] *
                       (vars.h[i][k] * d1.chi[j] + vars.h[j][k] * d1.chi[i] -
                        vars.h[i][j] * d1.chi[k]);
        }
        ricci_LL[i][j] = (ricci_chi + vars.chi * ricci_hat + z_terms) / vars.chi;
    }
    ricci_scalar = vars.chi * trace3(ricci_LL, h_UU);
}

/// Stress-energy of the complex scalar field (GRChombo conventions,
/// rho = (|Pi|^2 + |D phi|^2 + V)/2) and the potential derivative.
template <class data_t, class potential_t>
inline emtensor3_t<data_t>
emtensor3(data_t &dVdmod_phi_sq, const Vars3<data_t> &vars,
          const Vars3<Tensor<1, data_t, 3>> &d1,
          const Tensor<2, data_t, 3> &h_UU, const potential_t &potential)
{
    emtensor3_t<data_t> out;
    data_t V = 0.;
    dVdmod_phi_sq = 0.;
    potential.compute_potential(V, dVdmod_phi_sq, vars);

    const data_t mod_Pi_sq = vars.Pi * vars.Pi + vars.Pi_Im * vars.Pi_Im;
    data_t mod_dphi_sq = 0.;
    FOR3D2(i, j)
    {
        mod_dphi_sq += vars.chi * h_UU[i][j] *
                       (d1.phi[i] * d1.phi[j] + d1.phi_Im[i] * d1.phi_Im[j]);
    }
    FOR3D2(i, j)
    {
        out.Sij[i][j] = d1.phi[i] * d1.phi[j] + d1.phi_Im[i] * d1.phi_Im[j] -
                        0.5 * vars.h[i][j] * (mod_dphi_sq - mod_Pi_sq) /
                            vars.chi -
                        0.5 * vars.h[i][j] * V / vars.chi;
    }
    FOR3D1(i) out.Si[i] = vars.Pi * d1.phi[i] + vars.Pi_Im * d1.phi_Im[i];
    out.rho = 0.5 * (mod_Pi_sq + mod_dphi_sq) + 0.5 * V;
#ifdef CARTOONTWIST_RSF
    // massless real scalar field (GRChombo ScalarField with V = 0)
    data_t drsf_sq = 0.;
    FOR3D2(i, j) drsf_sq += vars.chi * h_UU[i][j] * d1.rsf[i] * d1.rsf[j];
    FOR3D2(i, j)
    {
        out.Sij[i][j] += d1.rsf[i] * d1.rsf[j] -
                         0.5 * vars.h[i][j] *
                             (drsf_sq - vars.rsf_Pi * vars.rsf_Pi) / vars.chi;
    }
    FOR3D1(i) out.Si[i] += vars.rsf_Pi * d1.rsf[i];
    out.rho += 0.5 * (vars.rsf_Pi * vars.rsf_Pi + drsf_sq);
#endif
    out.S = vars.chi * trace3(out.Sij, h_UU);
    return out;
}

/// Full 3D right-hand side: CCZ4 + moving-puncture gauge + complex scalar.
/// advec must hold beta^i d_i of every variable (all three directions).
template <class data_t, class potential_t, class d2_t>
CARTOONTWIST_INLINE void rhs3(Vars3<data_t> &rhs, const Vars3<data_t> &vars,
                 const Vars3<Tensor<1, data_t, 3>> &d1, const d2_t &d2,
                 const Vars3<data_t> &advec, const params_t &p,
                 const potential_t &potential)
{
    const double D = 3.;
    const auto h_UU = inverse_sym3(vars.h);
    const auto chris = christoffel3(d1.h, h_UU);

    Tensor<1, data_t, 3> Z_over_chi, Z;
    FOR3D1(i)
    {
        Z_over_chi[i] =
            (p.formulation == 1) ? data_t(0.)
                                 : data_t(0.5 * (vars.Gamma[i] -
                                                 chris.contracted[i]));
        Z[i] = vars.chi * Z_over_chi[i];
    }

    Tensor<2, data_t, 3> ricci_LL;
    data_t ricci_scalar;
    ricci3(ricci_LL, ricci_scalar, vars, d1, d2, h_UU, chris, Z_over_chi);

    data_t divshift = 0.;
    FOR3D1(i) divshift += d1.shift[i][i];
    data_t Z_dot_d1lapse = 0.;
    FOR3D1(i) Z_dot_d1lapse += Z[i] * d1.lapse[i];
    data_t dlapse_dot_dchi = 0.;
    FOR3D2(i, j) dlapse_dot_dchi += h_UU[i][j] * d1.lapse[i] * d1.chi[j];

    Tensor<2, data_t, 3> covd2lapse;
    FOR3D2(k, l)
    {
        data_t covdtilde2lapse = d2.lapse[k][l];
        FOR3D1(m) covdtilde2lapse -= chris.ULL[m][k][l] * d1.lapse[m];
        covd2lapse[k][l] =
            vars.chi * covdtilde2lapse +
            0.5 * (d1.lapse[k] * d1.chi[l] + d1.chi[k] * d1.lapse[l] -
                   vars.h[k][l] * dlapse_dot_dchi);
    }

    data_t tr_covd2lapse = -(D / 2.0) * dlapse_dot_dchi;
    FOR3D1(i)
    {
        tr_covd2lapse -= vars.chi * chris.contracted[i] * d1.lapse[i];
        FOR3D1(j)
        {
            tr_covd2lapse += h_UU[i][j] * (vars.chi * d2.lapse[i][j] +
                                           d1.lapse[i] * d1.chi[j]);
        }
    }

    Tensor<2, data_t, 3> A_UU;
    FOR3D2(i, j)
    {
        A_UU[i][j] = 0.;
        FOR3D2(k, l) A_UU[i][j] += h_UU[i][k] * h_UU[j][l] * vars.A[k][l];
    }
    data_t tr_A2 = 0.;
    FOR3D2(i, j) tr_A2 += vars.A[i][j] * A_UU[i][j];

    rhs.chi = advec.chi + (2.0 / D) * vars.chi * (vars.lapse * vars.K - divshift);
    FOR3D2(i, j)
    {
        rhs.h[i][j] = advec.h[i][j] - 2.0 * vars.lapse * vars.A[i][j] -
                      (2.0 / D) * vars.h[i][j] * divshift;
        FOR3D1(k)
        {
            rhs.h[i][j] +=
                vars.h[k][i] * d1.shift[k][j] + vars.h[k][j] * d1.shift[k][i];
        }
    }

    Tensor<2, data_t, 3> Adot_TF;
    FOR3D2(i, j)
    {
        Adot_TF[i][j] = -covd2lapse[i][j] + vars.chi * vars.lapse * ricci_LL[i][j];
    }
    make_trace_free3(Adot_TF, vars.h, h_UU);

    FOR3D2(i, j)
    {
        rhs.A[i][j] = advec.A[i][j] + Adot_TF[i][j] +
                      vars.A[i][j] * (vars.lapse * (vars.K - 2 * vars.Theta) -
                                      (2.0 / D) * divshift);
        FOR3D1(k)
        {
            rhs.A[i][j] +=
                vars.A[k][i] * d1.shift[k][j] + vars.A[k][j] * d1.shift[k][i];
            FOR3D1(l)
            {
                rhs.A[i][j] -=
                    2 * vars.lapse * h_UU[k][l] * vars.A[i][k] * vars.A[l][j];
            }
        }
    }

    const data_t kappa1_times_lapse =
        p.covariantZ4 ? data_t(p.kappa1) : data_t(p.kappa1 * vars.lapse);

    if (p.formulation == 1)
    {
        rhs.Theta = 0.;
        rhs.K = advec.K + vars.lapse * (tr_A2 + vars.K * vars.K / D) -
                tr_covd2lapse;
        rhs.K += -2 * vars.lapse * p.cosmological_constant / (D - 1.);
    }
    else
    {
        rhs.Theta = advec.Theta +
                    0.5 * vars.lapse *
                        (ricci_scalar - tr_A2 +
                         ((D - 1.0) / D) * vars.K * vars.K -
                         2 * vars.Theta * vars.K) -
                    0.5 * vars.Theta * kappa1_times_lapse *
                        ((D + 1) + p.kappa2 * (D - 1)) -
                    Z_dot_d1lapse;
        rhs.Theta += -vars.lapse * p.cosmological_constant;
        rhs.K = advec.K +
                vars.lapse * (ricci_scalar + vars.K * (vars.K - 2 * vars.Theta)) -
                kappa1_times_lapse * D * (1 + p.kappa2) * vars.Theta -
                tr_covd2lapse;
        rhs.K += -2 * vars.lapse * D / (D - 1.) * p.cosmological_constant;
    }

    FOR3D1(i)
    {
        data_t Gammadot =
            (2.0 / D) * (divshift * (chris.contracted[i] +
                                     2 * p.kappa3 * Z_over_chi[i]) -
                         2 * vars.lapse * vars.K * Z_over_chi[i]) -
            2 * kappa1_times_lapse * Z_over_chi[i];
        FOR3D1(j)
        {
            Gammadot +=
                2 * h_UU[i][j] *
                    (vars.lapse * d1.Theta[j] - vars.Theta * d1.lapse[j]) -
                2 * A_UU[i][j] * d1.lapse[j] -
                vars.lapse * ((2 * (D - 1.0) / D) * h_UU[i][j] * d1.K[j] +
                              D * A_UU[i][j] * d1.chi[j] / vars.chi) -
                (chris.contracted[j] + 2 * p.kappa3 * Z_over_chi[j]) *
                    d1.shift[i][j];
            FOR3D1(k)
            {
                Gammadot += 2 * vars.lapse * chris.ULL[i][j][k] * A_UU[j][k] +
                            h_UU[j][k] * d2.shift[i][j][k] +
                            ((D - 2.0) / D) * h_UU[i][j] * d2.shift[k][j][k];
            }
        }
        rhs.Gamma[i] = advec.Gamma[i] + Gammadot;
    }

    // moving puncture gauge (MovingPunctureGauge::rhs_gauge)
    using std::pow;
    // (pow is a scalar library call per grid point; 1+log slicing has
    // lapse_power = 1, for which pow returns its argument exactly)
    const data_t lapse_to_power = (p.lapse_power == 1.)
                                      ? vars.lapse
                                      : data_t(pow(vars.lapse, p.lapse_power));
    rhs.lapse = p.lapse_advec_coeff * advec.lapse -
                p.lapse_coeff * lapse_to_power * (vars.K - 2. * vars.Theta);
    FOR3D1(i)
    {
        rhs.shift[i] = p.shift_advec_coeff * advec.shift[i] +
                       p.shift_Gamma_coeff * vars.B[i];
        rhs.B[i] = p.shift_advec_coeff * advec.B[i] -
                   p.shift_advec_coeff * advec.Gamma[i] + rhs.Gamma[i] -
                   p.eta * vars.B[i];
    }

    // matter sources (MatterCCZ4RHS::add_emtensor_rhs)
    data_t dVdmod_phi_sq;
    const auto em = emtensor3(dVdmod_phi_sq, vars, d1, h_UU, potential);
    const double G = p.G_Newton;
    if (p.formulation == 1)
    {
        rhs.K += 4.0 * M_PI * G * vars.lapse * (em.S + em.rho);
    }
    else
    {
        rhs.K += 4.0 * M_PI * G * vars.lapse * (em.S - 3 * em.rho);
        rhs.Theta += -8.0 * M_PI * G * vars.lapse * em.rho;
    }
    Tensor<2, data_t, 3> Sij_TF = em.Sij;
    make_trace_free3(Sij_TF, vars.h, h_UU);
    FOR3D2(i, j)
    {
        rhs.A[i][j] += -8.0 * M_PI * G * vars.chi * vars.lapse * Sij_TF[i][j];
    }
    FOR3D1(i)
    {
        data_t mt = 0.;
        FOR3D1(j) mt += -16.0 * M_PI * G * vars.lapse * h_UU[i][j] * em.Si[j];
        rhs.Gamma[i] += mt;
        rhs.B[i] += mt;
    }

    // complex scalar field (ComplexScalarField::add_matter_rhs)
    rhs.phi = advec.phi - vars.lapse * vars.Pi;
    rhs.phi_Im = advec.phi_Im - vars.lapse * vars.Pi_Im;
    rhs.Pi = advec.Pi + vars.lapse * vars.Pi * vars.K;
    rhs.Pi_Im = advec.Pi_Im + vars.lapse * vars.Pi_Im * vars.K;
    FOR3D1(k)
    {
        rhs.Pi += vars.lapse * vars.chi * chris.contracted[k] * d1.phi[k];
        rhs.Pi_Im += vars.lapse * vars.chi * chris.contracted[k] * d1.phi_Im[k];
    }
    FOR3D2(k, l)
    {
        rhs.Pi += h_UU[k][l] * (-vars.chi * d1.lapse[k] * d1.phi[l] +
                                vars.lapse * (0.5 * d1.chi[k] * d1.phi[l] -
                                              vars.chi * d2.phi[k][l]));
        rhs.Pi_Im +=
            h_UU[k][l] * (-vars.chi * d1.lapse[k] * d1.phi_Im[l] +
                          vars.lapse * (0.5 * d1.chi[k] * d1.phi_Im[l] -
                                        vars.chi * d2.phi_Im[k][l]));
    }
    rhs.Pi += vars.lapse * dVdmod_phi_sq * vars.phi;
    rhs.Pi_Im += vars.lapse * dVdmod_phi_sq * vars.phi_Im;
#ifdef CARTOONTWIST_RSF
    // massless real scalar field (ScalarField::add_matter_rhs, V = 0)
    rhs.rsf = advec.rsf - vars.lapse * vars.rsf_Pi;
    rhs.rsf_Pi = advec.rsf_Pi + vars.lapse * vars.rsf_Pi * vars.K;
    FOR3D1(k)
    rhs.rsf_Pi += vars.lapse * vars.chi * chris.contracted[k] * d1.rsf[k];
    FOR3D2(k, l)
    {
        rhs.rsf_Pi += h_UU[k][l] * (-vars.chi * d1.lapse[k] * d1.rsf[l] +
                                    vars.lapse * (0.5 * d1.chi[k] * d1.rsf[l] -
                                                  vars.chi * d2.rsf[k][l]));
    }
#endif
}

/// Hamiltonian and momentum constraints (GRChombo NewMatterConstraints
/// conventions: Ham = R + 2/3 K^2 - A_ij A^ij - 16 pi G rho,
/// Mom_i = D^j A_ij - 2/3 d_i K - 3/2 A_ij d^j chi / chi - 8 pi G S_i;
/// Theta is not included, as in GRChombo).
template <class data_t, class potential_t, class d2_t>
inline void constraints3(data_t &Ham, Tensor<1, data_t, 3> &Mom,
                         emtensor3_t<data_t> &em, const Vars3<data_t> &vars,
                         const Vars3<Tensor<1, data_t, 3>> &d1, const d2_t &d2,
                         const params_t &p, const potential_t &potential)
{
    const auto h_UU = inverse_sym3(vars.h);
    const auto chris = christoffel3(d1.h, h_UU);
    Tensor<1, data_t, 3> Z0;
    FOR3D1(i) Z0[i] = 0.;
    Tensor<2, data_t, 3> ricci_LL;
    data_t ricci_scalar;
    // Ricci built with the evolved Gamma^i and no Z terms (as in GRChombo)
    ricci3(ricci_LL, ricci_scalar, vars, d1, d2, h_UU, chris, Z0);

    Tensor<2, data_t, 3> A_UU;
    FOR3D2(i, j)
    {
        A_UU[i][j] = 0.;
        FOR3D2(k, l) A_UU[i][j] += h_UU[i][k] * h_UU[j][l] * vars.A[k][l];
    }
    data_t tr_A2 = 0.;
    FOR3D2(i, j) tr_A2 += vars.A[i][j] * A_UU[i][j];

    Ham = ricci_scalar + vars.K * vars.K * 2. / 3. - tr_A2;

    // covariant derivative of A (conformal connection)
    Tensor<3, data_t, 3> covd_A; // covd_A[i][j][k] = tilde D_k A_ij
    FOR3D3(i, j, k)
    {
        covd_A[i][j][k] = d1.A[i][j][k];
        FOR3D1(l)
        {
            covd_A[i][j][k] += -chris.ULL[l][i][k] * vars.A[l][j] -
                               chris.ULL[l][j][k] * vars.A[i][l];
        }
    }
    FOR3D1(i)
    {
        Mom[i] = -(2. / 3.) * d1.K[i];
        FOR3D2(j, k)
        {
            Mom[i] += h_UU[j][k] * (covd_A[i][j][k] -
                                    1.5 * vars.A[i][j] * d1.chi[k] / vars.chi);
        }
    }

    data_t dV;
    em = emtensor3(dV, vars, d1, h_UU, potential);
    Ham += -16.0 * M_PI * p.G_Newton * em.rho;
    FOR3D1(i) Mom[i] += -8.0 * M_PI * p.G_Newton * em.Si[i];
}

} // namespace CartoonTwist

#endif /* CCZ4CARTOONTWISTCORE_HPP_ */
