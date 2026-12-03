/* GRChombo
 * Copyright 2012 The GRChombo collaboration.
 * Please refer to LICENSE in GRChombo's root directory.
 */

#ifndef CCZ4CARTOONTWIST_HPP_
#define CCZ4CARTOONTWIST_HPP_

// Chombo compute classes for the twist-compatible cartoon method.
// See Docs/CartoonTwist/README.md for the derivation and conventions.
//
// Each class loads the 2D grid data of one cell, takes x/y derivatives with
// the usual finite-difference stencils, lifts them to full 3D derivatives on
// the z = 0 plane with the generalised cartoon rules (CartoonTwistLift.hpp)
// and evaluates the ordinary 3D equations (CCZ4CartoonTwistCore.hpp).

#include "CCZ4RHS.hpp" // CCZ4_params_t
#include "CartoonTwistLift.hpp"
#include "Cell.hpp"
#include "Coordinates.hpp"
#include "FourthOrderDerivatives.hpp"
#include "MovingPunctureGauge.hpp"
#include "Tensor.hpp"
#include "UserVariables.hpp"
#include "simd.hpp"

namespace CartoonTwist
{

/// Build the core parameters from GRChombo's CCZ4 parameters
inline params_t
make_params(const CCZ4_params_t<MovingPunctureGauge::params_t> &a_ccz4,
            int a_formulation, double a_G_Newton)
{
    params_t p;
    p.kappa1 = a_ccz4.kappa1;
    p.kappa2 = a_ccz4.kappa2;
    p.kappa3 = a_ccz4.kappa3;
    p.covariantZ4 = a_ccz4.covariantZ4;
    p.formulation = a_formulation;
    p.lapse_advec_coeff = a_ccz4.lapse_advec_coeff;
    p.lapse_power = a_ccz4.lapse_power;
    p.lapse_coeff = a_ccz4.lapse_coeff;
    p.shift_Gamma_coeff = a_ccz4.shift_Gamma_coeff;
    p.shift_advec_coeff = a_ccz4.shift_advec_coeff;
    p.eta = a_ccz4.eta;
    p.G_Newton = a_G_Newton;
    return p;
}

/// Load one cell, take in-plane FD derivatives and lift them to 3D.
/// If advec is non-null, the full 3D advection beta^i d_i of every variable
/// is computed (upwinded in x, y; analytic in z).
template <class data_t, class deriv_t>
inline void load_and_lift(const Cell<data_t> &current_cell,
                          const deriv_t &deriv, const double m,
                          Vars3<data_t> &vars,
                          Vars3<Tensor<1, data_t, 3>> &d1,
                          Vars3<Tensor<2, data_t, 3>> &d2,
                          Vars3<data_t> *advec, double &y)
{
    constexpr int N = NUM_CCZ4_VARS;
    data_t v[N];
    current_cell.load_vars(v);

    Tensor<1, data_t> d1_2d[N];
    Tensor<2, data_t> d2_2d[N];
    FOR(dir)
    {
        deriv.diff1(d1_2d, current_cell, dir);
        deriv.diff2(d2_2d, current_cell, dir);
    }
    deriv.mixed_diff2(d2_2d, current_cell, 1, 0);

    data_t dx[N], dy[N], dxx[N], dxy[N], dyy[N];
    for (int i = 0; i < N; ++i)
    {
        dx[i] = d1_2d[i][0];
        dy[i] = d1_2d[i][1];
        dxx[i] = d2_2d[i][0][0];
        dxy[i] = d2_2d[i][0][1];
        dyy[i] = d2_2d[i][1][1];
    }

    Coordinates<data_t> coords(current_cell, deriv.m_dx);
    y = coords.y;
    lift(vars, d1, d2, v, dx, dy, dxx, dxy, dyy, y, m);

    if (advec)
    {
        data_t adv[N];
        for (int i = 0; i < N; ++i)
            adv[i] = 0.;
        deriv.add_advection(adv, current_cell, v[c_shift1], 0);
        deriv.add_advection(adv, current_cell, v[c_shift2], 1);
        add_z_advection(adv, v, v[c_shift3], y, m);
        pack(*advec, adv);
    }
}

} // namespace CartoonTwist

/// CCZ4 + complex scalar right-hand side with the twist-compatible cartoon
template <class potential_t, class deriv_t = FourthOrderDerivatives>
class CCZ4CartoonTwist
{
  public:
    CCZ4CartoonTwist(const CartoonTwist::params_t &a_params, double a_dx,
                     double a_sigma, const potential_t &a_potential,
                     double a_m_azimuthal)
        : m_params(a_params), m_deriv(a_dx), m_sigma(a_sigma),
          m_potential(a_potential), m_m(a_m_azimuthal)
    {
    }

    template <class data_t> void compute(Cell<data_t> current_cell) const
    {
        using namespace CartoonTwist;
        Vars3<data_t> vars, advec, rhs;
        Vars3<Tensor<1, data_t, 3>> d1;
        Vars3<Tensor<2, data_t, 3>> d2;
        double y;
        load_and_lift(current_cell, m_deriv, m_m, vars, d1, d2, &advec, y);

        rhs3(rhs, vars, d1, d2, advec, m_params, m_potential);

        data_t out[NUM_CCZ4_VARS];
        unpack(out, rhs);
        FOR(dir) { m_deriv.add_dissipation(out, current_cell, m_sigma, dir); }
        for (int i = 0; i < NUM_CCZ4_VARS; ++i)
            current_cell.store_vars(out[i], i);
    }

  protected:
    const CartoonTwist::params_t m_params;
    const deriv_t m_deriv;
    const double m_sigma;
    const potential_t m_potential;
    const double m_m;
};

/// Sets Gamma^i = h^{jk} Gamma^i_{jk} (full 3D, including the twist)
class GammaCartoonTwistCalculator
{
  public:
    GammaCartoonTwistCalculator(double a_dx, double a_m_azimuthal)
        : m_deriv(a_dx), m_m(a_m_azimuthal)
    {
    }

    template <class data_t> void compute(Cell<data_t> current_cell) const
    {
        using namespace CartoonTwist;
        Vars3<data_t> vars;
        Vars3<Tensor<1, data_t, 3>> d1;
        Vars3<Tensor<2, data_t, 3>> d2;
        double y;
        load_and_lift(current_cell, m_deriv, m_m, vars, d1, d2,
                      (Vars3<data_t> *)nullptr, y);
        const auto h_UU = inverse_sym3(vars.h);
        const auto chris = christoffel3(d1.h, h_UU);
        for (int i = 0; i < 3; ++i)
            current_cell.store_vars(chris.contracted[i], c_Gamma1 + i);
    }

  protected:
    const FourthOrderDerivatives m_deriv;
    const double m_m;
};

/// Enforces det h = 1 and tr A = 0 (3D)
class TraceARemovalTwist
{
  public:
    template <class data_t> void compute(Cell<data_t> current_cell) const
    {
        using namespace CartoonTwist;
        const int hc[6] = {c_h11, c_h12, c_h13, c_h22, c_h23, c_h33};
        const int Ac[6] = {c_A11, c_A12, c_A13, c_A22, c_A23, c_A33};
        const int ii[6] = {0, 0, 0, 1, 1, 2};
        const int jj[6] = {0, 1, 2, 1, 2, 2};
        Tensor<2, data_t, 3> h, A;
        for (int n = 0; n < 6; ++n)
        {
            h[ii[n]][jj[n]] = h[jj[n]][ii[n]] = current_cell.load_vars(hc[n]);
            A[ii[n]][jj[n]] = A[jj[n]][ii[n]] = current_cell.load_vars(Ac[n]);
        }
        const data_t deth = det_sym3(h);
        const data_t factor = pow(deth, -1. / 3.);
        FOR3D2(i, j) h[i][j] *= factor;
        const auto h_UU = inverse_sym3(h);
        make_trace_free3(A, h, h_UU);
        for (int n = 0; n < 6; ++n)
        {
            current_cell.store_vars(h[ii[n]][jj[n]], hc[n]);
            current_cell.store_vars(A[ii[n]][jj[n]], Ac[n]);
        }
    }
};

/// Diagnostics: Hamiltonian and momentum constraints, rho, Noether charge
/// density (with the 2 pi y sqrt(gamma) volume factor, so that a plain sum
/// times dx^2 gives Q) and |phi|.  Writes to the diagnostic variables
/// c_Ham, c_Mom1..3, c_rho, c_N, c_mod_phi (and, if
/// CARTOONTWIST_PHASE_DIAGNOSTIC is defined, c_phiw_Re/Im = phi |phi| times
/// the volume factor, whose sum gives the phase of the star).
template <class potential_t, class deriv_t = FourthOrderDerivatives>
class ConstraintsCartoonTwist
{
  public:
    ConstraintsCartoonTwist(const CartoonTwist::params_t &a_params,
                            double a_dx, const potential_t &a_potential,
                            double a_m_azimuthal)
        : m_params(a_params), m_deriv(a_dx), m_potential(a_potential),
          m_m(a_m_azimuthal)
    {
    }

    template <class data_t> void compute(Cell<data_t> current_cell) const
    {
        using namespace CartoonTwist;
        Vars3<data_t> vars;
        Vars3<Tensor<1, data_t, 3>> d1;
        Vars3<Tensor<2, data_t, 3>> d2;
        double y;
        load_and_lift(current_cell, m_deriv, m_m, vars, d1, d2,
                      (Vars3<data_t> *)nullptr, y);
        data_t Ham;
        Tensor<1, data_t, 3> Mom;
        emtensor3_t<data_t> em;
        constraints3(Ham, Mom, em, vars, d1, d2, m_params, m_potential);

        const data_t sqrt_gamma = pow(vars.chi, -1.5);
        const data_t N = sqrt_gamma *
                         (vars.phi_Im * vars.Pi - vars.phi * vars.Pi_Im) *
                         2. * M_PI * y;
        const data_t mod_phi =
            sqrt(vars.phi * vars.phi + vars.phi_Im * vars.phi_Im);

        current_cell.store_vars(Ham, c_Ham);
        current_cell.store_vars(Mom[0], c_Mom1);
        current_cell.store_vars(Mom[1], c_Mom2);
        current_cell.store_vars(Mom[2], c_Mom3);
        current_cell.store_vars(em.rho, c_rho);
        current_cell.store_vars(N, c_N);
        current_cell.store_vars(mod_phi, c_mod_phi);
#ifdef CARTOONTWIST_PHASE_DIAGNOSTIC
        const data_t w = mod_phi * sqrt_gamma * 2. * M_PI * y;
        current_cell.store_vars(vars.phi * w, c_phiw_Re);
        current_cell.store_vars(vars.phi_Im * w, c_phiw_Im);
#endif
    }

  protected:
    const CartoonTwist::params_t m_params;
    const deriv_t m_deriv;
    const potential_t m_potential;
    const double m_m;
};

#endif /* CCZ4CARTOONTWIST_HPP_ */
