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
#include "CPBoundaryRHS.hpp"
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

/// In-plane finite differences of all grid variables at one cell: first
/// derivatives dx, dy; second derivatives dxx, dxy, dyy of the variables
/// listed in diff2_vars (the other entries are not set); if adv is given,
/// the upwinded advection shift^x d_x + shift^y d_y is added to it; if diss
/// is given, the Kreiss-Oliger dissipation of both directions (without the
/// factor sigma) is added to it.
/// This version works for any derivative class with GRChombo's interface.
template <class data_t, class deriv_t, int N>
ALWAYS_INLINE void
in_plane_stencils(const Cell<data_t> &current_cell, const deriv_t &deriv,
                  const data_t (&v)[N], data_t (&dx)[N], data_t (&dy)[N],
                  data_t (&dxx)[N], data_t (&dxy)[N], data_t (&dyy)[N],
                  data_t (*adv)[N], data_t (*diss)[N])
{
    const auto &ptrs = current_cell.get_box_pointers();
    const int idx = current_cell.get_in_index();
    const int sx = ptrs.m_in_stride[0];
    const int sy = ptrs.m_in_stride[1];
    for (int i = 0; i < N; ++i)
    {
        dx[i] = deriv.template diff1<data_t>(ptrs.m_in_ptr[i], idx, sx);
        dy[i] = deriv.template diff1<data_t>(ptrs.m_in_ptr[i], idx, sy);
    }
    for (const int i : diff2_vars)
    {
        dxx[i] = deriv.template diff2<data_t>(ptrs.m_in_ptr[i], idx, sx);
        dyy[i] = deriv.template diff2<data_t>(ptrs.m_in_ptr[i], idx, sy);
        dxy[i] =
            deriv.template mixed_diff2<data_t>(ptrs.m_in_ptr[i], idx, sy, sx);
    }
    if (adv)
    {
        deriv.add_advection(*adv, current_cell, v[c_shift1], 0);
        deriv.add_advection(*adv, current_cell, v[c_shift2], 1);
    }
    if (diss)
    {
        FOR(dir) { deriv.add_dissipation(*diss, current_cell, 1., dir); }
    }
}

#ifndef CARTOONTWIST_GENERIC_STENCILS
/// The same for FourthOrderDerivatives, with fewer operations.  For each
/// variable and direction, the first and second derivative, the upwinded
/// advection and the dissipation all use the same seven points; the generic
/// version loads them four times and evaluates four to seven products for
/// each stencil (two stencils for the advection, of which one is kept).
/// Here the points are loaded once and combined into the sums s_k and
/// differences a_k of the points at distance k = 1, 2, 3 on either side:
///   d_x f       = (2/3 a_1 - 1/12 a_2) / dx
///   d_x^2 f     = (4/3 s_1 - 1/12 s_2 - 5/2 f) / dx^2
///   dissipation = (15/64 s_1 - 3/32 s_2 + 1/64 s_3 - 5/16 f) / dx
///   advection   = beta C + |beta| S, with
///        C = (7/8 a_1 - 1/4 a_2 + 1/24 a_3) / dx,
///        S = (5/8 s_1 - 1/4 s_2 + 1/24 s_3 - 5/6 f) / dx,
/// where C + S and C - S are GRChombo's two one-sided advection stencils
/// (used for beta > 0 and beta <= 0).  These are the same stencils as in
/// FourthOrderDerivatives; the results differ by rounding only.
/// Define CARTOONTWIST_GENERIC_STENCILS to use the generic version instead.
template <class data_t, int N>
ALWAYS_INLINE void
in_plane_stencils(const Cell<data_t> &current_cell,
                  const FourthOrderDerivatives &deriv, const data_t (&v)[N],
                  data_t (&dx)[N], data_t (&dy)[N], data_t (&dxx)[N],
                  data_t (&dxy)[N], data_t (&dyy)[N], data_t (*adv)[N],
                  data_t (*diss)[N])
{
    const auto &ptrs = current_cell.get_box_pointers();
    const int idx = current_cell.get_in_index();
    const int stride[2] = {ptrs.m_in_stride[0], ptrs.m_in_stride[1]};
    const double ood = 1 / deriv.m_dx;
    const double ood2 = 1 / (deriv.m_dx * deriv.m_dx);
    data_t *const d1[2] = {dx, dy};
    data_t *const d2[2] = {dxx, dyy};
    const data_t beta[2] = {v[c_shift1], v[c_shift2]};
    const data_t abs_beta[2] = {simd_max(beta[0], data_t(-beta[0])),
                                simd_max(beta[1], data_t(-beta[1]))};

    for (int i = 0; i < N; ++i)
    {
        const auto in = SIMDIFY<data_t>(ptrs.m_in_ptr[i]);
        const data_t f = v[i];
        for (int dir = 0; dir < 2; ++dir)
        {
            const int st = stride[dir];
            const data_t m1 = in[idx - st], p1 = in[idx + st];
            const data_t m2 = in[idx - 2 * st], p2 = in[idx + 2 * st];
            const data_t a1 = p1 - m1, s1 = p1 + m1;
            const data_t a2 = p2 - m2, s2 = p2 + m2;
            d1[dir][i] = (6.66666666666666666667e-1 * a1 -
                          8.33333333333333333333e-2 * a2) *
                         ood;
            d2[dir][i] = (1.33333333333333333333e+0 * s1 -
                          8.33333333333333333333e-2 * s2 - 2.5 * f) *
                         ood2;
            if (adv || diss)
            {
                const data_t m3 = in[idx - 3 * st], p3 = in[idx + 3 * st];
                const data_t a3 = p3 - m3, s3 = p3 + m3;
                if (adv)
                {
                    const data_t C = 8.75e-1 * a1 - 2.5e-1 * a2 +
                                     4.16666666666666666667e-2 * a3;
                    const data_t S = 6.25e-1 * s1 - 2.5e-1 * s2 +
                                     4.16666666666666666667e-2 * s3 -
                                     8.33333333333333333333e-1 * f;
                    (*adv)[i] += (beta[dir] * C + abs_beta[dir] * S) * ood;
                }
                if (diss)
                {
                    (*diss)[i] += (2.34375e-1 * s1 - 9.375e-2 * s2 +
                                   1.5625e-2 * s3 - 3.125e-1 * f) *
                                  ood;
                }
            }
        }
    }
    for (const int i : diff2_vars)
    {
        dxy[i] = deriv.template mixed_diff2<data_t>(ptrs.m_in_ptr[i], idx,
                                                    stride[1], stride[0]);
    }
}
#endif

/// Load one cell, take in-plane FD derivatives and lift them to 3D.
/// If advec is non-null, the full 3D advection beta^i d_i of every variable
/// is computed (upwinded in x, y; analytic in z).  If diss is non-null, the
/// Kreiss-Oliger dissipation (without the factor sigma) is returned in it.
/// Second derivatives are only taken of the variables of Diff2Vars3.
template <class data_t, class deriv_t>
ALWAYS_INLINE void load_and_lift(const Cell<data_t> &current_cell,
                                 const deriv_t &deriv, const double m,
                                 Vars3<data_t> &vars,
                                 Vars3<Tensor<1, data_t, 3>> &d1,
                                 Diff2Vars3<Tensor<2, data_t, 3>> &d2,
                                 Vars3<data_t> *advec, double &y,
                                 data_t (*diss)[NUM_CCZ4_VARS] = nullptr)
{
    constexpr int N = NUM_CCZ4_VARS;
    // all entries that are read are set below (see uninitialised in
    // CartoonTwistLift.hpp)
    uninitialised<data_t[N]> v_, dx_, dy_, dxx_, dxy_, dyy_, adv_;
    auto &v = v_.value;
    auto &dx = dx_.value;
    auto &dy = dy_.value;
    auto &dxx = dxx_.value;
    auto &dxy = dxy_.value;
    auto &dyy = dyy_.value;
    auto &adv = adv_.value;
    current_cell.load_vars(v);

    for (int i = 0; i < N; ++i)
        adv[i] = 0.;
    if (diss)
        for (int i = 0; i < N; ++i)
            (*diss)[i] = 0.;
    in_plane_stencils(current_cell, deriv, v, dx, dy, dxx, dxy, dyy,
                      advec ? &adv : nullptr, diss);

    Coordinates<data_t> coords(current_cell, deriv.m_dx);
    y = coords.y;
    lift_fast(vars, d1, d2, v, dx, dy, dxx, dxy, dyy, y, m);

    if (advec)
    {
        add_z_advection(adv, v, v[c_shift3], y, m);
        for_each_slot(*advec, [&](data_t &out, const int c) { out = adv[c]; });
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
        // load_and_lift sets every entry of vars, d1, d2, advec and diss,
        // rhs3 every entry of rhs and unpack every entry of out
        uninitialised<Vars3<data_t>> vars_, advec_, rhs_;
        uninitialised<Vars3<Tensor<1, data_t, 3>>> d1_;
        uninitialised<Diff2Vars3<Tensor<2, data_t, 3>>> d2_;
        uninitialised<data_t[NUM_CCZ4_VARS]> diss_, out_;
        auto &vars = vars_.value;
        auto &advec = advec_.value;
        auto &rhs = rhs_.value;
        auto &d1 = d1_.value;
        auto &d2 = d2_.value;
        auto &diss = diss_.value;
        auto &out = out_.value;
        double y;
        load_and_lift(current_cell, m_deriv, m_m, vars, d1, d2, &advec, y,
                      &diss);

        rhs3(rhs, vars, d1, d2, advec, m_params, m_potential);

        unpack(out, rhs);
        for (int i = 0; i < NUM_CCZ4_VARS; ++i)
            current_cell.store_vars(out[i] + m_sigma * diss[i], i);
    }

  protected:
    const CartoonTwist::params_t m_params;
    const deriv_t m_deriv;
    const double m_sigma;
    const potential_t m_potential;
    const double m_m;
};

/// Right-hand side in the outermost cells of the domain at a constraint
/// preserving boundary (BoundaryConditions::CONSTRAINT_PRESERVING_BC): the
/// bulk right-hand side with the equations of Theta, K, A_ij, Gamma^i, B^i
/// and Pi replaced by CartoonTwist::cpbc_rhs3 (CPBoundaryRHS.hpp).  The
/// derivatives use the ordinary stencils, with the ghost cells beyond the
/// boundary filled by extrapolation.  Loop over the boundary layer only,
/// without simd (BoxLoops::loop(..., layer_box, disable_simd())).
template <class potential_t, class deriv_t = FourthOrderDerivatives>
class CPBoundaryRHS
{
  public:
    /// a_center: the point the radial direction and the radius of the 1/r
    /// terms refer to; a_domain_box and a_is_cp_face[dir][side] (side 0 =
    /// low) are only used for the face normal (cpbc normal_mode 1)
    CPBoundaryRHS(const CartoonTwist::params_t &a_params,
                  const CartoonTwist::cpbc_params_t &a_cpbc_params,
                  double a_dx, double a_sigma, const potential_t &a_potential,
                  double a_m_azimuthal,
                  const std::array<double, CH_SPACEDIM> &a_center,
                  const Box &a_domain_box,
                  const std::array<std::array<bool, 2>, CH_SPACEDIM>
                      &a_is_cp_face,
                  const CartoonTwist::cpbc_background_t *a_background = nullptr,
                  bool a_store_background = false)
        : m_params(a_params), m_cpbc_params(a_cpbc_params), m_deriv(a_dx),
          m_sigma(a_sigma), m_potential(a_potential), m_m(a_m_azimuthal),
          m_center(a_center), m_domain_box(a_domain_box),
          m_is_cp_face(a_is_cp_face), m_background(a_background),
          m_store_background(a_store_background)
    {
    }

    void compute(Cell<double> current_cell) const
    {
        using namespace CartoonTwist;
        using data_t = double;
        Vars3<data_t> vars, advec, rhs;
        Vars3<Tensor<1, data_t, 3>> d1;
        Diff2Vars3<Tensor<2, data_t, 3>> d2;
        data_t diss[NUM_CCZ4_VARS], out[NUM_CCZ4_VARS];
        double y;
        load_and_lift(current_cell, m_deriv, m_m, vars, d1, d2, &advec, y,
                      &diss);
        rhs3(rhs, vars, d1, d2, advec, m_params, m_potential);

        // the 2D grid is the plane z = 0 of the 3D space
        const IntVect iv = current_cell.get_int_vect();
        const double x = (iv[0] + 0.5) * m_deriv.m_dx - m_center[0];
        const double yc = y - m_center[1];
        const double r = std::sqrt(x * x + yc * yc);
        // distance (in cells) to the nearest face of this type, per direction
        int dist[CH_SPACEDIM];
        int num_faces = 0;
        FOR(dir)
        {
            dist[dir] = 1000000;
            if (m_is_cp_face[dir][0])
                dist[dir] = iv[dir] - m_domain_box.smallEnd(dir);
            if (m_is_cp_face[dir][1])
                dist[dir] =
                    std::min(dist[dir], m_domain_box.bigEnd(dir) - iv[dir]);
            num_faces += (dist[dir] == 0);
        }
        bool near_corner = true;
        FOR(dir) near_corner &= (dist[dir] < m_cpbc_params.corner_width);

        if (m_cpbc_params.corner_mode >= 1 && near_corner)
        {
            // corner_mode 2: chi, h_ij, lapse, shift and the scalar field
            // keep the bulk equations, as on the faces
            data_t bulk[NUM_CCZ4_VARS];
            unpack(bulk, rhs);
            // Corner of two faces: the boundary right-hand side with either
            // normal is unstable there (Docs/cpbc/README.md).  Plain
            // outgoing condition on every variable along the radial
            // direction instead, as in the Sommerfeld boundary; with a
            // background, on the difference to the initial data.
            const auto &bp = current_cell.get_box_pointers();
            const int idx = current_cell.get_in_index();
            const double s[2] = {x / r, yc / r};
            const std::vector<double> *bg = nullptr;
            if (m_background != nullptr && !m_store_background)
            {
                const auto it = m_background->corner.find(
                    CartoonTwist::cpbc_background_t::key(iv[0], iv[1]));
                if (it == m_background->corner.end())
                    MayDay::Error("CPBoundaryRHS: no corner background");
                bg = &it->second;
            }
            for (int i = 0; i < NUM_CCZ4_VARS; ++i)
            {
                const double *a = bp.m_in_ptr[i];
                const double asymptotic =
                    (i == c_chi || i == c_h11 || i == c_h22 || i == c_h33 ||
                     i == c_lapse)
                        ? 1.
                        : 0.;
                double value = -(a[idx] - asymptotic) / r;
                FOR(dir)
                value -= s[dir] * m_deriv.template diff1<double>(
                                      a, idx, bp.m_in_stride[dir]);
                const bool keep_bulk =
                    m_cpbc_params.corner_mode == 2 &&
                    (i == c_chi || (i >= c_h11 && i <= c_h33) ||
                     i == c_lapse || (i >= c_shift1 && i <= c_shift3) ||
                     i == c_phi || i == c_phi_Im);
                if (m_store_background)
                    current_cell.store_vars(value, i);
                else if (keep_bulk)
                    current_cell.store_vars(bulk[i] + m_sigma * diss[i], i);
                else
                    current_cell.store_vars(
                        value - (bg ? (*bg)[i] : 0.) + m_sigma * diss[i], i);
            }
            return;
        }

        Tensor<1, data_t, 3> normal;
        normal[0] = x;
        normal[1] = yc;
        normal[2] = 0.;
        if (m_cpbc_params.normal_mode == 1)
        {
            FOR(dir)
            normal[dir] = (dist[dir] != 0)
                              ? 0.
                              : ((iv[dir] == m_domain_box.smallEnd(dir) &&
                                  m_is_cp_face[dir][0])
                                     ? -1.
                                     : 1.);
        }
        Tensor<1, data_t, 3> radial;
        radial[0] = x;
        radial[1] = yc;
        radial[2] = 0.;
        static const int sym[3][3] = {{0, 1, 2}, {1, 3, 4}, {2, 4, 5}};
        if (m_store_background)
        {
            // first pass on the initial data: output the Psi_0 field
            Tensor<2, data_t, 3> psi0;
            FOR3D2(i, j) psi0[i][j] = 0.;
            cpbc_rhs3(rhs, vars, d1, d2, advec, normal, r, m_params,
                      m_cpbc_params, m_potential, &radial,
                      (const Tensor<2, data_t, 3> *)nullptr, &psi0);
            for (int i = 0; i < 3; ++i)
                for (int j = i; j < 3; ++j)
                    current_cell.store_vars(psi0[i][j], sym[i][j]);
            // (marks a cell that is not a corner cell)
            current_cell.store_vars(1.e300, NUM_CCZ4_VARS - 1);
            return;
        }
        Tensor<2, data_t, 3> psi0_bg;
        const Tensor<2, data_t, 3> *psi0_bg_ptr = nullptr;
        if (m_background != nullptr)
        {
            const auto it = m_background->psi0.find(
                CartoonTwist::cpbc_background_t::key(iv[0], iv[1]));
            if (it == m_background->psi0.end())
                MayDay::Error("CPBoundaryRHS: no background for this cell");
            FOR3D2(i, j) psi0_bg[i][j] = it->second[sym[i][j]];
            psi0_bg_ptr = &psi0_bg;
        }
        cpbc_rhs3(rhs, vars, d1, d2, advec, normal, r, m_params, m_cpbc_params,
                  m_potential, &radial, psi0_bg_ptr);

        unpack(out, rhs);
        for (int i = 0; i < NUM_CCZ4_VARS; ++i)
            out[i] += m_sigma * diss[i];

        // Dissipation of A_ij along the boundary (second order,
        // c dx d_T^2 A_ij).  The static gauge modes h_ij = d_i d_j f with
        // harmonic f are a double zero of the continuum problem; the
        // truncation error of the one-sided boundary stencils splits it
        // into a growing and a decaying mode unless A_ij is damped
        // (Docs/cpbc/README.md, semidiscrete.py).
        // (not in a corner cell, where the stencil along either face is
        // one-sided and anti-diffusive)
        if (m_cpbc_params.tangential_dissipation != 0. && num_faces == 1)
        {
            const auto &bp = current_cell.get_box_pointers();
            const int idx = current_cell.get_in_index();
            FOR(dir)
            {
                const bool on_face =
                    (m_is_cp_face[dir][0] &&
                     iv[dir] == m_domain_box.smallEnd(dir)) ||
                    (m_is_cp_face[dir][1] &&
                     iv[dir] == m_domain_box.bigEnd(dir));
                if (!on_face)
                    continue;
                FOR(tdir)
                {
                    if (tdir == dir)
                        continue;
                    const int st = bp.m_in_stride[tdir];
                    for (int i = 0; i < NUM_CCZ4_VARS; ++i)
                    {
                        // A_ij, and the shift (a slow drift of the static
                        // gauge modes driven by the shift otherwise)
                        const bool damp =
                            (i >= c_A11 && i <= c_A33) ||
                            (m_cpbc_params.tangential_dissipation_shift == 1 &&
                             i >= c_shift1 && i <= c_shift3) ||
                            (m_cpbc_params.tangential_dissipation_shift == 2 &&
                             i >= c_shift1 && i <= c_shift2);
                        if (!damp)
                            continue;
                        const double *a = bp.m_in_ptr[i] + idx;
                        double lap = a[st] - 2. * a[0] + a[-st];
                        if (m_background != nullptr)
                        {
                            // of the difference to the initial data
                            const int c = (i <= c_A33) ? i - c_A11
                                                       : 6 + i - c_shift1;
                            IntVect ivp = iv, ivm = iv;
                            ivp[tdir] += 1;
                            ivm[tdir] -= 1;
                            lap -= background_state(ivp, c) -
                                   2. * background_state(iv, c) +
                                   background_state(ivm, c);
                        }
                        out[i] += m_cpbc_params.tangential_dissipation * lap /
                                  m_deriv.m_dx;
                    }
                }
            }
        }
        for (int i = 0; i < NUM_CCZ4_VARS; ++i)
            current_cell.store_vars(out[i], i);
    }

  protected:
    const CartoonTwist::params_t m_params;
    const CartoonTwist::cpbc_params_t m_cpbc_params;
    const deriv_t m_deriv;
    const double m_sigma;
    const potential_t m_potential;
    const double m_m;
    const std::array<double, CH_SPACEDIM> m_center;
    const Box m_domain_box;
    const std::array<std::array<bool, 2>, CH_SPACEDIM> m_is_cp_face;
    const CartoonTwist::cpbc_background_t *m_background;
    const bool m_store_background;

    double background_state(const IntVect &iv, int comp) const
    {
        const auto it = m_background->state.find(
            CartoonTwist::cpbc_background_t::key(iv[0], iv[1]));
        if (it == m_background->state.end())
            MayDay::Error("CPBoundaryRHS: no background state for a cell");
        return it->second[comp];
    }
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
        Diff2Vars3<Tensor<2, data_t, 3>> d2;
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

/// CartoonTwist::all_below for vectors: true if every lane of a is below b.
/// (In the global namespace, like simd, so that inverse_cbrt in
/// CCZ4CartoonTwistCore.hpp finds it by argument-dependent lookup.)
template <class t> ALWAYS_INLINE bool all_below(const simd<t> &a, const t b)
{
    t arr[simd_traits<t>::simd_len];
    simd<t>::store(arr, a);
    bool below = true;
    for (int i = 0; i < simd_traits<t>::simd_len; ++i)
        below &= (arr[i] < b);
    return below;
}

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
        const data_t factor = inverse_cbrt(deth);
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
        Diff2Vars3<Tensor<2, data_t, 3>> d2;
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
