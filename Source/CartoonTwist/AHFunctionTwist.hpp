/* GRChombo
 * Copyright 2012 The GRChombo collaboration.
 * Please refer to LICENSE in GRChombo's root directory.
 */

#ifndef AHFUNCTIONTWIST_HPP_
#define AHFUNCTIONTWIST_HPP_

// Expansion of an axisymmetric surface for the apparent horizon finder, for
// data in the twist-compatible cartoon layout (all 3D Cartesian components
// of h_ij and A_ij stored on the z = 0 plane, see Docs/CartoonTwist).
//
// The 2D finder parametrises a curve in the (x, y) half plane (x = axis,
// y = cylindrical radius); the horizon is the surface of revolution of that
// curve.  Its level function L(x, rho) is axisymmetric, so on z = 0
//   d_z L = d_xz L = d_yz L = 0,   d_zz L = d_y L / y.
// The metric's z derivatives follow from the rotation generator (the same
// rule as in the evolution, CartoonTwistLift.hpp):
//   d_z g_ij = (L g)_ij / y,  L g = G g + g G^T,  G = [[0,0,0],[0,0,-1],[0,1,0]]
// (d_z chi = 0).  With these the expansion
//   Theta = (g^ab - s^a s^b) D_a D_b L / |DL| - K + s^a s^b K_ab
// is evaluated with full 3D tensors: no assumption on g_xz, g_yz, K_xz, K_yz
// (the twist) is needed.
//
// For the area and the horizon spin, ApparentHorizon calls
//  * get_metric_hd_surface(t): the effective g_zz on the surface with
//    tangent t (in plane), g_zz - (g_az t^a)^2 / (g_ab t^a t^b), so that
//    sqrt(q_uu) * y * sqrt(that) = sqrt(det of the induced 2-metric);
//  * get_angular_momentum_integrand(...): phi^a s^b K_ab with the rotational
//    Killing field phi = (0, -z, y) -> (0, 0, y) on z = 0 (arXiv:gr-qc/0206008
//    eq. 25, the same formula as the 3D finder).

#include "AHFunctionDefault.hpp"
#include "CCZ4CartoonTwistUserVariables.hpp"
#include "Tensor.hpp"
#include "TensorAlgebra.hpp"
#include <cmath>

struct ExpansionFunctionTwist : AHFunctionDefault
{
    static constexpr bool twist_cartoon = true;

    // full 3D quantities on the z = 0 plane
    Tensor<2, double, 3> g3, g3_UU, K3;
    Tensor<3, double, 3> dg3; // dg3[i][j][k] = d_k g_ij
    double trK;
    double f;   // radial coordinate of the point (for r^p * expansion)
    double y;   // cylindrical radius
    double Kww; // K_zz (only printed)

    // chi, h_ij, K, A_ij (needs c_Theta right after A33)
    static ALWAYS_INLINE int vars_min() { return c_chi; }
    static ALWAYS_INLINE int vars_max() { return c_A33; }
    // first derivatives of chi and h_ij
    static ALWAYS_INLINE int d1_vars_min() { return c_chi; }
    static ALWAYS_INLINE int d1_vars_max() { return c_h33; }

    // in-plane blocks (used for the 1D tangent metric and for P)
    ALWAYS_INLINE const Tensor<2, double> get_metric() const
    {
        Tensor<2, double> g;
        FOR(a, b) g[a][b] = g3[a][b];
        return g;
    }
    ALWAYS_INLINE const Tensor<2, double> get_inverse_metric() const
    {
        Tensor<2, double> g;
        FOR(a, b) g[a][b] = g3_UU[a][b];
        return g;
    }
    ALWAYS_INLINE const Tensor<2, double> get_extrinsic_curvature() const
    {
        Tensor<2, double> K;
        FOR(a, b) K[a][b] = K3[a][b];
        return K;
    }
    ALWAYS_INLINE double get_metric_hd() const { return g3[2][2]; }
    double get_metric_hd_surface(const Tensor<1, double> &t) const
    {
        double gtt = 0., gzt = 0.;
        FOR(a)
        {
            gzt += g3[2][a] * t[a];
            FOR(b) gtt += g3[a][b] * t[a] * t[b];
        }
        return g3[2][2] - gzt * gzt / gtt;
    }

    static int num_write_vars() { return 12; }
    static void write_headers(std::string *vec)
    {
        const char *n[6] = {"11", "12", "13", "22", "23", "33"};
        for (int i = 0; i < 6; ++i)
        {
            vec[i] = std::string("g") + n[i];
            vec[6 + i] = std::string("K") + n[i];
        }
    }
    void write_vars(double *vec)
    {
        const int ii[6] = {0, 0, 0, 1, 1, 2}, jj[6] = {0, 1, 2, 1, 2, 2};
        for (int n = 0; n < 6; ++n)
        {
            vec[n] = g3[ii[n]][jj[n]];
            vec[6 + n] = K3[ii[n]][jj[n]];
        }
    }

    ExpansionFunctionTwist(const AHVarsData<int, double> &a_data,
                           const Tensor<1, double> &a_coords,
                           const Tensor<1, double> &a_coords_cartesian)
    {
        f = a_coords[CH_SPACEDIM - 1];
        y = a_coords_cartesian[1];

        const int hc[3][3] = {{c_h11, c_h12, c_h13},
                              {c_h12, c_h22, c_h23},
                              {c_h13, c_h23, c_h33}};
        const int Ac[3][3] = {{c_A11, c_A12, c_A13},
                              {c_A12, c_A22, c_A23},
                              {c_A13, c_A23, c_A33}};

        const double chi = a_data.vars.at(c_chi);
        trK = a_data.vars.at(c_K);
        double dchi[2];
        for (int k = 0; k < 2; ++k)
            dchi[k] = a_data.d1.at(c_chi)[k];

        Tensor<2, double, 3> h;
        for (int i = 0; i < 3; ++i)
            for (int j = 0; j < 3; ++j)
            {
                h[i][j] = a_data.vars.at(hc[i][j]);
                g3[i][j] = h[i][j] / chi;
            }
        g3_UU = TensorAlgebra::compute_inverse_sym(g3);

        for (int i = 0; i < 3; ++i)
            for (int j = 0; j < 3; ++j)
            {
                K3[i][j] = a_data.vars.at(Ac[i][j]) / chi + trK * g3[i][j] / 3.;
                for (int k = 0; k < 2; ++k)
                    dg3[i][j][k] = (a_data.d1.at(hc[i][j])[k] -
                                    h[i][j] * dchi[k] / chi) /
                                   chi;
            }
        Kww = K3[2][2];

        // d_z g_ij = (G g + g G^T)_ij / y; on the axis (y = 0, where the
        // finder only evaluates the area integrand with weight y) set to 0
        const double G[3][3] = {{0, 0, 0}, {0, 0, -1}, {0, 1, 0}};
        for (int i = 0; i < 3; ++i)
            for (int j = 0; j < 3; ++j)
            {
                double Lg = 0.;
                for (int k = 0; k < 3; ++k)
                    Lg += G[i][k] * g3[k][j] + g3[i][k] * G[j][k];
                dg3[i][j][2] = (y > 1e-12) ? Lg / y : 0.;
            }
    }

    struct params
    {
        double expansion_radius_power;
        void read_params(GRParmParse &pp)
        {
            pp.load("AH_expansion_radius_power", expansion_radius_power, 1.);
        }
    };

    // D_a L (3D; the z component vanishes on z = 0)
    Tensor<1, double, 3> level_derivative3(const AHGeometryData &geo,
                                           const AHDerivData &deriv) const
    {
        Tensor<1, double, 3> s = {0.};
        for (int a = 0; a < 2; ++a)
            s[a] = geo.df[a] - deriv.duF * geo.du[a];
        return s;
    }

    // unit normal s^a (3D, raised with the full metric) and |DL|
    void normal3(const Tensor<1, double, 3> &s_L, Tensor<1, double, 3> &S_U,
                 double &norm) const
    {
        norm = 0.;
        for (int a = 0; a < 3; ++a)
            for (int b = 0; b < 3; ++b)
                norm += g3_UU[a][b] * s_L[a] * s_L[b];
        norm = sqrt(norm);
        for (int a = 0; a < 3; ++a)
        {
            S_U[a] = 0.;
            for (int b = 0; b < 3; ++b)
                S_U[a] += g3_UU[a][b] * s_L[b] / norm;
        }
    }

    double get(const AHGeometryData &geo, const AHDerivData &deriv,
               const params &a_params) const
    {
        const auto s_L = level_derivative3(geo, deriv);

        // second partial derivatives of L
        Tensor<2, double, 3> dds = {0.};
        for (int a = 0; a < 2; ++a)
            for (int b = 0; b < 2; ++b)
                dds[a][b] = geo.ddf[a][b] - deriv.duF * geo.ddu[a][b] -
                            deriv.duduF * geo.du[a] * geo.du[b];
        dds[2][2] = s_L[1] / y;

        // Christoffel symbols and D_a D_b L
        Tensor<3, double, 3> chris = {0.};
        for (int a = 0; a < 3; ++a)
            for (int b = 0; b < 3; ++b)
                for (int c = 0; c < 3; ++c)
                    for (int d = 0; d < 3; ++d)
                        chris[a][b][c] += 0.5 * g3_UU[a][d] *
                                          (dg3[b][d][c] + dg3[c][d][b] -
                                           dg3[b][c][d]);
        Tensor<2, double, 3> Ds;
        for (int a = 0; a < 3; ++a)
            for (int b = 0; b < 3; ++b)
            {
                Ds[a][b] = dds[a][b];
                for (int c = 0; c < 3; ++c)
                    Ds[a][b] -= chris[c][a][b] * s_L[c];
            }

        Tensor<1, double, 3> S_U;
        double norm;
        normal3(s_L, S_U, norm);

        double DiSi = 0., KSS = 0.;
        for (int a = 0; a < 3; ++a)
            for (int b = 0; b < 3; ++b)
            {
                DiSi += (g3_UU[a][b] - S_U[a] * S_U[b]) * Ds[a][b] / norm;
                KSS += S_U[a] * S_U[b] * K3[a][b];
            }
        const double expansion = DiSi - trK + KSS;
        return expansion * pow(f, a_params.expansion_radius_power);
    }

    // phi^a s^b K_ab with phi = (0, 0, y) on z = 0
    double get_angular_momentum_integrand(const AHGeometryData &geo,
                                          const AHDerivData &deriv) const
    {
        const auto s_L = level_derivative3(geo, deriv);
        Tensor<1, double, 3> S_U;
        double norm;
        normal3(s_L, S_U, norm);
        double out = 0.;
        for (int b = 0; b < 3; ++b)
            out += y * S_U[b] * K3[2][b];
        return out;
    }

    // used by ApparentHorizon for the linear momentum (in-plane)
    Tensor<1, double>
    get_level_function_derivative(const AHGeometryData &geo,
                                  const AHDerivData &deriv) const
    {
        const auto s3 = level_derivative3(geo, deriv);
        Tensor<1, double> s;
        FOR(a) s[a] = s3[a];
        return s;
    }
    Tensor<1, double> get_spatial_normal_U(const Tensor<1, double> &s_L) const
    {
        Tensor<1, double, 3> s3 = {0.}, S3;
        FOR(a) s3[a] = s_L[a];
        double norm;
        normal3(s3, S3, norm);
        Tensor<1, double> S;
        FOR(a) S[a] = S3[a];
        return S;
    }
};

#endif /* AHFUNCTIONTWIST_HPP_ */
