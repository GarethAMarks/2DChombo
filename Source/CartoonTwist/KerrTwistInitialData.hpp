/* GRChombo
 * Copyright 2012 The GRChombo collaboration.
 * Please refer to LICENSE in GRChombo's root directory.
 */

#ifndef KERRTWISTINITIALDATA_HPP_
#define KERRTWISTINITIALDATA_HPP_

// Kerr black hole in quasi-isotropic coordinates (Liu, Etienne & Shapiro
// 2010, arXiv:1001.4077, as in GRChombo's KerrBH) in the twist-compatible
// cartoon layout: spin along the symmetry axis x, all 3D Cartesian components
// stored on the z = 0 plane.  A test for the apparent horizon finder: the
// horizon sits at r = r_+/4 with area 8 pi M r_+, J = a M.
//
// Kerr frame (X, Y, Z) with Z the spin axis maps to the cartoon frame as
// (x, y, z) = (Z, X, Y) (same as the rotating BS initial data), so on the
// plane z = 0 the point is (X, Y, Z) = (y, 0, x - x_c), at Kerr phi = 0.
// Lapse: pre-collapsed chi^(1/2); shift: the Kerr shift; Gamma^i must be set
// afterwards (GammaCartoonTwistCalculator); scalar field zero.
//
// a_twist_eps != 0 relabels the azimuth, phi -> phi - eps Z (a spatial
// diffeomorphism that keeps the slice): the metric gains g_r phi, g_theta phi
// (so the cartoon gamma_xz, gamma_yz are nonzero) while every horizon
// quantity stays the same.  Tests the metric-twist terms of the finder.

#include "Cell.hpp"
#include "Coordinates.hpp"
#include "UserVariables.hpp"
#include <array>
#include <cmath>

class KerrTwistInitialData
{
  public:
    KerrTwistInitialData(double a_mass, double a_spin, double a_dx,
                         const std::array<double, CH_SPACEDIM> &a_center,
                         double a_twist_eps = 0.)
        : m_M(a_mass), m_a(a_spin), m_dx(a_dx), m_center(a_center),
          m_eps(a_twist_eps)
    {
    }

    // use with disable_simd()
    template <class data_t> void compute(Cell<data_t> current_cell) const
    {
        const Coordinates<data_t> coords(current_cell, m_dx, m_center);
        const double Zk = coords.x, Xk = coords.y;
        const double M = m_M, a = m_a;

        const double r = std::max(std::sqrt(Xk * Xk + Zk * Zk), 1e-6);
        const double rho = std::max(Xk, 1e-12);
        const double cth = Zk / r, sth = rho / r;
        const double sth2 = sth * sth, cth2 = cth * cth;

        const double rp = M + std::sqrt(M * M - a * a);
        const double rm = M - std::sqrt(M * M - a * a);
        const double rBL = r * std::pow(1. + 0.25 * rp / r, 2);
        const double Sigma = rBL * rBL + a * a * cth2;
        const double Delta = rBL * rBL - 2. * M * rBL + a * a;
        const double AA = std::pow(rBL * rBL + a * a, 2) - Delta * a * a * sth2;

        // spherical (r, theta, phi) components
        double gs[3][3] = {{0}}, Ks[3][3] = {{0}};
        gs[0][0] = Sigma * std::pow(r + 0.25 * rp, 2) / (r * r * r * (rBL - rm));
        gs[1][1] = Sigma;
        gs[2][2] = AA / Sigma * sth2;
        Ks[0][2] = Ks[2][0] =
            a * M * sth2 / (Sigma * std::sqrt(AA * Sigma)) *
            (3. * std::pow(rBL, 4) + 2. * a * a * rBL * rBL - std::pow(a, 4) -
             a * a * (rBL * rBL - a * a) * sth2) *
            (1. + 0.25 * rp / r) / std::sqrt(r * rBL - r * rm);
        Ks[1][2] = Ks[2][1] = -2. * std::pow(a, 3) * M * rBL * cth * sth *
                              sth2 / (Sigma * std::sqrt(AA * Sigma)) *
                              (r - 0.25 * rp) * std::sqrt(rBL / r - rm / r);
        const double beta_phi = -2. * M * a * rBL / AA;

        // phi = phi' + eps r cos(theta): T' = Lam^T T Lam,
        // Lam = d(r, theta, phi) / d(r, theta, phi'); beta^phi' = beta^phi
        if (m_eps != 0.)
        {
            const double Lam[3][3] = {
                {1., 0., 0.}, {0., 1., 0.}, {m_eps * cth, -m_eps * r * sth, 1.}};
            double g2[3][3], K2[3][3];
            for (int p = 0; p < 3; ++p)
                for (int q = 0; q < 3; ++q)
                {
                    g2[p][q] = K2[p][q] = 0.;
                    for (int c = 0; c < 3; ++c)
                        for (int d = 0; d < 3; ++d)
                        {
                            g2[p][q] += Lam[c][p] * Lam[d][q] * gs[c][d];
                            K2[p][q] += Lam[c][p] * Lam[d][q] * Ks[c][d];
                        }
                }
            for (int p = 0; p < 3; ++p)
                for (int q = 0; q < 3; ++q)
                {
                    gs[p][q] = g2[p][q];
                    Ks[p][q] = K2[p][q];
                }
        }

        // d(r, theta, phi) / d(X, Y, Z) at phi = 0
        const double J[3][3] = {{sth, 0., cth},
                                {cth / r, 0., -sth / r},
                                {0., 1. / (r * sth), 0.}};
        double gk[3][3], Kk[3][3];
        for (int I = 0; I < 3; ++I)
            for (int L = 0; L < 3; ++L)
            {
                gk[I][L] = Kk[I][L] = 0.;
                for (int p = 0; p < 3; ++p)
                    for (int q = 0; q < 3; ++q)
                    {
                        gk[I][L] += J[p][I] * J[q][L] * gs[p][q];
                        Kk[I][L] += J[p][I] * J[q][L] * Ks[p][q];
                    }
            }
        const double betak[3] = {0., r * sth * beta_phi, 0.};

        // Kerr (X, Y, Z) -> cartoon (x, y, z) = (Z, X, Y)
        const int P[3] = {2, 0, 1};
        double g[3][3], K[3][3];
        for (int i = 0; i < 3; ++i)
            for (int j = 0; j < 3; ++j)
            {
                g[i][j] = gk[P[i]][P[j]];
                K[i][j] = Kk[P[i]][P[j]];
            }

        const double det = g[0][0] * (g[1][1] * g[2][2] - g[1][2] * g[1][2]) -
                           g[0][1] * (g[0][1] * g[2][2] - g[1][2] * g[0][2]) +
                           g[0][2] * (g[0][1] * g[1][2] - g[1][1] * g[0][2]);
        double gu[3][3];
        gu[0][0] = (g[1][1] * g[2][2] - g[1][2] * g[1][2]) / det;
        gu[0][1] = (g[0][2] * g[1][2] - g[0][1] * g[2][2]) / det;
        gu[0][2] = (g[0][1] * g[1][2] - g[0][2] * g[1][1]) / det;
        gu[1][1] = (g[0][0] * g[2][2] - g[0][2] * g[0][2]) / det;
        gu[1][2] = (g[0][1] * g[0][2] - g[0][0] * g[1][2]) / det;
        gu[2][2] = (g[0][0] * g[1][1] - g[0][1] * g[0][1]) / det;
        gu[1][0] = gu[0][1];
        gu[2][0] = gu[0][2];
        gu[2][1] = gu[1][2];
        double trK = 0.;
        for (int i = 0; i < 3; ++i)
            for (int j = 0; j < 3; ++j)
                trK += gu[i][j] * K[i][j];
        const double chi = std::pow(det, -1. / 3.);

        const int hc[3][3] = {{c_h11, c_h12, c_h13},
                              {c_h12, c_h22, c_h23},
                              {c_h13, c_h23, c_h33}};
        const int Ac[3][3] = {{c_A11, c_A12, c_A13},
                              {c_A12, c_A22, c_A23},
                              {c_A13, c_A23, c_A33}};
        for (int i = 0; i < 3; ++i)
            for (int j = i; j < 3; ++j)
            {
                current_cell.store_vars(chi * g[i][j], hc[i][j]);
                current_cell.store_vars(chi * (K[i][j] - g[i][j] * trK / 3.),
                                        Ac[i][j]);
            }
        current_cell.store_vars(chi, c_chi);
        current_cell.store_vars(trK, c_K);
        current_cell.store_vars(std::sqrt(chi), c_lapse);
        for (int i = 0; i < 3; ++i)
            current_cell.store_vars(betak[P[i]], c_shift1 + i);
    }

  protected:
    const double m_M, m_a, m_dx, m_eps;
    const std::array<double, CH_SPACEDIM> m_center;
};

#endif /* KERRTWISTINITIALDATA_HPP_ */
