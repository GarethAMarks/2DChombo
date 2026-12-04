/* GRChombo
 * Copyright 2012 The GRChombo collaboration.
 * Please refer to LICENSE in GRChombo's root directory.
 */

#ifndef ADMQUANTITIESTWIST_HPP_
#define ADMQUANTITIESTWIST_HPP_

// Integrands of the ADM mass and of the ADM angular momentum about the
// symmetry axis x, for data in the twist-compatible cartoon layout (all 3D
// Cartesian components of h_ij and A_ij stored on the z = 0 plane).
//
// These are the integrands of GRChombo's 3D ADMQuantities, evaluated with
// full 3D tensors on the plane z = 0.  The z derivatives follow from the
// rotation generator (as in the evolution, CartoonTwistLift.hpp):
//   d_z g_ij = (G g + g G^T)_ij / y,   G = [[0,0,0],[0,0,-1],[0,1,0]],
//   d_z chi = 0.
// The stored values are integrands per unit FLAT area of a coordinate sphere
// r = const (no 2 pi y or other measure factor): integrate them over the
// whole sphere, r^2 sin(theta) dtheta dphi, which is what
// ADMQuantitiesExtraction does in 2D (it integrates over phi too).
//
//   M = 1/(16 pi) oint chi^(-3/2) s_i g^il g^jk (d_j g_lk - d_l g_jk) dA
//   J = 1/(8 pi)  oint s^i (K_ij - K g_ij) phi^j dA,  phi = (0, -z, y)
// with s the outward unit normal of the coordinate sphere.  J > 0 for Kerr
// with a > 0 in KerrTwistInitialData.

#include "CCZ4CartoonTwistUserVariables.hpp"
#include "Cell.hpp"
#include "Coordinates.hpp"
#include "FourthOrderDerivatives.hpp"
#include "Tensor.hpp"
#include "TensorAlgebra.hpp"
#include <array>

class ADMQuantitiesTwist
{
  public:
    ADMQuantitiesTwist(const std::array<double, CH_SPACEDIM> &a_center,
                       double a_dx, int a_c_Madm, int a_c_Jadm = -1,
                       double a_G_Newton = 1.0)
        : m_deriv(a_dx), m_dx(a_dx), m_center(a_center),
          m_G_Newton(a_G_Newton), m_c_Madm(a_c_Madm), m_c_Jadm(a_c_Jadm)
    {
    }

    template <class data_t> void compute(Cell<data_t> current_cell) const
    {
        const int hc[3][3] = {{c_h11, c_h12, c_h13},
                              {c_h12, c_h22, c_h23},
                              {c_h13, c_h23, c_h33}};
        const int Ac[3][3] = {{c_A11, c_A12, c_A13},
                              {c_A12, c_A22, c_A23},
                              {c_A13, c_A23, c_A33}};

        const Coordinates<data_t> coords(current_cell, m_dx, m_center);
        const data_t x = coords.x, y = coords.y;

        const data_t chi = current_cell.load_vars(c_chi);
        const data_t K = current_cell.load_vars(c_K);
        Tensor<1, data_t> dchi;
        FOR(d) m_deriv.diff1(dchi, current_cell, d, c_chi);

        Tensor<2, data_t, 3> g, Kij;
        Tensor<3, data_t, 3> dg; // dg[i][j][k] = d_k g_ij
        for (int i = 0; i < 3; ++i)
            for (int j = 0; j < 3; ++j)
            {
                const data_t h = current_cell.load_vars(hc[i][j]);
                g[i][j] = h / chi;
                Kij[i][j] = (current_cell.load_vars(Ac[i][j]) + K * h / 3.) / chi;
                Tensor<1, data_t> dh;
                FOR(d) m_deriv.diff1(dh, current_cell, d, hc[i][j]);
                FOR(d) dg[i][j][d] = (dh[d] - h * dchi[d] / chi) / chi;
            }
        const double G[3][3] = {{0, 0, 0}, {0, 0, -1}, {0, 1, 0}};
        for (int i = 0; i < 3; ++i)
            for (int j = 0; j < 3; ++j)
            {
                data_t Lg = 0.;
                for (int k = 0; k < 3; ++k)
                    Lg += G[i][k] * g[k][j] + g[i][k] * G[j][k];
                dg[i][j][2] = Lg / y;
            }
        const auto g_UU = TensorAlgebra::compute_inverse_sym(g);

        // outward unit normal of the coordinate sphere (on z = 0)
        Tensor<1, data_t, 3> sL = {x, y, 0.};
        data_t norm = 0.;
        for (int i = 0; i < 3; ++i)
            for (int j = 0; j < 3; ++j)
                norm += g_UU[i][j] * sL[i] * sL[j];
        norm = sqrt(norm);
        for (int i = 0; i < 3; ++i)
            sL[i] /= norm;
        Tensor<1, data_t, 3> sU = {0., 0., 0.};
        for (int i = 0; i < 3; ++i)
            for (int j = 0; j < 3; ++j)
                sU[i] += g_UU[i][j] * sL[j];

        if (m_c_Madm >= 0)
        {
            data_t Madm = 0.;
            for (int j = 0; j < 3; ++j)
                for (int k = 0; k < 3; ++k)
                    for (int l = 0; l < 3; ++l)
                        Madm += sU[l] * g_UU[j][k] * (dg[l][k][j] - dg[j][k][l]);
            Madm *= 1. / (16. * M_PI * m_G_Newton * chi * sqrt(chi));
            current_cell.store_vars(Madm, m_c_Madm);
        }
        if (m_c_Jadm >= 0)
        {
            // phi^j = (0, 0, y) on z = 0
            data_t Jadm = 0.;
            for (int i = 0; i < 3; ++i)
                Jadm += sU[i] * (Kij[i][2] - K * g[i][2]) * y;
            Jadm *= 1. / (8. * M_PI * m_G_Newton);
            current_cell.store_vars(Jadm, m_c_Jadm);
        }
    }

  protected:
    const FourthOrderDerivatives m_deriv;
    const double m_dx;
    const std::array<double, CH_SPACEDIM> m_center;
    const double m_G_Newton;
    const int m_c_Madm, m_c_Jadm;
};

#endif /* ADMQUANTITIESTWIST_HPP_ */
