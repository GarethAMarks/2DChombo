#ifndef TESTNORMALISE_HPP_
#define TESTNORMALISE_HPP_
#include "TestData.hpp"
#include <cmath>
// Rescale the *value* of h_ij to unit determinant and remove the trace of
// the value of A_ij (derivatives untouched).  Grid order as in
// CCZ4CartoonTwistUserVariables.hpp: h = 1..6, A = 8..13 (11 12 13 22 23 33).
inline void normalise(TestPoint &tp)
{
    const int ii[6] = {0, 0, 0, 1, 1, 2}, jj[6] = {0, 1, 2, 1, 2, 2};
    double h[3][3], A[3][3];
    for (int n = 0; n < 6; ++n)
    {
        h[ii[n]][jj[n]] = h[jj[n]][ii[n]] = tp.v[1 + n];
        A[ii[n]][jj[n]] = A[jj[n]][ii[n]] = tp.v[8 + n];
    }
    double det = h[0][0] * (h[1][1] * h[2][2] - h[1][2] * h[1][2]) -
                 h[0][1] * (h[0][1] * h[2][2] - h[1][2] * h[0][2]) +
                 h[0][2] * (h[0][1] * h[1][2] - h[1][1] * h[0][2]);
    double f = 1. / std::cbrt(det);
    for (int i = 0; i < 3; ++i) for (int j = 0; j < 3; ++j) h[i][j] *= f;
    double hu[3][3];
    hu[0][0] = h[1][1] * h[2][2] - h[1][2] * h[1][2];
    hu[0][1] = h[0][2] * h[1][2] - h[0][1] * h[2][2];
    hu[0][2] = h[0][1] * h[1][2] - h[0][2] * h[1][1];
    hu[1][1] = h[0][0] * h[2][2] - h[0][2] * h[0][2];
    hu[1][2] = h[0][1] * h[0][2] - h[0][0] * h[1][2];
    hu[2][2] = h[0][0] * h[1][1] - h[0][1] * h[0][1];
    hu[1][0] = hu[0][1]; hu[2][0] = hu[0][2]; hu[2][1] = hu[1][2];
    double tr = 0;
    for (int i = 0; i < 3; ++i) for (int j = 0; j < 3; ++j) tr += hu[i][j] * A[i][j];
    for (int n = 0; n < 6; ++n)
    {
        tp.v[1 + n] = h[ii[n]][jj[n]];
        tp.v[8 + n] = A[ii[n]][jj[n]] - h[ii[n]][jj[n]] * tr / 3.;
    }
}

// Set the value of Gamma^i to h^{jk} Gamma^i_{jk} computed from the exact 3D
// derivatives (i.e. Z^i = 0).  Call after normalise().
inline void set_gamma_constraint_satisfying(TestPoint &tp)
{
    const int hidx[3][3] = {{1, 2, 3}, {2, 4, 5}, {3, 5, 6}};
    double h[3][3], dh[3][3][3];
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j)
        {
            h[i][j] = tp.v[hidx[i][j]];
            for (int k = 0; k < 3; ++k) dh[i][j][k] = tp.d1[hidx[i][j]][k];
        }
    double det = h[0][0] * (h[1][1] * h[2][2] - h[1][2] * h[1][2]) -
                 h[0][1] * (h[0][1] * h[2][2] - h[1][2] * h[0][2]) +
                 h[0][2] * (h[0][1] * h[1][2] - h[1][1] * h[0][2]);
    double hu[3][3];
    hu[0][0] = (h[1][1] * h[2][2] - h[1][2] * h[1][2]) / det;
    hu[0][1] = (h[0][2] * h[1][2] - h[0][1] * h[2][2]) / det;
    hu[0][2] = (h[0][1] * h[1][2] - h[0][2] * h[1][1]) / det;
    hu[1][1] = (h[0][0] * h[2][2] - h[0][2] * h[0][2]) / det;
    hu[1][2] = (h[0][1] * h[0][2] - h[0][0] * h[1][2]) / det;
    hu[2][2] = (h[0][0] * h[1][1] - h[0][1] * h[0][1]) / det;
    hu[1][0] = hu[0][1]; hu[2][0] = hu[0][2]; hu[2][1] = hu[1][2];
    for (int i = 0; i < 3; ++i)
    {
        double G = 0;
        for (int l = 0; l < 3; ++l)
            for (int j = 0; j < 3; ++j)
                for (int k = 0; k < 3; ++k)
                    G += hu[i][l] * hu[j][k] * 0.5 *
                         (dh[l][j][k] + dh[l][k][j] - dh[j][k][l]);
        tp.v[15 + i] = G;
    }
}
#endif
