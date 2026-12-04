// Shared code of the ADM mass / angular momentum tests (test_adm_old.cpp,
// test_adm_twist.cpp): quasi-isotropic Kerr data in the cartoon frame (spin
// along x), a uniform 2D box around the black hole, interpolation of the
// integrand onto circles r = R and the sphere integral
//   Q(R) = 2 pi int_0^pi f(R, theta) R^2 sin(theta) dtheta.
#ifndef TESTADM_HPP_
#define TESTADM_HPP_

#include <cmath>
#include <functional>
#include <vector>

// Physical metric g_ij and extrinsic curvature K_ij (3D Cartesian components
// in the cartoon frame) of Kerr at the point (x, y, 0), any sign of y.
inline void kerr_cartoon(double x, double y, double M, double a,
                         double g[3][3], double K[3][3])
{
    const double sgn = (y < 0.) ? -1. : 1.;
    const double Zk = x, Xk = std::fabs(y);
    const double r = std::sqrt(Xk * Xk + Zk * Zk);
    const double rho = Xk, cth = Zk / r, sth = rho / r;
    const double sth2 = sth * sth, cth2 = cth * cth;
    const double rp = M + std::sqrt(M * M - a * a);
    const double rm = M - std::sqrt(M * M - a * a);
    const double rBL = r * std::pow(1. + 0.25 * rp / r, 2);
    const double Sigma = rBL * rBL + a * a * cth2;
    const double Delta = rBL * rBL - 2. * M * rBL + a * a;
    const double AA = std::pow(rBL * rBL + a * a, 2) - Delta * a * a * sth2;
    double gs[3][3] = {{0}}, Ks[3][3] = {{0}};
    gs[0][0] = Sigma * std::pow(r + 0.25 * rp, 2) / (r * r * r * (rBL - rm));
    gs[1][1] = Sigma;
    gs[2][2] = AA / Sigma * sth2;
    Ks[0][2] = Ks[2][0] =
        a * M * sth2 / (Sigma * std::sqrt(AA * Sigma)) *
        (3. * std::pow(rBL, 4) + 2. * a * a * rBL * rBL - std::pow(a, 4) -
         a * a * (rBL * rBL - a * a) * sth2) *
        (1. + 0.25 * rp / r) / std::sqrt(r * rBL - r * rm);
    Ks[1][2] = Ks[2][1] = -2. * std::pow(a, 3) * M * rBL * cth * sth * sth2 /
                          (Sigma * std::sqrt(AA * Sigma)) * (r - 0.25 * rp) *
                          std::sqrt(rBL / r - rm / r);
    const double J[3][3] = {
        {sth, 0., cth}, {cth / r, 0., -sth / r}, {0., 1. / (r * sth), 0.}};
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
    // Kerr (X, Y, Z) -> cartoon (Z, X, Y); y < 0 is the rotation by pi
    // about x: T_ij -> s_i s_j T_ij, s = (+, -, -)
    const int P[3] = {2, 0, 1};
    const double s[3] = {1., sgn, sgn};
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j)
        {
            g[i][j] = s[i] * s[j] * gk[P[i]][P[j]];
            K[i][j] = s[i] * s[j] * Kk[P[i]][P[j]];
        }
}

inline void inverse3(const double g[3][3], double gu[3][3], double &det)
{
    det = g[0][0] * (g[1][1] * g[2][2] - g[1][2] * g[2][1]) -
          g[0][1] * (g[1][0] * g[2][2] - g[1][2] * g[2][0]) +
          g[0][2] * (g[1][0] * g[2][1] - g[1][1] * g[2][0]);
    gu[0][0] = (g[1][1] * g[2][2] - g[1][2] * g[2][1]) / det;
    gu[0][1] = (g[0][2] * g[2][1] - g[0][1] * g[2][2]) / det;
    gu[0][2] = (g[0][1] * g[1][2] - g[0][2] * g[1][1]) / det;
    gu[1][0] = gu[0][1];
    gu[1][1] = (g[0][0] * g[2][2] - g[0][2] * g[2][0]) / det;
    gu[1][2] = (g[0][2] * g[1][0] - g[0][0] * g[1][2]) / det;
    gu[2][0] = gu[0][2];
    gu[2][1] = gu[1][2];
    gu[2][2] = (g[0][0] * g[1][1] - g[0][1] * g[1][0]) / det;
}

// 4 x 4 point Lagrange interpolation of a cell-centred field f(i, j) with
// x = (i + 0.5) dx - x0, y = (j + 0.5) dx - y0
inline double interp4(const std::function<double(int, int)> &f, double x,
                      double y, double dx, double x0, double y0)
{
    const double u = (x + x0) / dx - 0.5, v = (y + y0) / dx - 0.5;
    const int i0 = (int)std::floor(u) - 1, j0 = (int)std::floor(v) - 1;
    double wx[4], wy[4];
    for (int a = 0; a < 4; ++a)
    {
        wx[a] = wy[a] = 1.;
        for (int b = 0; b < 4; ++b)
            if (b != a)
            {
                wx[a] *= (u - (i0 + b)) / (double)(a - b);
                wy[a] *= (v - (j0 + b)) / (double)(a - b);
            }
    }
    double out = 0.;
    for (int a = 0; a < 4; ++a)
        for (int b = 0; b < 4; ++b)
            out += wx[a] * wy[b] * f(i0 + a, j0 + b);
    return out;
}

// 2 pi int_0^pi f R^2 sin(theta) dtheta, Simpson with n (odd) points
inline double sphere_integral(const std::function<double(double, double)> &f,
                              double R, int n = 129)
{
    const double dth = M_PI / (n - 1);
    double sum = 0.;
    for (int k = 0; k < n; ++k)
    {
        const double th = k * dth;
        const double w = (k == 0 || k == n - 1) ? 1. : ((k % 2) ? 4. : 2.);
        sum += w * f(R * std::cos(th), R * std::sin(th)) * R * R * std::sin(th);
    }
    return 2. * M_PI * sum * dth / 3.;
}

#endif /* TESTADM_HPP_ */
