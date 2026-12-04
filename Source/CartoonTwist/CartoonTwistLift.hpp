/* GRChombo
 * Copyright 2012 The GRChombo collaboration.
 * Please refer to LICENSE in GRChombo's root directory.
 */

#ifndef CARTOONTWISTLIFT_HPP_
#define CARTOONTWISTLIFT_HPP_

// Generalised ("twist-compatible") cartoon rules.
//
// The 2D grid is the half plane z = 0, y > 0 of 3D Cartesian (x, y, z), with
// x the symmetry axis.  Fields are assumed to be invariant under rotations
// R(p) about x, up to the action of R(p) on their indices, and (for the
// boson-star field) up to a phase exp(i m p).  No reflection symmetry z -> -z
// is assumed, so the twist components (h13, h23, A13, A23, Gamma3, shift3,
// B3) are generally non-zero.
//
// With L the infinitesimal generator acting on the *values* of the fields,
//
//     d_z  F = L F / y
//     d_xz F = L d_x F / y
//     d_yz F = L d_y F / y - L F / y^2
//     d_zz F = L^2 F / y^2 + d_y F / y
//
// These are derived and verified symbolically for generic scalars, charged
// scalars, vectors and symmetric tensors in
// Docs/CartoonTwist/derivations/cartoon_rules.py.

#include "CCZ4CartoonTwistCore.hpp"
#include "CCZ4CartoonTwistUserVariables.hpp"

namespace CartoonTwist
{

/// Apply the generator L to the full array of grid variables (in place
/// allowed: out may not alias in).  m is the azimuthal number of the scalar.
template <class data_t, int N>
inline void apply_L(data_t (&out)[N], const data_t (&in)[N], const double m)
{
    for (int i = 0; i < N; ++i)
        out[i] = 0.;

    // symmetric tensors: (L T) = G T + T G^T, G = [[0,0,0],[0,0,-1],[0,1,0]]
    auto L_sym = [&](int c11, int c12, int c13, int c22, int c23, int c33) {
        out[c11] = 0.;
        out[c12] = -in[c13];
        out[c13] = in[c12];
        out[c22] = -2. * in[c23];
        out[c23] = in[c22] - in[c33];
        out[c33] = 2. * in[c23];
    };
    L_sym(c_h11, c_h12, c_h13, c_h22, c_h23, c_h33);
    L_sym(c_A11, c_A12, c_A13, c_A22, c_A23, c_A33);

    // vectors: L v = G v = (0, -v3, v2)
    auto L_vec = [&](int c1, int c2, int c3) {
        out[c1] = 0.;
        out[c2] = -in[c3];
        out[c3] = in[c2];
    };
    L_vec(c_Gamma1, c_Gamma2, c_Gamma3);
    L_vec(c_shift1, c_shift2, c_shift3);
    L_vec(c_B1, c_B2, c_B3);

    // charged scalar: L Phi = i m Phi, Phi = phi + i phi_Im (same for Pi)
    out[c_phi] = -m * in[c_phi_Im];
    out[c_phi_Im] = m * in[c_phi];
    out[c_Pi] = -m * in[c_Pi_Im];
    out[c_Pi_Im] = m * in[c_Pi];

    // scalars chi, K, Theta, lapse (and the real field rsf, rsf_Pi, m = 0):
    // L = 0 (already zero)
}

/// Pack a flat array of grid values into the 3D vars struct
template <class T, int N>
inline void pack(Vars3<T> &v, const T (&a)[N])
{
    v.chi = a[c_chi];
    v.K = a[c_K];
    v.Theta = a[c_Theta];
    v.lapse = a[c_lapse];
    const int hidx[3][3] = {{c_h11, c_h12, c_h13},
                            {c_h12, c_h22, c_h23},
                            {c_h13, c_h23, c_h33}};
    const int Aidx[3][3] = {{c_A11, c_A12, c_A13},
                            {c_A12, c_A22, c_A23},
                            {c_A13, c_A23, c_A33}};
    for (int i = 0; i < 3; ++i)
    {
        for (int j = 0; j < 3; ++j)
        {
            v.h[i][j] = a[hidx[i][j]];
            v.A[i][j] = a[Aidx[i][j]];
        }
        v.Gamma[i] = a[c_Gamma1 + i];
        v.shift[i] = a[c_shift1 + i];
        v.B[i] = a[c_B1 + i];
    }
    v.phi = a[c_phi];
    v.phi_Im = a[c_phi_Im];
    v.Pi = a[c_Pi];
    v.Pi_Im = a[c_Pi_Im];
#ifdef CARTOONTWIST_RSF
    v.rsf = a[c_rsf];
    v.rsf_Pi = a[c_rsf_Pi];
#endif
}

/// Inverse of pack (only the independent components are written)
template <class T, int N>
inline void unpack(T (&a)[N], const Vars3<T> &v)
{
    a[c_chi] = v.chi;
    a[c_K] = v.K;
    a[c_Theta] = v.Theta;
    a[c_lapse] = v.lapse;
    a[c_h11] = v.h[0][0];
    a[c_h12] = v.h[0][1];
    a[c_h13] = v.h[0][2];
    a[c_h22] = v.h[1][1];
    a[c_h23] = v.h[1][2];
    a[c_h33] = v.h[2][2];
    a[c_A11] = v.A[0][0];
    a[c_A12] = v.A[0][1];
    a[c_A13] = v.A[0][2];
    a[c_A22] = v.A[1][1];
    a[c_A23] = v.A[1][2];
    a[c_A33] = v.A[2][2];
    for (int i = 0; i < 3; ++i)
    {
        a[c_Gamma1 + i] = v.Gamma[i];
        a[c_shift1 + i] = v.shift[i];
        a[c_B1 + i] = v.B[i];
    }
    a[c_phi] = v.phi;
    a[c_phi_Im] = v.phi_Im;
    a[c_Pi] = v.Pi;
    a[c_Pi_Im] = v.Pi_Im;
#ifdef CARTOONTWIST_RSF
    a[c_rsf] = v.rsf;
    a[c_rsf_Pi] = v.rsf_Pi;
#endif
}

/// Build the full 3D values, first and second derivatives on the plane from
/// the in-plane values v, in-plane derivatives d1 (d/dx, d/dy) and d2.
/// y is the cartoon coordinate (y > 0), m the azimuthal number of the scalar.
/// If advec_xy is given (the upwinded beta^x d_x + beta^y d_y), the full 3D
/// advection beta^i d_i is returned in advec_out.
template <class data_t, int N>
inline void lift(Vars3<data_t> &vars, Vars3<Tensor<1, data_t, 3>> &d1_3d,
                 Vars3<Tensor<2, data_t, 3>> &d2_3d, const data_t (&v)[N],
                 const data_t (&dx)[N], const data_t (&dy)[N],
                 const data_t (&dxx)[N], const data_t (&dxy)[N],
                 const data_t (&dyy)[N], const double y, const double m)
{
    const double oy = 1. / y;
    const double oy2 = oy * oy;

    data_t Lv[N], LLv[N], Ldx[N], Ldy[N];
    apply_L(Lv, v, m);
    apply_L(LLv, Lv, m);
    apply_L(Ldx, dx, m);
    apply_L(Ldy, dy, m);

    data_t dz[N], dxz[N], dyz[N], dzz[N];
    for (int i = 0; i < N; ++i)
    {
        dz[i] = Lv[i] * oy;
        dxz[i] = Ldx[i] * oy;
        dyz[i] = Ldy[i] * oy - Lv[i] * oy2;
        dzz[i] = LLv[i] * oy2 + dy[i] * oy;
    }

    pack(vars, v);

    // first derivatives: component k of each field
    const data_t *d1p[3] = {dx, dy, dz};
    for (int k = 0; k < 3; ++k)
    {
        Vars3<data_t> tmp;
        data_t buf[N];
        for (int i = 0; i < N; ++i)
            buf[i] = d1p[k][i];
        pack(tmp, buf);
        set_component(d1_3d, tmp, k);
    }

    // second derivatives
    const data_t *d2p[3][3] = {
        {dxx, dxy, dxz}, {dxy, dyy, dyz}, {dxz, dyz, dzz}};
    for (int k = 0; k < 3; ++k)
        for (int l = 0; l < 3; ++l)
        {
            Vars3<data_t> tmp;
            data_t buf[N];
            for (int i = 0; i < N; ++i)
                buf[i] = d2p[k][l][i];
            pack(tmp, buf);
            set_component(d2_3d, tmp, k, l);
        }
}

/// Out-of-plane part of the advection, beta^z d_z F = beta^z L F / y
template <class data_t, int N>
inline void add_z_advection(data_t (&advec)[N], const data_t (&v)[N],
                            const data_t &shift_z, const double y,
                            const double m)
{
    data_t Lv[N];
    apply_L(Lv, v, m);
    for (int i = 0; i < N; ++i)
        advec[i] += shift_z * Lv[i] / y;
}

} // namespace CartoonTwist

#endif /* CARTOONTWISTLIFT_HPP_ */
