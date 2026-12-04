/* GRChombo
 * Copyright 2012 The GRChombo collaboration.
 * Please refer to LICENSE in GRChombo's root directory.
 */

#ifndef CCZ4CARTOONTWISTUSERVARIABLES_HPP
#define CCZ4CARTOONTWISTUSERVARIABLES_HPP

#include <array>
#include <string>

/// Grid variables of the twist-compatible cartoon (see
/// Docs/CartoonTwist/README.md).  The 2D plane is z = 0 (x = symmetry axis,
/// y = cylindrical radius); index 3 is the suppressed direction w = z.  All
/// tensors are stored as full 3D Cartesian components on that plane, so the
/// "twist" components h13, h23, A13, A23, Gamma3, shift3, B3 are evolved.
/// In the twist-free case they vanish and h33 = hww, A33 = Aww.
/// With CARTOONTWIST_RSF defined (make ... RSF=TRUE) a massless real scalar
/// field rsf, rsf_Pi is added (e.g. a ring perturbing the star).
enum
{
    c_chi,

    c_h11,
    c_h12,
    c_h13,
    c_h22,
    c_h23,
    c_h33,

    c_K,

    c_A11,
    c_A12,
    c_A13,
    c_A22,
    c_A23,
    c_A33,

    c_Theta,

    c_Gamma1,
    c_Gamma2,
    c_Gamma3,

    c_lapse,

    c_shift1,
    c_shift2,
    c_shift3,

    c_B1,
    c_B2,
    c_B3,

    c_phi,
    c_phi_Im,
    c_Pi,
    c_Pi_Im,

#ifdef CARTOONTWIST_RSF
    // massless real scalar field (axisymmetric, m = 0) and its momentum
    // Pi_rsf = -n^a d_a rsf (GRChombo ScalarField convention)
    c_rsf,
    c_rsf_Pi,
#endif

    NUM_CCZ4_VARS
};

namespace UserVariables
{
static const std::array<std::string, NUM_CCZ4_VARS> ccz4_variable_names = {
    "chi",

    "h11",    "h12",    "h13",    "h22",  "h23", "h33",

    "K",

    "A11",    "A12",    "A13",    "A22",  "A23", "A33",

    "Theta",

    "Gamma1", "Gamma2", "Gamma3",

    "lapse",

    "shift1", "shift2", "shift3",

    "B1",     "B2",     "B3",

    "phi",    "phi_Im", "Pi",     "Pi_Im"
#ifdef CARTOONTWIST_RSF
    ,
    "rsf",    "rsf_Pi"
#endif
};
} // namespace UserVariables

#endif /* CCZ4CARTOONTWISTUSERVARIABLES_HPP */
