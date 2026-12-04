/* GRChombo
 * Copyright 2012 The GRChombo collaboration.
 * Please refer to LICENSE in GRChombo's root directory.
 */

#ifndef DIAGNOSTICVARIABLES_HPP
#define DIAGNOSTICVARIABLES_HPP

#include <array>
#include <string>

#define CARTOONTWIST_PHASE_DIAGNOSTIC

enum
{
    c_Ham,
    c_Mom1,
    c_Mom2,
    c_Mom3,
    c_rho,
    c_N, // Noether charge density x 2 pi y sqrt(gamma): sum = Q
    c_mod_phi,
    c_phiw_Re, // phi |phi| x 2 pi y sqrt(gamma): the phase of its sum
    c_phiw_Im, // tracks the oscillation of the star
    c_Madm,    // ADM mass and angular momentum integrands (per unit flat
    c_Jadm,    // area of a coordinate sphere, see ADMQuantitiesTwist)
    NUM_DIAGNOSTIC_VARS
};

namespace DiagnosticVariables
{
static const std::array<std::string, NUM_DIAGNOSTIC_VARS> variable_names = {
    "Ham", "Mom1", "Mom2", "Mom3", "rho", "N", "mod_phi", "phiw_Re", "phiw_Im", "M_adm", "J_adm"};
}

#endif /* DIAGNOSTICVARIABLES_HPP */
