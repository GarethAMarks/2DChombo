/* GRChombo
 * Copyright 2012 The GRChombo collaboration.
 * Please refer to LICENSE in GRChombo's root directory.
 */

#ifndef SIMULATIONPARAMETERS_HPP_
#define SIMULATIONPARAMETERS_HPP_

#include "CPBoundaryRHS.hpp"
#include "ComplexPotential.hpp"
#include "FlatTestInitialData.hpp"
#include "GRParmParse.hpp"
#include "SimulationParametersBase.hpp"

class SimulationParameters : public SimulationParametersBase
{
  public:
    SimulationParameters(GRParmParse &pp) : SimulationParametersBase(pp)
    {
        readParams(pp);
    }

    void readParams(GRParmParse &pp)
    {
        pp.load("G_Newton", G_Newton, 1.0);

        // initial data from the rotating BS solver (bs3d_cartesian.dat)
        // or (kerr_test = true) a Kerr black hole with its spin along the
        // axis, as a test of the apparent horizon finder
        pp.load("kerr_test", kerr_test, false);
        pp.load("kerr_mass", kerr_mass, 1.0);
        pp.load("kerr_spin", kerr_spin, 0.0);
        pp.load("kerr_twist_eps", kerr_twist_eps, 0.0);
        pp.load("rotating_bs_file", rotating_bs_file, std::string(""));
        pp.load("m_azimuthal", m_azimuthal, 0);
        // scale the scalar field (phi, Pi) of the initial data by this factor
        // (a perturbation, e.g. to push an unstable star toward collapse;
        // the constraints are not re-solved)
        pp.load("phi_amplitude_factor", phi_amplitude_factor, 1.0);
        pp.load("star_center_x", star_center_x, center[0]);

        // potential (2DChombo convention V = mu^2 |phi|^2 + ...)
        pp.load("scalar_mass", potential_params.scalar_mass, 1.0);
        pp.load("phi4_coeff", potential_params.phi4_coeff, 0.0);
        pp.load("solitonic", potential_params.solitonic, false);
        pp.load("sigma_soliton", potential_params.sigma_soliton, 0.02);

        // refinement: level l covers r < tag_radius / 2^l around the star
        pp.load("tag_radius", tag_radius, 0.25 * L);
        // optional per-level radii (one per level 0..max_level-1): level l
        // covers r < tag_radii[l]; overrides tag_radius (compact stars)
        tag_radii.clear();
        if (pp.contains("tag_radii"))
        {
            tag_radii.resize(max_level);
            pp.load("tag_radii", tag_radii, max_level);
        }
        // levels l >= tag_chi_from_level are only refined where
        // chi < tag_chi_max (e.g. around a forming black hole; set a nonzero
        // regrid_interval for level tag_chi_from_level - 1)
        pp.load("tag_chi_from_level", tag_chi_from_level, max_level + 1);
        pp.load("tag_chi_max", tag_chi_max, 1e30);

        // set the twist components to zero after every step (comparison
        // runs only: this is the twist-free approximation)
        pp.load("zero_twist", zero_twist, false);
        // continue Gamma^i from the valid cells into the ghost cells of the
        // Sommerfeld boundaries at t = 0 (they start from zero otherwise)
        pp.load("extrapolate_initial_gamma", extrapolate_initial_gamma, false);

        // constraint preserving boundaries (hi_boundary / lo_boundary = 5),
        // see Docs/cpbc/README.md and CPBoundaryRHS.hpp
        pp.load("cpbc_normal_mode", cpbc_params.normal_mode, 1);
        pp.load("cpbc_corner_mode", cpbc_params.corner_mode, 1);
        pp.load("cpbc_corner_width", cpbc_params.corner_width, 2);
        pp.load("cpbc_shift_mode", cpbc_params.shift_mode, 1);
        pp.load("cpbc_lapse_tangential", cpbc_params.lapse_tangential, 0.);
        pp.load("cpbc_theta_falloff", cpbc_params.theta_falloff, 1.);
        pp.load("cpbc_z_falloff", cpbc_params.z_falloff, 1.);
        pp.load("cpbc_z_damping", cpbc_params.z_damping, 0.);
        pp.load("cpbc_constraints", cpbc_params.constraints, 1.);
        pp.load("cpbc_psi0", cpbc_params.psi0, 1.);
        pp.load("cpbc_sommerfeld_A", cpbc_params.sommerfeld_A, false);
        pp.load("cpbc_matter_speed", cpbc_params.matter_speed, 1.);
        pp.load("cpbc_debug_A_mix", cpbc_params.debug_A_mix, 0);
        pp.load("cpbc_tangential_dissipation",
                cpbc_params.tangential_dissipation, 0.6);
        pp.load("cpbc_background_mass", cpbc_params.background_mass, 0.);
        pp.load("cpbc_tangential_dissipation_shift",
                cpbc_params.tangential_dissipation_shift, 2);
        pp.load("cpbc_freeze_background", cpbc_freeze_background, true);
        pp.load("cpbc_allow_refined_boundary", cpbc_allow_refined_boundary,
                false);

        // flat space with perturbations (boundary tests; overrides the
        // other initial data)
        pp.load("flat_test", flat_test, false);
        pp.load("flat_lapse_amplitude", flat_test_params.lapse_amplitude, 0.);
        pp.load("flat_theta_amplitude", flat_test_params.theta_amplitude, 0.);
        pp.load("flat_momentum_amplitude",
                flat_test_params.momentum_amplitude, 0.);
        pp.load("flat_gw_amplitude", flat_test_params.gw_amplitude, 0.);
        pp.load("flat_scalar_amplitude", flat_test_params.scalar_amplitude,
                0.);
        pp.load("flat_width", flat_test_params.width, 2.);
        pp.load("flat_noise_amplitude", flat_test_params.noise_amplitude, 0.);
        pp.load("flat_noise_seed", flat_test_params.noise_seed, 1);
        // more columns in rotating_bs_diagnostics (norms of Theta, K, ...)
        pp.load("boundary_test_diagnostics", boundary_test_diagnostics,
                false);

#ifdef USE_AHFINDER
        // initial guess (coordinate radius) for the apparent horizon
        pp.load("AH_initial_guess", AH_initial_guess, 1.0);
        // optional second search for the outer horizon (see Main)
        pp.load("AH_outer_start_time", AH_outer_start_time, -1.0);
        pp.load("AH_outer_initial_guess", AH_outer_initial_guess, 1.0);
#endif
    }

    double G_Newton;
    bool kerr_test;
    double kerr_mass, kerr_spin, kerr_twist_eps;
    std::string rotating_bs_file;
    int m_azimuthal;
    double phi_amplitude_factor;
    double star_center_x;
    Potential::params_t potential_params;
    double tag_radius;
    std::vector<double> tag_radii;
    int tag_chi_from_level;
    double tag_chi_max;
    bool zero_twist;
    bool extrapolate_initial_gamma;
    CartoonTwist::cpbc_params_t cpbc_params;
    bool cpbc_allow_refined_boundary, cpbc_freeze_background;
    bool flat_test;
    CartoonTwist::flat_test_params_t flat_test_params;
    bool boundary_test_diagnostics;
#ifdef USE_AHFINDER
    double AH_initial_guess, AH_outer_start_time, AH_outer_initial_guess;
#endif
};

#endif /* SIMULATIONPARAMETERS_HPP_ */
