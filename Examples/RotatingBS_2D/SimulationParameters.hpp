/* GRChombo
 * Copyright 2012 The GRChombo collaboration.
 * Please refer to LICENSE in GRChombo's root directory.
 */

#ifndef SIMULATIONPARAMETERS_HPP_
#define SIMULATIONPARAMETERS_HPP_

#include "ComplexPotential.hpp"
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
        // optional second set of radii, used from tag_switch_time on (needs a
        // nonzero regrid_interval for level 0, e.g. a divisor of the switch
        // step): e.g. resolve a wide star early, only its core after collapse
        tag_radii_late.clear();
        pp.load("tag_switch_time", tag_switch_time, -1.);
        if (pp.contains("tag_radii_late"))
        {
            tag_radii_late.resize(max_level);
            pp.load("tag_radii_late", tag_radii_late, max_level);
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
    std::vector<double> tag_radii_late;
    double tag_switch_time;
    int tag_chi_from_level;
    double tag_chi_max;
    bool zero_twist;
    bool extrapolate_initial_gamma;
#ifdef USE_AHFINDER
    double AH_initial_guess, AH_outer_start_time, AH_outer_initial_guess;
#endif
};

#endif /* SIMULATIONPARAMETERS_HPP_ */
