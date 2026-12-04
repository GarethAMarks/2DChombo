/* GRChombo
 * Copyright 2012 The GRChombo collaboration.
 * Please refer to LICENSE in GRChombo's root directory.
 */

#ifndef SIMULATIONPARAMETERS_HPP_
#define SIMULATIONPARAMETERS_HPP_

#undef USE_AHFINDER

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
        pp.load("rotating_bs_file", rotating_bs_file);
        pp.load("m_azimuthal", m_azimuthal);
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

        // set the twist components to zero after every step (comparison
        // runs only: this is the twist-free approximation)
        pp.load("zero_twist", zero_twist, false);
    }

    double G_Newton;
    std::string rotating_bs_file;
    int m_azimuthal;
    double star_center_x;
    Potential::params_t potential_params;
    double tag_radius;
    std::vector<double> tag_radii;
    bool zero_twist;
};

#endif /* SIMULATIONPARAMETERS_HPP_ */
