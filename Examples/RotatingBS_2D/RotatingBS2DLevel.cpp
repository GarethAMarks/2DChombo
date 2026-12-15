/* GRChombo
 * Copyright 2012 The GRChombo collaboration.
 * Please refer to LICENSE in GRChombo's root directory.
 */

#include "RotatingBS2DLevel.hpp"

#include "ADMQuantitiesExtraction.hpp"
#include "AMRReductions.hpp"
#include "BoxLoops.hpp"
#include "ComputePack.hpp"
#include "NanCheck.hpp"
#include "PositiveChiAndAlpha.hpp"
#include "SetValue.hpp"
#include "SmallDataIO.hpp"

#include "ADMQuantitiesTwist.hpp"
#include "CCZ4CartoonTwist.hpp"
#include "ComplexPotential.hpp"
#include "RadiusTaggingCriterion.hpp"
#include "KerrTwistInitialData.hpp"
#include "RotatingBSInitialData.hpp"

namespace
{
/// Comparison runs only: drop the twist (z-reflection-odd) components
class ZeroTwist
{
  public:
    template <class data_t> void compute(Cell<data_t> current_cell) const
    {
        for (int c : {c_h13, c_h23, c_A13, c_A23, c_Gamma3, c_shift3, c_B3})
            current_cell.store_vars(data_t(0.), c);
    }
};
} // namespace

void RotatingBS2DLevel::specificAdvance()
{
    BoxLoops::loop(make_compute_pack(TraceARemovalTwist(), PositiveChiAndAlpha()),
                   m_state_new, m_state_new, INCLUDE_GHOST_CELLS);
    if (m_p.zero_twist)
        BoxLoops::loop(ZeroTwist(), m_state_new, m_state_new, INCLUDE_GHOST_CELLS);
    if (m_p.nan_check)
        BoxLoops::loop(NanCheck(m_dx, m_p.center, "NaNCheck in specific Advance: "),
                       m_state_new, m_state_new, EXCLUDE_GHOST_CELLS,
                       disable_simd());
}

void RotatingBS2DLevel::initialData()
{
    CH_TIME("RotatingBS2DLevel::initialData");
    if (m_verbosity)
        pout() << "RotatingBS2DLevel::initialData " << m_level << endl;

    if (m_p.kerr_test)
    {
        KerrTwistInitialData id(m_p.kerr_mass, m_p.kerr_spin, m_dx,
                                star_center(), m_p.kerr_twist_eps);
        BoxLoops::loop(make_compute_pack(SetValue(0.), id), m_state_new,
                       m_state_new, INCLUDE_GHOST_CELLS, disable_simd());
        if (m_p.phi_amplitude_factor != 1.)
            for (DataIterator dit = m_state_new.dataIterator(); dit.ok();
                 ++dit)
                m_state_new[dit].mult(m_p.phi_amplitude_factor, c_phi,
                                      c_Pi_Im - c_phi + 1);
    }
    else
    {
        RotatingBSInitialData id(m_p.rotating_bs_file, m_dx, star_center());
        if (id.m_azimuthal() != m_p.m_azimuthal)
            MayDay::Error("m_azimuthal differs from the initial data file");
        BoxLoops::loop(make_compute_pack(SetValue(0.), id), m_state_new,
                       m_state_new, INCLUDE_GHOST_CELLS, disable_simd());
        if (m_p.phi_amplitude_factor != 1.)
            for (DataIterator dit = m_state_new.dataIterator(); dit.ok();
                 ++dit)
                m_state_new[dit].mult(m_p.phi_amplitude_factor, c_phi,
                                      c_Pi_Im - c_phi + 1);
    }
    fillAllGhosts();
    BoxLoops::loop(GammaCartoonTwistCalculator(m_dx, m_p.m_azimuthal),
                   m_state_new, m_state_new, EXCLUDE_GHOST_CELLS);
    if (m_p.zero_twist)
        BoxLoops::loop(ZeroTwist(), m_state_new, m_state_new, INCLUDE_GHOST_CELLS);
    fillAllGhosts();
    // The Gamma^i are computed in the valid cells only, so they are still
    // zero in the ghost cells of the Sommerfeld boundaries: a jump at the
    // outer boundary at t = 0. Continue them outwards by extrapolation.
    if (m_p.extrapolate_initial_gamma)
    {
        FOR(idir)
        {
            if (m_p.boundary_params.is_periodic[idir])
                continue;
            for (SideIterator sit; sit.ok(); ++sit)
            {
                if (m_boundaries.get_boundary_condition(sit(), idir) ==
                    BoundaryConditions::SOMMERFELD_BC)
                    m_boundaries.fill_boundary_cells_dir(
                        sit(), m_state_new, m_state_new, idir,
                        BoundaryConditions::EXTRAPOLATING_BC,
                        Interval(c_Gamma1, c_Gamma3), VariableType::evolution,
                        false);
            }
        }
    }
}

void RotatingBS2DLevel::prePlotLevel()
{
    fillAllGhosts();
    Potential potential(m_p.potential_params);
    BoxLoops::loop(
        ConstraintsCartoonTwist<Potential>(
            CartoonTwist::make_params(m_p.ccz4_params, m_p.formulation, m_p.G_Newton),
            m_dx, potential, m_p.m_azimuthal),
        m_state_new, m_state_diagnostics, EXCLUDE_GHOST_CELLS);
}

void RotatingBS2DLevel::specificEvalRHS(GRLevelData &a_soln, GRLevelData &a_rhs,
                                        const double a_time)
{
    {
        CH_TIME("RotatingBS2DLevel::specificEvalRHS::enforce");
        BoxLoops::loop(
            make_compute_pack(TraceARemovalTwist(), PositiveChiAndAlpha()),
            a_soln, a_soln, INCLUDE_GHOST_CELLS);
    }
    Potential potential(m_p.potential_params);
    CH_TIME("RotatingBS2DLevel::specificEvalRHS::rhs");
    BoxLoops::loop(
        CCZ4CartoonTwist<Potential>(
            CartoonTwist::make_params(m_p.ccz4_params, m_p.formulation, m_p.G_Newton),
            m_dx, m_p.sigma, potential, m_p.m_azimuthal),
        a_soln, a_rhs, EXCLUDE_GHOST_CELLS);
    if (m_p.zero_twist)
        BoxLoops::loop(ZeroTwist(), a_rhs, a_rhs, EXCLUDE_GHOST_CELLS);
}

void RotatingBS2DLevel::specificUpdateODE(GRLevelData &a_soln,
                                          const GRLevelData &a_rhs, Real a_dt)
{
    CH_TIME("RotatingBS2DLevel::specificUpdateODE");
    BoxLoops::loop(TraceARemovalTwist(), a_soln, a_soln, INCLUDE_GHOST_CELLS);
}

void RotatingBS2DLevel::computeTaggingCriterion(FArrayBox &tagging_criterion,
                                                const FArrayBox &current_state,
                                                const double a_maximum)
{
    // level l covers r < tag_radius / 2^l, or r < tag_radii[l] if given
    // (tag_radii_late from tag_switch_time on)
    const bool late = m_p.tag_switch_time >= 0. && !m_p.tag_radii_late.empty() &&
                      m_time >= m_p.tag_switch_time - 1e-8;
    const std::vector<double> &radii = late ? m_p.tag_radii_late : m_p.tag_radii;
    const double R0 = (m_level < (int)radii.size())
                          ? radii[m_level] * pow(2., m_level)
                          : m_p.tag_radius;
    // levels >= tag_chi_from_level only where chi < tag_chi_max
    const double chi_max =
        (m_level >= m_p.tag_chi_from_level) ? m_p.tag_chi_max : 1e30;
    BoxLoops::loop(RadiusTaggingCriterion(m_dx, m_level, R0, star_center(),
                                          chi_max),
                   current_state, tagging_criterion);
}

void RotatingBS2DLevel::specificPostTimeStep()
{
    CH_TIME("RotatingBS2DLevel::specificPostTimeStep");
#ifdef USE_AHFINDER
    if (m_p.AH_activate && m_level == m_p.AH_params.level_to_run)
        m_bh_amr.m_ah_finder.solve(m_dt, m_time, m_restart_time);
#endif
    if (!at_level_timestep_multiple(0))
        return;
    fillAllGhosts();
    Potential potential(m_p.potential_params);
    BoxLoops::loop(
        ConstraintsCartoonTwist<Potential>(
            CartoonTwist::make_params(m_p.ccz4_params, m_p.formulation, m_p.G_Newton),
            m_dx, potential, m_p.m_azimuthal),
        m_state_new, m_state_diagnostics, EXCLUDE_GHOST_CELLS);

    // ADM mass and angular momentum: surface integrals over the coordinate
    // spheres extraction_radii around extraction_center (= the star centre)
    if (m_p.activate_extraction)
    {
        BoxLoops::loop(ADMQuantitiesTwist(m_p.extraction_params.center, m_dx,
                                          c_Madm, c_Jadm, m_p.G_Newton),
                       m_state_new, m_state_diagnostics, EXCLUDE_GHOST_CELLS,
                       disable_simd());
        if (m_level == 0)
        {
            m_gr_amr.m_interpolator->refresh();
            ADMQuantitiesExtraction adm(m_p.extraction_params, m_dt, m_time,
                                        m_time == m_dt, m_restart_time,
                                        c_Madm, Interval(), c_Jadm);
            adm.execute_query(m_gr_amr.m_interpolator);
        }
    }

    if (m_level != 0)
        return;
    const bool first_step = (m_time == 0.);
    AMRReductions<VariableType::diagnostic> red(m_bh_amr);
    AMRReductions<VariableType::evolution> red_ev(m_bh_amr);
    const double L2_Ham = red.norm(c_Ham, 2, true);
    const double L2_Mom = red.norm(Interval(c_Mom1, c_Mom3), 2, true);
    const double Q = red.sum(c_N);
    const double max_mod_phi = red.max(c_mod_phi);
    const double min_chi = red_ev.min(c_chi);
    const double min_lapse = red_ev.min(c_lapse);
    const double max_shift3 = std::max(red_ev.max(c_shift3), -red_ev.min(c_shift3));
    const double max_A23 = std::max(red_ev.max(c_A23), -red_ev.min(c_A23));
    const double phase = std::atan2(red.sum(c_phiw_Im), red.sum(c_phiw_Re));

    std::vector<std::string> header = {
        "L2_Ham", "L2_Mom", "Q", "max|phi|", "min_chi",
        "min_lapse", "max|shift3|", "max|A23|", "phase"};
    std::vector<double> values = {L2_Ham, L2_Mom, Q, max_mod_phi, min_chi,
                                  min_lapse, max_shift3, max_A23, phase};
#ifdef CARTOONTWIST_RSF
    header.push_back("max|rsf|");
    values.push_back(std::max(red_ev.max(c_rsf), -red_ev.min(c_rsf)));
#endif
    SmallDataIO out("rotating_bs_diagnostics", m_dt, m_time, m_restart_time,
                    SmallDataIO::APPEND, first_step);
    out.remove_duplicate_time_data();
    if (first_step)
        out.write_header_line(header);
    out.write_time_data_line(values);
}
