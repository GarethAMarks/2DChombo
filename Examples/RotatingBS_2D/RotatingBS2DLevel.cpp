/* GRChombo
 * Copyright 2012 The GRChombo collaboration.
 * Please refer to LICENSE in GRChombo's root directory.
 */

#include "RotatingBS2DLevel.hpp"
#include <cstdio>
#include <fstream>
#include <string>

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
#include "FlatTestInitialData.hpp"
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

    if (m_p.flat_test)
    {
        BoxLoops::loop(FlatTestInitialData(m_p.flat_test_params, m_dx,
                                           star_center()),
                       m_state_new, m_state_new, INCLUDE_GHOST_CELLS,
                       disable_simd());
    }
    else if (m_p.kerr_test)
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
    if (m_p.flat_test && m_p.flat_test_params.noise_amplitude != 0.)
        BoxLoops::loop(FlatTestNoise(m_p.flat_test_params.noise_amplitude,
                                     m_p.flat_test_params.noise_seed, m_level),
                       m_state_new, m_state_new, EXCLUDE_GHOST_CELLS,
                       disable_simd());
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
    if (m_p.boundary_params.constraint_preserving_boundaries_exist)
        constraintPreservingBoundaryRHS(a_soln, a_rhs);
    if (m_p.zero_twist)
        BoxLoops::loop(ZeroTwist(), a_rhs, a_rhs, EXCLUDE_GHOST_CELLS);
}

void RotatingBS2DLevel::constraintPreservingBoundaryRHS(GRLevelData &a_soln,
                                                        GRLevelData &a_rhs)
{
    CH_TIME("RotatingBS2DLevel::constraintPreservingBoundaryRHS");
    // The conditions replace the right-hand side in the outermost layer of
    // cells of the domain on every face of this type. The ghost cells
    // beyond were filled by extrapolation in GRAMRLevel::evalRHS.
    const Box domain_box = problemDomain().domainBox();
    std::array<std::array<bool, 2>, CH_SPACEDIM> is_cp_face;
    FOR(idir)
    {
        for (SideIterator sit; sit.ok(); ++sit)
        {
            is_cp_face[idir][sit() == Side::Hi] =
                !m_p.boundary_params.is_periodic[idir] &&
                m_boundaries.get_boundary_condition(sit(), idir) ==
                    BoundaryConditions::CONSTRAINT_PRESERVING_BC;
        }
    }
    Potential potential(m_p.potential_params);
    const auto ccz4_params = CartoonTwist::make_params(
        m_p.ccz4_params, m_p.formulation, m_p.G_Newton);
    DataIterator dit = a_rhs.dataIterator();

    // Freezing condition: the values of the initial data are kept per
    // boundary cell (computed in the first right-hand side evaluation of a
    // new run, written to cpbc_background_<rank>.dat for restarts).
    static CartoonTwist::cpbc_background_t background;
    using CartoonTwist::cpbc_background_t;
    if (m_p.cpbc_freeze_background)
    {
        bool missing = false;
        for (dit.begin(); dit.ok(); ++dit)
        {
            const Box valid_box = a_rhs.disjointBoxLayout()[dit];
            FOR(idir)
            {
                for (SideIterator sit; sit.ok(); ++sit)
                {
                    if (!is_cp_face[idir][sit() == Side::Hi])
                        continue;
                    Box layer = adjCellBox(domain_box, idir, sit(), -1);
                    layer &= valid_box;
                    if (layer.isEmpty())
                        continue;
                    const IntVect iv = layer.smallEnd();
                    missing |= (background.psi0.count(cpbc_background_t::key(
                                    iv[0], iv[1])) == 0);
                }
            }
        }
        if (missing && m_time > 0.)
        {
            // restart: read the files of all ranks of the earlier run
            for (int rank = 0;; ++rank)
            {
                std::ifstream file("cpbc_background_" + std::to_string(rank) +
                                   ".dat");
                if (!file.good())
                    break;
                int kind, i, j;
                while (file >> kind >> i >> j)
                {
                    const long key = cpbc_background_t::key(i, j);
                    if (kind == 0)
                        for (auto &v : background.psi0[key])
                            file >> v;
                    else if (kind == 2)
                    {
                        auto &corner = background.corner[key];
                        corner.resize(NUM_CCZ4_VARS);
                        for (auto &v : corner)
                            file >> v;
                    }
                    else
                        for (auto &v : background.state[key])
                            file >> v;
                }
            }
        }
        else if (missing)
        {
            CPBoundaryRHS<Potential> store_background(
                ccz4_params, m_p.cpbc_params, m_dx, m_p.sigma, potential,
                m_p.m_azimuthal, star_center(), domain_box, is_cp_face,
                nullptr, true);
            for (dit.begin(); dit.ok(); ++dit)
            {
                const Box valid_box = a_rhs.disjointBoxLayout()[dit];
                const FArrayBox &soln = a_soln[dit];
                FOR(idir)
                {
                    for (SideIterator sit; sit.ok(); ++sit)
                    {
                        if (!is_cp_face[idir][sit() == Side::Hi])
                            continue;
                        Box layer = adjCellBox(domain_box, idir, sit(), -1);
                        layer &= valid_box;
                        if (layer.isEmpty())
                            continue;
                        FArrayBox psi0(layer, NUM_CCZ4_VARS);
                        BoxLoops::loop(store_background, soln, psi0, layer,
                                       disable_simd());
                        for (BoxIterator bit(layer); bit.ok(); ++bit)
                        {
                            auto &entry = background.psi0[cpbc_background_t::key(
                                bit()[0], bit()[1])];
                            for (int c = 0; c < 6; ++c)
                                entry[c] = psi0(bit(), c);
                            if (psi0(bit(), NUM_CCZ4_VARS - 1) != 1.e300)
                            {
                                auto &corner =
                                    background.corner[cpbc_background_t::key(
                                        bit()[0], bit()[1])];
                                corner.resize(NUM_CCZ4_VARS);
                                for (int c = 0; c < NUM_CCZ4_VARS; ++c)
                                    corner[c] = psi0(bit(), c);
                            }
                        }
                        // the state also in the neighbours along the face
                        Box grown = grow(layer, 1);
                        grown &= soln.box();
                        for (BoxIterator bit(grown); bit.ok(); ++bit)
                        {
                            auto &entry =
                                background.state[cpbc_background_t::key(
                                    bit()[0], bit()[1])];
                            for (int c = 0; c < 6; ++c)
                                entry[c] = soln(bit(), c_A11 + c);
                            for (int c = 0; c < 3; ++c)
                                entry[6 + c] = soln(bit(), c_shift1 + c);
                        }
                    }
                }
            }
            std::ofstream file("cpbc_background_" + std::to_string(procID()) +
                               ".dat");
            file.precision(17);
            for (const auto &e : background.psi0)
            {
                file << 0 << " " << (e.first / 1048576 - 4096) << " "
                     << (e.first % 1048576 - 4096);
                for (double v : e.second)
                    file << " " << v;
                file << "\n";
            }
            for (const auto &e : background.state)
            {
                file << 1 << " " << (e.first / 1048576 - 4096) << " "
                     << (e.first % 1048576 - 4096);
                for (double v : e.second)
                    file << " " << v;
                file << "\n";
            }
            for (const auto &e : background.corner)
            {
                file << 2 << " " << (e.first / 1048576 - 4096) << " "
                     << (e.first % 1048576 - 4096);
                for (double v : e.second)
                    file << " " << v;
                file << "\n";
            }
            // files of a previous run on more ranks would be read at a
            // restart
            if (procID() == 0)
                for (int rank = numProc();; ++rank)
                    if (std::remove(("cpbc_background_" +
                                     std::to_string(rank) + ".dat")
                                        .c_str()) != 0)
                        break;
        }
    }

    CPBoundaryRHS<Potential> boundary_rhs(
        ccz4_params, m_p.cpbc_params, m_dx, m_p.sigma, potential,
        m_p.m_azimuthal, star_center(), domain_box, is_cp_face,
        m_p.cpbc_freeze_background ? &background : nullptr);
    for (dit.begin(); dit.ok(); ++dit)
    {
        const Box valid_box = a_rhs.disjointBoxLayout()[dit];
        FOR(idir)
        {
            for (SideIterator sit; sit.ok(); ++sit)
            {
                if (!is_cp_face[idir][sit() == Side::Hi])
                    continue;
                // (negative length: the cells inside the domain)
                Box layer = adjCellBox(domain_box, idir, sit(), -1);
                layer &= valid_box;
                if (layer.isEmpty())
                    continue;
                if (m_level > 0 && !m_p.cpbc_allow_refined_boundary)
                    MayDay::Error(
                        "A refined level touches a constraint preserving "
                        "boundary. This has not been tested: keep the "
                        "refined levels inside, or set "
                        "cpbc_allow_refined_boundary = 1.");
                BoxLoops::loop(boundary_rhs, a_soln[dit], a_rhs[dit], layer,
                               disable_simd());
            }
        }
    }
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
    const double R0 =
        (m_level < (int)m_p.tag_radii.size())
            ? m_p.tag_radii[m_level] * pow(2., m_level)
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
    if (m_p.boundary_test_diagnostics)
    {
        // norms over the whole grid, for the boundary tests
        auto max_abs = [&](int comp, double offset) {
            return std::max(red_ev.max(comp) - offset,
                            offset - red_ev.min(comp));
        };
        header.insert(header.end(),
                      {"L2_Theta", "L2_K", "max|Theta|", "max|K|",
                       "max|lapse-1|", "max|chi-1|", "max|A_ij|",
                       "max|Gamma^i|", "max|shift|", "max|B|", "max|h_ij-d_ij|"});
        double max_A = 0., max_Gamma = 0., max_shift = 0., max_B = 0.,
               max_h = 0.;
        for (int c = c_A11; c <= c_A33; ++c)
            max_A = std::max(max_A, max_abs(c, 0.));
        for (int c = 0; c < 3; ++c)
        {
            max_Gamma = std::max(max_Gamma, max_abs(c_Gamma1 + c, 0.));
            max_shift = std::max(max_shift, max_abs(c_shift1 + c, 0.));
            max_B = std::max(max_B, max_abs(c_B1 + c, 0.));
        }
        for (int c = c_h11; c <= c_h33; ++c)
            max_h = std::max(max_h,
                             max_abs(c, (c == c_h11 || c == c_h22 ||
                                         c == c_h33)
                                            ? 1.
                                            : 0.));
        values.insert(values.end(),
                      {red_ev.norm(c_Theta, 2, true), red_ev.norm(c_K, 2, true),
                       max_abs(c_Theta, 0.), max_abs(c_K, 0.),
                       max_abs(c_lapse, 1.), max_abs(c_chi, 1.), max_A,
                       max_Gamma, max_shift, max_B, max_h});
    }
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
