/* GRChombo
 * Copyright 2012 The GRChombo collaboration.
 * Please refer to LICENSE in GRChombo's root directory.
 */

#ifndef ROTATINGBS2DLEVEL_HPP_
#define ROTATINGBS2DLEVEL_HPP_

#include "BHAMR.hpp"
#include "DefaultLevelFactory.hpp"
#include "GRAMRLevel.hpp"

class RotatingBS2DLevel : public GRAMRLevel
{
    friend class DefaultLevelFactory<RotatingBS2DLevel>;
    using GRAMRLevel::GRAMRLevel;
    BHAMR &m_bh_amr = dynamic_cast<BHAMR &>(m_gr_amr);

    virtual void specificAdvance() override;
    virtual void initialData() override;
    virtual void prePlotLevel() override;
    virtual void specificEvalRHS(GRLevelData &a_soln, GRLevelData &a_rhs,
                                 const double a_time) override;
    virtual void specificUpdateODE(GRLevelData &a_soln,
                                   const GRLevelData &a_rhs,
                                   Real a_dt) override;
    virtual void computeTaggingCriterion(FArrayBox &tagging_criterion,
                                         const FArrayBox &current_state,
                                         const double a_maximum) override;
    virtual void specificPostTimeStep() override;

    /// replaces the right-hand side in the outermost cells of the domain at
    /// the boundaries of type CONSTRAINT_PRESERVING_BC
    void constraintPreservingBoundaryRHS(GRLevelData &a_soln,
                                         GRLevelData &a_rhs);

    std::array<double, CH_SPACEDIM> star_center() const
    {
        return {m_p.star_center_x, 0.};
    }
};

#endif /* ROTATINGBS2DLEVEL_HPP_ */
