/* GRChombo
 * Copyright 2012 The GRChombo collaboration.
 * Please refer to LICENSE in GRChombo's root directory.
 */

#ifndef RADIUSTAGGINGCRITERION_HPP_
#define RADIUSTAGGINGCRITERION_HPP_

#include "Cell.hpp"
#include "Coordinates.hpp"
#include "UserVariables.hpp"
#include "simd.hpp"

/// Fixed mesh refinement around the star: level l is refined (tagged) inside
/// r < R0 / 2^l, r measured from the star centre on the axis.  With a_chi_max
/// set, only cells with chi < a_chi_max are tagged (refinement that appears
/// once a black hole forms; needs regridding).
class RadiusTaggingCriterion
{
  public:
    RadiusTaggingCriterion(double a_dx, int a_level, double a_R0,
                           const std::array<double, CH_SPACEDIM> &a_center,
                           double a_chi_max = 1e30)
        : m_dx(a_dx), m_R(a_R0 / pow(2., a_level)), m_center(a_center),
          m_chi_max(a_chi_max)
    {
    }

    template <class data_t> void compute(Cell<data_t> current_cell) const
    {
        const Coordinates<data_t> coords(current_cell, m_dx, m_center);
        const data_t r = sqrt(coords.x * coords.x + coords.y * coords.y);
        const data_t chi = current_cell.load_vars(c_chi);
        const data_t in_r =
            simd_conditional(simd_compare_lt(r, m_R), data_t(1.), data_t(0.));
        const data_t criterion = simd_conditional(
            simd_compare_lt(chi, data_t(m_chi_max)), in_r, data_t(0.));
        current_cell.store_vars(criterion, 0);
    }

  protected:
    const double m_dx, m_R, m_chi_max;
    const std::array<double, CH_SPACEDIM> m_center;
};

#endif /* RADIUSTAGGINGCRITERION_HPP_ */
