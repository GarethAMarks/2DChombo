/* GRChombo
 * Copyright 2012 The GRChombo collaboration.
 * Please refer to LICENSE in GRChombo's root directory.
 */

#ifndef FLATTESTINITIALDATA_HPP_
#define FLATTESTINITIALDATA_HPP_

// Flat space with small perturbations, for tests of the outer boundary
// conditions (Docs/cpbc/README.md): Gaussian pulses of width `width` about
// the centre in the lapse (gauge wave), in Theta (constraint violating
// wave), in A_12 (violates the momentum constraint), in h_13, h_23 (an
// odd-parity, i.e. twisting, gravitational wave: transverse and trace free,
// so it satisfies the linearised constraints at a moment of time symmetry)
// and in the real part of the scalar field; and random noise in every
// variable (robust stability test).

#include "CCZ4CartoonTwistUserVariables.hpp"
#include "Cell.hpp"
#include <array>
#include <cmath>
#include <cstdint>

namespace CartoonTwist
{
struct flat_test_params_t
{
    double lapse_amplitude = 0.;
    double theta_amplitude = 0.;
    double momentum_amplitude = 0.;
    double gw_amplitude = 0.;
    double scalar_amplitude = 0.;
    double width = 2.;
    double noise_amplitude = 0.;
    int noise_seed = 1;
};

/// uniform in [-1, 1], a fixed function of its arguments (the same on any
/// box layout and number of ranks)
inline double hash_noise(int i, int j, int comp, int seed)
{
    std::uint64_t z =
        (std::uint64_t)(i + 1000000) * 0x9E3779B97F4A7C15ULL ^
        (std::uint64_t)(j + 1000000) * 0xBF58476D1CE4E5B9ULL ^
        (std::uint64_t)(comp + 1 + 1000 * seed) * 0x94D049BB133111EBULL;
    z ^= z >> 30;
    z *= 0xBF58476D1CE4E5B9ULL;
    z ^= z >> 27;
    z *= 0x94D049BB133111EBULL;
    z ^= z >> 31;
    return 2. * (double)(z >> 11) * (1. / 9007199254740992.) - 1.;
}
} // namespace CartoonTwist

class FlatTestInitialData
{
  public:
    FlatTestInitialData(const CartoonTwist::flat_test_params_t &a_params,
                        double a_dx,
                        const std::array<double, CH_SPACEDIM> &a_center)
        : m_params(a_params), m_dx(a_dx), m_center(a_center)
    {
    }

    void compute(Cell<double> current_cell) const
    {
        const IntVect iv = current_cell.get_int_vect();
        const double x = (iv[0] + 0.5) * m_dx - m_center[0];
        const double y = (iv[1] + 0.5) * m_dx - m_center[1];
        const double w2 = m_params.width * m_params.width;
        const double g = std::exp(-(x * x + y * y) / w2);

        double v[NUM_CCZ4_VARS];
        for (int i = 0; i < NUM_CCZ4_VARS; ++i)
            v[i] = 0.;
        v[c_chi] = 1.;
        v[c_h11] = 1.;
        v[c_h22] = 1.;
        v[c_h33] = 1.;
        v[c_lapse] = 1. + m_params.lapse_amplitude * g;
        v[c_Theta] = m_params.theta_amplitude * g;
        v[c_A12] = m_params.momentum_amplitude * y / m_params.width * g;
        // h_x phi = rho^2 d_rho w + 4 rho w, h_rho phi = - rho^2 d_x w
        // with w = amplitude exp(-r^2 / width^2) / width^2
        const double wgw = m_params.gw_amplitude * g / w2;
        v[c_h13] = y * y * (-2. * y / w2) * wgw + 4. * y * wgw;
        v[c_h23] = -y * y * (-2. * x / w2) * wgw;
        v[c_phi] = m_params.scalar_amplitude * g;
        for (int i = 0; i < NUM_CCZ4_VARS; ++i)
            current_cell.store_vars(v[i], i);
    }

  protected:
    const CartoonTwist::flat_test_params_t m_params;
    const double m_dx;
    const std::array<double, CH_SPACEDIM> m_center;
};

/// adds the noise (after the Gamma^i have been computed)
class FlatTestNoise
{
  public:
    FlatTestNoise(double a_amplitude, int a_seed, int a_level)
        : m_amplitude(a_amplitude), m_seed(a_seed + 17 * a_level)
    {
    }

    void compute(Cell<double> current_cell) const
    {
        const IntVect iv = current_cell.get_int_vect();
        for (int i = 0; i < NUM_CCZ4_VARS; ++i)
        {
            current_cell.store_vars(
                current_cell.load_vars(i) +
                    m_amplitude *
                        CartoonTwist::hash_noise(iv[0], iv[1], i, m_seed),
                i);
        }
    }

  protected:
    const double m_amplitude;
    const int m_seed;
};

#endif /* FLATTESTINITIALDATA_HPP_ */
