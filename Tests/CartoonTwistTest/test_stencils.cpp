// Test 5: the evolution's combined finite-difference stencils
// (in_plane_stencils for FourthOrderDerivatives in CCZ4CartoonTwist.hpp)
// against GRChombo's FourthOrderDerivatives routines, through the full
// right-hand side (derivatives, upwinded advection with both signs of the
// shift, dissipation) and the constraints, with and without vectorisation.
#include "BoxLoops.hpp"
#include "CCZ4CartoonTwist.hpp"
#include "ComplexPotential.hpp"
#include "UserVariables.hpp"
#include <cmath>
#include <cstdio>

// A derivative class that is not FourthOrderDerivatives itself selects the
// generic in_plane_stencils (the same stencils, evaluated by GRChombo's code)
struct GenericDerivatives : public FourthOrderDerivatives
{
    GenericDerivatives(double dx) : FourthOrderDerivatives(dx) {}
};

int main()
{
    const double dx = 0.07, m = 3.;
    const int Nx = 37, Ny = 29; // not multiples of the vector length
    Box in_box(IntVect(0, 0), IntVect(Nx - 1, Ny - 1));
    Box out_box = in_box;
    out_box.grow(-3);
    FArrayBox in(in_box, NUM_VARS);
    for (BoxIterator bit(in_box); bit.ok(); ++bit)
    {
        const IntVect iv = bit();
        const double x = (iv[0] + 0.5) * dx, y = (iv[1] + 0.5) * dx;
        for (int c = 0; c < NUM_VARS; ++c)
            in(iv, c) = 0.3 * std::sin(1.3 * x + 0.7 * c) *
                        std::cos(0.9 * y - 0.4 * c) +
                        0.05 * std::sin(3.1 * x * y + c);
        for (int c : {c_chi, c_h11, c_h22, c_h33, c_lapse})
            in(iv, c) += 1.2;
    }

    CCZ4_params_t<MovingPunctureGauge::params_t> ccz4;
    ccz4.kappa1 = 0.13; ccz4.kappa2 = -0.2; ccz4.kappa3 = 0.8;
    ccz4.covariantZ4 = true;
    ccz4.lapse_advec_coeff = 1.; ccz4.lapse_power = 1.; ccz4.lapse_coeff = 2.;
    ccz4.shift_Gamma_coeff = 0.75; ccz4.shift_advec_coeff = 0.5; ccz4.eta = 0.7;
    const auto p = CartoonTwist::make_params(ccz4, 0, 0.9);
    Potential::params_t pp{};
    pp.scalar_mass = 1.;
    pp.phi4_coeff = 0.3;
    Potential pot(pp);
    const double sigma = 0.3;

    double worst = 0.;
    for (int simd = 0; simd < 2; ++simd)
    {
        FArrayBox rhs[2], con[2];
        for (int k = 0; k < 2; ++k)
        {
            rhs[k].define(out_box, NUM_VARS);
            con[k].define(out_box, NUM_DIAGNOSTIC_VARS);
            rhs[k].setVal(0.);
            con[k].setVal(0.);
        }
        typedef CCZ4CartoonTwist<Potential, FourthOrderDerivatives> rhs_fast;
        typedef CCZ4CartoonTwist<Potential, GenericDerivatives> rhs_gen;
        typedef ConstraintsCartoonTwist<Potential, FourthOrderDerivatives> c_fast;
        typedef ConstraintsCartoonTwist<Potential, GenericDerivatives> c_gen;
        if (simd)
        {
            BoxLoops::loop(rhs_fast(p, dx, sigma, pot, m), in, rhs[0]);
            BoxLoops::loop(rhs_gen(p, dx, sigma, pot, m), in, rhs[1]);
            BoxLoops::loop(c_fast(p, dx, pot, m), in, con[0]);
            BoxLoops::loop(c_gen(p, dx, pot, m), in, con[1]);
        }
        else
        {
            BoxLoops::loop(rhs_fast(p, dx, sigma, pot, m), in, rhs[0], disable_simd());
            BoxLoops::loop(rhs_gen(p, dx, sigma, pot, m), in, rhs[1], disable_simd());
            BoxLoops::loop(c_fast(p, dx, pot, m), in, con[0], disable_simd());
            BoxLoops::loop(c_gen(p, dx, pot, m), in, con[1], disable_simd());
        }
        int npos = 0, nneg = 0;
        for (BoxIterator bit(out_box); bit.ok(); ++bit)
        {
            npos += in(bit(), c_shift1) > 0.;
            nneg += in(bit(), c_shift1) < 0.;
        }
        for (int which = 0; which < 2; ++which)
        {
            FArrayBox &a = which ? con[0] : rhs[0], &b = which ? con[1] : rhs[1];
            const int ncomp = which ? (int)c_mod_phi + 1 : (int)NUM_VARS;
            double w = 0.;
            int wc = -1;
            for (int c = 0; c < ncomp; ++c)
            {
                double scale = 0., diff = 0.;
                for (BoxIterator bit(out_box); bit.ok(); ++bit)
                {
                    scale = std::fmax(scale, std::fabs(b(bit(), c)));
                    diff = std::fmax(diff, std::fabs(a(bit(), c) - b(bit(), c)));
                }
                if (!(scale > 0.) || !(diff / scale <= w)) { if (!(diff/scale <= w)) { w = diff / scale; wc = c; } }
                if (!(scale > 0.)) { w = 1.; wc = c; }
            }
            std::printf("%s, %s: worst relative difference fast - generic "
                        "%.2e (component %d); shift_x > 0 at %d, < 0 at %d points\n",
                        simd ? "vectorised" : "scalar", which ? "constraints" : "rhs",
                        w, wc, npos, nneg);
            worst = std::fmax(worst, w);
        }
    }
    const bool ok = worst < 1e-11;
    std::printf("combined stencils: worst relative difference %.2e -> %s\n",
                worst, ok ? "PASS" : "FAIL");
    return ok ? 0 : 1;
}
