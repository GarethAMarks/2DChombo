// Test 1: the generalised cartoon lift inside the full RHS.
// For exact, genuinely 3D twisting data, the RHS computed from in-plane data
// plus the cartoon rules must equal the RHS computed from the exact 3D
// derivatives (same 3D core), for every variable.  Also checks the constraints.
#include "CartoonTwistLift.hpp"
#include "TestData.hpp"
#include "TestPotential.hpp"
#include <cmath>
#include <cstdio>

using namespace CartoonTwist;
constexpr int N = NUM_CCZ4_VARS;

int main(int argc, char **argv)
{
    static_assert(N == 29, "variable count");
    int m;
    auto pts = read_test_data(argv[1], m);
    params_t p;
    p.kappa1 = 0.13; p.kappa2 = -0.2; p.kappa3 = 0.8; p.covariantZ4 = false;
    p.lapse_advec_coeff = 1.; p.shift_advec_coeff = 0.5; p.eta = 0.7;
    p.lapse_power = 1.3; p.G_Newton = 0.9;
    TestPotential pot;
    double worst = 0., worst_fast = 0.;
    for (auto &tp : pts)
    {
        // ---- path A: 2D data + cartoon rules
        double v[N], dx[N], dy[N], dxx[N], dxy[N], dyy[N];
        for (int i = 0; i < N; ++i)
        {
            v[i] = tp.v[i];
            dx[i] = tp.d1[i][0];
            dy[i] = tp.d1[i][1];
            dxx[i] = tp.d2[i][0][0];
            dxy[i] = tp.d2[i][0][1];
            dyy[i] = tp.d2[i][1][1];
        }
        Vars3<double> varsA, advA, rhsA;
        Vars3<Tensor<1, double, 3>> d1A;
        Vars3<Tensor<2, double, 3>> d2A;
        lift(varsA, d1A, d2A, v, dx, dy, dxx, dxy, dyy, tp.y, (double)m);
        double adv[N];
        for (int i = 0; i < N; ++i)
            adv[i] = v[c_shift1] * dx[i] + v[c_shift2] * dy[i];
        add_z_advection(adv, v, v[c_shift3], tp.y, (double)m);
        pack(advA, adv);
        rhs3(rhsA, varsA, d1A, d2A, advA, p, pot);

        // ---- path B: exact 3D derivatives
        Vars3<double> varsB, advB, rhsB;
        Vars3<Tensor<1, double, 3>> d1B;
        Vars3<Tensor<2, double, 3>> d2B;
        pack(varsB, v);
        for (int k = 0; k < 3; ++k)
        {
            double buf[N];
            for (int i = 0; i < N; ++i)
                buf[i] = tp.d1[i][k];
            Vars3<double> tmp;
            pack(tmp, buf);
            set_component(d1B, tmp, k);
            for (int l = 0; l < 3; ++l)
            {
                for (int i = 0; i < N; ++i)
                    buf[i] = tp.d2[i][k][l];
                pack(tmp, buf);
                set_component(d2B, tmp, k, l);
            }
        }
        for (int i = 0; i < N; ++i)
            adv[i] = v[c_shift1] * tp.d1[i][0] + v[c_shift2] * tp.d1[i][1] +
                     v[c_shift3] * tp.d1[i][2];
        pack(advB, adv);
        rhs3(rhsB, varsB, d1B, d2B, advB, p, pot);

        // ---- path A': the evolution's direct lift (lift_fast) with the
        // reduced set of second derivatives must reproduce path A exactly
        {
            Vars3<double> varsF, rhsF;
            Vars3<Tensor<1, double, 3>> d1F;
            Diff2Vars3<Tensor<2, double, 3>> d2F;
            lift_fast(varsF, d1F, d2F, v, dx, dy, dxx, dxy, dyy, tp.y,
                      (double)m);
            rhs3(rhsF, varsF, d1F, d2F, advA, p, pot);
            double a[N], f[N];
            unpack(a, rhsA);
            unpack(f, rhsF);
            for (int i = 0; i < N; ++i)
                worst_fast = std::fmax(worst_fast, std::fabs(a[i] - f[i]));
            double HF;
            Tensor<1, double, 3> MF;
            emtensor3_t<double> eF;
            double HA2;
            Tensor<1, double, 3> MA2;
            emtensor3_t<double> eA2;
            constraints3(HF, MF, eF, varsF, d1F, d2F, p, pot);
            constraints3(HA2, MA2, eA2, varsA, d1A, d2A, p, pot);
            worst_fast = std::fmax(worst_fast, std::fabs(HF - HA2));
            for (int k = 0; k < 3; ++k)
                worst_fast = std::fmax(worst_fast, std::fabs(MF[k] - MA2[k]));
        }

        double a[N], b[N];
        unpack(a, rhsA);
        unpack(b, rhsB);
        double scale = 0, maxdiff = 0;
        int worst_i = -1;
        for (int i = 0; i < N; ++i)
        {
            scale = std::fmax(scale, std::fabs(b[i]));
            double d = std::fabs(a[i] - b[i]);
            if (d > maxdiff) { maxdiff = d; worst_i = i; }
        }
        // constraints
        double HA, HB;
        Tensor<1, double, 3> MA, MB;
        emtensor3_t<double> eA, eB;
        constraints3(HA, MA, eA, varsA, d1A, d2A, p, pot);
        constraints3(HB, MB, eB, varsB, d1B, d2B, p, pot);
        double cdiff = std::fabs(HA - HB);
        for (int k = 0; k < 3; ++k) cdiff = std::fmax(cdiff, std::fabs(MA[k] - MB[k]));
        std::printf("x=%+.3f y=%.3f  max|rhs|=%.3e  max|lift-3D|=%.2e (var %d)  "
                    "constraints diff=%.2e  |Mom_z|=%.3e |S_z|=%.3e\n",
                    tp.x, tp.y, scale, maxdiff, worst_i, cdiff, std::fabs(MB[2]),
                    std::fabs(eB.Si[2]));
        worst = std::fmax(worst, std::fmax(maxdiff / scale, cdiff));
    }
    // inverse_cbrt (Newton near 1, pow elsewhere) against pow
    double worst_cbrt = 0.;
    for (int i = 0; i <= 4000; ++i)
    {
        const double d = 0.5 + 1.5 * i / 4000.; // 0.5 ... 2, through 0.9, 1.1
        worst_cbrt = std::fmax(worst_cbrt, std::fabs(inverse_cbrt(d) /
                                                      std::pow(d, -1. / 3.) -
                                                  1.));
    }
    for (double e : {1e-16, 1e-12, 1e-8, 1e-4, 0.0999999, 0.1, 0.1000001})
        for (double sgn : {-1., 1.})
        {
            const double d = 1. + sgn * e;
            worst_cbrt =
                std::fmax(worst_cbrt, std::fabs(inverse_cbrt(d) /
                                                    std::pow(d, -1. / 3.) -
                                                1.));
        }
    const bool ok = worst < 1e-11 && worst_fast == 0. && worst_cbrt < 5e-16;
    std::printf("%s: m=%d worst relative difference %.2e, lift_fast - lift "
                "%.1e, inverse_cbrt/pow - 1 %.1e -> %s\n",
                argv[1], m, worst, worst_fast, worst_cbrt,
                ok ? "PASS" : "FAIL");
    return ok ? 0 : 1;
}
