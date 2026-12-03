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
    double worst = 0.;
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
    std::printf("%s: m=%d worst relative difference %.2e -> %s\n", argv[1], m,
                worst, worst < 1e-11 ? "PASS" : "FAIL");
    return worst < 1e-11 ? 0 : 1;
}
