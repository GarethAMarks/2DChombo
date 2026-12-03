// Dumps the RHS of the new 3D core (exact 3D derivative path) for each test
// point, for comparison with GRChombo's 3D CCZ4RHS and the original cartoon.
// usage: dump_new DATAFILE G_Newton normalise(0/1) covariantZ4(0/1)
#include "CartoonTwistLift.hpp"
#include "TestData.hpp"
#include "TestPotential.hpp"
#include "TestNormalise.hpp"
#include <cstdio>
#include <cstdlib>
using namespace CartoonTwist;
constexpr int N = NUM_CCZ4_VARS;
int main(int argc, char **argv)
{
    int m;
    auto pts = read_test_data(argv[1], m);
    params_t p;
    p.kappa1 = 0.13; p.kappa2 = -0.2; p.kappa3 = 0.8;
    p.covariantZ4 = std::atoi(argv[4]);
    p.lapse_advec_coeff = 1.; p.shift_advec_coeff = 0.5; p.eta = 0.7;
    p.lapse_power = 1.3; p.G_Newton = std::atof(argv[2]);
    const int norm = std::atoi(argv[3]);
    TestPotential pot;
    for (auto &tp : pts)
    {
        if (norm) normalise(tp);
        if (norm > 1) set_gamma_constraint_satisfying(tp);
        double v[N], adv[N];
        for (int i = 0; i < N; ++i) v[i] = tp.v[i];
        Vars3<double> vars, advec, rhs;
        Vars3<Tensor<1, double, 3>> d1;
        Vars3<Tensor<2, double, 3>> d2;
        pack(vars, v);
        for (int k = 0; k < 3; ++k)
        {
            double buf[N];
            Vars3<double> tmp;
            for (int i = 0; i < N; ++i) buf[i] = tp.d1[i][k];
            pack(tmp, buf);
            set_component(d1, tmp, k);
            for (int l = 0; l < 3; ++l)
            {
                for (int i = 0; i < N; ++i) buf[i] = tp.d2[i][k][l];
                pack(tmp, buf);
                set_component(d2, tmp, k, l);
            }
        }
        for (int i = 0; i < N; ++i)
            adv[i] = v[c_shift1] * tp.d1[i][0] + v[c_shift2] * tp.d1[i][1] +
                     v[c_shift3] * tp.d1[i][2];
        pack(advec, adv);
        rhs3(rhs, vars, d1, d2, advec, p, pot);
        double out[N];
        unpack(out, rhs);
        for (int i = 0; i < N; ++i) std::printf("%.17e ", out[i]);
        std::printf("\n");
    }
}
