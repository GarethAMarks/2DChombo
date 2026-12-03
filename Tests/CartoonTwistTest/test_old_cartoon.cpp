// Evaluates the ORIGINAL twist-free cartoon RHS (Source/Cartoon/CCZ4Cartoon)
// on exact twist-free, m = 0 test data (2D data only), and prints it in the
// variable order of the new twist layout so that it can be compared with
// dump_new.  Compiled against the original 2D variable layout.
#include "ComplexPotential.hpp" // must precede CCZ4Cartoon (default template arg)
#include "CCZ4Cartoon.hpp"
#include "MovingPunctureGauge.hpp"
#include "TestData.hpp"
#include "TestNormalise.hpp"
#include <cstdio>
#include <cstdlib>

// new-layout indices (CCZ4CartoonTwistUserVariables.hpp)
enum { n_chi, n_h11, n_h12, n_h13, n_h22, n_h23, n_h33, n_K, n_A11, n_A12, n_A13,
       n_A22, n_A23, n_A33, n_Theta, n_G1, n_G2, n_G3, n_lapse, n_s1, n_s2, n_s3,
       n_B1, n_B2, n_B3, n_phi, n_phi_Im, n_Pi, n_Pi_Im };

using Old = CCZ4Cartoon<MovingPunctureGauge, FourthOrderDerivatives, Potential>;
struct Exposed : public Old
{
    using Old::Old;
    template <class... Ts> void run(Ts &&...args) const
    {
        this->rhs_equation(std::forward<Ts>(args)...);
    }
};

template <class T, class F> void fill(Old::Vars<T> &v, F get)
{
    v.chi = get(n_chi); v.K = get(n_K); v.Theta = get(n_Theta);
    v.lapse = get(n_lapse);
    v.h[0][0] = get(n_h11); v.h[0][1] = v.h[1][0] = get(n_h12); v.h[1][1] = get(n_h22);
    v.hww = get(n_h33);
    v.A[0][0] = get(n_A11); v.A[0][1] = v.A[1][0] = get(n_A12); v.A[1][1] = get(n_A22);
    v.Aww = get(n_A33);
    for (int i = 0; i < 2; ++i)
    {
        v.Gamma[i] = get(n_G1 + i); v.shift[i] = get(n_s1 + i); v.B[i] = get(n_B1 + i);
    }
    v.phi = get(n_phi); v.phi_Im = get(n_phi_Im); v.Pi = get(n_Pi); v.Pi_Im = get(n_Pi_Im);
}

int main(int argc, char **argv)
{
    int m;
    auto pts = read_test_data(argv[1], m);
    CCZ4_params_t<MovingPunctureGauge::params_t> params;
    params.kappa1 = 0.13; params.kappa2 = -0.2; params.kappa3 = 0.8;
    params.covariantZ4 = true; // the original cartoon always uses covariant Z4
    params.lapse_advec_coeff = 1.; params.shift_advec_coeff = 0.5; params.eta = 0.7;
    params.lapse_power = 1.3; params.lapse_coeff = 2.; params.shift_Gamma_coeff = 0.75;
    Potential::params_t pp;
    pp.scalar_mass = 1.0; pp.phi4_coeff = 0.7; pp.solitonic = false;
    Exposed old(params, 0.1, 0., Potential(pp), 0.9, Old::CCZ4::USE_CCZ4);

    for (auto &tp : pts)
    {
        normalise(tp);
        if (argc > 2 && std::atoi(argv[2]) > 1) set_gamma_constraint_satisfying(tp);
        Old::Vars<double> vars, advec, rhs;
        Old::Vars<Tensor<1, double>> d1;
        Old::Diff2Vars<Tensor<2, double>> d2;
        fill(vars, [&](int i) { return tp.v[i]; });
        fill(advec, [&](int i) { return tp.v[n_s1] * tp.d1[i][0] + tp.v[n_s2] * tp.d1[i][1]; });
        fill(d1, [&](int i) { return Tensor<1, double>{tp.d1[i][0], tp.d1[i][1]}; });
        // Diff2Vars has only some members: fill them by hand
        auto t2 = [&](int i) {
            Tensor<2, double> t;
            for (int k = 0; k < 2; ++k) for (int l = 0; l < 2; ++l) t[k][l] = tp.d2[i][k][l];
            return t;
        };
        d2.chi = t2(n_chi); d2.lapse = t2(n_lapse); d2.phi = t2(n_phi); d2.phi_Im = t2(n_phi_Im);
        d2.hww = t2(n_h33); d2.Aww = t2(n_A33);
        d2.h[0][0] = t2(n_h11); d2.h[0][1] = d2.h[1][0] = t2(n_h12); d2.h[1][1] = t2(n_h22);
        for (int i = 0; i < 2; ++i) d2.shift[i] = t2(n_s1 + i);

        old.run(rhs, vars, d1, d2, advec, tp.y);

        double out[29] = {0};
        out[n_chi] = rhs.chi; out[n_K] = rhs.K; out[n_Theta] = rhs.Theta; out[n_lapse] = rhs.lapse;
        out[n_h11] = rhs.h[0][0]; out[n_h12] = rhs.h[0][1]; out[n_h22] = rhs.h[1][1]; out[n_h33] = rhs.hww;
        out[n_A11] = rhs.A[0][0]; out[n_A12] = rhs.A[0][1]; out[n_A22] = rhs.A[1][1]; out[n_A33] = rhs.Aww;
        for (int i = 0; i < 2; ++i)
        {
            out[n_G1 + i] = rhs.Gamma[i]; out[n_s1 + i] = rhs.shift[i]; out[n_B1 + i] = rhs.B[i];
        }
        out[n_phi] = rhs.phi; out[n_phi_Im] = rhs.phi_Im; out[n_Pi] = rhs.Pi; out[n_Pi_Im] = rhs.Pi_Im;
        for (int i = 0; i < 29; ++i) std::printf("%.17e ", out[i]);
        std::printf("\n");
    }
}
