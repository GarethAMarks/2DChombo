// Evaluates GRChombo's own 3D CCZ4RHS::rhs_equation (vacuum CCZ4 + moving
// puncture gauge, CH_SPACEDIM = 3) on the exact 3D test data and prints it in
// the twist-cartoon variable order (scalar-field slots zero).  Compared with
// dump_new run with G_Newton = 0 this checks the 3D transcription in
// CCZ4CartoonTwistCore.hpp.
// usage: test_grchombo3d DATAFILE normalise covariantZ4
#include "CCZ4RHS.hpp"
#include "TestData.hpp"
#include "TestNormalise.hpp"
#include <cstdio>
#include <cstdlib>

using Base = CCZ4RHS<MovingPunctureGauge, FourthOrderDerivatives>;
struct Exposed : public Base
{
    using Base::Base;
    template <class... Ts> void run(Ts &&...args) const
    {
        this->rhs_equation(std::forward<Ts>(args)...);
    }
};

int main(int argc, char **argv)
{
    int m;
    auto pts = read_test_data(argv[1], m);
    const int norm = std::atoi(argv[2]);
    CCZ4_params_t<MovingPunctureGauge::params_t> params;
    params.kappa1 = 0.13; params.kappa2 = -0.2; params.kappa3 = 0.8;
    params.covariantZ4 = std::atoi(argv[3]);
    params.lapse_advec_coeff = 1.; params.shift_advec_coeff = 0.5; params.eta = 0.7;
    params.lapse_power = 1.3; params.lapse_coeff = 2.; params.shift_Gamma_coeff = 0.75;
    Exposed ccz4(params, 0.1, 0., Base::USE_CCZ4);
    for (auto &tp : pts)
    {
        if (norm) normalise(tp);
        if (norm > 1) set_gamma_constraint_satisfying(tp);
        Base::Vars<double> vars, advec, rhs;
        Base::Vars<Tensor<1, double>> d1;
        Base::Diff2Vars<Tensor<2, double>> d2;
        vars.enum_mapping([&](const int &i, double &v) { v = tp.v[i]; });
        advec.enum_mapping([&](const int &i, double &v) {
            v = 0;
            for (int k = 0; k < 3; ++k) v += tp.v[c_shift1 + k] * tp.d1[i][k];
        });
        d1.enum_mapping([&](const int &i, Tensor<1, double> &v) {
            for (int k = 0; k < 3; ++k) v[k] = tp.d1[i][k];
        });
        d2.enum_mapping([&](const int &i, Tensor<2, double> &v) {
            for (int k = 0; k < 3; ++k) for (int l = 0; l < 3; ++l) v[k][l] = tp.d2[i][k][l];
        });
        ccz4.run(rhs, vars, d1, d2, advec);
        double out[NUM_VARS] = {0};
        rhs.enum_mapping([&](const int &i, double &v) { out[i] = v; });
        for (int i : {c_phi, c_phi_Im, c_Pi, c_Pi_Im}) out[i] = 0;
        for (int i = 0; i < NUM_VARS; ++i) std::printf("%.17e ", out[i]);
        std::printf("\n");
    }
}
