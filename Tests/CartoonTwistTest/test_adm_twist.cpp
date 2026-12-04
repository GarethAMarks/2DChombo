// ADM mass and angular momentum of quasi-isotropic Kerr from the twist
// cartoon integrands (ADMQuantitiesTwist), on a uniform box, integrated over
// coordinate spheres.  Usage: test_adm_twist M a dx
#include "ADMQuantitiesTwist.hpp"
#include "BoxLoops.hpp"
#include "TestADM.hpp"
#include "UserVariables.hpp"
#include <cstdio>
#include <cstdlib>

int main(int argc, char **argv)
{
    const double M = atof(argv[1]), a = atof(argv[2]), dx = atof(argv[3]);
    const double L = 64., x0 = L, y0 = 2.;
    const int Nx = (int)std::lround(2. * L / dx), Ny = (int)std::lround((L + y0) / dx);
    Box in_box(IntVect(0, 0), IntVect(Nx - 1, Ny - 1));
    Box out_box = in_box;
    out_box.grow(-3);
    FArrayBox in(in_box, NUM_VARS), out(out_box, 2);
    in.setVal(0.);
    out.setVal(0.);
    const int hc[3][3] = {{c_h11, c_h12, c_h13}, {c_h12, c_h22, c_h23}, {c_h13, c_h23, c_h33}};
    const int Ac[3][3] = {{c_A11, c_A12, c_A13}, {c_A12, c_A22, c_A23}, {c_A13, c_A23, c_A33}};
    for (BoxIterator bit(in_box); bit.ok(); ++bit)
    {
        const IntVect iv = bit();
        const double x = (iv[0] + 0.5) * dx - x0, y = (iv[1] + 0.5) * dx - y0;
        double g[3][3], K[3][3], gu[3][3], det;
        kerr_cartoon(x, y, M, a, g, K);
        inverse3(g, gu, det);
        double trK = 0.;
        for (int i = 0; i < 3; ++i)
            for (int j = 0; j < 3; ++j) trK += gu[i][j] * K[i][j];
        const double chi = std::pow(det, -1. / 3.);
        in(iv, c_chi) = chi;
        in(iv, c_K) = trK;
        in(iv, c_lapse) = 1.;
        for (int i = 0; i < 3; ++i)
            for (int j = i; j < 3; ++j)
            {
                in(iv, hc[i][j]) = chi * g[i][j];
                in(iv, Ac[i][j]) = chi * (K[i][j] - g[i][j] * trK / 3.);
            }
    }
    std::array<double, CH_SPACEDIM> center = {x0, y0};
    BoxLoops::loop(ADMQuantitiesTwist(center, dx, 0, 1), in, out, disable_simd());

    printf("# twist cartoon, Kerr M=%g a=%g dx=%g\n#   R        M_ADM(R)       J_ADM(R)\n", M, a, dx);
    for (double R : {5., 10., 20., 40., 60.})
    {
        double res[2];
        for (int c = 0; c < 2; ++c)
        {
            auto f = [&](int i, int j) { return out(IntVect(i, j), c); };
            res[c] = sphere_integral(
                [&](double x, double y) { return interp4(f, x, y, dx, x0, y0); }, R);
        }
        printf("%6.1f  %.8f  %.8f\n", R, res[0], res[1]);
    }
    return 0;
}
