// ADM mass of quasi-isotropic Kerr from the ORIGINAL cartoon ADMQuantities
// (Source/CCZ4/ADMQuantities.hpp, 2D variables h, hww), on a uniform box,
// integrated over coordinate spheres.  Also prints what the ScalarField_2D
// example used to report: the volume sum of the integrand x 2 pi y.
// Usage: test_adm_old M a dx
#include "ADMQuantities.hpp"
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
    FArrayBox in(in_box, NUM_VARS), out(out_box, NUM_DIAGNOSTIC_VARS);
    in.setVal(0.);
    out.setVal(0.);
    for (BoxIterator bit(in_box); bit.ok(); ++bit)
    {
        const IntVect iv = bit();
        const double x = (iv[0] + 0.5) * dx - x0, y = (iv[1] + 0.5) * dx - y0;
        double g[3][3], K[3][3], gu[3][3], det;
        kerr_cartoon(x, y, M, a, g, K); // g_xz = g_yz = 0 for Kerr
        inverse3(g, gu, det);
        const double chi = std::pow(det, -1. / 3.);
        in(iv, c_chi) = chi;
        in(iv, c_h11) = chi * g[0][0];
        in(iv, c_h12) = chi * g[0][1];
        in(iv, c_h22) = chi * g[1][1];
        in(iv, c_hww) = chi * g[2][2];
        in(iv, c_lapse) = 1.;
    }
    std::array<double, CH_SPACEDIM> center = {x0, y0};
    BoxLoops::loop(ADMQuantities(center, dx, c_Madm), in, out, disable_simd());

    // what ScalarField_2D reported before: sum over cells (y > 0) of the
    // integrand x 2 pi y x dx^2 (its AMRReductions::sum)
    double old_sum = 0.;
    for (BoxIterator bit(out_box); bit.ok(); ++bit)
    {
        const double y = (bit()[1] + 0.5) * dx - y0;
        if (y > 0.) old_sum += out(bit(), c_Madm) * 2. * M_PI * y * dx * dx;
    }

    printf("# original cartoon, Kerr M=%g a=%g dx=%g\n", M, a, dx);
    printf("# old report (volume sum of integrand x 2 pi y over the box): %.6f\n", old_sum);
    printf("#   R        M_ADM(R)\n");
    for (double R : {5., 10., 20., 40., 60.})
    {
        auto f = [&](int i, int j) { return out(IntVect(i, j), c_Madm); };
        const double m = sphere_integral(
            [&](double x, double y) { return interp4(f, x, y, dx, x0, y0); }, R);
        printf("%6.1f  %.8f\n", R, m);
    }
    return 0;
}
