#ifndef TESTPOTENTIAL_HPP_
#define TESTPOTENTIAL_HPP_
// mini + quartic potential in the 2DChombo convention:
// V = mu^2 |phi|^2 + lambda/2 |phi|^4, dV/d|phi|^2 = mu^2 + lambda |phi|^2
struct TestPotential
{
    double mu2 = 1.0, lambda = 0.7;
    template <class data_t, template <typename> class vars_t>
    void compute_potential(data_t &V, data_t &dV, const vars_t<data_t> &vars) const
    {
        const data_t p2 = vars.phi * vars.phi + vars.phi_Im * vars.phi_Im;
        V = mu2 * p2 + 0.5 * lambda * p2 * p2;
        dV = mu2 + lambda * p2;
    }
};
#endif
