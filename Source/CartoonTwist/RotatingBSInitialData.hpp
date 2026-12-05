/* GRChombo
 * Copyright 2012 The GRChombo collaboration.
 * Please refer to LICENSE in GRChombo's root directory.
 */

#ifndef ROTATINGBSINITIALDATA_HPP_
#define ROTATINGBSINITIALDATA_HPP_

// Initial data for a rotating boson star from the rotating BS solver
// (https://github.com/garethamarks/rotating_bs_solver), read from the
// solver's `bs3d_cartesian.dat` (write it with `output_cartesian_values = 1`).
//
// The solver file holds 3+1 data in *its* Cartesian components
// (x_s, y_s, z_s) with z_s the rotation axis, on its (r, theta) nodes in the
// half plane varphi_s = 0 (y_s = 0, x_s >= 0), in the normalisation
//   action -dPhi* dPhi - U,  Pi_s = n^a d_a Phi.
// The 2DChombo cartoon plane is (x, y, z = 0) with x the axis and y >= 0 the
// cylindrical radius, so  x = z_s, y = x_s, z = y_s  (a cyclic, hence
// orientation-preserving, relabelling: the solver's varphi_s and the cartoon
// rotation angle p agree, and so does the e^{i m varphi} convention).  The
// GRChombo complex field has action -1/2 |dphi|^2 - V/2 and
// Pi = -n^a d_a phi, hence
//   phi + i phi_Im = sqrt(2) Phi,   Pi + i Pi_Im = -sqrt(2) Pi_s.
// The conformal variables follow as chi = det(gamma)^(-1/3), h = chi gamma,
// K = gamma^ij K_ij, A_ij = chi (K_ij - gamma_ij K / 3), Theta = B = 0; the
// lapse and shift of the stationary solution are kept.  Gamma^i must be
// computed afterwards (GammaCartoonTwistCalculator).
//
// Hairy black holes (solver bh_rh > 0, header line "# black hole: bh_rh = rH"):
// the file covers both sheets of the Einstein-Rosen bridge, r < rH being the
// image of r > rH under r -> rH^2/r, with the signed stationary lapse.  gamma_ij
// and K_ij grow like psi^4, psi = 1 + rH/r, toward the puncture r -> 0, so
// they are interpolated divided by psi^4 (smooth through r = 0) and multiplied
// back.  The evolution starts from the pre-collapsed lapse chi^(1/2) (as
// KerrTwistInitialData); the stationary shift is kept.

#include "Cell.hpp"
#include "Coordinates.hpp"
#include "UserVariables.hpp"
#include "simd.hpp"
#include <cmath>
#include <fstream>
#include <map>
#include <memory>
#include <sstream>
#include <string>
#include <vector>

class RotatingBSData
{
  public:
    // columns of bs3d_cartesian.dat
    enum
    {
        col_r, col_theta, col_varphi, col_x, col_y, col_z, col_alpha,
        col_bx, col_by, col_bz,
        col_gxx, col_gxy, col_gxz, col_gyy, col_gyz, col_gzz,
        col_Kxx, col_Kxy, col_Kxz, col_Kyy, col_Kyz, col_Kzz,
        col_Phi_re, col_Phi_im, col_Pi_re, col_Pi_im,
        col_rho, col_Sx, col_Sy, col_Sz,
        // optional (solver rsf_ring = 1): massless real scalar field and
        // Pi_rsf = n^a d_a psi_rsf (zero when absent)
        col_rsf, col_rsf_Pi,
        NUM_COLS_USED
    };

    bool has_rsf = false;
    double bh_rh = 0.; // > 0: hairy black hole (both sheets, see above)

    int m_azimuthal = 0;
    std::vector<double> r, theta;
    std::vector<double> u; // r / (r + r_scale), the interpolation variable
    double r_scale;
    // data[(ir * Ntheta + jt) * NUM_COLS_USED + col]
    std::vector<double> data;

    explicit RotatingBSData(const std::string &a_file)
    {
        std::ifstream in(a_file);
        if (!in)
            MayDay::Error(("RotatingBSData: cannot open " + a_file).c_str());
        std::string line;
        std::vector<std::vector<double>> rows;
        while (std::getline(in, line))
        {
            if (line.empty())
                continue;
            if (line[0] == '#')
            {
                const auto pos = line.find(", m = ");
                if (pos != std::string::npos)
                    m_azimuthal = std::stoi(line.substr(pos + 6));
                const auto pbh = line.find("bh_rh = ");
                if (pbh != std::string::npos)
                    bh_rh = std::stod(line.substr(pbh + 8));
                continue;
            }
            std::istringstream ss(line);
            std::vector<double> row;
            double v;
            while (ss >> v)
                row.push_back(v);
            if (row.size() < col_rsf)
                MayDay::Error("RotatingBSData: need scalar-matter columns");
            if (row.size() >= NUM_COLS_USED)
                has_rsf = true;
            if (std::abs(row[col_varphi]) > 1e-12)
                continue; // full_cartesian_grid files: keep varphi = 0 only
            row.resize(NUM_COLS_USED);
            rows.push_back(row);
        }
        // rows run over r (slow) then theta
        for (auto &row : rows)
        {
            if (r.empty() || row[col_r] != r.back())
                r.push_back(row[col_r]);
        }
        // interpolate in u = r / (r + r_scale) rather than in r: the solver's
        // radial nodes are compactified (spacing grows ~ r^2 far out), and
        // the far field (g - 1 ~ M/r, K ~ J/r^3) is smooth in u up to r = inf
        // but poorly represented by cubics in r on those sparse nodes, which
        // spoils derivatives there (e.g. the ADM mass integrand)
        // (black hole: the middle of the outer sheet, the second half of r)
        r_scale = r[bh_rh > 0. ? (3 * r.size()) / 4 : r.size() / 2];
        for (double ri : r)
            u.push_back(ri / (ri + r_scale));
        const size_t Nt = rows.size() / r.size();
        if (Nt * r.size() != rows.size())
            MayDay::Error("RotatingBSData: file is not an r x theta grid");
        for (size_t j = 0; j < Nt; ++j)
            theta.push_back(rows[j][col_theta]);
        data.resize(rows.size() * NUM_COLS_USED);
        for (size_t n = 0; n < rows.size(); ++n)
        {
            const double p4 = psi4(rows[n][col_r]);
            for (int c = 0; c < NUM_COLS_USED; ++c)
                data[n * NUM_COLS_USED + c] =
                    rows[n][c] / (is_psi4_col(c) ? p4 : 1.);
        }
        pout() << "RotatingBSData: read " << a_file
               << (has_rsf ? " (with a real scalar field)" : "") << ": " << r.size()
               << " x " << Nt << " (r x theta) points, r_max = " << r.back()
               << ", m = " << m_azimuthal;
        if (bh_rh > 0.)
            pout() << ", black hole with rH = " << bh_rh << " (r_min = "
                   << r.front() << ")";
        pout() << endl;
    }

    /// psi^4 with psi = 1 + rH/r (1 without a black hole)
    double psi4(double a_r) const
    {
        if (bh_rh <= 0.)
            return 1.;
        const double psi = 1. + bh_rh / a_r;
        return psi * psi * psi * psi;
    }
    static bool is_psi4_col(int c)
    {
        return (c >= col_gxx && c <= col_gzz) || (c >= col_Kxx && c <= col_Kzz);
    }

    /// shared, read-once instance per file
    static std::shared_ptr<const RotatingBSData> get(const std::string &a_file)
    {
        static std::map<std::string, std::shared_ptr<const RotatingBSData>>
            cache;
        auto it = cache.find(a_file);
        if (it != cache.end())
            return it->second;
        auto ptr = std::make_shared<const RotatingBSData>(a_file);
        cache[a_file] = ptr;
        return ptr;
    }

    /// cubic Lagrange interpolation in (r, theta) of all columns
    void interpolate(double a_r, double a_theta, double (&out)[NUM_COLS_USED]) const
    {
        int ir0, jt0;
        double wr[4], wt[4];
        stencil(u, a_r / (a_r + r_scale), ir0, wr);
        stencil(theta, a_theta, jt0, wt);
        const int Nt = theta.size();
        for (int c = 0; c < NUM_COLS_USED; ++c)
            out[c] = 0.;
        for (int a = 0; a < 4; ++a)
            for (int b = 0; b < 4; ++b)
            {
                const double w = wr[a] * wt[b];
                const double *row =
                    &data[((ir0 + a) * Nt + (jt0 + b)) * NUM_COLS_USED];
                for (int c = 0; c < NUM_COLS_USED; ++c)
                    out[c] += w * row[c];
            }
        if (bh_rh > 0.)
        {
            const double p4 = psi4(a_r);
            for (int c = 0; c < NUM_COLS_USED; ++c)
                if (is_psi4_col(c))
                    out[c] *= p4;
        }
    }

  private:
    static void stencil(const std::vector<double> &nodes, double a_x, int &i0,
                        double (&w)[4])
    {
        const int n = nodes.size();
        if (a_x >= nodes.back())
            a_x = nodes.back();
        int i = std::upper_bound(nodes.begin(), nodes.end(), a_x) -
                nodes.begin() - 1; // nodes[i] <= x < nodes[i+1]
        i0 = std::min(std::max(i - 1, 0), n - 4);
        for (int a = 0; a < 4; ++a)
        {
            w[a] = 1.;
            for (int b = 0; b < 4; ++b)
                if (b != a)
                    w[a] *= (a_x - nodes[i0 + b]) /
                            (nodes[i0 + a] - nodes[i0 + b]);
        }
    }
};

/// Compute class: sets all evolution variables from RotatingBSData.
/// The star's centre is at (a_center[0], 0) (on the axis).
class RotatingBSInitialData
{
  public:
    RotatingBSInitialData(const std::string &a_file, double a_dx,
                          const std::array<double, CH_SPACEDIM> &a_center)
        : m_data(RotatingBSData::get(a_file)), m_dx(a_dx), m_center(a_center)
    {
    }

    template <class data_t> void compute(Cell<data_t> current_cell) const
    {
        const Coordinates<data_t> coords(current_cell, m_dx, m_center);
        const double X = coords.x; // used with disable_simd()
        const double Y = coords.y;
        const double rr = std::sqrt(X * X + Y * Y);
        const double th = std::atan2(Y, X); // angle from the +x axis
        double s[RotatingBSData::NUM_COLS_USED];
        m_data->interpolate(rr, th, s);

        // solver (x_s, y_s, z_s) -> cartoon (x, y, z) = (z_s, x_s, y_s)
        const int P[3] = {2, 0, 1};
        auto gs = [&](int a, int b) {
            static const int idx[3][3] = {
                {RotatingBSData::col_gxx, RotatingBSData::col_gxy,
                 RotatingBSData::col_gxz},
                {RotatingBSData::col_gxy, RotatingBSData::col_gyy,
                 RotatingBSData::col_gyz},
                {RotatingBSData::col_gxz, RotatingBSData::col_gyz,
                 RotatingBSData::col_gzz}};
            return s[idx[a][b]];
        };
        auto Ks = [&](int a, int b) {
            static const int idx[3][3] = {
                {RotatingBSData::col_Kxx, RotatingBSData::col_Kxy,
                 RotatingBSData::col_Kxz},
                {RotatingBSData::col_Kxy, RotatingBSData::col_Kyy,
                 RotatingBSData::col_Kyz},
                {RotatingBSData::col_Kxz, RotatingBSData::col_Kyz,
                 RotatingBSData::col_Kzz}};
            return s[idx[a][b]];
        };
        double g[3][3], K[3][3], beta[3];
        for (int a = 0; a < 3; ++a)
        {
            for (int b = 0; b < 3; ++b)
            {
                g[a][b] = gs(P[a], P[b]);
                K[a][b] = Ks(P[a], P[b]);
            }
            beta[a] = s[RotatingBSData::col_bx + P[a]];
        }

        const double det =
            g[0][0] * (g[1][1] * g[2][2] - g[1][2] * g[1][2]) -
            g[0][1] * (g[0][1] * g[2][2] - g[1][2] * g[0][2]) +
            g[0][2] * (g[0][1] * g[1][2] - g[1][1] * g[0][2]);
        double gu[3][3];
        gu[0][0] = (g[1][1] * g[2][2] - g[1][2] * g[1][2]) / det;
        gu[0][1] = (g[0][2] * g[1][2] - g[0][1] * g[2][2]) / det;
        gu[0][2] = (g[0][1] * g[1][2] - g[0][2] * g[1][1]) / det;
        gu[1][1] = (g[0][0] * g[2][2] - g[0][2] * g[0][2]) / det;
        gu[1][2] = (g[0][1] * g[0][2] - g[0][0] * g[1][2]) / det;
        gu[2][2] = (g[0][0] * g[1][1] - g[0][1] * g[0][1]) / det;
        gu[1][0] = gu[0][1];
        gu[2][0] = gu[0][2];
        gu[2][1] = gu[1][2];
        double trK = 0;
        for (int a = 0; a < 3; ++a)
            for (int b = 0; b < 3; ++b)
                trK += gu[a][b] * K[a][b];
        const double chi = std::pow(det, -1. / 3.);

        const int hc[3][3] = {{c_h11, c_h12, c_h13},
                              {c_h12, c_h22, c_h23},
                              {c_h13, c_h23, c_h33}};
        const int Ac[3][3] = {{c_A11, c_A12, c_A13},
                              {c_A12, c_A22, c_A23},
                              {c_A13, c_A23, c_A33}};
        for (int a = 0; a < 3; ++a)
            for (int b = a; b < 3; ++b)
            {
                current_cell.store_vars(chi * g[a][b], hc[a][b]);
                current_cell.store_vars(
                    chi * (K[a][b] - g[a][b] * trK / 3.), Ac[a][b]);
            }
        current_cell.store_vars(chi, c_chi);
        current_cell.store_vars(trK, c_K);
        current_cell.store_vars(0., c_Theta);
        // black hole: pre-collapsed lapse (the stationary one vanishes on the
        // horizon and changes sign on the second sheet)
        current_cell.store_vars(m_data->bh_rh > 0. ? std::sqrt(chi)
                                                   : s[RotatingBSData::col_alpha],
                                c_lapse);
        for (int a = 0; a < 3; ++a)
        {
            current_cell.store_vars(beta[a], c_shift1 + a);
            current_cell.store_vars(0., c_B1 + a);
            current_cell.store_vars(0., c_Gamma1 + a);
        }
        const double sq2 = std::sqrt(2.);
        current_cell.store_vars(sq2 * s[RotatingBSData::col_Phi_re], c_phi);
        current_cell.store_vars(sq2 * s[RotatingBSData::col_Phi_im], c_phi_Im);
        current_cell.store_vars(-sq2 * s[RotatingBSData::col_Pi_re], c_Pi);
        current_cell.store_vars(-sq2 * s[RotatingBSData::col_Pi_im], c_Pi_Im);
#ifdef CARTOONTWIST_RSF
        // real field: same normalisation (action -1/2 dpsi dpsi), and
        // Pi_GR = -n^a d_a psi
        current_cell.store_vars(s[RotatingBSData::col_rsf], c_rsf);
        current_cell.store_vars(-s[RotatingBSData::col_rsf_Pi], c_rsf_Pi);
#else
        if (m_data->has_rsf)
            MayDay::Error("RotatingBSInitialData: the file has a real scalar "
                          "field (rsf_ring); build with RSF=TRUE");
#endif
    }

    int m_azimuthal() const { return m_data->m_azimuthal; }
    double bh_rh() const { return m_data->bh_rh; }

  protected:
    std::shared_ptr<const RotatingBSData> m_data;
    const double m_dx;
    const std::array<double, CH_SPACEDIM> m_center;
};

#endif /* ROTATINGBSINITIALDATA_HPP_ */
