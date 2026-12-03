#ifndef TESTDATA_HPP_
#define TESTDATA_HPP_
#include <fstream>
#include <sstream>
#include <string>
#include <vector>
// One point of exact data: for each of the 29 grid variables (in the order of
// CCZ4CartoonTwistUserVariables.hpp) its value, d_k and d_k d_l (k,l = x,y,z)
struct TestPoint
{
    double x, y;
    double v[29], d1[29][3], d2[29][3][3];
};
inline std::vector<TestPoint> read_test_data(const std::string &file, int &m)
{
    std::ifstream in(file);
    std::string line;
    std::vector<TestPoint> pts;
    int npts = 0;
    while (std::getline(in, line))
    {
        if (line.empty() || line[0] == '#')
            continue;
        std::istringstream(line) >> m >> npts;
        break;
    }
    for (int p = 0; p < npts; ++p)
    {
        TestPoint tp;
        in >> tp.x >> tp.y;
        for (int i = 0; i < 29; ++i)
        {
            in >> tp.v[i];
            for (int k = 0; k < 3; ++k)
                in >> tp.d1[i][k];
            for (int k = 0; k < 3; ++k)
                for (int l = 0; l < 3; ++l)
                    in >> tp.d2[i][k][l];
        }
        pts.push_back(tp);
    }
    return pts;
}
#endif
