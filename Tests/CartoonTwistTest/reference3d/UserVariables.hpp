// 3D GRChombo variable layout for the reference test.  The twist-cartoon
// layout is exactly GRChombo's 3D CCZ4 + complex scalar layout.
#ifndef USERVARIABLES_HPP
#define USERVARIABLES_HPP
#include "CCZ4CartoonTwistUserVariables.hpp"
#include "DiagnosticVariables.hpp"
enum
{
    NUM_VARS = NUM_CCZ4_VARS
};
namespace UserVariables
{
static const std::array<std::string, NUM_VARS> variable_names =
    ccz4_variable_names;
}
#include "UserVariables.inc.hpp"
#endif
