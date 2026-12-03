#ifndef DIAGNOSTICVARIABLES_HPP
#define DIAGNOSTICVARIABLES_HPP
#include <array>
#include <string>
enum
{
    c_Ham,
    NUM_DIAGNOSTIC_VARS
};
namespace DiagnosticVariables
{
static const std::array<std::string, NUM_DIAGNOSTIC_VARS> variable_names = {"Ham"};
}
#endif
