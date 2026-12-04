/* GRChombo
 * Copyright 2012 The GRChombo collaboration.
 * Please refer to LICENSE in GRChombo's root directory.
 */

#ifndef USERVARIABLES_HPP
#define USERVARIABLES_HPP

#include "ArrayTools.hpp"
#include "CCZ4CartoonTwistUserVariables.hpp"
#include "DiagnosticVariables.hpp"

enum
{
    NUM_VARS = NUM_CCZ4_VARS,
};

namespace UserVariables
{
static const std::array<std::string, NUM_VARS> variable_names =
    ccz4_variable_names;
} // namespace UserVariables

#include "UserVariables.inc.hpp"

// apparent horizon finder: expansion for twist-compatible cartoon data
#ifdef USE_AHFINDER
#include "AHFunctionTwist.hpp"
#define AHFunction ExpansionFunctionTwist
#endif

#endif /* USERVARIABLES_HPP */
