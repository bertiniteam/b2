//This file is part of Bertini 2.
//
//solver_header_and_parsed_configs.cpp is free software: you can redistribute it and/or modify
//it under the terms of the GNU General Public License as published by
//the Free Software Foundation, either version 3 of the License, or
//(at your option) any later version.
//
//solver_header_and_parsed_configs.cpp is distributed in the hope that it will be useful,
//but WITHOUT ANY WARRANTY; without even the implied warranty of
//MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
//GNU General Public License for more details.
//
//You should have received a copy of the GNU General Public License
//along with solver_header_and_parsed_configs.cpp.  If not, see <http://www.gnu.org/licenses/>.
//
// Copyright(C) Bertini2 Development Team
//
// See <http://www.gnu.org/licenses/> for a copy of the license,
// as well as COPYING.  Bertini2 is provided with permitted
// additional terms in the b2/licenses/ directory.

// The solver header does not bring the classic settings parsers with it, and a solver's settings
// are still read from a configuration string (ADR-0004).
//
// The first half of this file is a check made by the compiler.  The solver header must stay the
// first thing included here, before anything that could bring Boost.Spirit by another road.

#include "bertini2/nag_algorithms/zero_dim_solve.hpp"

#ifdef BERTINI2_CLASSIC_SETTINGS_PARSERS_INCLUDED
# error "bertini2/nag_algorithms/zero_dim_solve.hpp includes the classic settings parsers.  They belong in zero_dim_parsed_configs.hpp: every file that includes the solver header would pay about 0.8 GB of compiler memory for them (ADR-0004)."
#endif

#include <boost/test/unit_test.hpp>

#include <memory>
#include <string>

#include "bertini2/system/precon.hpp"

// This file's helpers and tests, in a namespace of their own so that test files can share a
// translation unit (unity batches, ADR-0106).
namespace solver_header_and_parsed_configs_tests {


BOOST_AUTO_TEST_SUITE(solver_header_and_parsed_configs)

using namespace bertini;
using Tolerances = algorithm::TolerancesConfig;

// This file never includes zero_dim_parsed_configs.hpp: for the solver types the library
// instantiates, ApplyParsedConfigs is the library's, reached here through the base class as the
// command-line program reaches it.
template <typename TrackerT, typename EndgameT>
void CheckSettingsAreReadFromAString()
{
    auto sys = system::Precon::GriewankOsborn();
    auto solver = std::make_unique<algorithm::ZeroDimSolver<TrackerT, EndgameT, decltype(sys)>>(sys);
    solver->DefaultSetup();

    const auto before = solver->template Get<Tolerances>();
    BOOST_REQUIRE(before.newton_before_endgame != 1e-7);
    BOOST_REQUIRE(before.newton_during_endgame != 1e-8);

    algorithm::AnyZeroDim& as_the_program_holds_it = *solver;
    as_the_program_holds_it.ApplyParsedConfigs("tracktolbeforeeg: 1e-7;\ntracktolduringeg: 1e-8;\nmaxnewtonits: 3;\n");

    const auto after = solver->template Get<Tolerances>();
    BOOST_CHECK_EQUAL(after.newton_before_endgame, 1e-7);
    BOOST_CHECK_EQUAL(after.newton_during_endgame, 1e-8);
    BOOST_CHECK_EQUAL(solver->GetTracker().template Get<tracking::NewtonConfig>().max_num_newton_iterations, 3u);
}

BOOST_AUTO_TEST_CASE(a_double_precision_solver_reads_its_settings_from_a_string)
{
    using TrackerT = tracking::DoublePrecisionTracker;
    CheckSettingsAreReadFromAString<TrackerT, endgame::EndgameSelector<TrackerT>::PSEG>();
    CheckSettingsAreReadFromAString<TrackerT, endgame::EndgameSelector<TrackerT>::Cauchy>();
}

BOOST_AUTO_TEST_CASE(a_fixed_multiple_precision_solver_reads_its_settings_from_a_string)
{
    using TrackerT = tracking::MultiplePrecisionTracker;
    CheckSettingsAreReadFromAString<TrackerT, endgame::EndgameSelector<TrackerT>::PSEG>();
    CheckSettingsAreReadFromAString<TrackerT, endgame::EndgameSelector<TrackerT>::Cauchy>();
}

BOOST_AUTO_TEST_CASE(an_adaptive_precision_solver_reads_its_settings_from_a_string)
{
    using TrackerT = tracking::AMPTracker;
    CheckSettingsAreReadFromAString<TrackerT, endgame::EndgameSelector<TrackerT>::PSEG>();
    CheckSettingsAreReadFromAString<TrackerT, endgame::EndgameSelector<TrackerT>::Cauchy>();
}

BOOST_AUTO_TEST_SUITE_END()

} // namespace solver_header_and_parsed_configs_tests
