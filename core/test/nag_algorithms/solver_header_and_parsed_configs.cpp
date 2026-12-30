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
#include "bertini2/io/classic_writer.hpp"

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

// A solver writes its settings (SolverToClassicConfig, #613), and a fresh solver of the same kind
// that reads them writes the same text: every setting written is read back to its value.  The
// settings read first are changed from the defaults across the solver's own configs, its
// tracker's and its endgame's, and the adaptive-precision ones, which the solver used to drop
// (#680), are among them.
template <typename TrackerT, typename EndgameT>
void CheckSettingsWrittenAreReadBack(std::string const& mptype, std::string const& endgamenum)
{
    auto sys = system::Precon::GriewankOsborn();
    using Solver = algorithm::ZeroDimSolver<TrackerT, EndgameT, decltype(sys)>;
    std::string const changes =
        "tracktolbeforeeg: 1e-6;\nmaxstepsize: 0.075;\nmaxnewtonits: 3;\nodepredictor: 3;\n"
        "finaltol: 1e-12;\nsecuritymaxnorm: 1e6;\nmaxcyclenum: 9;\nratiotimecutoff: 1e-13;\n"
        "endgamebdry: 0.05;\nmidpathtol: 1e-4;\nimagthreshold: 1e-7;\n"
        "ampmaxprec: 500;\nampsafetydigits1: 3;\nphi: 123.5;\nprecision: 200;\n";

    auto first = std::make_unique<Solver>(sys);
    static_cast<algorithm::AnyZeroDim&>(*first).ApplyParsedConfigs(changes);
    auto const text = classic::SolverToClassicConfig(*first);

    BOOST_CHECK(text.find("tracktype: 0;\n") != std::string::npos);
    BOOST_CHECK(text.find("mptype: " + mptype + ";\n") != std::string::npos);
    BOOST_CHECK(text.find("endgamenum: " + endgamenum + ";\n") != std::string::npos);
    for (auto const* setting : {"tracktolbeforeeg: 1e-6;", "maxstepsize: 0.075;", "maxnewtonits: 3;",
                                "odepredictor: 3;", "finaltol: 1e-12;", "securitymaxnorm: 1000000;",
                                "endgamebdry: 0.05;", "midpathtol: 0.0001;", "imagthreshold: 1e-7;"})
        BOOST_CHECK_MESSAGE(text.find(setting) != std::string::npos, setting << " not in\n" << text);
    BOOST_CHECK_EQUAL(text.find("maxcyclenum: 9;") != std::string::npos, endgamenum == "1");
    BOOST_CHECK_EQUAL(text.find("ratiotimecutoff: 1e-13;") != std::string::npos, endgamenum == "2");
    BOOST_CHECK_EQUAL(text.find("ampmaxprec: 500;") != std::string::npos, mptype == "2");
    BOOST_CHECK_EQUAL(text.find("ampsafetydigits1: 3;") != std::string::npos, mptype == "2");
    BOOST_CHECK_EQUAL(text.find("phi: 123.5;") != std::string::npos, mptype == "2");
    // Bertini 1's precision, in bits, is a fixed-multiple solve's: 200 bits are 60 digits
    BOOST_CHECK_EQUAL(text.find("\nprecision: 200;") != std::string::npos, mptype == "1");
    BOOST_CHECK_EQUAL(text.find("\nprecision:") != std::string::npos, mptype == "1");
    if constexpr (std::is_same<TrackerT, tracking::MultiplePrecisionTracker>::value)
        BOOST_CHECK_EQUAL(first->GetTracker().template Get<tracking::FixedPrecisionConfig>().precision, 60u);
    BOOST_CHECK(text.find("coefficientbound") == std::string::npos);   // the system's, not the solver's

    auto second = std::make_unique<Solver>(sys);
    static_cast<algorithm::AnyZeroDim&>(*second).ApplyParsedConfigs(text);
    BOOST_CHECK_EQUAL(classic::SolverToClassicConfig(*second), text);

    // #680: a name Bertini 2 does not know stops the reading
    BOOST_CHECK_THROW(static_cast<algorithm::AnyZeroDim&>(*second).ApplyParsedConfigs("maxstepsise: 0.1;"),
                      ParseError);
}

BOOST_AUTO_TEST_CASE(a_double_precision_solver_reads_its_settings_from_a_string)
{
    using TrackerT = tracking::DoublePrecisionTracker;
    CheckSettingsAreReadFromAString<TrackerT, endgame::EndgameSelector<TrackerT>::PSEG>();
    CheckSettingsAreReadFromAString<TrackerT, endgame::EndgameSelector<TrackerT>::Cauchy>();
    CheckSettingsWrittenAreReadBack<TrackerT, endgame::EndgameSelector<TrackerT>::PSEG>("0", "1");
    CheckSettingsWrittenAreReadBack<TrackerT, endgame::EndgameSelector<TrackerT>::Cauchy>("0", "2");
}

BOOST_AUTO_TEST_CASE(a_fixed_multiple_precision_solver_reads_its_settings_from_a_string)
{
    using TrackerT = tracking::MultiplePrecisionTracker;
    CheckSettingsAreReadFromAString<TrackerT, endgame::EndgameSelector<TrackerT>::PSEG>();
    CheckSettingsAreReadFromAString<TrackerT, endgame::EndgameSelector<TrackerT>::Cauchy>();
    CheckSettingsWrittenAreReadBack<TrackerT, endgame::EndgameSelector<TrackerT>::PSEG>("1", "1");
    CheckSettingsWrittenAreReadBack<TrackerT, endgame::EndgameSelector<TrackerT>::Cauchy>("1", "2");
}

BOOST_AUTO_TEST_CASE(an_adaptive_precision_solver_reads_its_settings_from_a_string)
{
    using TrackerT = tracking::AMPTracker;
    CheckSettingsAreReadFromAString<TrackerT, endgame::EndgameSelector<TrackerT>::PSEG>();
    CheckSettingsAreReadFromAString<TrackerT, endgame::EndgameSelector<TrackerT>::Cauchy>();
    CheckSettingsWrittenAreReadBack<TrackerT, endgame::EndgameSelector<TrackerT>::PSEG>("2", "1");
    CheckSettingsWrittenAreReadBack<TrackerT, endgame::EndgameSelector<TrackerT>::Cauchy>("2", "2");
}

BOOST_AUTO_TEST_CASE(given_adaptive_precision_settings_reach_the_tracker)
{
    // #680: they were read and then dropped, the precision config being derived from the
    // homotopy alone
    using TrackerT = tracking::AMPTracker;
    auto sys = system::Precon::GriewankOsborn();
    algorithm::ZeroDimSolver<TrackerT, endgame::EndgameSelector<TrackerT>::Cauchy, decltype(sys)> solver(sys);
    auto const derived = solver.GetTracker().template Get<tracking::AdaptiveMultiplePrecisionConfig>();
    BOOST_REQUIRE(derived.maximum_precision != 500);

    static_cast<algorithm::AnyZeroDim&>(solver).ApplyParsedConfigs("ampmaxprec: 500;\ndegreebound: 9;\n");
    auto const& amp = solver.GetTracker().template Get<tracking::AdaptiveMultiplePrecisionConfig>();
    BOOST_CHECK_EQUAL(amp.maximum_precision, 500u);
    BOOST_CHECK_EQUAL(amp.degree_bound, 9);
    // the coefficient bound is derived again, and it is estimated at random points, so it is not
    // the number derived before; phi and psi follow the bounds in force
    BOOST_CHECK_EQUAL(amp.function_eval_error_bound, 9 * amp.coefficient_bound);
    BOOST_CHECK_EQUAL(amp.jacobian_eval_error_bound, 9 * 8 * amp.coefficient_bound);
    BOOST_CHECK_EQUAL(amp.safety_digits_1, derived.safety_digits_1);
}

BOOST_AUTO_TEST_SUITE_END()

} // namespace solver_header_and_parsed_configs_tests
