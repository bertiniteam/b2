//This file is part of Bertini 2.
//
//postprocess_endgame.cpp is free software: you can redistribute it and/or modify
//it under the terms of the GNU General Public License as published by
//the Free Software Foundation, either version 3 of the License, or
//(at your option) any later version.
//
//postprocess_endgame.cpp is distributed in the hope that it will be useful,
//but WITHOUT ANY WARRANTY; without even the implied warranty of
//MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
//GNU General Public License for more details.
//
//You should have received a copy of the GNU General Public License
//along with postprocess_endgame.cpp.  If not, see <http://www.gnu.org/licenses/>.
//
// Copyright(C) Bertini2 Development Team
//
// See <http://www.gnu.org/licenses/> for a copy of the license,
// as well as COPYING.  Bertini2 is provided with permitted
// additional terms in the b2/licenses/ directory.

/**
\file test/nag_algorithms/postprocess_endgame.cpp  Tests the postprocessor that finds the solutions
among the endgames' endpoints (PostProcessEndgame), run on a copy of a result under other
thresholds.
*/

#include "bertini2/nag_algorithms/zero_dim_solve.hpp"
#include "bertini2/endgames.hpp"
#include <boost/test/unit_test.hpp>
#include <algorithm>
#include <string>
#include <vector>
#include "test/utility/select_endgame.hpp"

// This file's helpers and tests, in a namespace of their own so that test files can share a
// translation unit (unity batches, ADR-0106).
namespace postprocess_endgame_tests {

using namespace bertini;
using TrackerT = tracking::AMPTracker;
using SolverT = algorithm::ZeroDimSolver<TrackerT, System>;
using ResultT = SolverT::ResultT;

// {(x - 1)^2 (x + 2), x y - 1}: a double root at (1, 1), a simple root at (-2, -1/2), and paths to
// infinity.
System ADoubleRoot()
{
    auto x = node::Variable::Make("x");
    auto y = node::Variable::Make("y");
    System sys;
    sys.AddFunction(pow(x - 1, 2) * (x + 2));
    sys.AddFunction(x * y - 1);
    sys.AddVariableGroup(VariableGroup{x, y});
    return sys;
}

// {x^2 - 2, y^2 - 3}: four paths, each to a nonsingular root (+-sqrt 2, +-sqrt 3).
System OnlySimpleRoots()
{
    auto x = node::Variable::Make("x");
    auto y = node::Variable::Make("y");
    System sys;
    sys.AddFunction(pow(x, 2) - 2);
    sys.AddFunction(pow(y, 2) - 3);
    sys.AddVariableGroup(VariableGroup{x, y});
    return sys;
}

// Three equations in two unknowns, whose solutions are (1, 2) and (2, 1): the solver squares it up,
// and the square system's other roots are nonsolutions.
System AnOverdeterminedSystem()
{
    auto x = node::Variable::Make("x");
    auto y = node::Variable::Make("y");
    System sys;
    sys.AddFunction(pow(x, 2) + pow(y, 2) - 5);
    sys.AddFunction(x * y - 2);
    sys.AddFunction(x + y - 3);
    sys.AddVariableGroup(VariableGroup{x, y});
    return sys;
}

// A solve of the system, with the Cauchy endgame and a fixed seed, and the thresholds it was
// postprocessed with.
struct Solved
{
    System system;
    SolverT solver;
    ResultT result;

    explicit Solved(System sys) : Solved(std::move(sys), algorithm::PostProcessingConfig{}) {}

    Solved(System sys, algorithm::PostProcessingConfig const& thresholds) : system(std::move(sys)), solver(system)
    {
        SetGlobalSeed(20261231);
        testing::SelectTheEndgame(solver, algorithm::Endgame::Cauchy);
        solver.DefaultSetup();
        solver.Set(thresholds);
        result = solver.Solve();
    }

    algorithm::PostProcessingConfig Thresholds() const { return solver.Get<algorithm::PostProcessingConfig>(); }
};

std::vector<algorithm::SolutionMetaData> SolutionMetaDataOfEachPath(ResultT const& result)
{
    std::vector<algorithm::SolutionMetaData> out;
    for (auto const& path : result.PathMetadata())
        out.push_back(path.solution);
    return out;
}

// PostProcessingConfig has no comparison of its own; a test compares it field by field.
bool SameThresholds(algorithm::PostProcessingConfig const& a, algorithm::PostProcessingConfig const& b)
{
    return a.real_threshold == b.real_threshold
        && a.endpoint_finite_threshold == b.endpoint_finite_threshold
        && a.same_point_tolerance_multiplier == b.same_point_tolerance_multiplier
        && a.condition_number_threshold == b.condition_number_threshold;
}


BOOST_AUTO_TEST_SUITE(postprocess_endgame, * boost::unit_test::label("ambient_threads"))

BOOST_AUTO_TEST_CASE(postprocessing_again_with_the_solves_own_thresholds_finds_what_the_solve_found)
{
    for (auto const& [name, system] : {std::make_pair(std::string("a double root"), ADoubleRoot()),
                                        std::make_pair(std::string("only simple roots"), OnlySimpleRoots()),
                                        std::make_pair(std::string("an over-determined system"), AnOverdeterminedSystem())})
    {
        BOOST_TEST_CONTEXT(name)
        {
            Solved const solved(system);
            auto again = solved.result;
            algorithm::PostProcessEndgame(again, solved.Thresholds());

            auto const& before = solved.result.PathMetadata();
            auto const& after = again.PathMetadata();
            BOOST_REQUIRE_EQUAL(after.size(), before.size());
            for (std::size_t ii = 0; ii < before.size(); ++ii)
            {
                BOOST_TEST_CONTEXT("path " << ii)
                {
                    BOOST_CHECK(after[ii].solution == before[ii].solution);
                    BOOST_CHECK(after[ii] == before[ii]);
                }
            }
            BOOST_CHECK_EQUAL(again.SamePointTolerance(), solved.result.SamePointTolerance());
            BOOST_CHECK(again.RepresentativePathsOfFiniteSolutions() == solved.result.RepresentativePathsOfFiniteSolutions());
        }
    }
}

BOOST_AUTO_TEST_CASE(the_test_systems_have_a_double_root_and_nonsolutions)
{
    Solved const double_root(ADoubleRoot());
    auto const& metadata = double_root.result.PathMetadata();
    BOOST_CHECK(std::any_of(metadata.begin(), metadata.end(),
                            [](auto const& path){ return path.solution.multiplicity == 2 && path.solution.is_singular; }));

    Solved const overdetermined(AnOverdeterminedSystem());
    BOOST_CHECK_GT(overdetermined.result.Report().num_nonsolutions, 0u);
}

BOOST_AUTO_TEST_CASE(a_much_larger_same_point_tolerance_merges_solutions_that_were_distinct)
{
    Solved const solved(OnlySimpleRoots());
    BOOST_REQUIRE_EQUAL(solved.result.Report().num_finite_solutions, 4u);

    // the four roots are about 3 apart, so a tolerance of about 10 makes them one
    auto thresholds = solved.Thresholds();
    thresholds.same_point_tolerance_multiplier = 10 / solved.result.DefaultPointMatchTolerance();
    auto merged = solved.result;
    algorithm::PostProcessEndgame(merged, thresholds);

    BOOST_CHECK_EQUAL(merged.Report().num_finite_solutions, 1u);
    BOOST_CHECK_EQUAL(merged.RepresentativePathsOfFiniteSolutions().size(), 1u);
    BOOST_CHECK_CLOSE(merged.SamePointTolerance(), 10.0, 1e-10);
    for (auto const& path : merged.PathMetadata())
    {
        BOOST_CHECK_EQUAL(path.solution.multiplicity, 4);
        BOOST_CHECK(path.solution.is_singular);    // a solution of more than one path is singular
    }
}

BOOST_AUTO_TEST_CASE(a_condition_number_threshold_below_a_solutions_condition_number_makes_it_singular)
{
    Solved const solved(OnlySimpleRoots());
    auto const& path = solved.result.PathMetadata()[0];
    BOOST_REQUIRE(path.endgame.success_code == SuccessCode::Success);
    BOOST_REQUIRE(!path.solution.is_singular);

    auto thresholds = solved.Thresholds();
    thresholds.condition_number_threshold = path.endgame.condition_number_internal_coords / 2;
    auto stricter = solved.result;
    algorithm::PostProcessEndgame(stricter, thresholds);

    BOOST_CHECK(stricter.PathMetadata()[0].solution.is_singular);
    BOOST_CHECK_EQUAL(stricter.PathMetadata()[0].solution.multiplicity, 1);
}

BOOST_AUTO_TEST_CASE(postprocessing_a_copy_leaves_the_result_it_was_given_as_it_was)
{
    Solved const solved(OnlySimpleRoots());
    auto const solution_metadata_before = SolutionMetaDataOfEachPath(solved.result);
    auto const same_point_tolerance_before = solved.result.SamePointTolerance();
    auto const representatives_before = solved.result.RepresentativePathsOfFiniteSolutions();

    auto thresholds = solved.Thresholds();
    thresholds.same_point_tolerance_multiplier = 10 / solved.result.DefaultPointMatchTolerance();
    thresholds.condition_number_threshold = 1;
    auto changed = solved.result;
    algorithm::PostProcessEndgame(changed, thresholds);
    BOOST_REQUIRE(SolutionMetaDataOfEachPath(changed) != solution_metadata_before);

    BOOST_CHECK(SolutionMetaDataOfEachPath(solved.result) == solution_metadata_before);
    BOOST_CHECK_EQUAL(solved.result.SamePointTolerance(), same_point_tolerance_before);
    BOOST_CHECK(solved.result.RepresentativePathsOfFiniteSolutions() == representatives_before);
    BOOST_CHECK(SameThresholds(solved.result.PostProcessingThresholds(), solved.Thresholds()));
}

BOOST_AUTO_TEST_CASE(a_result_keeps_the_thresholds_its_solutions_were_found_with)
{
    algorithm::PostProcessingConfig given;
    given.condition_number_threshold = 12345;      // not the default, so it cannot be read by accident
    Solved const solved(OnlySimpleRoots(), given);
    BOOST_CHECK(SameThresholds(solved.result.PostProcessingThresholds(), given));

    auto thresholds = solved.result.PostProcessingThresholds();
    thresholds.same_point_tolerance_multiplier = 1000;
    auto again = solved.result;
    algorithm::PostProcessEndgame(again, thresholds);

    BOOST_CHECK(SameThresholds(again.PostProcessingThresholds(), thresholds));
    BOOST_CHECK_EQUAL(again.PostProcessingThresholds().condition_number_threshold, 12345);
    BOOST_CHECK(SameThresholds(solved.result.PostProcessingThresholds(), given));
}

BOOST_AUTO_TEST_CASE(an_endpoint_judged_infinite_on_postprocessing_has_no_point_in_the_users_coordinates)
{
    Solved const solved(OnlySimpleRoots());
    // Read the endpoints in the user's coordinates first: the result makes them once and keeps them,
    // and a copy keeps what was made.
    auto const& before = solved.result.SolutionsUserCoords();
    BOOST_REQUIRE_EQUAL(before.size(), 4u);
    for (auto const& point : before)
        BOOST_REQUIRE_EQUAL(point.size(), 2);

    // the roots are of size sqrt(2) and sqrt(3), so a finite threshold of 1 puts every one at infinity
    auto thresholds = solved.Thresholds();
    thresholds.endpoint_finite_threshold = 1;
    auto at_infinity = solved.result;
    algorithm::PostProcessEndgame(at_infinity, thresholds);

    BOOST_CHECK_EQUAL(at_infinity.Report().num_infinite, 4u);
    auto const& after = at_infinity.SolutionsUserCoords();
    BOOST_REQUIRE_EQUAL(after.size(), 4u);
    for (std::size_t ii = 0; ii < after.size(); ++ii)
    {
        BOOST_TEST_CONTEXT("path " << ii)
        {
            BOOST_CHECK(!at_infinity.HasEndpointInUserCoords(ii));
            BOOST_CHECK_EQUAL(after[ii].size(), 0);
        }
    }

    // and postprocessing again with the solve's own thresholds gives the points back
    algorithm::PostProcessEndgame(at_infinity, solved.Thresholds());
    for (std::size_t ii = 0; ii < before.size(); ++ii)
        BOOST_CHECK(at_infinity.SolutionsUserCoords()[ii] == before[ii]);
}

BOOST_AUTO_TEST_SUITE_END()

} // namespace postprocess_endgame_tests
