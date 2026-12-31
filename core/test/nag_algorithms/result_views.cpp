//This file is part of Bertini 2.
//
//test/nag_algorithms/result_views.cpp is free software: you can redistribute it and/or modify
//it under the terms of the GNU General Public License as published by
//the Free Software Foundation, either version 3 of the License, or
//(at your option) any later version.
//
//test/nag_algorithms/result_views.cpp is distributed in the hope that it will be useful,
//but WITHOUT ANY WARRANTY; without even the implied warranty of
//MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
//GNU General Public License for more details.
//
//You should have received a copy of the GNU General Public License
//along with test/nag_algorithms/result_views.cpp.  If not, see <http://www.gnu.org/licenses/>.
//
// Copyright(C) 2015 - 2026 by Bertini2 Development Team
//
// See <http://www.gnu.org/licenses/> for a copy of the license,
// as well as COPYING.  Bertini2 is provided with permitted
// additional terms in the b2/licenses/ directory.

/**
\file test/nag_algorithms/result_views.cpp  Tests how a zero-dimensional solve's result is read:
its paths and its solutions, their views, and the two tracking stages of a path.
*/

#include "bertini2/nag_algorithms/zero_dim_solve.hpp"
#include "bertini2/endgames.hpp"
#include <boost/test/unit_test.hpp>
#include <set>
#include <string>
#include <vector>
#include "test/utility/select_endgame.hpp"

// This file's helpers and tests, in a namespace of their own so that test files can share a
// translation unit (unity batches, ADR-0106).
namespace result_views_tests {

using namespace bertini;
using TrackerT = tracking::AMPTracker;
using SolverT = algorithm::ZeroDimSolver<TrackerT, System>;
using ResultT = SolverT::ResultT;

// {(x - 1)^2 (x + 2), x y - 1}: six paths.  Two end at the double root (1, 1), one at the simple
// root (-2, -1/2), and three go to infinity.
ResultT SolveASystemWithADoubleRootAndPathsToInfinity()
{
    auto x = node::Variable::Make("x");
    auto y = node::Variable::Make("y");
    System sys;
    sys.AddFunction(pow(x - 1, 2) * (x + 2));
    sys.AddFunction(x * y - 1);
    sys.AddVariableGroup(VariableGroup{x, y});

    SetGlobalSeed(20261231);
    SolverT solver(sys);
    testing::SelectTheEndgame(solver, algorithm::Endgame::PowerSeries);
    solver.DefaultSetup();
    return solver.Solve();
}

BOOST_AUTO_TEST_SUITE(result_views)

BOOST_AUTO_TEST_CASE(the_paths_of_a_result_are_read_in_path_order_and_each_knows_its_index)
{
    auto const result_zd = SolveASystemWithADoubleRootAndPathsToInfinity();
    auto const paths = result_zd.Paths();

    BOOST_CHECK_EQUAL(paths.size(), 6u);
    std::size_t place = 0;
    for (auto const& path : paths)
    {
        BOOST_CHECK_EQUAL(path.Index(), place);
        BOOST_CHECK(path == paths[place]);
        ++place;
    }
    BOOST_CHECK_EQUAL(place, 6u);
    BOOST_CHECK_THROW(paths[6], InvalidArgument);
}

BOOST_AUTO_TEST_CASE(a_view_of_some_paths_keeps_each_paths_own_index)
{
    auto const result_zd = SolveASystemWithADoubleRootAndPathsToInfinity();
    auto const infinite = result_zd.Paths().Infinite();

    BOOST_CHECK_EQUAL(infinite.size(), 3u);
    for (auto const& path : infinite)
    {
        BOOST_CHECK(path.HowItEnded() == algorithm::PathEnding::Infinite);
        BOOST_CHECK(path == result_zd.Paths()[path.Index()]);
    }
    BOOST_CHECK(result_zd.Paths().Failed().empty());
    BOOST_CHECK(result_zd.Paths().Nonsolutions().empty());
    BOOST_CHECK(result_zd.Paths().NotSelected().empty());
    // a view of a view is still of the same paths
    BOOST_CHECK_EQUAL(infinite.Infinite().size(), 3u);
    BOOST_CHECK(infinite.Failed().empty());
}

BOOST_AUTO_TEST_CASE(a_path_that_ended_at_a_solution_has_an_endpoint_and_names_its_solution)
{
    auto const result_zd = SolveASystemWithADoubleRootAndPathsToInfinity();

    std::size_t num_at_a_solution = 0;
    for (auto const& path : result_zd.Paths())
    {
        if (!path.EndedAtASolution())
            continue;
        ++num_at_a_solution;
        BOOST_CHECK(path.HasEndpoint());
        BOOST_CHECK_EQUAL(path.Endpoint().size(), 2);
        BOOST_CHECK_EQUAL(path.EndpointInInternalCoordinates().size(), 3);

        auto const solution = path.Solution();
        bool is_among_its_solutions_paths = false;
        for (auto const& other : solution.Paths())
            if (other == path)
                is_among_its_solutions_paths = true;
        BOOST_CHECK(is_among_its_solutions_paths);
        BOOST_CHECK_EQUAL(static_cast<std::size_t>(solution.Multiplicity()), solution.Paths().size());
    }
    BOOST_CHECK_EQUAL(num_at_a_solution, 3u);
}

BOOST_AUTO_TEST_CASE(a_path_to_infinity_has_no_endpoint_and_no_solution_and_says_why)
{
    auto const result_zd = SolveASystemWithADoubleRootAndPathsToInfinity();
    auto const path = result_zd.Paths().Infinite()[0];

    BOOST_CHECK(!path.HasEndpoint());
    BOOST_CHECK(!path.EndedAtASolution());
    BOOST_CHECK_EXCEPTION(path.Endpoint(), InvalidOperation, [](InvalidOperation const& e)
        { return std::string(e.what()).find("at infinity") != std::string::npos; });
    BOOST_CHECK_EXCEPTION(path.Solution(), InvalidOperation, [](InvalidOperation const& e)
        { return std::string(e.what()).find("ended at no solution") != std::string::npos; });
}

BOOST_AUTO_TEST_CASE(the_two_tracking_stages_of_a_path_each_have_an_endpoint_and_their_metadata)
{
    auto const result_zd = SolveASystemWithADoubleRootAndPathsToInfinity();

    for (auto const& path : result_zd.Paths())
    {
        auto const to_the_boundary = path.Tracks().PreEndgame();
        auto const endgame = path.Tracks().Endgame();

        // each stage's metadata is that stage's part of the path's
        BOOST_CHECK(to_the_boundary.Metadata() == path.Metadata().pre_endgame);
        BOOST_CHECK(endgame.Metadata() == path.Metadata().endgame);

        // every path of this solve reached the boundary, at a finite point there
        BOOST_CHECK(to_the_boundary.HasEndpoint());
        BOOST_CHECK_EQUAL(to_the_boundary.Endpoint().size(), 2);
        BOOST_CHECK_EQUAL(to_the_boundary.EndpointInInternalCoordinates().size(), 3);

        // the endgame's endpoint is the path's
        BOOST_CHECK_EQUAL(endgame.HasEndpoint(), path.HasEndpoint());
        BOOST_CHECK(endgame.EndpointInInternalCoordinates() == path.EndpointInInternalCoordinates());
        if (path.HasEndpoint())
            BOOST_CHECK(endgame.Endpoint() == path.Endpoint());
        else
            BOOST_CHECK_THROW(endgame.Endpoint(), InvalidOperation);
    }
}

BOOST_AUTO_TEST_CASE(the_solutions_are_the_distinct_points_and_a_double_root_is_one_of_them)
{
    auto const result_zd = SolveASystemWithADoubleRootAndPathsToInfinity();
    auto const solutions = result_zd.Solutions();

    BOOST_CHECK_EQUAL(solutions.size(), 2u);
    std::multiset<int> multiplicities;
    std::size_t place = 0;
    for (auto const& solution : solutions)
    {
        BOOST_CHECK_EQUAL(solution.Index(), place);
        BOOST_CHECK(solution == solutions[place]);
        BOOST_CHECK(solution.RepresentativePath() == solution.Paths().front());
        BOOST_CHECK(solution.Point() == solution.RepresentativePath().Endpoint());
        BOOST_CHECK(solution.RepresentativePath().Solution() == solution);
        multiplicities.insert(solution.Multiplicity());
        ++place;
    }
    BOOST_CHECK((multiplicities == std::multiset<int>{1, 2}));
    BOOST_CHECK_THROW(solutions[2], InvalidArgument);
    BOOST_CHECK_EQUAL(solutions.Points().size(), 2u);
}

BOOST_AUTO_TEST_CASE(a_view_of_some_solutions_keeps_each_solutions_own_index)
{
    auto const result_zd = SolveASystemWithADoubleRootAndPathsToInfinity();
    auto const solutions = result_zd.Solutions();

    // the double root is singular and the simple root is not; both are real
    auto const singular = solutions.Singular();
    auto const nonsingular = solutions.Nonsingular();
    BOOST_REQUIRE_EQUAL(singular.size(), 1u);
    BOOST_REQUIRE_EQUAL(nonsingular.size(), 1u);
    BOOST_CHECK_EQUAL(singular[0].Multiplicity(), 2);
    BOOST_CHECK_EQUAL(nonsingular[0].Multiplicity(), 1);
    BOOST_CHECK(singular[0] == solutions[singular[0].Index()]);
    BOOST_CHECK(nonsingular[0] == solutions[nonsingular[0].Index()]);
    BOOST_CHECK_NE(singular[0].Index(), nonsingular[0].Index());

    BOOST_CHECK_EQUAL(solutions.Real().size(), 2u);
    BOOST_CHECK(solutions.Nonreal().empty());
    BOOST_CHECK_EQUAL(solutions.Real().Singular().size(), 1u);
}

BOOST_AUTO_TEST_SUITE_END()

} // namespace result_views_tests
