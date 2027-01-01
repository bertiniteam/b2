//This file is part of Bertini 2.
//
//test/nag_algorithms/values_per_path.cpp is free software: you can redistribute it and/or modify
//it under the terms of the GNU General Public License as published by
//the Free Software Foundation, either version 3 of the License, or
//(at your option) any later version.
//
//test/nag_algorithms/values_per_path.cpp is distributed in the hope that it will be useful,
//but WITHOUT ANY WARRANTY; without even the implied warranty of
//MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
//GNU General Public License for more details.
//
//You should have received a copy of the GNU General Public License
//along with test/nag_algorithms/values_per_path.cpp.  If not, see <http://www.gnu.org/licenses/>.
//
// Copyright(C) 2015 - 2026 by Bertini2 Development Team
//
// See <http://www.gnu.org/licenses/> for a copy of the license,
// as well as COPYING.  Bertini2 is provided with permitted
// additional terms in the b2/licenses/ directory.

/**
\file test/nag_algorithms/values_per_path.cpp  Tests the solve of a family's parameter homotopy in
which each path has its own start and target values, and that a path does not depend on how many
paths its solve has.
*/

#include "bertini2/nag_algorithms/zero_dim_solve.hpp"
#include "bertini2/endgames.hpp"
#include "bertini2/system/parameter_homotopy.hpp"
#include <boost/test/unit_test.hpp>
#include <cmath>
#include <map>
#include <memory>
#include <string>
#include <vector>
#include "test/utility/select_endgame.hpp"

// This file's helpers and tests, in a namespace of their own so that test files can share a
// translation unit (unity batches, ADR-0106).
namespace values_per_path_tests {

using namespace bertini;
using algorithm::Endgame;

// x^2 - s, y - x - b: the solutions are (r, r + b) for the two square roots r of s.
struct ShiftedSquareRoots
{
    std::shared_ptr<node::Variable> x = node::Variable::Make("x");
    std::shared_ptr<node::Variable> y = node::Variable::Make("y");
    std::shared_ptr<node::Variable> s = node::Variable::Make("s");
    std::shared_ptr<node::Variable> b = node::Variable::Make("b");
    System family;

    ShiftedSquareRoots()
    {
        family.AddVariableGroup(VariableGroup{x, y});
        family.AddParameter(s);
        family.AddParameter(b);
        family.AddFunction(x*x - s);
        family.AddFunction(y - x - b);
    }

    // The member with these values of s and b.
    ParameterValues At(long s_value, long b_value) const
    {
        return ParameterValues{{s, ExactNumber(s_value)}, {b, ExactNumber(b_value)}};
    }

    // A target that names s alone, so b is held.
    ParameterValues ToS(long s_value) const { return ParameterValues{{s, ExactNumber(s_value)}}; }

    // The solution (root, root + b_value).
    static Vec<complex_mp> Point(long root, long b_value)
    {
        Vec<complex_mp> point(2);
        point << complex_mp(root), complex_mp(root + b_value);
        return point;
    }
};

// A solver of a family's parameter homotopy over the coordinates as given, for an endgame, a
// gamma and a number of threads.
template<typename TrackerT>
std::unique_ptr<algorithm::HomotopySolver<TrackerT, System>>
MakeSolver(System const& family, Endgame endgame, Gamma const& gamma, unsigned num_threads)
{
    auto solver = std::make_unique<algorithm::HomotopySolver<TrackerT, System>>(
        MakeParameterHomotopyAsGiven(family, gamma));
    testing::SelectTheEndgame(*solver, endgame);
    auto zero_dim = solver->template Get<algorithm::ZeroDimConfig>();
    zero_dim.num_threads = num_threads;
    solver->Set(zero_dim);
    return solver;
}

// MakeSolver for the family of shifted square roots.
template<typename TrackerT>
std::unique_ptr<algorithm::HomotopySolver<TrackerT, System>>
MakeSolver(ShiftedSquareRoots const& roots, Endgame endgame, Gamma const& gamma, unsigned num_threads)
{
    return MakeSolver<TrackerT>(roots.family, endgame, gamma, num_threads);
}

// Whether a path of one result is a path of another, to the last bit: the metadata of its two
// tracking stages, which leaves out the wall-clock times, and both endpoints.
template<typename ResultT>
bool IsTheSamePath(ResultT const& one, std::size_t path_of_one, ResultT const& other, std::size_t path_of_other)
{
    auto const a = one.Paths()[path_of_one];
    auto const b = other.Paths()[path_of_other];
    return a.Metadata().pre_endgame == b.Metadata().pre_endgame
        && a.Metadata().endgame == b.Metadata().endgame
        && a.EndpointInternalCoordinates() == b.EndpointInternalCoordinates()
        && a.Tracks().PreEndgame().EndpointInternalCoordinates() == b.Tracks().PreEndgame().EndpointInternalCoordinates();
}

bool SameNumber(ExactNumber const& u, ExactNumber const& v) { return u.AtPrecision(60) == v.AtPrecision(60); }

template<typename PathT>
double DistanceFrom(PathT const& path, double x, double y)
{
    auto const endpoint = path.Endpoint();
    return std::max(static_cast<double>(abs(endpoint(0) - complex_mp(x))), static_cast<double>(abs(endpoint(1) - complex_mp(y))));
}


BOOST_AUTO_TEST_SUITE(values_per_path)

using TrackerT = tracking::AMPTracker;
using SolverT = algorithm::HomotopySolver<TrackerT, System>;

// Three paths, each from its own member to its own member:
//   path 0 from (2, 2) at s = 4, b = 0 to s = 9:  ends at (3, 3)
//   path 1 from (-3, -2) at s = 9, b = 1 to s = 16: ends at (-4, -3)
//   path 2 from (5, 7) at s = 25, b = 2 to s = 36 and b = 5: ends at (6, 11)
struct ThreePaths
{
    ShiftedSquareRoots roots;
    SampCont<complex_mp> points{ ShiftedSquareRoots::Point(2, 0), ShiftedSquareRoots::Point(-3, 1), ShiftedSquareRoots::Point(5, 2) };
    ParameterValuesPerPath start{ roots.At(4, 0), roots.At(9, 1), roots.At(25, 2) };
    ParameterValuesPerPath target{ roots.ToS(9), roots.ToS(16), roots.At(36, 5) };
};


BOOST_AUTO_TEST_CASE(each_path_goes_from_its_own_start_to_its_own_target)
{
    ThreePaths three;
    for (auto const endgame : {Endgame::PowerSeries, Endgame::Cauchy, Endgame::None})
    {
        auto const solver = MakeSolver<TrackerT>(three.roots, endgame, Gamma::None(), 1);
        auto const result_zd = solver->Solve(three.points, three.start, three.target);

        BOOST_REQUIRE_EQUAL(result_zd.Paths().size(), 3u);
        for (auto const& path : result_zd.Paths())
            BOOST_REQUIRE(path.EndedAtASolution());
        BOOST_CHECK_SMALL(DistanceFrom(result_zd.Paths()[0], 3, 3), 1e-9);
        BOOST_CHECK_SMALL(DistanceFrom(result_zd.Paths()[1], -4, -3), 1e-9);
        BOOST_CHECK_SMALL(DistanceFrom(result_zd.Paths()[2], 6, 11), 1e-9);
    }
}


BOOST_AUTO_TEST_CASE(a_path_and_a_solution_say_their_own_values_and_the_result_says_none_for_all)
{
    ThreePaths three;
    auto const solver = MakeSolver<TrackerT>(three.roots, Endgame::Cauchy, Gamma::None(), 1);
    auto const result_zd = solver->Solve(three.points, three.start, three.target);
    auto const& roots = three.roots;

    // every parameter's value at each end, the held one included
    auto const second = result_zd.Paths()[1];
    BOOST_CHECK(SameNumber(second.StartParameters().Value(roots.s), ExactNumber(9)));
    BOOST_CHECK(SameNumber(second.Parameters().Value(roots.s), ExactNumber(16)));
    BOOST_CHECK(SameNumber(second.Parameters().Value(roots.b), ExactNumber(1)));
    BOOST_CHECK(SameNumber(result_zd.Paths()[2].Parameters().Value(roots.b), ExactNumber(5)));
    BOOST_CHECK(SameNumber(second.Solution().Parameters().Value(roots.s), ExactNumber(16)));

    BOOST_CHECK(!result_zd.HasOneTarget());
    BOOST_CHECK(!result_zd.HasOneStart());
    BOOST_CHECK_THROW(result_zd.Parameters(), InvalidOperation);
    BOOST_CHECK_THROW(result_zd.TargetSystem(), InvalidOperation);
    BOOST_CHECK_THROW(result_zd.StartParameters(), InvalidOperation);
    BOOST_CHECK_THROW(result_zd.MovedParameters(), InvalidOperation);
    BOOST_CHECK_THROW(result_zd.StartSystemDigest(), InvalidOperation);
    BOOST_CHECK_THROW(result_zd.AdaptivePrecisionBoundsUsed(), InvalidOperation);
    BOOST_CHECK(result_zd.GammaUsed().IsNone());
    BOOST_CHECK(!result_zd.WasRecorded());
    BOOST_CHECK_EQUAL(result_zd.RunId().size(), 16u);
}


BOOST_AUTO_TEST_CASE(endpoints_of_one_target_are_one_solution_and_two_targets_are_never_mixed)
{
    // Paths 0 and 1 end on the target s = 0, b = 0, at its double root (0, 0).  Paths 2 and 3
    // start on different members and end on the target s = 9, b = 0, both at (3, 3); path 2
    // names s alone and holds b, path 3 names both, and the two targets are the same values.
    ShiftedSquareRoots roots;
    SampCont<complex_mp> const points{ ShiftedSquareRoots::Point(2, 0), ShiftedSquareRoots::Point(-2, 0),
                                       ShiftedSquareRoots::Point(2, 0), ShiftedSquareRoots::Point(5, -2) };
    ParameterValuesPerPath const start{ roots.At(4, 0), roots.At(4, 0), roots.At(4, 0), roots.At(25, -2) };
    ParameterValuesPerPath const target{ roots.ToS(0), roots.ToS(0), roots.ToS(9), roots.At(9, 0) };

    auto const solver = MakeSolver<TrackerT>(roots, Endgame::Cauchy, Gamma::None(), 1);
    auto const result_zd = solver->Solve(points, start, target);

    BOOST_REQUIRE_EQUAL(result_zd.Paths().size(), 4u);
    for (auto const& path : result_zd.Paths())
        BOOST_REQUIRE(path.EndedAtASolution());

    // the two paths to the double root are one solution of multiplicity two
    BOOST_CHECK(result_zd.Paths()[0].Solution() == result_zd.Paths()[1].Solution());
    BOOST_CHECK_EQUAL(result_zd.Paths()[0].Solution().Multiplicity(), 2);
    // paths 2 and 3 started on different members and ended on the same one: one solution
    BOOST_CHECK(result_zd.Paths()[2].Solution() == result_zd.Paths()[3].Solution());
    BOOST_CHECK_EQUAL(result_zd.Solutions().size(), 2u);
    BOOST_CHECK(!result_zd.HasOneTarget());
}


BOOST_AUTO_TEST_CASE(two_paths_that_end_at_one_point_on_different_targets_are_two_solutions)
{
    // x^2 - s, y - x - b*(x - 3): at s = 9 the point (3, 3) is a solution for every b, so two
    // members that differ in b share it.
    auto x = node::Variable::Make("x");
    auto y = node::Variable::Make("y");
    auto s = node::Variable::Make("s");
    auto b = node::Variable::Make("b");
    System family;
    family.AddVariableGroup(VariableGroup{x, y});
    family.AddParameter(s);
    family.AddParameter(b);
    family.AddFunction(x*x - s);
    family.AddFunction(y - x - b*(x - 3));

    Vec<complex_mp> from(2);
    from << complex_mp(2), complex_mp(2 - 1);   // x = 2 at s = 4, b = 1: y = 2 + (2 - 3)
    SampCont<complex_mp> const points{ from, from };
    ParameterValues const at_start{{s, ExactNumber(4)}, {b, ExactNumber(1)}};
    ParameterValuesPerPath const start{ at_start, at_start };
    ParameterValuesPerPath const target{ ParameterValues{{s, ExactNumber(9)}, {b, ExactNumber(2)}},
                                         ParameterValues{{s, ExactNumber(9)}, {b, ExactNumber(5)}} };

    algorithm::HomotopySolver<TrackerT, System> solver(MakeParameterHomotopyAsGiven(family, Gamma::None()));
    testing::SelectTheEndgame(solver, Endgame::Cauchy);
    auto const result_zd = solver.Solve(points, start, target);

    BOOST_REQUIRE(result_zd.Paths()[0].EndedAtASolution());
    BOOST_REQUIRE(result_zd.Paths()[1].EndedAtASolution());
    BOOST_CHECK_SMALL(DistanceFrom(result_zd.Paths()[0], 3, 3), 1e-9);
    BOOST_CHECK_SMALL(DistanceFrom(result_zd.Paths()[1], 3, 3), 1e-9);
    // the same point, and two solutions: each of its own member
    BOOST_CHECK_EQUAL(result_zd.Solutions().size(), 2u);
    BOOST_CHECK_EQUAL(result_zd.Paths()[0].Solution().Multiplicity(), 1);
    BOOST_CHECK(SameNumber(result_zd.Solutions()[1].Parameters().Value(b), ExactNumber(5)));
    // the point is a solution of two targets, so it does not say which solution is meant
    BOOST_CHECK_THROW(result_zd.SolutionAtPoint(result_zd.Solutions()[0].Point()), InvalidArgument);
    // the two paths have one start, so the result says it, and no one target
    BOOST_CHECK(result_zd.HasOneStart());
    BOOST_CHECK(SameNumber(result_zd.StartParameters().Value(s), ExactNumber(4)));
    BOOST_CHECK(!result_zd.HasOneTarget());
    BOOST_CHECK_THROW(result_zd.MovedParameters(), InvalidOperation);
}


// A path of a solve that gives each path its own values is, to the last bit, the path with its
// index in a solve of that start and that target alone, under the same seed.  The solves are
// different asks, so each derives its own seed unless a ScopedSolveSeed gives them one.  A path's
// random streams are keyed by its index, so the path compared keeps its index:
//   path 0 from (2, 2) at s = 4, b = 0 to s = 9, whose own solve has (-2, -2) as path 1
//   path 1 from (-3, -2) at s = 9, b = 1 to s = 16, whose own solve has (3, 4) as path 0
template<typename TrackerType>
void CheckEachPathIsThePathOfItsOwnSolve(Endgame endgame, unsigned num_threads)
{
    ShiftedSquareRoots roots;
    ScopedSolveSeed const under_one_seed(20270101);
    auto const solver = MakeSolver<TrackerType>(roots, endgame, Gamma::Random(), num_threads);
    auto const together = solver->Solve(SampCont<complex_mp>{ ShiftedSquareRoots::Point(2, 0), ShiftedSquareRoots::Point(-3, 1) },
                                        ParameterValuesPerPath{ roots.At(4, 0), roots.At(9, 1) },
                                        ParameterValuesPerPath{ roots.ToS(9), roots.ToS(16) });

    auto const one_solver = MakeSolver<TrackerType>(roots, endgame, Gamma::Random(), 1);
    auto const of_the_first = one_solver->Solve(SampCont<complex_mp>{ ShiftedSquareRoots::Point(2, 0), ShiftedSquareRoots::Point(-2, 0) },
                                                roots.At(4, 0), roots.ToS(9));
    auto const of_the_second = one_solver->Solve(SampCont<complex_mp>{ ShiftedSquareRoots::Point(3, 1), ShiftedSquareRoots::Point(-3, 1) },
                                                 roots.At(9, 1), roots.ToS(16));

    BOOST_REQUIRE(together.Paths()[0].EndedAtASolution());
    BOOST_REQUIRE(together.Paths()[1].EndedAtASolution());
    BOOST_CHECK_MESSAGE(IsTheSamePath(together, 0, of_the_first, 0), "path 0 differs from the path of its own solve");
    BOOST_CHECK_MESSAGE(IsTheSamePath(together, 1, of_the_second, 1), "path 1 differs from the path of its own solve");
}

BOOST_AUTO_TEST_CASE(each_path_is_the_path_of_a_solve_of_its_own_start_and_target_at_adaptive_precision)
{
    for (auto const endgame : {Endgame::PowerSeries, Endgame::Cauchy, Endgame::None})
        for (unsigned const num_threads : {1u, 4u})
            CheckEachPathIsThePathOfItsOwnSolve<tracking::AMPTracker>(endgame, num_threads);
}

BOOST_AUTO_TEST_CASE(each_path_is_the_path_of_a_solve_of_its_own_start_and_target_in_double)
{
    for (auto const endgame : {Endgame::PowerSeries, Endgame::Cauchy})
        for (unsigned const num_threads : {1u, 4u})
            CheckEachPathIsThePathOfItsOwnSolve<tracking::DoublePrecisionTracker>(endgame, num_threads);
}


BOOST_AUTO_TEST_CASE(the_same_values_for_every_path_give_the_solve_of_one_start_and_target)
{
    ShiftedSquareRoots roots;
    SampCont<complex_mp> const points{ ShiftedSquareRoots::Point(2, 0), ShiftedSquareRoots::Point(-2, 0) };
    auto const solver = MakeSolver<TrackerT>(roots, Endgame::Cauchy, Gamma::Random(), 1);

    // two asks, so two seeds unless one is given for both
    ScopedSolveSeed const under_one_seed(7);
    auto const of_one = solver->Solve(points, roots.At(4, 0), roots.ToS(9));
    auto const of_each = solver->Solve(points, ParameterValuesPerPath(2, roots.At(4, 0)), ParameterValuesPerPath(2, roots.ToS(9)));

    for (std::size_t path = 0; path < 2; ++path)
        BOOST_CHECK(IsTheSamePath(of_one, path, of_each, path));
    BOOST_CHECK(of_each.HasOneTarget());
    BOOST_CHECK(of_each.HasOneStart());
    BOOST_CHECK(SameNumber(of_each.Parameters().Value(roots.s), ExactNumber(9)));
    BOOST_CHECK(SameNumber(of_each.StartParameters().Value(roots.s), ExactNumber(4)));
    BOOST_CHECK_EQUAL(of_each.MovedParameters().symbols.size(), 1u);
    BOOST_REQUIRE(of_each.AdaptivePrecisionBoundsUsed().has_value());
    BOOST_CHECK(static_cast<double>(of_each.AdaptivePrecisionBoundsUsed()->coefficient_bound.StatedValue())
                == static_cast<double>(of_one.AdaptivePrecisionBoundsUsed()->coefficient_bound.StatedValue()));
    BOOST_CHECK_EQUAL(of_each.Solutions().size(), of_one.Solutions().size());
    // the two solves are different asks
    BOOST_CHECK(of_each.RunId() != of_one.RunId());
}


BOOST_AUTO_TEST_CASE(the_solver_serves_an_ordinary_solve_after_one_with_values_for_each_path)
{
    ThreePaths three;
    auto const& roots = three.roots;
    SampCont<complex_mp> const points{ ShiftedSquareRoots::Point(2, 0), ShiftedSquareRoots::Point(-2, 0) };
    for (unsigned const num_threads : {1u, 4u})
    {
        auto const solver = MakeSolver<TrackerT>(roots, Endgame::Cauchy, Gamma::None(), num_threads);
        auto const before = solver->Solve(points, roots.At(4, 0), roots.ToS(9));
        solver->Solve(three.points, three.start, three.target);
        auto const after = solver->Solve(points, roots.At(4, 0), roots.ToS(9));
        for (std::size_t path = 0; path < 2; ++path)
            BOOST_CHECK(IsTheSamePath(before, path, after, path));
        BOOST_CHECK(after.HasOneTarget());
    }
}


BOOST_AUTO_TEST_CASE(values_that_do_not_fit_are_refused_before_any_path_is_tracked)
{
    ThreePaths three;
    auto const& roots = three.roots;
    auto const solver = MakeSolver<TrackerT>(roots, Endgame::Cauchy, Gamma::None(), 1);

    // not one entry for each point
    BOOST_CHECK_THROW(solver->Solve(three.points, ParameterValuesPerPath{ roots.At(4, 0) }, three.target), InvalidArgument);
    BOOST_CHECK_THROW(solver->Solve(three.points, three.start, ParameterValuesPerPath{ roots.ToS(9) }), InvalidArgument);
    // no point
    BOOST_CHECK_THROW(solver->Solve(SampCont<complex_mp>{}, ParameterValuesPerPath{}, ParameterValuesPerPath{}), InvalidArgument);

    // nothing moves on path 1, and the message names the path
    auto stands_still = three.target;
    stands_still[1] = roots.ToS(9);
    try
    {
        solver->Solve(three.points, three.start, stands_still);
        BOOST_ERROR("a path on which nothing moves was not refused");
    }
    catch (InvalidArgument const& refusal)
    {
        BOOST_CHECK(std::string(refusal.what()).find("path 1") != std::string::npos);
        BOOST_CHECK(std::string(refusal.what()).find("nothing moves") != std::string::npos);
    }

    // a start that leaves a parameter out, on path 2
    auto leaves_one_out = three.start;
    leaves_one_out[2] = roots.ToS(25);
    BOOST_CHECK_THROW(solver->Solve(three.points, leaves_one_out, three.target), InvalidArgument);

    // the start values are given one way
    algorithm::StartSet<complex_mp> with_values{ three.points, {}, {}, roots.At(4, 0) };
    BOOST_CHECK_THROW(solver->Solve(with_values, three.start, three.target), InvalidArgument);

    // a homotopy given as a system has no parameters to give values to
    auto const t = node::Variable::Make("t");
    System homotopy_as_a_system, its_target;
    homotopy_as_a_system.AddVariableGroup(VariableGroup{roots.x, roots.y});
    homotopy_as_a_system.AddFunction(roots.x*roots.x - (9 - 5*t));
    homotopy_as_a_system.AddFunction(roots.y - roots.x);
    homotopy_as_a_system.AddPathVariable(t);
    its_target.AddVariableGroup(VariableGroup{roots.x, roots.y});
    its_target.AddFunction(roots.x*roots.x - 9);
    its_target.AddFunction(roots.y - roots.x);
    SolverT of_a_system(homotopy_as_a_system, its_target);
    BOOST_CHECK_THROW(of_a_system.Solve(three.points, three.start, three.target), InvalidOperation);

    // and after the refusals the solver solves
    auto const result_zd = solver->Solve(three.points, three.start, three.target);
    BOOST_CHECK(result_zd.Paths()[2].EndedAtASolution());
}


BOOST_AUTO_TEST_CASE(a_solve_with_values_for_each_path_takes_settings_per_path)
{
    ThreePaths three;
    auto const solver = MakeSolver<TrackerT>(three.roots, Endgame::PowerSeries, Gamma::None(), 1);
    auto const as_the_solver_says = solver->Solve(three.points, three.start, three.target);

    algorithm::SettingsForSomePaths for_path_one;
    for_path_one.paths = {1};
    for_path_one.endgame = Endgame::Cauchy;
    auto const with_cauchy_on_one = solver->Solve(three.points, three.start, three.target,
                                                  algorithm::SettingsPerPath{ for_path_one });

    BOOST_CHECK(IsTheSamePath(as_the_solver_says, 0, with_cauchy_on_one, 0));
    BOOST_CHECK(IsTheSamePath(as_the_solver_says, 2, with_cauchy_on_one, 2));
    BOOST_CHECK(!(as_the_solver_says.Paths()[1].Metadata().endgame == with_cauchy_on_one.Paths()[1].Metadata().endgame));
    BOOST_CHECK_SMALL(DistanceFrom(with_cauchy_on_one.Paths()[1], -4, -3), 1e-9);
}


BOOST_AUTO_TEST_CASE(each_path_moves_its_own_slice)
{
    // The unit circle, cut by a line that is a slice: each path moves its own line to its own line.
    auto x = node::Variable::Make("x");
    auto y = node::Variable::Make("y");
    VariableGroup const variables{x, y};
    System circle;
    circle.AddVariableGroup(variables);
    circle.AddFunction(x*x + y*y - 1);
    // a slice whose row is  a*x + b*y + c
    auto const line = [&variables](long a, long b_coefficient, long c)
    {
        Mat<complex_mp> coefficients(1, 3);
        coefficients << complex_mp(a), complex_mp(b_coefficient), complex_mp(c);
        return Slice::FromCoefficients(variables, coefficients);
    };
    circle.AddSlice(line(0, 1, 0), "L");
    auto const L = circle.SliceNamed("L");

    Vec<complex_mp> east(2), north(2);
    east << complex_mp(1), complex_mp(0);
    north << complex_mp(0), complex_mp(1);
    SampCont<complex_mp> const points{ east, north };
    // path 0: from y = 0 at (1, 0) to x = 0, ending at (0, 1) or (0, -1)
    // path 1: from x = 0 at (0, 1) to y = 0, ending at (1, 0) or (-1, 0)
    ParameterValuesPerPath const start{ ParameterValues{{L, line(0, 1, 0)}}, ParameterValues{{L, line(1, 0, 0)}} };
    ParameterValuesPerPath const target{ ParameterValues{{L, line(1, 0, 0)}}, ParameterValues{{L, line(0, 1, 0)}} };

    // the Cauchy endgame goes around its circles with the path variable substituted, which a
    // moving slice takes like the rest of the homotopy (#694); both endgames reach the same points
    std::map<Endgame, std::vector<Vec<complex_mp>>> endpoints;
    for (Endgame const which_endgame : {Endgame::PowerSeries, Endgame::Cauchy})
    for (unsigned const num_threads : {1u, 2u})
    {
        BOOST_TEST_CONTEXT((which_endgame == Endgame::Cauchy ? "Cauchy" : "power series") << ", " << num_threads << " threads")
        {
            algorithm::HomotopySolver<TrackerT, System> solver(MakeParameterHomotopyAsGiven(circle, Gamma::Value(ExactNumber(complex_mp("0.6", "0.8")))));
            testing::SelectTheEndgame(solver, which_endgame);
            auto zero_dim = solver.Get<algorithm::ZeroDimConfig>();
            zero_dim.num_threads = num_threads;
            solver.Set(zero_dim);
            auto const result_zd = solver.Solve(points, start, target);

            BOOST_REQUIRE(result_zd.Paths()[0].EndedAtASolution());
            BOOST_REQUIRE(result_zd.Paths()[1].EndedAtASolution());
            auto const first = result_zd.Paths()[0].Endpoint();
            auto const second = result_zd.Paths()[1].Endpoint();
            BOOST_CHECK_SMALL(static_cast<double>(abs(first(0))), 1e-9);
            BOOST_CHECK_SMALL(static_cast<double>(abs(first(1)*first(1) - complex_mp(1))), 1e-9);
            BOOST_CHECK_SMALL(static_cast<double>(abs(second(1))), 1e-9);
            BOOST_CHECK_SMALL(static_cast<double>(abs(second(0)*second(0) - complex_mp(1))), 1e-9);
            BOOST_CHECK(HaveTheSameValues(result_zd.Paths()[1].Parameters(), ParameterValues{{L, line(0, 1, 0)}}));
            BOOST_CHECK_EQUAL(result_zd.Solutions().size(), 2u);
            if (num_threads == 1)
                endpoints[which_endgame] = {first, second};
        }
    }
    BOOST_REQUIRE_EQUAL(endpoints.size(), 2u);
    for (std::size_t path = 0; path < 2; ++path)
        for (Eigen::Index k = 0; k < 2; ++k)
            BOOST_CHECK_SMALL(static_cast<double>(abs(endpoints[Endgame::Cauchy][path](k) - endpoints[Endgame::PowerSeries][path](k))), 1e-9);
}

BOOST_AUTO_TEST_SUITE_END()


BOOST_AUTO_TEST_SUITE(a_path_does_not_depend_on_the_number_of_paths)

// (x^2 - s)(x^2 - 4s), y - x^2: the solutions are (r, r^2) for r = +-sqrt(s) and +-2 sqrt(s).  At
// s = 0 the four meet at the origin, each path with cycle number 2.  Near the origin y moves at
// another rate than x, so an endgame's samples of a path do not lie on one line, and the random
// direction it projects them along changes what it computes.
struct TwoPairsOfSquareRoots
{
    std::shared_ptr<node::Variable> x = node::Variable::Make("x");
    std::shared_ptr<node::Variable> y = node::Variable::Make("y");
    std::shared_ptr<node::Variable> s = node::Variable::Make("s");
    System family;

    TwoPairsOfSquareRoots()
    {
        family.AddVariableGroup(VariableGroup{x, y});
        family.AddParameter(s);
        family.AddFunction((x*x - s)*(x*x - 4*s));
        family.AddFunction(y - x*x);
    }

    // The member with this value of s.
    ParameterValues At(long s_value) const { return ParameterValues{{s, ExactNumber(s_value)}}; }

    // The solution (root, root^2).
    static Vec<complex_mp> Point(long root)
    {
        Vec<complex_mp> point(2);
        point << complex_mp(root), complex_mp(root*root);
        return point;
    }
};

// Each path of a solve from three of the solutions at s = 1 is, to the last bit, the path with its
// index in a solve from all four, with the same seed.  The start points are far apart and the
// paths stay apart until the endgame, so no path is tracked again after a crossing, and a
// difference can come only from what the paths draw.
template<typename TrackerType>
void CheckAPathDoesNotDependOnTheNumberOfPaths(Endgame endgame, unsigned num_threads, long target_s)
{
    TwoPairsOfSquareRoots roots;
    SampCont<complex_mp> const three_points{ TwoPairsOfSquareRoots::Point(1), TwoPairsOfSquareRoots::Point(-1), TwoPairsOfSquareRoots::Point(2) };
    SampCont<complex_mp> four_points = three_points;
    four_points.push_back(TwoPairsOfSquareRoots::Point(-2));

    auto const solver = MakeSolver<TrackerType>(roots.family, endgame, Gamma::Value(ExactNumber(complex_mp("0.6", "0.8"))), num_threads);
    SetGlobalSeed(20261231);
    auto const of_three = solver->Solve(three_points, roots.At(1), roots.At(target_s));
    SetGlobalSeed(20261231);
    auto const of_four = solver->Solve(four_points, roots.At(1), roots.At(target_s));

    BOOST_REQUIRE_EQUAL(of_three.MidpathReport().num_resolve_attempts, 0u);
    BOOST_REQUIRE_EQUAL(of_four.MidpathReport().num_resolve_attempts, 0u);
    for (std::size_t path = 0; path < three_points.size(); ++path)
    {
        BOOST_TEST_CONTEXT("path " << path)
        {
            BOOST_CHECK(of_three.Paths()[path].EndedAtASolution());
            BOOST_CHECK(IsTheSamePath(of_three, path, of_four, path));
        }
    }
}

// The check for every endgame, on 1 thread and on 4.  The endgames finish the paths at the
// singular endpoint of s = 0, where what they draw matters.  The endgame that is off is justified
// only where every endpoint is nonsingular, so its paths end at s = 9.
template<typename TrackerType>
void CheckForEveryEndgameAndThreadCount()
{
    struct EndgameAndTarget { Endgame endgame; std::string name; long target_s; };
    std::vector<EndgameAndTarget> const cases{
        {Endgame::PowerSeries, "power series", 0}, {Endgame::Cauchy, "Cauchy", 0}, {Endgame::None, "no endgame", 9}};
    for (auto const& each : cases)
        for (unsigned const num_threads : {1u, 4u})
        {
            BOOST_TEST_CONTEXT(each.name << ", " << num_threads << " threads")
            {
                CheckAPathDoesNotDependOnTheNumberOfPaths<TrackerType>(each.endgame, num_threads, each.target_s);
            }
        }
}

BOOST_AUTO_TEST_CASE(a_path_does_not_depend_on_the_number_of_paths_at_adaptive_precision)
{
    CheckForEveryEndgameAndThreadCount<tracking::AMPTracker>();
}

BOOST_AUTO_TEST_CASE(a_path_does_not_depend_on_the_number_of_paths_in_double)
{
    CheckForEveryEndgameAndThreadCount<tracking::DoublePrecisionTracker>();
}

BOOST_AUTO_TEST_SUITE_END()


BOOST_AUTO_TEST_SUITE(parameter_values_compared_exactly)

BOOST_AUTO_TEST_CASE(the_same_values_are_the_same_however_they_are_held_and_in_any_order)
{
    auto a = node::Variable::Make("a");
    auto b = node::Variable::Make("b");
    ParameterValues const one{{a, ExactNumber(2)}, {b, ExactNumber(mpq_rational(1, 3))}};
    ParameterValues const reordered{{b, ExactNumber(mpq_rational(1, 3))}, {a, ExactNumber(mpq_rational(4, 2))}};
    BOOST_CHECK(HaveTheSameValues(one, reordered));

    ParameterValues const another{{a, ExactNumber(2)}, {b, ExactNumber(mpq_rational(1, 3) + mpq_rational(1, 1000000000))}};
    BOOST_CHECK(!HaveTheSameValues(one, another));
    BOOST_CHECK(!HaveTheSameValues(one, ParameterValues{{a, ExactNumber(2)}}));
    BOOST_CHECK(HaveTheSameValues(ParameterValues{}, ParameterValues{}));
}

BOOST_AUTO_TEST_SUITE_END()

} // namespace values_per_path_tests
