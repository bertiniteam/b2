//This file is part of Bertini 2.
//
//endgame_none.cpp is free software: you can redistribute it and/or modify
//it under the terms of the GNU General Public License as published by
//the Free Software Foundation, either version 3 of the License, or
//(at your option) any later version.
//
//endgame_none.cpp is distributed in the hope that it will be useful,
//but WITHOUT ANY WARRANTY; without even the implied warranty of
//MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
//GNU General Public License for more details.
//
//You should have received a copy of the GNU General Public License
//along with endgame_none.cpp.  If not, see <http://www.gnu.org/licenses/>.
//
// Copyright(C) Bertini2 Development Team
//
// See <http://www.gnu.org/licenses/> for a copy of the license,
// as well as COPYING.  Bertini2 is provided with permitted
// additional terms in the b2/licenses/ directory.

/**
\file test/nag_algorithms/endgame_none.cpp  Tests the endgame that is off (NoEndgame, ADR-0125), the
refusal of a step budget that cannot reach, and that an endpoint at infinity has no user coordinates.
*/

#include "bertini2/nag_algorithms/zero_dim_solve.hpp"
#include "bertini2/endgames.hpp"
#include "bertini2/records/config_encoding.hpp"
#include "bertini2/system/precon.hpp"
#include <boost/test/unit_test.hpp>
#include <limits>
#include <memory>
#include <string>
#include <utility>
#include <vector>
#include "test/utility/select_endgame.hpp"

// This file's helpers and tests, in a namespace of their own so that test files can share a
// translation unit (unity batches, ADR-0106).
namespace endgame_none_tests {

using namespace bertini;

// {x^2 - 2, y^2 - 3}: four total-degree paths, each to a nonsingular root (+-sqrt 2, +-sqrt 3).
System FourNonsingularRoots()
{
    auto x = node::Variable::Make("x");
    auto y = node::Variable::Make("y");
    System sys;
    sys.AddFunction(pow(x, 2) - 2);
    sys.AddFunction(pow(y, 2) - 3);
    sys.AddVariableGroup(VariableGroup{x, y});
    return sys;
}

template<typename TrackerT>
void CheckFourNonsingularRootsAreFound(std::string const& which)
{
    SetGlobalSeed(20261230);
    auto sys = FourNonsingularRoots();
    auto zd = algorithm::ZeroDimSolver<TrackerT, System>(sys);
    testing::SelectTheEndgame(zd, algorithm::Endgame::None);
    zd.DefaultSetup();
    auto const result = zd.Solve();

    BOOST_TEST_CONTEXT(which)
    {
        BOOST_REQUIRE_EQUAL(result.NumPaths(), 4u);
        BOOST_CHECK_EQUAL(result.Report().num_finite_solutions, 4u);
        auto const final_tolerance = zd.template Get<endgame::EndgameConfig>().final_tolerance;
        for (auto const& path : result.Paths())
        {
            BOOST_TEST_CONTEXT("path " << path.Index())
            {
                auto const& metadata = path.Metadata();
                BOOST_CHECK(metadata.endgame.success_code == SuccessCode::Success);
                BOOST_CHECK(metadata.endpoint.is_finite);
                // nothing estimates a cycle number with the endgame off
                BOOST_CHECK(!metadata.endgame.cycle_number.has_value());
                // the last Newton step passed the endgames' own test of convergence
                BOOST_CHECK_GE(metadata.endgame.accuracy_digits, 11u);
                BOOST_CHECK_LT(metadata.endgame.accuracy_estimate_user_coords, 10 * final_tolerance);

                BOOST_REQUIRE(path.HasEndpoint());
                auto const point = path.Endpoint();
                BOOST_REQUIRE_EQUAL(point.size(), 2);
                BOOST_CHECK_LT(std::abs(complex_dbl(point(0) * point(0)) - 2.0), 1e-10);
                BOOST_CHECK_LT(std::abs(complex_dbl(point(1) * point(1)) - 3.0), 1e-10);
            }
        }
    }
}


BOOST_AUTO_TEST_SUITE(the_endgame_can_be_none, * boost::unit_test::label("ambient_threads"))

BOOST_AUTO_TEST_CASE(nonsingular_roots_are_found_with_the_endgame_off_in_every_precision)
{
    CheckFourNonsingularRootsAreFound<tracking::DoublePrecisionTracker>("double precision");
    CheckFourNonsingularRootsAreFound<tracking::AMPTracker>("adaptive precision");
    ScopedDefaultPrecision const at_thirty_digits(30);
    CheckFourNonsingularRootsAreFound<tracking::MultiplePrecisionTracker>("fixed multiple precision");
}

BOOST_AUTO_TEST_CASE(the_endgame_off_is_named_none_in_the_settings_digest)
{
    algorithm::ZeroDimConfig zero_dim;
    zero_dim.endgame = algorithm::Endgame::None;
    BOOST_CHECK_NE(records::CanonicalEncoding(zero_dim).find("None"), std::string::npos);
    BOOST_CHECK_EQUAL(std::string(endgame::AlgoTraits<endgame::EndgameSelector<tracking::AMPTracker>::NoEndgame>::kRecordName), "none");
}

// {x*y - 1, x - 1} has Bezout number 2 and one affine solution (1, 1); the other path goes to
// infinity.  With the endgame off the tracker truncates it on its way there.
BOOST_AUTO_TEST_CASE(a_path_to_infinity_ends_infinite_with_the_endgame_off)
{
    SetGlobalSeed(20261230);
    auto x = node::Variable::Make("x");
    auto y = node::Variable::Make("y");
    System sys;
    sys.AddFunction(x*y - 1);
    sys.AddFunction(x - 1);
    sys.AddVariableGroup(VariableGroup{x, y});

    auto zd = algorithm::ZeroDimSolver<tracking::AMPTracker, System>(sys);
    testing::SelectTheEndgame(zd, algorithm::Endgame::None);
    zd.DefaultSetup();
    auto const result = zd.Solve();

    auto const report = result.Report();
    BOOST_CHECK_EQUAL(report.num_finite_solutions, 1u);
    BOOST_CHECK_EQUAL(report.num_infinite, 1u);
    BOOST_CHECK_EQUAL(report.num_failed, 0u);
}

// Systems whose only finite solution is singular: double and triple roots, and Griewank-Osborn,
// whose root at the origin has multiplicity 3 and where Newton's method is known to behave badly.
std::vector<std::pair<std::string, System>> SystemsWithOnlySingularRoots()
{
    auto x = node::Variable::Make("x");
    auto y = node::Variable::Make("y");
    System double_root, triple_root, double_root_in_two;
    double_root.AddVariableGroup(VariableGroup{x});
    double_root.AddFunction(pow(x - 1, 2));
    triple_root.AddVariableGroup(VariableGroup{x});
    triple_root.AddFunction(pow(x - 1, 3));
    double_root_in_two.AddVariableGroup(VariableGroup{x, y});
    double_root_in_two.AddFunction(pow(x - 1, 2));
    double_root_in_two.AddFunction(y - 1);
    return {{"(x-1)^2", double_root}, {"(x-1)^3", triple_root}, {"{(x-1)^2, y-1}", double_root_in_two},
            {"Griewank-Osborn", system::Precon::GriewankOsborn()}};
}

// The endgame off is justified only when every endpoint is known to be nonsingular.  Used where
// one is singular, it must fail that path, gracefully, and never count it as a solution.  Each path
// reaches t = 0 and then fails Newton's test, or the tracker gives up near t = 0 first (in fixed
// multiple precision on Griewank-Osborn, MinStepSizeReached), so the code is not pinned.  With the
// power series endgame the same system has its one singular solution, so it is the system that is
// singular, and not merely hard.
template<typename TrackerT>
void CheckASingularEndpointFailsItsPath(std::string const& which)
{
    for (auto const& [name, sys] : SystemsWithOnlySingularRoots())
    {
        BOOST_TEST_CONTEXT(which << ", " << name)
        {
            SetGlobalSeed(20261230);
            auto off = algorithm::ZeroDimSolver<TrackerT, System>(sys);
            testing::SelectTheEndgame(off, algorithm::Endgame::None);
            off.DefaultSetup();
            auto const result = off.Solve();
            BOOST_CHECK_EQUAL(result.Report().num_finite_solutions, 0u);
            for (auto const& path : result.Paths())
            {
                BOOST_TEST_CONTEXT("path " << path.Index())
                {
                    auto const ending = path.HowItEnded();
                    BOOST_CHECK(ending == algorithm::PathEnding::Failed || ending == algorithm::PathEnding::Infinite);
                    BOOST_CHECK(!path.Metadata().endgame.cycle_number.has_value());
                }
            }

            SetGlobalSeed(20261230);
            auto on = algorithm::ZeroDimSolver<TrackerT, System>(sys);
            testing::SelectTheEndgame(on, algorithm::Endgame::PowerSeries);
            on.DefaultSetup();
            auto const report = on.Solve().Report();
            BOOST_CHECK_EQUAL(report.num_finite_solutions, 1u);
            BOOST_CHECK_EQUAL(report.num_singular, 1u);
        }
    }
}

BOOST_AUTO_TEST_CASE(a_singular_endpoint_fails_its_path_and_is_no_solution)
{
    CheckASingularEndpointFailsItsPath<tracking::DoublePrecisionTracker>("double precision");
    CheckASingularEndpointFailsItsPath<tracking::AMPTracker>("adaptive precision");
    ScopedDefaultPrecision const at_thirty_digits(30);
    CheckASingularEndpointFailsItsPath<tracking::MultiplePrecisionTracker>("fixed multiple precision");
}

BOOST_AUTO_TEST_SUITE_END()


BOOST_AUTO_TEST_SUITE(an_endpoint_at_infinity_has_no_user_coordinates, * boost::unit_test::label("ambient_threads"))

// At security level 1 the Cauchy endgame computes the path to infinity's endpoint: a projective
// point whose homogenizing coordinate is nearly zero.  Dehomogenized it is meaningless numbers, so
// it has no endpoint in the user's coordinates; its projective point is kept.
BOOST_AUTO_TEST_CASE(the_projective_point_is_kept_and_the_user_coordinates_are_empty)
{
    SetGlobalSeed(20261230);
    auto x = node::Variable::Make("x");
    auto y = node::Variable::Make("y");
    System sys;
    sys.AddFunction(x*y - 1);
    sys.AddFunction(x - 1);
    sys.AddVariableGroup(VariableGroup{x, y});

    auto zd = algorithm::ZeroDimSolver<tracking::DoublePrecisionTracker, System>(sys);
    testing::SelectTheEndgame(zd, algorithm::Endgame::Cauchy);
    zd.DefaultSetup();
    endgame::SecurityConfig security;
    security.level = 1;
    zd.Set(security);
    auto const result = zd.Solve();

    auto const infinite = result.Paths().Infinite();
    for (auto const& path : infinite)
    {
        BOOST_CHECK(path.Metadata().endgame.success_code == SuccessCode::Success);
        BOOST_CHECK_GT(path.EndpointInternalCoordinates().size(), 0);
        BOOST_CHECK(!path.HasEndpoint());
        BOOST_CHECK_THROW(path.Endpoint(), InvalidOperation);
    }
    BOOST_CHECK_EQUAL(infinite.size(), 1u);
}

BOOST_AUTO_TEST_SUITE_END()


BOOST_AUTO_TEST_SUITE(a_step_budget_that_cannot_reach_is_refused, * boost::unit_test::label("ambient_threads"))

BOOST_AUTO_TEST_CASE(the_budget_is_insufficient_exactly_when_the_steps_cannot_cover_the_distance)
{
    tracking::SteppingConfig stepping;
    stepping.max_num_steps = 9;
    stepping.max_step_size = mpq_rational(1, 10);
    BOOST_CHECK(!tracking::IsStepBudgetInsufficient(stepping, mpq_rational(9, 10)));    // reaches exactly
    BOOST_CHECK(tracking::IsStepBudgetInsufficient(stepping, mpq_rational(9, 10) + mpq_rational(1, 1000000)));
    stepping.max_num_steps = 8;
    BOOST_CHECK(tracking::IsStepBudgetInsufficient(stepping, mpq_rational(9, 10)));
}

// The whole message, since a refusal is read by a person deciding what to change.
std::string Refusal(algorithm::ZeroDimSolver<tracking::DoublePrecisionTracker, System>& zd)
{
    try
    {
        auto const result = zd.Solve();
    }
    catch (InvalidArgument const& e)
    {
        return e.what();
    }
    return "";
}

BOOST_AUTO_TEST_CASE(a_solve_is_refused_before_any_path_when_its_steps_cannot_reach_the_boundary)
{
    auto sys = FourNonsingularRoots();
    auto zd = algorithm::ZeroDimSolver<tracking::DoublePrecisionTracker, System>(sys);
    zd.DefaultSetup();
    auto stepping = zd.Get<tracking::SteppingConfig>();
    stepping.max_num_steps = 8;
    stepping.max_step_size = mpq_rational(1, 10);
    zd.Set(stepping);

    auto const refusal = Refusal(zd);
    BOOST_CHECK_MESSAGE(refusal.find("the endgame boundary from the start time") != std::string::npos
                        && refusal.find("a distance of 9/10") != std::string::npos
                        && refusal.find("at least 9 steps") != std::string::npos,
                        "the refusal was: " << refusal);

    stepping.max_num_steps = 9;
    zd.Set(stepping);
    BOOST_CHECK_NO_THROW(zd.Solve());
}

// With the endgame off, the leg from the boundary to the target time is one tracking call too.  A
// boundary at 9/10 makes it the long leg: 5 steps of 1/10 reach the boundary, and not the target.
BOOST_AUTO_TEST_CASE(with_the_endgame_off_the_leg_to_the_target_time_is_checked_too)
{
    auto sys = FourNonsingularRoots();
    auto zd = algorithm::ZeroDimSolver<tracking::DoublePrecisionTracker, System>(sys);
    zd.DefaultSetup();
    auto zero_dim = zd.Get<algorithm::ZeroDimConfig>();
    zero_dim.endgame_boundary = mpq_rational(9, 10);
    zd.Set(zero_dim);
    auto stepping = zd.Get<tracking::SteppingConfig>();
    stepping.max_num_steps = 5;
    stepping.max_step_size = mpq_rational(1, 10);
    zd.Set(stepping);

    // the power series endgame's own tracking calls are shorter: not refused
    BOOST_CHECK_EQUAL(Refusal(zd), "");

    testing::SelectTheEndgame(zd, algorithm::Endgame::None);
    auto const refusal = Refusal(zd);
    BOOST_CHECK_MESSAGE(refusal.find("the target time from the endgame boundary") != std::string::npos
                        && refusal.find("at least 9 steps") != std::string::npos,
                        "the refusal was: " << refusal);
}

BOOST_AUTO_TEST_SUITE_END()


// x in x^2 = 1 + t: one nonsingular path, from sqrt(11/10) at t = 1/10 to 1 at t = 0.
System OneNonsingularPath()
{
    auto x = node::Variable::Make("x");
    auto t = node::Variable::Make("t");
    System sys;
    sys.AddFunction(pow(x, 2) - 1 - t);
    sys.AddVariableGroup(VariableGroup{x});
    sys.AddPathVariable(t);
    return sys;
}

// An endgame of type EndgameT, on a tracker of OneNonsingularPath set up for it, with its boundary
// at t = 1/10 and its target at t = 0.  Made at 30 digits.
template<typename EndgameT>
struct EndgameOnOnePath
{
    using TrackerT = typename EndgameT::TrackerType;
    using BCT = typename tracking::TrackerTraits<TrackerT>::BaseComplexT;

    System sys;
    std::unique_ptr<TrackerT> tracker;
    std::unique_ptr<EndgameT> endgame;
    Vec<BCT> boundary_point;
    BCT boundary_time;
    BCT target_time;

    EndgameOnOnePath()
    {
        DefaultPrecision(30);
        SetGlobalSeed(20270101);
        sys = OneNonsingularPath();
        tracker = std::make_unique<TrackerT>(sys);
        tracker->Setup(tracking::Predictor::RKF45, 1e-6, 1e5, tracking::SteppingConfig(), tracking::NewtonConfig());
        if constexpr (tracking::TrackerTraits<TrackerT>::IsAdaptivePrec)
            tracker->PrecisionSetup(tracking::AMPConfigFrom(sys));
        endgame = std::make_unique<EndgameT>(*tracker);
        using std::sqrt;
        boundary_point.resize(1);
        boundary_point << sqrt(BCT(11) / BCT(10));
        boundary_time = BCT(1) / BCT(10);
        target_time = BCT(0);
        endgame->SetBoundaryTime(boundary_time);
        endgame->SetTargetTime(target_time);
    }
};

// Runs the endgame through Run and through the function Run calls, with this thread's precision
// at a value no path uses, and checks each run leaves it there.
template<typename EndgameT>
void CheckRunsLeaveTheThreadPrecision(std::string const& which)
{
    EndgameOnOnePath<EndgameT> on;
    unsigned const found_at = 77;
    const ScopedThreadPrecision restore_after_the_test;
    BOOST_TEST_CONTEXT(which)
    {
        ThreadPrecision(found_at);
        BOOST_CHECK(on.endgame->Run(on.boundary_point) == SuccessCode::Success);
        BOOST_CHECK_EQUAL(ThreadPrecision(), found_at);

        ThreadPrecision(found_at);
        SuccessCode code;
        if constexpr (tracking::TrackerTraits<typename EndgameT::TrackerType>::IsAdaptivePrec)
            code = on.endgame->template RunImplAMP<>(on.boundary_time, on.boundary_point, on.target_time);
        else
            code = on.endgame->RunImpl(on.boundary_time, on.boundary_point, on.target_time);
        BOOST_CHECK(code == SuccessCode::Success);
        BOOST_CHECK_EQUAL(ThreadPrecision(), found_at);
    }
}

BOOST_AUTO_TEST_SUITE(an_endgame_run_leaves_the_thread_precision_as_it_found_it)

/**
A run of an endgame, through Run or through the function Run calls, leaves this thread's precision
as it found it (ADR-0111, b2#699).  The endgame that is off and the power series endgame set the
thread's precision to the start point's when a run began, and the adaptive drivers of the power
series and Cauchy endgames as they escalate, and only Run put it back.
*/
BOOST_AUTO_TEST_CASE(each_endgame_puts_the_thread_precision_back)
{
    using AMP = tracking::AMPTracker;
    using MP = tracking::MultiplePrecisionTracker;
    CheckRunsLeaveTheThreadPrecision<endgame::EndgameSelector<AMP>::NoEndgame>("adaptive, endgame off");
    CheckRunsLeaveTheThreadPrecision<endgame::EndgameSelector<AMP>::PSEG>("adaptive, power series");
    CheckRunsLeaveTheThreadPrecision<endgame::EndgameSelector<AMP>::Cauchy>("adaptive, Cauchy");
    // A multiple-precision tracker tracks only at the thread's precision, which the Cauchy endgame
    // does not set, so it is run at a precision a path uses and is not here.
    CheckRunsLeaveTheThreadPrecision<endgame::EndgameSelector<MP>::NoEndgame>("multiple precision, endgame off");
    CheckRunsLeaveTheThreadPrecision<endgame::EndgameSelector<MP>::PSEG>("multiple precision, power series");
}

BOOST_AUTO_TEST_SUITE_END()


BOOST_AUTO_TEST_SUITE(the_power_series_endgame_reports_the_bound_of_its_latest_run)

/**
The power series endgame's bound on the cycle number is the latest run's, and 0 when that run
computed none (b2#699).  It was never initialized, and a run that failed before its first estimate
of the cycle number left the bound of the run before.
*/
BOOST_AUTO_TEST_CASE(a_run_that_estimates_no_cycle_number_reports_no_bound)
{
    using PSEG = endgame::EndgameSelector<tracking::MultiplePrecisionTracker>::PSEG;
    EndgameOnOnePath<PSEG> on;
    BOOST_CHECK_EQUAL(on.endgame->UpperBoundOnCycleNumber(), 0u);

    BOOST_REQUIRE(on.endgame->Run(on.boundary_point) == SuccessCode::Success);
    BOOST_REQUIRE_GE(on.endgame->UpperBoundOnCycleNumber(), 1u);

    // a start point no step can be taken from: the run fails before it estimates a cycle number
    Vec<complex_mp> nowhere(1);
    nowhere << complex_mp(std::numeric_limits<double>::quiet_NaN());
    BOOST_REQUIRE(on.endgame->Run(nowhere) != SuccessCode::Success);
    BOOST_CHECK_EQUAL(on.endgame->UpperBoundOnCycleNumber(), 0u);
}

BOOST_AUTO_TEST_SUITE_END()

} // namespace endgame_none_tests
