//This file is part of Bertini 2.
//
//zero_dim.cpp is free software: you can redistribute it and/or modify
//it under the terms of the GNU General Public License as published by
//the Free Software Foundation, either version 3 of the License, or
//(at your option) any later version.
//
//zero_dim.cpp is distributed in the hope that it will be useful,
//but WITHOUT ANY WARRANTY; without even the implied warranty of
//MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
//GNU General Public License for more details.
//
//You should have received a copy of the GNU General Public License
//along with zero_dim.cpp.  If not, see <http://www.gnu.org/licenses/>.
//
// Copyright(C) Bertini2 Development Team
//
// See <http://www.gnu.org/licenses/> for a copy of the license,
// as well as COPYING.  Bertini2 is provided with permitted
// additional terms in the b2/licenses/ directory.

/**
\file test/nag_algorithms/zero_dim.cpp  Tests the zero dim algorithm.
*/

#include "bertini2/system/precon.hpp"
#include "bertini2/nag_algorithms/zero_dim_solve.hpp"
#include "bertini2/endgames.hpp"
#include "bertini2/system/start_systems.hpp"
#include <functional>
#include <boost/test/unit_test.hpp>
#include "bertini2/nag_algorithms/output.hpp"
#include "bertini2/trackers/observers.hpp"
#include "bertini2/trackers/events.hpp"
#include "bertini2/records/records_directory.hpp"
#include <algorithm>
#include <chrono>
#include <filesystem>
#include <iostream>
#include <iomanip>
#include <map>
#include <memory>
#include <random>
#include <set>
#include <thread>
#include <typeindex>
#include "test/utility/recalled_equals_computed.hpp"
#include "test/utility/scratch_dir.hpp"
#include "test/utility/select_endgame.hpp"

// This file's helpers and tests, in a namespace of their own so that test files can share a
// translation unit (unity batches, ADR-0106).
namespace zero_dim_tests {


using Variable = bertini::node::Variable;

// Shared by the zero_dim_* suites below.
using TrackerT = bertini::tracking::DoublePrecisionTracker;

// How many paths ended at a solution and have metadata that `keeps` keeps: a solution of multiplicity m counts m times.
template<typename ResultT, typename KeepT>
std::size_t NumPathsThatEndedAtASolution(ResultT const& result_zd, KeepT keeps)
{
    std::size_t count = 0;
    for (auto const& path : result_zd.Paths())
        if (path.EndedAtASolution() && keeps(path.Metadata()))
            ++count;
    return count;
}

// How many paths ended at a solution: a solution of multiplicity m counts m times.
template<typename ResultT>
std::size_t NumPathsThatEndedAtASolution(ResultT const& result_zd)
{
    return NumPathsThatEndedAtASolution(result_zd, [](auto const&){ return true; });
}

// The cyclic-5 roots system: 120 total-degree paths, 70 of them to finite solutions.
static bertini::System Cyclic5()
{
    using namespace bertini;
    const int N = 5;

    VariableGroup x;
    for (int i = 0; i < N; ++i)
        x.push_back(node::Variable::Make("x" + std::to_string(i)));

    System sys;
    // f_k = sum_i prod_{j=0}^{k-1} x_{(i+j) mod N},  for k = 1 .. N-1
    for (int k = 1; k < N; ++k)
    {
        std::shared_ptr<node::Node> f;
        for (int i = 0; i < N; ++i)
        {
            std::shared_ptr<node::Node> term = x[i];
            for (int j = 1; j < k; ++j)
                term = term * x[(i + j) % N];
            f = (i == 0) ? term : (f + term);
        }
        sys.AddFunction(f);
    }
    // closing relation: (prod_i x_i) - 1
    std::shared_ptr<node::Node> prod = x[0];
    for (int i = 1; i < N; ++i)
        prod = prod * x[i];
    sys.AddFunction(prod - 1);
    sys.AddVariableGroup(x);
    return sys;
}

// Every path to the root of (x-root)^c has cycle number c.  The start points are the c-th roots of
// unity, so with a root near 1 the first path starts beside it, and hardly moves until t is tiny
// (#578).  The homotopy is fixed: nothing here depends on a random draw but the patch and the probes.
struct CuspOutcome { unsigned right = 0; unsigned wrong_cycle = 0; unsigned too_high = 0; unsigned other = 0; double worst_error = 0; std::string misses; };

template<typename ConfigureT>
static CuspOutcome SolveCusp(bertini::algorithm::Endgame which_endgame, int c, bertini::mpq_rational const& root, ConfigureT configure)
{
    using namespace bertini;
    using AMPTracker = tracking::AMPTracker;

    auto x = node::Variable::Make("x");
    auto t = node::Variable::Make("t");
    auto a = node::Rational::Make(root, mpq_rational(0));
    auto gamma = node::Rational::Make(mpq_rational(3,5), mpq_rational(4,5));   // on the unit circle

    System target;
    target.AddFunction(pow(x-a, c));
    target.AddVariableGroup(VariableGroup{x});

    System homotopy;
    homotopy.AddPathVariable(t);
    homotopy.AddVariableGroup(VariableGroup{x});
    homotopy.AddFunction((1-t)*pow(x-a, c) + gamma*t*(pow(x, c) - 1));

    SampCont<complex_mp> starts;
    for (int k = 0; k < c; ++k)
    {
        real_mp const angle = 2*acos(real_mp(-1))*k/c;
        starts.push_back(Vec<complex_mp>::Constant(1, complex_mp(cos(angle), sin(angle))));
    }

    auto solver = algorithm::HomotopySolver<AMPTracker, System>(homotopy, target);
    testing::SelectTheEndgame(solver, which_endgame);
    solver.DefaultSetup();
    configure(solver);
    auto const result = solver.Solve(starts);

    CuspOutcome out;
    double const exact = static_cast<double>(root);
    for (auto const& path : result.Paths())
    {
        auto const& m = path.Metadata();
        if (m.endgame.success_code != SuccessCode::Success || m.endgame.cycle_number != static_cast<unsigned>(c))
        {
            std::ostringstream miss;
            miss << " [path " << path.Index() << ": " << m.pre_endgame.success_code << "/" << m.endgame.success_code
                 << ", cycle number " << m.endgame.cycle_number.value_or(0) << ", t " << m.LatestTimeUsed()
                 << ", precision " << m.MaxPrecisionUsed() << "]";
            out.misses += miss.str();
        }
        if (m.endgame.success_code == SuccessCode::CycleNumTooHigh)
            ++out.too_high;
        else if (m.endgame.success_code != SuccessCode::Success)
            ++out.other;
        else
        {
            ++(m.endgame.cycle_number == static_cast<unsigned>(c) ? out.right : out.wrong_cycle);
            out.worst_error = std::max(out.worst_error, std::abs(complex_dbl(path.Endpoint()(0)) - exact));
        }
    }
    return out;
}

BOOST_AUTO_TEST_SUITE(zero_dim, * boost::unit_test::label("ambient_threads"))



BOOST_AUTO_TEST_CASE(can_run_griewank_osborn)
{
    using namespace bertini;
    using namespace tracking;

    using Tolerances = algorithm::TolerancesConfig;

    auto sys = system::Precon::GriewankOsborn();

    auto zd = bertini::algorithm::ZeroDimSolver<TrackerT, decltype(sys)>(sys);
    bertini::testing::SelectTheEndgame(zd, bertini::algorithm::Endgame::Cauchy);

    zd.DefaultSetup();

    auto tols = zd.Get<Tolerances>();
    tols.newton_before_endgame = 1e-5;
    tols.newton_during_endgame = 1e-6;
    zd.Set(tols);

    // a logger on each path's tracker; it only logs, so it is not stored
    decltype(zd)::PathObserverOptions log_only;
    log_only.store = false;
    zd.ObservePaths<GoryDetailLogger<TrackerT>>("log", log_only);


    zd.Set(tols);

    // the endgame owns final_tolerance -- it is what achieves it -- and there is one copy
    auto eg = zd.Get<endgame::EndgameConfig>();
    eg.final_tolerance = 1e-12;
    zd.Set(eg);

    auto const result = zd.Solve();

    BOOST_CHECK_EQUAL(zd.Get<endgame::EndgameConfig>().final_tolerance,
                      zd.DefaultPointMatchTolerance());

    bertini::algorithm::output::Classic<decltype(zd)>::All(std::cout, zd, result);
}



BOOST_AUTO_TEST_CASE(can_run_change_some_settings)
{

    using namespace bertini;
    using namespace tracking;

    using Tolerances = algorithm::TolerancesConfig;

    auto sys = system::Precon::GriewankOsborn();

    auto zd = algorithm::ZeroDimSolver<TrackerT, decltype(sys)>(sys);

    zd.DefaultSetup();

    // a logger on each path's tracker; it only logs, so it is not stored
    decltype(zd)::PathObserverOptions log_only;
    log_only.store = false;
    zd.ObservePaths<GoryDetailLogger<TrackerT>>("log", log_only);


    auto tols = zd.Get<Tolerances>();
    tols.newton_before_endgame = 1e-4;
    tols.newton_during_endgame = 1e-4;

    zd.Set(tols);

    auto const result = zd.Solve();


    bertini::algorithm::output::Classic<decltype(zd)>::All(std::cout, zd, result);
}


/**
Check whether we can run zero dim on the non-homogenized version of Griewank Osborn.
*/
BOOST_AUTO_TEST_CASE(reference_managed_systems_GO_nonhom)
{
    using namespace bertini;
    using namespace tracking;

    auto sys = system::Precon::GriewankOsborn();
    auto TD = start_system::TotalDegreeBinomial(sys);

    auto t = Variable::Make("t");
    auto h = (1-t)* sys + t*TD;
    h.AddPathVariable(t);

    auto zd = algorithm::HomotopySolver<
                TrackerT,
                decltype(sys)
                    >
            (h, sys);

    zd.DefaultSetup();

    auto const result = zd.Solve(TD);   // the start system gives the start points

    bertini::algorithm::output::Classic<decltype(zd)>::All(std::cout, zd, result);
}




/**
Check whether we can run zero dim on the non-homogenized version of Griewank Osborn.
*/
BOOST_AUTO_TEST_CASE(reference_managed_systems_GO)
{
    using namespace bertini;
    using namespace tracking;

    auto sys = system::Precon::GriewankOsborn();
    sys.Homogenize();
    sys.AutoPatch();

    auto TD = start_system::TotalDegreeBinomial(sys);

    auto t = Variable::Make("t");
    auto h = (1-t)* sys + t*TD;
    h.AddPathVariable(t);

    auto zd = algorithm::HomotopySolver<
                TrackerT,
                decltype(sys)
                    >
            (h, sys);

    zd.DefaultSetup();

    // a logger on each path's tracker; it only logs, so it is not stored
    decltype(zd)::PathObserverOptions log_only;
    log_only.store = false;
    zd.ObservePaths<GoryDetailLogger<TrackerT>>("log", log_only);

    auto const result = zd.Solve(TD);   // the start system gives the start points

    bertini::algorithm::output::Classic<decltype(zd)>::All(std::cout, zd, result);
}


// Run ZeroDim from a USER-CONSTRUCTED homotopy and a GIVEN list of start points -- the
// parameter-homotopy workflow.  Crucially this reuses the ENTIRE ZeroDim solve pipeline
// (pre-endgame tracking, the midpath check, the endgame, post-processing) UNCHANGED: it is the
// same engine, merely driven from start_system::UserStartSystem (start points come
// from the supplied list, not generated) and a user-supplied homotopy (taken as-is,
// not formed by homogenizing + coupling a start system).
//
// Parameter homotopy H(x,t) = x^2 - (9 - 5 t).  At t = 1 the roots are +/-2 (the given start
// points); at t = 0 they are +/-3 (the target x^2 - 9).  Tracking the two start points down to
// t = 0 must recover +/-3 -- i.e. ZeroDim moved the t=1 solutions to the t=0 parameter.
BOOST_AUTO_TEST_CASE(user_homotopy_parameter_homotopy_solves)
{
    using namespace bertini;
    using namespace tracking;
    using mpfr = bertini::complex_mp;

    auto x = Variable::Make("x");
    auto t = Variable::Make("t");

    // the homotopy H(x,t) = x^2 - (9 - 5 t), with t as its path variable
    System H;
    H.AddVariableGroup(VariableGroup{x});
    H.AddFunction(x*x - (9 - 5*t));
    H.AddPathVariable(t);

    // the target system (H at t = 0): x^2 - 9, used for dehomogenize / residual in post-processing
    System target;
    target.AddVariableGroup(VariableGroup{x});
    target.AddFunction(x*x - 9);

    // the GIVEN start points: the t = 1 solutions +/- 2 (as if computed by an earlier solve)
    SampCont<mpfr> start_points;
    {
        Vec<mpfr> p(1); p(0) = mpfr(2);  start_points.push_back(p);
        Vec<mpfr> q(1); q(0) = mpfr(-2); start_points.push_back(q);
    }

    auto zd = bertini::algorithm::HomotopySolver<
                AMPTracker,
                System>
            (H, target);   // the solver keeps its own copies of both
    bertini::testing::SelectTheEndgame(zd, bertini::algorithm::Endgame::Cauchy);

    zd.DefaultSetup();
    auto const result = zd.Solve(start_points);

    std::vector<complex_dbl> ends;
    for (auto const& path : result.Paths())
        if (path.Metadata().endgame.success_code == SuccessCode::Success && path.HasEndpoint())
            ends.push_back(complex_dbl(path.Endpoint()(0)));

    BOOST_CHECK_EQUAL(ends.size(), 2u);
    bool has_pos = false, has_neg = false;
    for (auto const& e : ends)
    {
        if (std::abs(e - complex_dbl(3,0))  < 1e-7) has_pos = true;
        if (std::abs(e - complex_dbl(-3,0)) < 1e-7) has_neg = true;
    }
    BOOST_CHECK(has_pos); // tracked +2 -> +3
    BOOST_CHECK(has_neg); // tracked -2 -> -3
}


// End-to-end multihomogeneous solve through the block-composed start system and the
// blend-block homotopy.  x*y - 1 = 0, x + y = 0 over variable groups {x}, {y}:
// y = -x gives -x^2 - 1 = 0, so x = +/- i -> exactly the two solutions (i,-i),(-i,i).
// The m-homogeneous Bezout number for bidegrees (1,1),(1,1) is 2, below the total-degree
// Bezout number 4 -- so MHom tracks 2 paths, not 4.  This exercises the whole new chain:
// the products-of-linears start block, the blend-block homotopy formed by FormHomotopy,
// and the block-aware System eval/Jacobian/time-derivative through the AMP tracker + Cauchy endgame.
//
// Deterministic: SetGlobalSeed pins the homotopy gamma and the MHom start coefficients (RandomMp is
// reseedable now), so this is a single, reproducible solve -- no gamma-retry loop.
BOOST_AUTO_TEST_CASE(mhom_solves_two_variable_group_system)
{
    using namespace bertini;
    using namespace tracking;

    SetGlobalSeed(1); // reproducible homotopy gamma + MHom start coefficients

    System sys;
    auto x = Variable::Make("x");
    auto y = Variable::Make("y");
    sys.AddVariableGroup(VariableGroup{x});
    sys.AddVariableGroup(VariableGroup{y});
    sys.AddFunction(x*y - 1);
    sys.AddFunction(x + y);

    auto zd = bertini::algorithm::ZeroDimSolver<AMPTracker,
                                 decltype(sys)>(sys, bertini::start_system::MakeStartFactory<bertini::start_system::MHomogeneous>());
    bertini::testing::SelectTheEndgame(zd, bertini::algorithm::Endgame::Cauchy);
    zd.DefaultSetup();
    auto const result = zd.Solve();

    // Collect the successfully-tracked solutions (a failed path has no endpoint).
    std::vector<Vec<complex_mp>> good;
    for (auto const& path : result.Paths())
        if (path.Metadata().endgame.success_code == SuccessCode::Success && path.HasEndpoint())
            good.push_back(path.Endpoint());

    BOOST_REQUIRE_EQUAL(good.size(), 2u); // both MHom paths solved (the m-homogeneous Bezout number)

    for (auto const& s : good)   // AMP returns complex_mp coords; double is plenty for a root check
    {
        complex_dbl a(s(0)), b(s(1));
        BOOST_CHECK_SMALL(std::abs(a * b - complex_dbl(1)), 1e-8);
        BOOST_CHECK_SMALL(std::abs(a + b), 1e-8);
    }
    BOOST_CHECK_GT(std::abs(complex_dbl(good[0](0)) - complex_dbl(good[1](0))), 1e-3); // the two distinct roots
}



// The decisive block-vs-function-tree check on the ACTUAL problematic homotopy: take the seed-6
// MHom blend homotopy (a BlendBlock of the homogenized target's polynomial block and the
// products-of-linears start), build its pure-function-tree twin via ExpandToFunctionTree(), and
// assert the two evaluate and (crucially) DIFFERENTIATE identically -- across random points and
// near t->0 (the endgame region), in double and mpfr.  If the block Jacobian were wrong (inflating
// ||J^{-1}|| and hence DigitsB), this is where it would show.  Together with the faithful
// ||J^{-1}|| estimate (amp_jacobian_estimate) and DegreeBound=2 (so Phi is tiny), agreement here
// means the DigitsB escalation reflects a GENUINE near-singular pass for that gamma, not a bug in
// the block representation.
BOOST_AUTO_TEST_CASE(mhom_homotopy_block_matches_function_tree)
{
    using namespace bertini;
    using namespace tracking;

    SetGlobalSeed(6); // the gamma that escalated to 140 digits in the probe

    System sys;
    auto x = Variable::Make("x");
    auto y = Variable::Make("y");
    sys.AddVariableGroup(VariableGroup{x});
    sys.AddVariableGroup(VariableGroup{y});
    sys.AddFunction(x*y - 1);
    sys.AddFunction(x + y);

    auto zd = bertini::algorithm::ZeroDimSolver<AMPTracker,
                                 decltype(sys)>(sys, bertini::start_system::MakeStartFactory<bertini::start_system::MHomogeneous>());
    bertini::testing::SelectTheEndgame(zd, bertini::algorithm::Endgame::Cauchy);
    zd.DefaultSetup();

    System const& H = zd.Homotopy();          // the block-composed blend homotopy
    System He = H.ExpandToFunctionTree();      // its pure-function-tree twin

    BOOST_CHECK_EQUAL(H.NumVariables(), He.NumVariables());
    BOOST_CHECK_EQUAL(H.NumTotalFunctions(), He.NumTotalFunctions());
    BOOST_CHECK_EQUAL(H.DegreeBound(), He.DegreeBound()); // drives Phi/Psi; must match

    auto compare = [](auto const& A, auto const& B, double tol)
    {
        BOOST_REQUIRE_EQUAL(A.rows(), B.rows());
        BOOST_REQUIRE_EQUAL(A.cols(), B.cols());
        for (Eigen::Index i = 0; i < A.rows(); ++i)
            for (Eigen::Index j = 0; j < A.cols(); ++j)
            {
                double err   = static_cast<double>(abs(A(i,j) - B(i,j)));
                double scale = 1.0 + static_cast<double>(abs(A(i,j)));
                BOOST_CHECK_SMALL(err / scale, tol);
            }
    };

    const int n = static_cast<int>(H.NumVariables());

    // double, including t very close to 0 (endgame region, where the spike lives)
    for (int trial = 0; trial < 10; ++trial)
    {
        Vec<complex_dbl> p = Vec<complex_dbl>::Random(n);
        complex_dbl t = (trial < 5) ? complex_dbl(0.4, -0.3) * complex_dbl(trial + 1)
                            : complex_dbl(std::pow(10.0, -(trial - 1)), 0.0); // 1e-4 .. 1e-8
        compare(H.Eval(p, t),     He.Eval(p, t),     1e-11);
        compare(H.Jacobian(p, t), He.Jacobian(p, t), 1e-11);
    }

    // mpfr at 80 digits, for this test only
    bertini::ScopedDefaultPrecision at_80_digits(80);
    for (int trial = 0; trial < 5; ++trial)
    {
        Vec<complex_mp> p = RandomOfUnits<complex_mp>(static_cast<unsigned int>(n));
        complex_mp t = RandomOfUnits<complex_mp>(1)(0);
        compare(H.Eval(p, t),     He.Eval(p, t),     1e-70);
        compare(H.Jacobian(p, t), He.Jacobian(p, t), 1e-70);
    }
}

BOOST_AUTO_TEST_SUITE_END()

BOOST_AUTO_TEST_SUITE(zero_dim_solve_report, * boost::unit_test::label("ambient_threads"))


// SolveReport: the end-of-solve diagnostic summary.  SummarizeSolve is pure aggregation, so unit-test
// it on synthetic metadata that includes a genuine tracking failure.
BOOST_AUTO_TEST_CASE(solve_report_buckets_metadata_and_flags_failures)
{
    using bertini::algorithm::ZeroDimMetaData;
    using bertini::algorithm::SummarizeSolve;
    using bertini::algorithm::MidpathCheckReport;
    using SC = bertini::SuccessCode;
    using CT = bertini::complex_dbl;

    auto set = [](ZeroDimMetaData<CT>& m, SC code, bool finite, int mult,
                  bool real, bool sing, double cond){
        m.endgame.success_code = code; m.endpoint.is_finite = finite; m.solution.multiplicity = mult;
        m.endpoint.is_real = real; m.solution.is_singular = sing; m.endgame.condition_number_internal_coords = cond; m.endgame.max_precision_used = 16;
    };

    std::vector<ZeroDimMetaData<CT>> md(8);
    set(md[0], SC::Success,            true,  1, true,  false, 1e3);   // finite, real
    set(md[1], SC::Success,            true,  1, false, false, 1e8);   // finite, complex
    set(md[2], SC::Success,            true,  2, false, true,  1e9);   // a double root: two paths...
    set(md[3], SC::Success,            true,  2, false, true,  1e9);   // ...counted once (sum 1/mult)
    md[3].solution.is_solution_representative = false;   // the second path of the double root
    set(md[4], SC::Success,            false, 1, false, false, 0);     // diverged (success + infinite)
    set(md[5], SC::GoingToInfinity,    false, 1, false, false, 0);     // diverged (clean)
    set(md[6], SC::MinStepSizeReached, false, 1, false, false, 0);     // FAILED -- a lost path
    set(md[7], SC::FailedToConverge,   false, 1, false, false, 0);     // FAILED

    auto r = SummarizeSolve(md, MidpathCheckReport{});
    BOOST_CHECK_EQUAL(r.num_paths_tracked,    8u);
    BOOST_CHECK_EQUAL(r.num_finite_endpoints, 4u);
    BOOST_CHECK_EQUAL(r.num_finite_solutions, 3u);   // 1 + 1 + (1/2 + 1/2)
    BOOST_CHECK_EQUAL(r.num_infinite,         2u);
    BOOST_CHECK_EQUAL(r.num_failed,           2u);
    BOOST_CHECK_EQUAL(r.num_real,             1u);
    BOOST_CHECK_EQUAL(r.num_singular,         1u);
    BOOST_CHECK_EQUAL(r.failures_by_reason[SC::MinStepSizeReached], 1u);
    BOOST_CHECK_EQUAL(r.failures_by_reason[SC::FailedToConverge],   1u);
    BOOST_CHECK(r.max_condition_number >= 1e9);
    BOOST_CHECK(!r.is_complete);                     // failures present -> not complete

    // drop the two failures: now the solve is complete (and the midpath check passed by default)
    std::vector<ZeroDimMetaData<CT>> clean(md.begin(), md.begin() + 6);
    auto rc = SummarizeSolve(clean, MidpathCheckReport{});
    BOOST_CHECK_EQUAL(rc.num_failed, 0u);
    BOOST_CHECK(rc.is_complete);
}

// One definition of complete: no path failed, none was not selected, and no crossing was left
// unresolved.  A path at infinity and a nonsolution do not count against it.  The report's field and
// the free function the result's IsComplete calls agree in every case.
BOOST_AUTO_TEST_CASE(is_complete_counts_failed_and_not_selected_paths_and_unresolved_crossings)
{
    using bertini::algorithm::ZeroDimMetaData;
    using bertini::algorithm::SummarizeSolve;
    using bertini::algorithm::MidpathCheckReport;
    using SC = bertini::SuccessCode;
    using CT = bertini::complex_dbl;

    auto path_that_ended = [](SC code, bool is_finite, bool is_nonsolution){
        ZeroDimMetaData<CT> m;
        m.endgame.success_code = code;
        m.endpoint.is_finite = is_finite;
        m.endpoint.is_nonsolution = is_nonsolution;
        return m;
    };
    auto const solution    = path_that_ended(SC::Success,            true,  false);
    auto const nonsolution = path_that_ended(SC::Success,            true,  true);
    auto const at_infinity = path_that_ended(SC::GoingToInfinity,    false, false);
    auto const failed      = path_that_ended(SC::MinStepSizeReached, false, false);
    auto const not_started = path_that_ended(SC::NeverStarted,       false, false);
    auto const not_selected = path_that_ended(SC::NotSelected,       false, false);

    MidpathCheckReport const crossings_resolved;
    MidpathCheckReport crossing_unresolved;
    crossing_unresolved.passed = false;

    auto complete = [](std::vector<ZeroDimMetaData<CT>> const& md, MidpathCheckReport const& midpath){
        bool const by_the_definition = bertini::algorithm::IsComplete(md, midpath);
        BOOST_CHECK_EQUAL(SummarizeSolve(md, midpath).is_complete, by_the_definition);
        return by_the_definition;
    };

    BOOST_CHECK( complete({solution, nonsolution, at_infinity}, crossings_resolved));
    BOOST_CHECK(!complete({solution, nonsolution, at_infinity}, crossing_unresolved));
    BOOST_CHECK(!complete({solution, failed, at_infinity}, crossings_resolved));
    BOOST_CHECK(!complete({solution, not_started, at_infinity}, crossings_resolved));
    BOOST_CHECK(!complete({solution, not_selected, at_infinity}, crossings_resolved));
}

// Regression: a path the security check truncated near infinity (SecurityMaxNormReached) is a
// divergence, not a failure.  With infinite-path truncation on by default, cyclic-n's infinite
// paths come back as SecurityMaxNormReached; before this fix they were bucketed as num_failed,
// which (wrongly) cleared the report's health flag and broke the cyclic-5 example's `num_failed == 0` gate.
BOOST_AUTO_TEST_CASE(solve_report_security_truncation_counts_as_diverged)
{
    using bertini::algorithm::ZeroDimMetaData;
    using bertini::algorithm::SummarizeSolve;
    using bertini::algorithm::MidpathCheckReport;
    using SC = bertini::SuccessCode;
    using CT = bertini::complex_dbl;

    auto set = [](ZeroDimMetaData<CT>& m, SC code, bool finite){
        m.endgame.success_code = code; m.endpoint.is_finite = finite; m.solution.multiplicity = 1;
        m.endpoint.is_real = false; m.solution.is_singular = false; m.endgame.condition_number_internal_coords = 1e3; m.endgame.max_precision_used = 16;
    };

    std::vector<ZeroDimMetaData<CT>> md(4);
    set(md[0], SC::Success,                true);   // finite
    set(md[1], SC::GoingToInfinity,        false);  // diverged (clean)
    set(md[2], SC::SecurityMaxNormReached, false);  // diverged (security-truncated near infinity)
    set(md[3], SC::SecurityMaxNormReached, false);  // diverged (security-truncated near infinity)

    auto r = SummarizeSolve(md, MidpathCheckReport{});
    BOOST_CHECK_EQUAL(r.num_finite_endpoints, 1u);
    BOOST_CHECK_EQUAL(r.num_infinite,         3u);   // 1 GoingToInfinity + 2 SecurityMaxNormReached
    BOOST_CHECK_EQUAL(r.num_failed,           0u);   // truncations are NOT failures
    BOOST_CHECK(r.failures_by_reason.find(SC::SecurityMaxNormReached) == r.failures_by_reason.end());
    BOOST_CHECK(r.is_complete);
}

// A real solve: x^2-1, y^2-1 -> exactly 4 finite roots, no losses.
BOOST_AUTO_TEST_CASE(solve_report_from_a_real_solve)
{
    using namespace bertini;

    auto x = node::Variable::Make("x");
    auto y = node::Variable::Make("y");
    System sys;
    sys.AddFunction(pow(x, 2) - 1);
    sys.AddFunction(pow(y, 2) - 1);
    sys.AddVariableGroup(VariableGroup{x, y});

    auto zd = bertini::algorithm::ZeroDimSolver<TrackerT, System>(sys);
    bertini::testing::SelectTheEndgame(zd, bertini::algorithm::Endgame::Cauchy);
    zd.DefaultSetup();
    auto const result = zd.Solve();

    auto r = result.Report();

    BOOST_CHECK_EQUAL(r.num_paths_tracked, result.Paths().size());             // total degree 2*2 = 4
    BOOST_CHECK_EQUAL(r.num_finite_endpoints + r.num_infinite + r.num_failed,  // the buckets partition
                      r.num_paths_tracked);
    BOOST_CHECK_EQUAL(r.num_finite_solutions, 4u);
    BOOST_CHECK_EQUAL(r.num_failed, 0u);
    BOOST_CHECK(r.is_complete);
    BOOST_CHECK(result.IsComplete());

    std::ostringstream oss; oss << r;                                          // it prints
    BOOST_CHECK(oss.str().find("complete?           yes") != std::string::npos);
}


BOOST_AUTO_TEST_SUITE_END()

BOOST_AUTO_TEST_SUITE(zero_dim_precision, * boost::unit_test::label("ambient_threads") * boost::unit_test::label("slow"))

// ADR-0038 regression: AMP Criterion B in the tracker cost model must use the latest Newton residual
// (norm_delta_z), NOT size_proportion.  size_proportion = err_est/|dt|^(p+1) blows up to ~1e51 in the
// endgame roundoff regime; passed raw into Criterion B it added ~25 spurious digits and forced ~39 of
// cyclic5's 70 finite paths into multiprecision even though all 70 converge in pure double.  After the
// fix only a couple paths need MP.  Guard: solve cyclic5 with AMP and assert almost every path stays
// in double.
BOOST_AUTO_TEST_CASE(cyclic5_amp_does_not_overescalate_precision)
{
    using namespace bertini;
    using AMPTracker = tracking::AMPTracker;   // not this file's TrackerT, which is fixed double
    auto sys = Cyclic5();

    auto zd = bertini::algorithm::ZeroDimSolver<AMPTracker, System>(sys);
    bertini::testing::SelectTheEndgame(zd, bertini::algorithm::Endgame::Cauchy);
    zd.DefaultSetup();
    auto const result = zd.Solve();

    BOOST_CHECK_EQUAL(NumPathsThatEndedAtASolution(result), 70u);

    unsigned escalated = 0;
    for (auto const& path : result.Paths())
    {
        auto const& m = path.Metadata();
        if (m.endgame.success_code == SuccessCode::Success && m.MaxPrecisionUsed() > DoublePrecision())
            ++escalated;
    }
    BOOST_TEST_MESSAGE("cyclic5 AMP finite paths that escalated to multiprecision: " << escalated << " / 70");
    BOOST_CHECK_LT(escalated, 10u);   // ~39 before the ADR-0038 fix; ~2 after
}

// #577: the power series endgame raises the precision between two tracks, and the tracker starts the
// next one there without a PrecisionChanged event.  The path's metadata must still say it changed, and
// when.  Every path here is started in double, so using more than double means precision increased.
BOOST_AUTO_TEST_CASE(precision_metadata_sees_increases_made_between_endgame_tracks)
{
    using namespace bertini;

    using AMPTracker = tracking::AMPTracker;   // not this file's TrackerT, which is fixed double
    auto sys = Cyclic5();
    auto zd = algorithm::ZeroDimSolver<AMPTracker, System>(sys);
    zd.DefaultSetup();
    auto const result = zd.Solve();

    unsigned above_double = 0;
    for (auto const& path : result.Paths())
    {
        auto const& m = path.Metadata();
        bool const used_more_than_double = m.MaxPrecisionUsed() > DoublePrecision();
        above_double += used_more_than_double;
        BOOST_CHECK_EQUAL(m.PrecisionChanged(), used_more_than_double);
        BOOST_CHECK_EQUAL(m.TimeOfFirstPrecIncrease() != complex_mp(0), used_more_than_double);
    }
    BOOST_CHECK_GT(above_double, 0u);   // otherwise this test exercises nothing
}

BOOST_AUTO_TEST_SUITE_END()

BOOST_AUTO_TEST_SUITE(zero_dim_endpoints, * boost::unit_test::label("ambient_threads"))

// The filtered-solution convenience accessors, on the same x^2-1, y^2-1 solve: all four roots
// (+-1, +-1) are finite, real, and nonsingular.
BOOST_AUTO_TEST_CASE(filtered_solution_accessors)
{
    using namespace bertini;

    auto x = node::Variable::Make("x");
    auto y = node::Variable::Make("y");
    System sys;
    sys.AddFunction(pow(x, 2) - 1);
    sys.AddFunction(pow(y, 2) - 1);
    sys.AddVariableGroup(VariableGroup{x, y});

    auto zd = bertini::algorithm::ZeroDimSolver<TrackerT, System>(sys);
    bertini::testing::SelectTheEndgame(zd, bertini::algorithm::Endgame::Cauchy);
    zd.DefaultSetup();
    auto const result = zd.Solve();

    auto const is_real = [](auto const& metadata){ return metadata.endpoint.is_real; };
    auto const is_singular = [](auto const& metadata){ return metadata.solution.is_singular; };
    auto const is_nonsingular = [](auto const& metadata){ return !metadata.solution.is_singular; };

    auto r = result.Report();
    BOOST_CHECK_EQUAL(NumPathsThatEndedAtASolution(result),                 4u);
    BOOST_CHECK_EQUAL(NumPathsThatEndedAtASolution(result, is_real),        4u);
    BOOST_CHECK_EQUAL(NumPathsThatEndedAtASolution(result, is_nonsingular), 4u);
    BOOST_CHECK_EQUAL(NumPathsThatEndedAtASolution(result, is_singular),    0u);

    // the counts agree with the report's
    BOOST_CHECK_EQUAL(NumPathsThatEndedAtASolution(result), r.num_finite_endpoints);
    BOOST_CHECK_EQUAL(NumPathsThatEndedAtASolution(result, is_real), r.num_real);
    BOOST_CHECK_EQUAL(NumPathsThatEndedAtASolution(result, is_singular), r.num_singular);

    // singular + nonsingular partition the finite set
    BOOST_CHECK_EQUAL(NumPathsThatEndedAtASolution(result, is_singular) + NumPathsThatEndedAtASolution(result, is_nonsingular),
                      NumPathsThatEndedAtASolution(result));

    // a path that ended at a solution has its endpoint in both coordinates
    for (auto const& path : result.Paths())
        if (path.EndedAtASolution())
        {
            BOOST_CHECK(path.HasEndpoint());
            BOOST_CHECK(path.EndpointInternalCoordinates().size() != 0);
        }
}

// The Bertini 1.7-compatible solution-file writers (output::Classic): each file is count-led and
// machine-readable -- first line is the solution count, then one block of NumVariables "re im"
// coordinate lines per solution.  On x^2-1, y^2-1 the four roots (+-1,+-1) are all finite, real,
// and nonsingular.
BOOST_AUTO_TEST_CASE(classic_solution_file_output)
{
    using namespace bertini;
    namespace out = bertini::algorithm::output;

    auto x = node::Variable::Make("x");
    auto y = node::Variable::Make("y");
    System sys;
    sys.AddFunction(pow(x, 2) - 1);
    sys.AddFunction(pow(y, 2) - 1);
    sys.AddVariableGroup(VariableGroup{x, y});

    auto zd = bertini::algorithm::ZeroDimSolver<TrackerT, System>(sys);
    bertini::testing::SelectTheEndgame(zd, bertini::algorithm::Endgame::Cauchy);
    zd.DefaultSetup();
    auto const result = zd.Solve();

    // first whitespace-delimited token is the solution count
    auto first_count = [](std::string const& s){ std::istringstream iss(s); long n=-1; iss >> n; return n; };
    // "re im" coordinate lines contain a space; count lines, path-index lines, and blanks do not
    auto coord_lines = [](std::string const& s){
        std::istringstream iss(s); std::string line; std::size_t c=0;
        while (std::getline(iss, line)) if (line.find(' ') != std::string::npos) ++c;
        return c; };

    std::ostringstream fin, real, nonsing, sing, raw;
    out::Classic<decltype(zd)>::FiniteSolutions(fin, zd, result);
    out::Classic<decltype(zd)>::RealFiniteSolutions(real, zd, result);
    out::Classic<decltype(zd)>::NonsingularSolutions(nonsing, zd, result);
    out::Classic<decltype(zd)>::SingularSolutions(sing, zd, result);
    out::Classic<decltype(zd)>::RawSolutions(raw, zd, result);

    BOOST_CHECK_EQUAL(first_count(fin.str()),     4);
    BOOST_CHECK_EQUAL(first_count(real.str()),    4);
    BOOST_CHECK_EQUAL(first_count(nonsing.str()), 4);
    BOOST_CHECK_EQUAL(first_count(sing.str()),    0);
    BOOST_CHECK_EQUAL(first_count(raw.str()),     4);

    // the count in the file agrees with how many paths ended at such a solution
    BOOST_CHECK_EQUAL(first_count(fin.str()),  static_cast<long>(NumPathsThatEndedAtASolution(result)));
    BOOST_CHECK_EQUAL(first_count(sing.str()), static_cast<long>(NumPathsThatEndedAtASolution(result,
                          [](auto const& metadata){ return metadata.solution.is_singular; })));

    // exactly one coordinate block (NumVariables lines) per finite solution
    BOOST_CHECK_EQUAL(coord_lines(fin.str()), sys.NumVariables() * 4u);
}

// Paths().Infinite(): the paths that ended at infinity.  The system {x*y - 1, x - 1}
// has Bezout number 2 but exactly one affine solution (1,1); the second total-degree path must
// diverge -- so there is one finite endpoint and one at infinity.
BOOST_AUTO_TEST_CASE(infinite_solutions_at_infinity)
{
    using namespace bertini;

    auto x = node::Variable::Make("x");
    auto y = node::Variable::Make("y");
    System sys;
    sys.AddFunction(x*y - 1);
    sys.AddFunction(x - 1);
    sys.AddVariableGroup(VariableGroup{x, y});

    auto zd = bertini::algorithm::ZeroDimSolver<TrackerT, System>(sys);
    bertini::testing::SelectTheEndgame(zd, bertini::algorithm::Endgame::Cauchy);
    zd.DefaultSetup();
    // SecurityLevel <= 0 truncates paths heading to infinity as failures (SecurityMaxNormReached);
    // this test wants the at-infinity path actually computed, so raise the level to keep tracking it
    // to its (infinite) endpoint, where it is classified as a divergence.
    endgame::SecurityConfig sec;
    sec.level = 1;
    zd.Set(sec);
    auto const result = zd.Solve();

    auto r = result.Report();
    BOOST_CHECK_EQUAL(result.Paths().size(), 2u);   // Bezout 2
    BOOST_CHECK_EQUAL(NumPathsThatEndedAtASolution(result), 1u);
    BOOST_CHECK_EQUAL(result.Paths().Infinite().size(),     1u);

    // finite + infinite partition the paths (no failed paths on this clean solve)
    BOOST_CHECK_EQUAL(r.num_failed, 0u);
    BOOST_CHECK_EQUAL(NumPathsThatEndedAtASolution(result) + result.Paths().Infinite().size(),
                      result.Paths().size());

    // the at-infinity count matches the report's diverged bucket
    BOOST_CHECK_EQUAL(result.Paths().Infinite().size(), r.num_infinite);

    // a path at infinity has no endpoint in the user's coordinates
    for (auto const& path : result.Paths().Infinite())
        BOOST_CHECK(!path.HasEndpoint());
}

// The security ceiling is ONE rule, and both endgames apply it: at security level 0, two
// consecutive endpoint approximations whose dehomogenized infinity norm is above max_norm
// truncate the path.  {x^2 - 100, y - 2x} has two FINITE roots, (+-10, +-20); with the ceiling
// set to 5 they are above it.  The Cauchy endgame used to test acceptance before security, so
// it returned Success for exactly the roots the power series endgame truncated; the two endgames
// differ in how they estimate the root and in nothing else.  (The ceiling is lowered rather than
// the roots raised because the double precision tracker is not reliable on a badly scaled
// system: it runs out of steps before the endgame on x^2 = 1e6 always, and on x^2 = 1e4 in
// some draws.)
struct CeilingOutcome
{
    unsigned truncated = 0;   ///< paths ended by SecurityMaxNormReached
    unsigned succeeded = 0;   ///< paths ended Success at a finite point
    std::string codes;        ///< every path's (pre-endgame, endgame) codes, for the failure message
};

template <typename TrackerType>
CeilingOutcome SolveLargeFiniteRoots(bertini::algorithm::Endgame which_endgame, double max_norm, int level)
{
    using namespace bertini;

    auto x = node::Variable::Make("x");
    auto y = node::Variable::Make("y");
    System sys;
    sys.AddFunction(pow(x, 2) - 100);
    sys.AddFunction(y - 2*x);
    sys.AddVariableGroup(VariableGroup{x, y});

    auto zd = algorithm::ZeroDimSolver<TrackerType, System>(sys);
    testing::SelectTheEndgame(zd, which_endgame);
    zd.DefaultSetup();
    endgame::SecurityConfig sec;
    sec.level = level;
    sec.max_norm = max_norm;
    zd.Set(sec);
    auto const result = zd.Solve();

    CeilingOutcome out;
    for (auto const& path : result.Paths())
    {
        auto const& m = path.Metadata();
        if (m.endgame.success_code == SuccessCode::SecurityMaxNormReached)
            ++out.truncated;
        else if (m.endgame.success_code == SuccessCode::Success && m.endpoint.is_finite)
            ++out.succeeded;
        out.codes += " (" + std::to_string(static_cast<int>(m.pre_endgame.success_code)) + ", "
                   + std::to_string(static_cast<int>(m.endgame.success_code))
                   + (m.endpoint.is_finite ? ", finite)" : ", not finite)");
    }
    return out;
}

template <typename TrackerType>
void CheckSecurityCeiling(bertini::algorithm::Endgame which_endgame, std::string const& which)
{
    // above the ceiling: both paths truncated
    auto const above = SolveLargeFiniteRoots<TrackerType>(which_endgame, 5, 0);
    BOOST_CHECK_MESSAGE(above.truncated == 2u && above.succeeded == 0u,
        which << ": roots above max_norm must be truncated at security level 0;" << above.codes);
    // under the default ceiling: both kept
    auto const under = SolveLargeFiniteRoots<TrackerType>(which_endgame, 1e4, 0);
    BOOST_CHECK_MESSAGE(under.truncated == 0u && under.succeeded == 2u,
        which << ": roots under max_norm must be kept;" << under.codes);
    // security level 1 does not truncate, whatever the ceiling
    auto const level_one = SolveLargeFiniteRoots<TrackerType>(which_endgame, 5, 1);
    BOOST_CHECK_MESSAGE(level_one.truncated == 0u && level_one.succeeded == 2u,
        which << ": security level 1 must not truncate;" << level_one.codes);
}

BOOST_AUTO_TEST_CASE(security_ceiling_is_the_same_rule_in_both_endgames)
{
    using Dbl = bertini::tracking::DoublePrecisionTracker;
    using Amp = bertini::tracking::AMPTracker;
    CheckSecurityCeiling<Dbl>(bertini::algorithm::Endgame::PowerSeries, "double, power series");
    CheckSecurityCeiling<Dbl>(bertini::algorithm::Endgame::Cauchy, "double, Cauchy");
    CheckSecurityCeiling<Amp>(bertini::algorithm::Endgame::PowerSeries, "adaptive, power series");
    CheckSecurityCeiling<Amp>(bertini::algorithm::Endgame::Cauchy, "adaptive, Cauchy");
    CheckSecurityCeiling<Dbl>(bertini::algorithm::Endgame::None, "double, endgame off");
    CheckSecurityCeiling<Amp>(bertini::algorithm::Endgame::None, "adaptive, endgame off");
}

// multiplicity_representative: a multiplicity-m solution arrives as m coincident endpoints, and
// the solver must mark exactly ONE of them the representative (the rest false), so a consumer can
// collapse the cluster to one row.  {x^2, y^2} has a single solution (0,0) of multiplicity 4.
BOOST_AUTO_TEST_CASE(multiplicity_representative_marks_one_per_cluster)
{
    using namespace bertini;

    auto x = node::Variable::Make("x");
    auto y = node::Variable::Make("y");
    System sys;
    sys.AddFunction(pow(x, 2));
    sys.AddFunction(pow(y, 2));
    sys.AddVariableGroup(VariableGroup{x, y});

    auto zd = bertini::algorithm::ZeroDimSolver<TrackerT, System>(sys);
    bertini::testing::SelectTheEndgame(zd, bertini::algorithm::Endgame::Cauchy);
    zd.DefaultSetup();
    auto const repeated_root_result = zd.Solve();

    BOOST_CHECK_EQUAL(repeated_root_result.Paths().size(), 4u);    // Bezout 2*2 = 4 paths

    unsigned representatives = 0, duplicates = 0;
    for (auto const& path : repeated_root_result.Paths())
    {
        auto const& m = path.Metadata();
        if (!m.endpoint.is_finite) continue;
        if (m.solution.is_solution_representative) { ++representatives; BOOST_CHECK_EQUAL(m.solution.multiplicity, 4); }
        else                                 ++duplicates;
    }
    BOOST_CHECK_EQUAL(representatives, 1u);                          // exactly one representative
    BOOST_CHECK_EQUAL(duplicates,     3u);                          // the other m-1 copies

    // the representative count equals the number of DISTINCT finite solutions in the report
    BOOST_CHECK_EQUAL(representatives, repeated_root_result.Report().num_finite_solutions);

    // a clean simple-root solve marks every finite endpoint a representative (nothing to merge):
    // x^2 - 1, y^2 - 1 has four distinct simple roots.
    System simple;
    simple.AddFunction(pow(x, 2) - 1);
    simple.AddFunction(pow(y, 2) - 1);
    simple.AddVariableGroup(VariableGroup{x, y});
    auto zd2 = bertini::algorithm::ZeroDimSolver<TrackerT, System>(simple);
    bertini::testing::SelectTheEndgame(zd2, bertini::algorithm::Endgame::Cauchy);
    zd2.DefaultSetup();
    auto const simple_roots_result = zd2.Solve();
    unsigned reps2 = 0;
    for (auto const& path : simple_roots_result.Paths())
        if (path.Metadata().endpoint.is_finite && path.Metadata().solution.is_solution_representative) ++reps2;
    BOOST_CHECK_EQUAL(reps2, 4u);
}

// issue #299 / #302: the four paths to a solution of multiplicity 4 are one solution, and
// SolutionAtPoint(point) finds a solution by its point.  {x^2, y^2} has one solution (0,0)
// of multiplicity 4 (Bezout 4 = four coincident endpoints).
BOOST_AUTO_TEST_CASE(the_solution_at_a_point_is_found_with_its_multiplicity_and_its_paths)
{
    using namespace bertini;

    auto x = node::Variable::Make("x");
    auto y = node::Variable::Make("y");
    System sys;
    sys.AddFunction(pow(x, 2));
    sys.AddFunction(pow(y, 2));
    sys.AddVariableGroup(VariableGroup{x, y});

    auto zd = bertini::algorithm::ZeroDimSolver<TrackerT, System>(sys);
    bertini::testing::SelectTheEndgame(zd, bertini::algorithm::Endgame::Cauchy);
    zd.DefaultSetup();
    auto const result = zd.Solve();

    // #299: the multiplicity-4 solution collapses to ONE representative with merge, stays 4 without.
    BOOST_CHECK_EQUAL(result.Solutions().size(), 1u);
    BOOST_CHECK_EQUAL(NumPathsThatEndedAtASolution(result), 4u);

    // #302: the solution at (0,0), which says its multiplicity and its four paths.
    auto const pt  = result.Solutions()[0].Point();   // (0,0)
    auto const found = result.SolutionAtPoint(pt, 1e-5);
    BOOST_CHECK(found == result.Solutions()[0]);
    BOOST_CHECK_EQUAL(found.Multiplicity(), 4);
    BOOST_CHECK_EQUAL(found.Paths().size(), 4u);
    BOOST_CHECK(found.RepresentativePath().Metadata().solution.is_solution_representative);

    // The default point-match tolerance is the solver's final_tolerance (the accuracy each endpoint is
    // computed to) -- NOT the looser same-point clustering tolerance.  SolutionAtPoint matches against
    // the solutions, which are at least SamePointTolerance apart, so this tight default still resolves
    // a fed-back solution to itself while making an ambiguous match structurally impossible.
    BOOST_CHECK_EQUAL(zd.DefaultPointMatchTolerance(),
                      zd.Get<endgame::EndgameConfig>().final_tolerance);
    BOOST_CHECK_EQUAL(zd.SamePointTolerance(),
                      zd.Get<endgame::EndgameConfig>().final_tolerance *
                      zd.Get<algorithm::PostProcessingConfig>().same_point_tolerance_multiplier);

    // the round-trip: a solution fed straight back resolves to its representative, at the default AND at
    // a tolerance far TIGHTER than the same-point clustering tolerance (regression: a tight tol used to
    // be able to split a scattered singular cluster and report a spurious ambiguity).
    BOOST_CHECK_EQUAL(result.SolutionAtPoint(pt).Multiplicity(), 4);          // the default tolerance
    BOOST_CHECK_EQUAL(result.SolutionAtPoint(pt, 1e-13).Multiplicity(), 4);

    // a point matching nothing throws, and so does a point with another number of coordinates
    auto far = pt;
    for (int i = 0; i < far.size(); ++i)
        far(i) = far(i) + 1000.0;
    BOOST_CHECK_THROW(result.SolutionAtPoint(far, 1e-5), bertini::InvalidArgument);
    auto with_another_coordinate = pt;
    with_another_coordinate.conservativeResize(pt.size() + 1);
    with_another_coordinate(pt.size()) = pt(0);
    BOOST_CHECK_THROW(result.SolutionAtPoint(with_another_coordinate, 1e-5), bertini::InvalidArgument);
}

// #535: a path that goes to infinity leaves no endpoint, and looking a solution up among the endpoints
// must pass over it.  {x*y - 1, x - 1} has two paths and one solution, (1,1).
BOOST_AUTO_TEST_CASE(the_solution_at_a_point_passes_over_paths_without_an_endpoint)
{
    using namespace bertini;
    using AMPTracker = tracking::AMPTracker;

    auto x = node::Variable::Make("x");
    auto y = node::Variable::Make("y");
    System sys;
    sys.AddFunction(x*y - 1);
    sys.AddFunction(x - 1);
    sys.AddVariableGroup(VariableGroup{x, y});

    auto zd = algorithm::ZeroDimSolver<AMPTracker, System>(sys);
    zd.DefaultSetup();
    auto const result = zd.Solve();

    auto const finite = result.Solutions().Points();
    BOOST_REQUIRE_EQUAL(finite.size(), 1u);
    bool some_path_has_no_endpoint = false;
    for (auto const& path : result.Paths())
        some_path_has_no_endpoint = some_path_has_no_endpoint || !path.HasEndpoint();
    BOOST_REQUIRE(some_path_has_no_endpoint);   // otherwise this test exercises nothing

    BOOST_CHECK_EQUAL(result.SolutionAtPoint(finite[0], 1e-5).Paths().size(), 1u);
    BOOST_CHECK_EQUAL(result.SolutionAtPoint(finite[0], 1e-5).Multiplicity(), 1);
}

// #541: being the same point is transitive.  Points 10, 12 and 14 are a chain (10 and 14 are farther apart
// than the tolerance), listed out of order; 100 stands alone, and the last point does not take part.
BOOST_AUTO_TEST_CASE(same_points_are_grouped_through_chains)
{
    using namespace bertini;

    std::vector<Vec<complex_dbl>> points;
    for (double v : {14.0, 100.0, 10.0, 12.0, 12.0})
        points.push_back(Vec<complex_dbl>::Constant(1, complex_dbl(v)));
    std::vector<char> const eligible{1, 1, 1, 1, 0};

    std::vector<std::size_t> const expected{0, 1, 0, 0, 4};
    auto const found = algorithm::GroupSamePoints(points, eligible, 0.2);
    BOOST_CHECK_EQUAL_COLLECTIONS(found.begin(), found.end(), expected.begin(), expected.end());

    // too tight to join anything: every point represents itself
    auto const apart = algorithm::GroupSamePoints(points, eligible, 0.1);
    for (std::size_t ii = 0; ii < apart.size(); ++ii)
        BOOST_CHECK_EQUAL(apart[ii], ii);

    // the tolerance is relative above size 1 and absolute below it
    std::vector<Vec<complex_dbl>> const small{Vec<complex_dbl>::Constant(1, complex_dbl(0.0)),
                                              Vec<complex_dbl>::Constant(1, complex_dbl(0.15))};
    BOOST_CHECK_EQUAL(algorithm::GroupSamePoints(small, {1, 1}, 0.2)[1], 0u);
}

// The double screen in front of every all-pairs comparison may rule a pair out only when its distance is
// certainly beyond the threshold.  Measured at 50 digits: pairs within, at and just past the threshold, a
// difference finer than double can hold, and values beyond double's range are all left to be measured.
BOOST_AUTO_TEST_CASE(the_double_screen_rules_out_only_pairs_certainly_apart)
{
    using namespace bertini;
    auto saved = DefaultPrecision();
    DefaultPrecision(50);

    const double threshold = 1e-7;
    Vec<complex_mp> a(3);
    a << complex_mp(123, -45), complex_mp(real_mp("0.1"), real_mp("7.5")), complex_mp(-999, 1);

    std::vector<Vec<complex_mp>> points;
    for (real_mp factor : {real_mp("0.5"), real_mp(1) - real_mp("1e-20"), real_mp(1) + real_mp("1e-20"),
                              real_mp("1.9"), real_mp(3)})
    {
        Vec<complex_mp> b = a;
        b(1) += complex_mp(real_mp(factor * threshold), real_mp(0));
        points.push_back(b);
    }
    Vec<complex_mp> finer = a;                   // differs from a far below double's resolution
    finer(0) += complex_mp(real_mp("1e-30"), real_mp(0));
    points.push_back(finer);
    Vec<complex_mp> huge = a;                    // beyond double's range
    huge(2) = complex_mp(real_mp("1e400"), real_mp(0));
    points.push_back(huge);
    points.push_back(a);

    const std::size_t a_index = points.size() - 1;
    algorithm::PointsInDouble in_double(points.size(), [&points](std::size_t ii) { return &points[ii]; });
    BOOST_CHECK(!in_double.CertainlyFartherThan(a_index, 0, threshold));   // 0.5 threshold apart
    BOOST_CHECK(!in_double.CertainlyFartherThan(a_index, 1, threshold));   // just within
    BOOST_CHECK(!in_double.CertainlyFartherThan(a_index, 2, threshold));   // just beyond: measure it
    BOOST_CHECK(!in_double.CertainlyFartherThan(a_index, 3, threshold));   // within the factor-2 margin
    BOOST_CHECK(in_double.CertainlyFartherThan(a_index, 4, threshold));    // 3 thresholds apart: ruled out
    BOOST_CHECK(!in_double.CertainlyFartherThan(a_index, 5, 1e-25));       // 1e-30 apart, finer than double
    BOOST_CHECK(!in_double.CertainlyFartherThan(a_index, 6, threshold));   // beyond double: never ruled out
    BOOST_CHECK(!in_double.CertainlyFartherThan(6, 4, threshold));

    algorithm::PointsInDouble none_taking_part(points.size(), [](std::size_t) { return static_cast<Vec<complex_mp> const*>(nullptr); });
    BOOST_CHECK(!none_taking_part.CertainlyFartherThan(0, 4, threshold));

    DefaultPrecision(saved);
}

// The screen's one promise, attacked at random: whenever it rules a pair out, their distance at 30 digits
// exceeds the threshold.  20,000 pairs, points of sizes from 1e-200 to 1e200, distances log-uniform from
// a tenth of the threshold to ten times it, in random directions, with thresholds tied to the points' size
// (as both callers' are) or absolute.
BOOST_AUTO_TEST_CASE(the_double_screen_never_rules_out_a_pair_within_the_threshold)
{
    using namespace bertini;
    auto saved = DefaultPrecision();
    DefaultPrecision(30);

    std::mt19937 gen(20261223);
    std::uniform_real_distribution<double> unit(-1.0, 1.0);
    std::uniform_real_distribution<double> exponent(-200.0, 200.0);
    std::uniform_real_distribution<double> log_factor(-1.0, 1.0);

    unsigned ruled_out = 0, measured = 0;
    for (unsigned trial = 0; trial < 20000; ++trial)
    {
        const unsigned n = 1 + trial % 6;
        const real_mp size = pow(real_mp(10), real_mp(exponent(gen)));
        Vec<complex_mp> a(n), b(n);
        for (unsigned k = 0; k < n; ++k)
            a(k) = complex_mp(real_mp(unit(gen)) * size, real_mp(unit(gen)) * size);
        const real_mp norm_a = a.template lpNorm<Eigen::Infinity>();
        const double relative = std::pow(10.0, -3.0 - 10.0 * (unit(gen) + 1.0) / 2.0);   // 1e-3 .. 1e-13
        const double threshold = trial % 2 ? relative * std::max(1.0, static_cast<double>(norm_a)) : relative;
        if (!std::isfinite(threshold))
            continue;
        const real_mp distance = real_mp(threshold) * pow(real_mp(10), real_mp(log_factor(gen)));
        for (unsigned k = 0; k < n; ++k)
            b(k) = a(k) + complex_mp(distance * real_mp(unit(gen)), distance * real_mp(unit(gen)));

        std::vector<Vec<complex_mp>> pair{a, b};
        algorithm::PointsInDouble in_double(2, [&pair](std::size_t ii) { return &pair[ii]; });
        if (in_double.CertainlyFartherThan(0, 1, threshold))
        {
            ++ruled_out;
            BOOST_CHECK_MESSAGE(static_cast<double>((a - b).template lpNorm<Eigen::Infinity>()) >= threshold,
                                "ruled out a pair within the threshold: trial " << trial);
        }
        else
            ++measured;
    }
    BOOST_TEST_MESSAGE("ruled out " << ruled_out << ", left to measure " << measured);
    BOOST_CHECK_GT(ruled_out, 1000u);   // the screen does its job
    BOOST_CHECK_GT(measured, 1000u);    // and declines when it should

    DefaultPrecision(saved);
}

// Grouping same points gives the same groups with the double screen as without it: 60 points at 40 digits,
// of sizes from 1e-3 to 1e4, with neighbours planted at 0.5 to 3 times the threshold, compared with the
// grouping measured on every pair.
BOOST_AUTO_TEST_CASE(grouping_same_points_is_unchanged_by_the_double_screen)
{
    using namespace bertini;
    auto saved = DefaultPrecision();
    DefaultPrecision(40);

    const NumErrorT tol = 1e-9;
    std::vector<Vec<complex_mp>> points;
    const std::vector<double> sizes{1e-3, 0.7, 1.0, 42.0, 1e4};
    const std::vector<double> factors{0.5, 0.999999, 1.000001, 1.5, 1.99, 2.01, 3.0};
    for (std::size_t s = 0; s < sizes.size(); ++s)
    {
        Vec<complex_mp> base(2);
        base << complex_mp(sizes[s], -0.3 * sizes[s]), complex_mp(0.25 * sizes[s], sizes[s] / 3);
        points.push_back(base);
        const double scale = std::max(1.0, static_cast<double>(base.template lpNorm<Eigen::Infinity>()));   // the threshold's scale for this base
        for (double f : factors)
        {
            Vec<complex_mp> near = base;
            near(1) += complex_mp(0, f * tol * scale);
            points.push_back(near);
        }
        // and a few far away
        for (int k = 1; k <= 4; ++k)
        {
            Vec<complex_mp> far = base;
            far(0) += complex_mp(k * 0.01 * scale, 0);
            points.push_back(far);
        }
    }
    std::vector<char> eligible(points.size(), 1);
    eligible[3] = 0;

    // the grouping measured on every pair, as GroupSamePoints did before the screen
    std::vector<std::size_t> parent(points.size());
    for (std::size_t ii = 0; ii < parent.size(); ++ii)
        parent[ii] = ii;
    std::vector<NumErrorT> scale(points.size(), 1);
    for (std::size_t ii = 0; ii < points.size(); ++ii)
        if (eligible[ii])
            scale[ii] = std::max(NumErrorT(1), static_cast<NumErrorT>(points[ii].template lpNorm<Eigen::Infinity>()));
    auto find_root = [&parent](std::size_t ii) { while (parent[ii] != ii) ii = parent[ii] = parent[parent[ii]]; return ii; };
    for (std::size_t ii = 0; ii < points.size(); ++ii)
        for (std::size_t jj = ii + 1; jj < points.size(); ++jj)
            if (eligible[ii] && eligible[jj]
                && static_cast<NumErrorT>((points[ii] - points[jj]).template lpNorm<Eigen::Infinity>()) < tol * std::max(scale[ii], scale[jj]))
            {
                auto const r1 = find_root(ii), r2 = find_root(jj);
                parent[std::max(r1, r2)] = std::min(r1, r2);
            }
    for (std::size_t ii = 0; ii < parent.size(); ++ii)
        parent[ii] = find_root(ii);

    auto const found = algorithm::GroupSamePoints(points, eligible, tol);
    BOOST_CHECK_EQUAL_COLLECTIONS(found.begin(), found.end(), parent.begin(), parent.end());

    // the test means something only if some pairs were joined and some planted ones were not
    std::size_t joined = 0;
    for (std::size_t ii = 0; ii < found.size(); ++ii)
        joined += (found[ii] != ii);
    BOOST_CHECK_GT(joined, 0u);
    BOOST_CHECK_LT(joined, points.size() - sizes.size());

    DefaultPrecision(saved);
}

// #541, through the solver: with a same-point tolerance of 0.2 the roots 10, 12 and 14 are one
// cluster by a chain, and 100 is another.  Every member must report the cluster's size, and the
// solution at a point must have the whole cluster as its paths.
BOOST_AUTO_TEST_CASE(every_member_of_a_cluster_reports_its_multiplicity)
{
    using namespace bertini;
    using AMPTracker = tracking::AMPTracker;   // roots 10 to 100 together are too hard for fixed double

    auto x = node::Variable::Make("x");
    System sys;
    sys.AddFunction((x-10)*(x-12)*(x-14)*(x-100));
    sys.AddVariableGroup(VariableGroup{x});

    auto zd = bertini::algorithm::ZeroDimSolver<AMPTracker, System>(sys);
    bertini::testing::SelectTheEndgame(zd, bertini::algorithm::Endgame::Cauchy);
    zd.DefaultSetup();
    auto pp = zd.Get<algorithm::PostProcessingConfig>();
    pp.same_point_tolerance_multiplier = 0.2 / zd.Get<endgame::EndgameConfig>().final_tolerance;
    zd.Set(pp);
    auto const result = zd.Solve();

    BOOST_REQUIRE_EQUAL(NumPathsThatEndedAtASolution(result), 4u);
    for (auto const& path : result.Paths())
    {
        if (!path.EndedAtASolution())
            continue;
        auto const pt = path.Endpoint();
        int const expected = abs(pt(0) - 100.0) < 0.5 ? 1 : 3;
        BOOST_CHECK_EQUAL(path.Metadata().solution.multiplicity, expected);
        BOOST_CHECK_EQUAL(path.Solution().Multiplicity(), expected);
    }

    auto const distinct = result.Solutions().Points();
    BOOST_REQUIRE_EQUAL(distinct.size(), 2u);
    for (auto const& pt : distinct)
    {
        auto const found = result.SolutionAtPoint(pt, 1e-5);
        BOOST_CHECK_EQUAL(found.Paths().size(), static_cast<std::size_t>(found.Multiplicity()));
    }
}

// #515, ADR-0084: final_tolerance bounds the error of the point the user receives.  The roots of
// x^3 = 2 S^3, y^2 = 3 S x have size about S; judged in the internal coordinates, the user's error
// grew with S.  Checked against the known roots as well as against the solver's own estimate.
void CheckFinalToleranceHoldsInUserCoordinates(int S, bertini::algorithm::Endgame which_endgame)
{
    using namespace bertini;
    using SolverT = algorithm::ZeroDimSolver<tracking::AMPTracker, System>;

    auto x = node::Variable::Make("x");
    auto y = node::Variable::Make("y");
    System sys;
    sys.AddFunction(pow(x,3) - 2*pow(node::Integer::Make(S),3));
    sys.AddFunction(pow(y,2) - 3*S*x);
    sys.AddVariableGroup(VariableGroup{x, y});

    SolverT zd(sys);
    testing::SelectTheEndgame(zd, which_endgame);
    zd.DefaultSetup();
    auto const result = zd.Solve();
    double const tol = static_cast<double>(zd.template Get<endgame::EndgameConfig>().final_tolerance);

    unsigned finite = 0;
    for (auto const& path : result.Paths())
    {
        auto const& m = path.Metadata();
        if (m.endgame.success_code != SuccessCode::Success || !m.endpoint.is_finite)
            continue;
        ++finite;
        auto const point = path.Endpoint();
        double const size = std::max(1.0, static_cast<double>(point.template lpNorm<Eigen::Infinity>()));
        BOOST_CHECK_LE(static_cast<double>(m.endgame.accuracy_estimate_user_coords), tol * size * 1.000001);

        // relative residuals of the two equations: each is a relative error of a coordinate, times its degree
        complex_dbl const px(point(0)), py(point(1));
        double const Sd = S;
        BOOST_CHECK_LE(std::abs(px*px*px/(2*Sd*Sd*Sd) - 1.0), 10*tol);
        BOOST_CHECK_LE(std::abs(py*py/(3*Sd*px) - 1.0), 10*tol);
    }
    BOOST_CHECK_EQUAL(finite, 6u);
}

BOOST_AUTO_TEST_CASE(final_tolerance_bounds_the_error_in_user_coordinates)
{
    using namespace bertini;
    for (int S : {2, 200, 2000})
    {
        BOOST_TEST_CONTEXT("roots of size about " << S)
        {
            CheckFinalToleranceHoldsInUserCoordinates(S, algorithm::Endgame::PowerSeries);
            CheckFinalToleranceHoldsInUserCoordinates(S, algorithm::Endgame::Cauchy);
        }
    }
}


BOOST_AUTO_TEST_SUITE_END()

BOOST_AUTO_TEST_SUITE(zero_dim_endgame_boundary, * boost::unit_test::label("ambient_threads") * boost::unit_test::label("slow"))

// #578: both endgames accepted the path that starts beside the root as converged, at t = 1e-2, with
// cycle number 1 and an endpoint wrong by the distance it started at.  Its samples move apart, which
// is a negative c/k; the sign was dropped.
BOOST_AUTO_TEST_CASE(a_path_that_starts_beside_a_multiple_root_reaches_it)
{
    using bertini::mpq_rational;
    auto as_is = [](auto&) {};
    for (int c : {5, 7, 9})
        for (auto const& root : {mpq_rational(103,100), mpq_rational(97,100), mpq_rational(11,10)})
        {
            BOOST_TEST_CONTEXT("cycle number " << c << ", root " << root)
            {
                auto check = [c](char const* endgame, CuspOutcome const& out)
                {
                    BOOST_CHECK_MESSAGE(out.right == static_cast<unsigned>(c),
                                        endgame << ": " << out.right << " of " << c << " paths right;" << out.misses);
                    BOOST_CHECK_LT(out.worst_error, 1e-10);
                };
                check("power series", SolveCusp(bertini::algorithm::Endgame::PowerSeries, c, root, as_is));
                check("Cauchy", SolveCusp(bertini::algorithm::Endgame::Cauchy, c, root, as_is));
            }
        }
}

// A path that never moves has no c/k to settle, and must succeed all the same.  With the root on a
// start point, the first path is that path.
BOOST_AUTO_TEST_CASE(a_path_that_never_moves_succeeds)
{
    auto as_is = [](auto&) {};
    for (auto const& out : {SolveCusp(bertini::algorithm::Endgame::PowerSeries, 3, 1, as_is),
                                SolveCusp(bertini::algorithm::Endgame::Cauchy, 3, 1, as_is)})
    {
        BOOST_CHECK_EQUAL(out.right + out.wrong_cycle, 3u);   // the cycle number of a constant path is 1
        BOOST_CHECK_EQUAL(out.other + out.too_high, 0u);
        BOOST_CHECK_LT(out.worst_error, 1e-10);
    }
}

BOOST_AUTO_TEST_SUITE_END()

BOOST_AUTO_TEST_SUITE(zero_dim_cycle_numbers, * boost::unit_test::label("ambient_threads"))

// #539, ADR-0085: cycle numbers past the routine search are found, and the ones within it are not
// disturbed.
BOOST_AUTO_TEST_CASE(powerseries_finds_cycle_numbers_past_the_routine_search)
{
    for (int c : {2, 5, 6, 7, 9})
    {
        BOOST_TEST_CONTEXT("cycle number " << c)
        {
            auto const out = SolveCusp(bertini::algorithm::Endgame::PowerSeries, c, bertini::mpq_rational(3,2), [](auto&) {});
            BOOST_CHECK_EQUAL(out.right, static_cast<unsigned>(c));   // c paths, all of them right
            BOOST_CHECK_LT(out.worst_error, 1e-10);
        }
    }
}

// The limit is firm, and never answered with a wrong number: a path whose cycle number is the limit
// succeeds, and one that needs a larger number says so.
BOOST_AUTO_TEST_CASE(powerseries_reports_a_cycle_number_past_the_limit)
{
    auto limit_to = [](unsigned limit)
    {
        return [limit](auto& solver)
        {
            auto ps = solver.template Get<bertini::endgame::PowerSeriesConfig>();
            ps.max_cycle_number = limit;
            solver.Set(ps);
        };
    };

    auto const at_limit = SolveCusp(bertini::algorithm::Endgame::PowerSeries, 9, bertini::mpq_rational(3,2), limit_to(9));
    BOOST_CHECK_EQUAL(at_limit.right, 9u);

    auto const past_limit = SolveCusp(bertini::algorithm::Endgame::PowerSeries, 9, bertini::mpq_rational(3,2), limit_to(8));
    BOOST_CHECK_EQUAL(past_limit.wrong_cycle, 0u);
    BOOST_CHECK_EQUAL(past_limit.too_high, 9u);
}

BOOST_AUTO_TEST_SUITE_END()

BOOST_AUTO_TEST_SUITE(zero_dim_precision, * boost::unit_test::label("ambient_threads") * boost::unit_test::label("slow"))

// Regression: a fixed-multiple (MultiplePrecisionTracker) zero-dim solve used to throw at the start
// of tracking -- "start point ... differing precision from default (20!=16)" -- because the tracker
// (built at DefaultPrecision) and the config-driven ambient/thread precision (DoublePrecision)
// disagreed.  ZeroDimConfig::initial_precision now defaults to the multiprecision
// DefaultPrecision, so the precision is uniform everywhere and the solve completes -- at whatever
// precision is the default when the solver is constructed.
BOOST_AUTO_TEST_CASE(fixed_multiple_precision_solves_uniformly)
{
    using namespace bertini;
    using MPTracker = tracking::MultiplePrecisionTracker;

    auto solve_at = [](unsigned at_precision) -> unsigned long long {
        auto saved = DefaultPrecision();
        DefaultPrecision(at_precision);
        auto x = node::Variable::Make("x");
        System sys;
        sys.AddFunction(pow(x, 2) - 1);
        sys.AddVariableGroup(VariableGroup{x});
        auto zd = bertini::algorithm::ZeroDimSolver<MPTracker,
                                     System>(sys);
        bertini::testing::SelectTheEndgame(zd, bertini::algorithm::Endgame::Cauchy);
        zd.DefaultSetup();
        auto const result = zd.Solve();                                  // used to throw on the precision mismatch
        auto n = result.Report().num_finite_solutions;
        DefaultPrecision(saved);
        return n;
    };

    BOOST_CHECK_EQUAL(solve_at(30), 2u);             // a typical multiprecision default
    BOOST_CHECK_EQUAL(solve_at(60), 2u);             // and a higher one -- still uniform, still solves
}

// FixedPrecisionConfig.precision sets a fixed-multiple solve's precision *after* construction -- no
// DefaultPrecision()-before-construct dance.  This is the "real precision setter" ADR-0030 deferred:
// the algorithm lifts the tracker, the systems, and the ambient/start-point precision to the config's
// value at PreSolveSetup.
BOOST_AUTO_TEST_CASE(fixed_multiple_precision_set_via_config)
{
    using namespace bertini;
    using MPTracker = tracking::MultiplePrecisionTracker;

    auto saved = DefaultPrecision();
    DefaultPrecision(30);                            // construct at a modest default
    auto x = node::Variable::Make("x");
    System sys;
    sys.AddFunction(pow(x, 2) - 1);
    sys.AddVariableGroup(VariableGroup{x});
    auto zd = bertini::algorithm::ZeroDimSolver<MPTracker,
                                 System>(sys);
    bertini::testing::SelectTheEndgame(zd, bertini::algorithm::Endgame::Cauchy);
    zd.DefaultSetup();

    // the solver's config says the precision in effect, the one it was built at, and a solve runs
    // at it
    BOOST_CHECK_EQUAL(zd.Get<tracking::FixedPrecisionConfig>().precision, 30u);
    auto const natural_result = zd.Solve();
    for (auto const& path : natural_result.Paths())
        BOOST_CHECK_EQUAL(path.Metadata().MaxPrecisionUsed(), 30u);

    // choose a different fixed precision via the config, then solve at it
    auto fp = zd.Get<tracking::FixedPrecisionConfig>();
    fp.precision = 70;
    zd.Set(fp);

    BOOST_CHECK_EQUAL(zd.Get<tracking::FixedPrecisionConfig>().precision, 70u);

    auto const result = zd.Solve();
    BOOST_CHECK_EQUAL(result.Report().num_finite_solutions, 2u);
    for (auto const& path : result.Paths())
        BOOST_CHECK_EQUAL(path.Metadata().MaxPrecisionUsed(), 70u);   // the solve ran at 70

    // a fixed precision is a number of digits: 0 is refused, and the precision is as it was
    fp.precision = 0;
    BOOST_CHECK_THROW(zd.Set(fp), InvalidArgument);
    BOOST_CHECK_EQUAL(zd.Get<tracking::FixedPrecisionConfig>().precision, 70u);
    DefaultPrecision(saved);
}

// Double-precision tracking is fixed at DoublePrecision(); asking the config for any other precision
// is rejected (use mptype multiple/adaptive for more digits).
BOOST_AUTO_TEST_CASE(double_precision_rejects_a_different_precision)
{
    using namespace bertini;
    auto x = node::Variable::Make("x");
    System sys;
    sys.AddFunction(pow(x, 2) - 1);
    sys.AddVariableGroup(VariableGroup{x});
    tracking::DoublePrecisionTracker tracker(sys);

    BOOST_CHECK_EQUAL(tracker.template Get<tracking::FixedPrecisionConfig>().precision, DoublePrecision());
    tracking::FixedPrecisionConfig fp;
    fp.precision = 50;
    BOOST_CHECK_THROW(tracker.PrecisionSetup(fp), std::runtime_error);
    fp.precision = DoublePrecision();
    BOOST_CHECK_NO_THROW(tracker.PrecisionSetup(fp));   // the native precision is fine
}

// PROBE observer (branch perf/amp-block-precision-escalation): record, per successful step, the
// |t|, working precision, and the tracker's condition-number estimate -- so we can SEE whether the
// condition number (||J|| * ||J^{-1}||) spikes then RECOVERS along the actual seed-6 path, and at
// what |t| (mid-path vs the t->0 endgame region).
// REGRESSION: max_precision_used must be harvested even when the ENDGAME FAILS.
// The failure path used to return before the observer harvest, so a path that escalated
// precision during the endgame and then failed reported its pre-endgame precision (e.g.
// 16 digits while the endgame ran far higher).  Force escalate-then-fail deterministically:
// demand a final tolerance far beyond what a lowered AMP precision ceiling can deliver.
BOOST_AUTO_TEST_CASE(max_precision_used_is_recorded_on_failed_endgames)
{
    using namespace bertini;
    using namespace bertini::tracking;
    SetGlobalSeed(2);

    System sys;
    auto x = Variable::Make("x");
    sys.AddVariableGroup(bertini::VariableGroup{x});
    sys.AddFunction(x*x - 1);

    auto zd = bertini::algorithm::ZeroDimSolver<AMPTracker,
                  decltype(sys)>(sys);
    bertini::testing::SelectTheEndgame(zd, bertini::algorithm::Endgame::Cauchy);
    zd.DefaultSetup();

    auto eg_settings = zd.Get<endgame::EndgameConfig>();
    eg_settings.final_tolerance = 1e-60;          // needs ~60+ digits of working precision...
    zd.Set(eg_settings);

    auto amp = AMPConfigFrom(zd.TargetSystem());
    amp.maximum_precision = 25;                   // ...which this ceiling forbids
    zd.Set(amp);

    auto const result = zd.Solve();

    unsigned failed_after_escalating = 0;
    auto const num_vars = zd.Homotopy().NumVariables();
    for (auto const& path : result.Paths())
    {
        auto const& m = path.Metadata();
        if (m.endgame.success_code == SuccessCode::Success)
            continue;
        // the endgame escalated past double before failing; the metadata must say so
        BOOST_CHECK_GE(m.MaxPrecisionUsed(), 20u);
        ++failed_after_escalating;

        // and a path abandoned IN the endgame is stamped with where it got to: a point of the
        // right size, a time inside the endgame region, the steps it took -- and no solution,
        // in particular not a stale copy of some other path's approximation
        BOOST_CHECK_EQUAL(m.LatestPathPoint().size(), static_cast<Eigen::Index>(num_vars));
        BOOST_CHECK(abs(m.LatestTimeUsed()) <= 0.1);
        BOOST_CHECK_GT(m.NumSuccessfulSteps(), 0u);
        BOOST_CHECK_EQUAL(path.EndpointInternalCoordinates().size(), 0);
    }
    BOOST_CHECK_GE(failed_after_escalating, 1u);   // the scenario must actually occur
}

BOOST_AUTO_TEST_SUITE_END()

BOOST_AUTO_TEST_SUITE(zero_dim_stopping, * boost::unit_test::label("ambient_threads"))

/**
A stop request asked before a solve begins means no path is tracked, and the solver says it
was cut short rather than presenting an empty answer as a complete one.

This is the coarse half of the contract.  Stopping a solve MID-flight is what the Python
bindings do with a signal handler, and there is no portable way to raise a signal partway
through a C++ test; what is testable here is that the request is honoured, that the taxonomy
of outcomes is right, and that the solver reports being cut short.

*/
BOOST_AUTO_TEST_CASE(a_stop_request_stops_a_solve_and_the_solver_says_so)
{
    using namespace bertini;
    using namespace tracking;

    auto sys = system::Precon::GriewankOsborn();
    auto zd = algorithm::ZeroDimSolver<TrackerT, decltype(sys)>(sys);
    zd.DefaultSetup();

    bertini::ScopedStopRequest guard;    // clears any stale request, and again on the way out
    bertini::RequestStop();

    auto const result = zd.Solve();

    BOOST_CHECK(result.WasStoppedEarly());
    BOOST_CHECK_GT(result.NumPathsNeverStarted(), 0u);

    // every path was left untouched, which is a different statement from "failed"
    for (auto const& path : result.Paths())
        BOOST_CHECK(path.Metadata().pre_endgame.success_code == SuccessCode::NeverStarted);
}

/**
Withdrawing the request leaves the solver in its ordinary state: the same solve that was
stopped a moment ago runs to completion and reports that it was not cut short.  A stop is a
request, not a mode, and having been stopped once is not sticky.
*/
BOOST_AUTO_TEST_CASE(withdrawing_a_stop_request_leaves_the_solver_normal)
{
    using namespace bertini;
    using namespace tracking;

    auto sys = system::Precon::GriewankOsborn();
    auto zd = algorithm::ZeroDimSolver<TrackerT, decltype(sys)>(sys);
    zd.DefaultSetup();

    {
        bertini::ScopedStopRequest guard;
        bertini::RequestStop();
        auto const result = zd.Solve();
        BOOST_REQUIRE(result.WasStoppedEarly());
    }   // the guard withdraws the request

    auto const result = zd.Solve();

    BOOST_CHECK(!result.WasStoppedEarly());
    BOOST_CHECK_EQUAL(result.NumPathsNeverStarted(), 0u);
}

/**
A path that did not succeed says where it got to.  Every path here is made to run out of
steps partway to the endgame boundary, and each one must then carry the stamp: the code that
stopped it, a step tally that adds up to the budget, a point of the right size, a time short of
the boundary, and the precision it was working in.  Before this, such a path reported a time
of zero and no point at all.  The solution slot stays empty: there is no solution, and the
stamp is where the point lives.
*/
BOOST_AUTO_TEST_CASE(a_path_abandoned_before_the_endgame_is_stamped_with_where_it_got_to)
{
    using namespace bertini;
    using namespace tracking;
    using std::abs;

    auto sys = system::Precon::GriewankOsborn();
    auto zd = algorithm::ZeroDimSolver<TrackerT, decltype(sys)>(sys);
    zd.DefaultSetup();

    // Three steps of at most 1/2 could cover the 9/10 to the boundary, so the solve is not refused
    // (ADR-0125); but steps begin at 1/10 and grow only after five successes in a row, so three
    // steps reach t = 0.7 at the furthest, and every path runs out of them.
    auto stepping = zd.Get<SteppingConfig>();
    stepping.max_num_steps = 3;
    stepping.max_step_size = mpq_rational(1, 2);
    zd.Set(stepping);

    auto const result = zd.Solve();

    auto const num_vars = zd.Homotopy().NumVariables();
    BOOST_REQUIRE(!result.Paths().empty());
    for (auto const& path : result.Paths())
    {
        auto const& md = path.Metadata();
        BOOST_CHECK(md.pre_endgame.success_code == SuccessCode::MaxNumStepsTaken);
        BOOST_CHECK_EQUAL(md.NumSuccessfulSteps() + md.NumFailedSteps(), 3u);
        BOOST_CHECK_EQUAL(md.LatestPathPoint().size(), static_cast<Eigen::Index>(num_vars));
        // three steps from t = 1 get nowhere near the boundary at 0.1, and a successful step
        // moves the time off the start
        BOOST_CHECK_GT(abs(md.LatestTimeUsed()), 0.1);
        BOOST_CHECK_LE(abs(md.LatestTimeUsed()), 1.0);
        if (md.NumSuccessfulSteps() > 0)
            BOOST_CHECK_LT(abs(md.LatestTimeUsed()), 1.0);
        BOOST_CHECK_EQUAL(md.MaxPrecisionUsed(), DoublePrecision());
        BOOST_CHECK_EQUAL(path.EndpointInternalCoordinates().size(), 0);
    }
    BOOST_CHECK(!result.WasStoppedEarly());   // running out of budget is not being stopped
}

/**
The other side of the stamp: a path that succeeded does not carry a last point (its endpoint
is the solution), its time is the endgame's latest time near the target, its step tally is
non-empty, and a fixed-precision tracker reports its one precision instead of zero.
*/
BOOST_AUTO_TEST_CASE(a_successful_path_carries_its_step_tally_and_no_latest_path_point)
{
    using namespace bertini;
    using namespace tracking;
    using std::abs;

    auto sys = system::Precon::GriewankOsborn();
    auto zd = algorithm::ZeroDimSolver<TrackerT, decltype(sys)>(sys);
    zd.DefaultSetup();
    auto const result = zd.Solve();

    unsigned successes = 0;
    for (auto const& path : result.Paths())
    {
        auto const& md = path.Metadata();
        if (md.endgame.success_code != SuccessCode::Success)
            continue;
        ++successes;
        BOOST_CHECK_EQUAL(md.LatestPathPoint().size(), 0);
        BOOST_CHECK_GT(md.NumSuccessfulSteps(), 0u);
        BOOST_CHECK_LT(abs(md.LatestTimeUsed()), 0.1);
        BOOST_CHECK_EQUAL(md.MaxPrecisionUsed(), DoublePrecision());
    }
    BOOST_CHECK_GT(successes, 0u);
}

/**
Each path's endgame tracks on the conjugate patch at its boundary point (b2#651), on a copy of the
homotopy of its own.  Everything a path hands back is on the homotopy's own patch again: its
endpoint and the samples it keeps.  The homotopy itself keeps its patch, and the tracker is handed
back tracking it.  Both endgames.
*/
void EveryPointHandedBackIsOnTheHomotopysPatch(bertini::algorithm::Endgame which_endgame)
{
    using namespace bertini;

    auto sys = system::Precon::GriewankOsborn();
    auto zd = algorithm::ZeroDimSolver<TrackerT, decltype(sys)>(sys);
    testing::SelectTheEndgame(zd, which_endgame);
    zd.DefaultSetup();
    auto const& homotopy = zd.Homotopy();
    auto const patch_before = homotopy.GetPatch();
    auto const result = zd.Solve();

    BOOST_CHECK(homotopy.GetPatch() == patch_before);

    unsigned successes = 0;
    for (auto const& path : result.Paths())
    {
        auto const& md = path.Metadata();
        if (md.endgame.success_code != SuccessCode::Success)
            continue;
        ++successes;
        auto const& endpoint = path.EndpointInternalCoordinates();
        BOOST_CHECK_SMALL(patch_before.Eval(endpoint).template lpNorm<Eigen::Infinity>(), 1e-12);
        for (auto const& sample : md.endgame.samples)
            BOOST_CHECK_SMALL(patch_before.Eval(sample).template lpNorm<Eigen::Infinity>(), 1e-12);
    }
    BOOST_CHECK_GT(successes, 0u);
}

BOOST_AUTO_TEST_CASE(every_point_a_path_hands_back_is_on_the_homotopys_own_patch)
{
    EveryPointHandedBackIsOnTheHomotopysPatch(bertini::algorithm::Endgame::PowerSeries);
    EveryPointHandedBackIsOnTheHomotopysPatch(bertini::algorithm::Endgame::Cauchy);
}

/**
A per-path wall-clock budget through the solver.  With a budget no path can meet, every path
is abandoned between steps with WallClockLimitReached, stamped with where it got to, and
recorded with the budget that stopped it; the solve was not "stopped early" -- nobody
interrupted it, each path simply ran out of patience -- and the tracker is handed back with
no deadline left on it.  A generous budget changes nothing.
*/
BOOST_AUTO_TEST_CASE(a_per_path_wall_clock_budget_abandons_paths_that_exceed_it)
{
    using namespace bertini;
    using namespace tracking;

    auto sys = system::Precon::GriewankOsborn();
    auto zd = algorithm::ZeroDimSolver<TrackerT, decltype(sys)>(sys);
    zd.DefaultSetup();

    auto cfg = zd.Get<tracking::TrackerConfig>();
    cfg.max_path_wall_clock_duration = 1e-9;   // a nanosecond: gone before the first step
    zd.Set(cfg);
    auto const abandoned_result = zd.Solve();

    auto const num_vars = zd.Homotopy().NumVariables();
    BOOST_REQUIRE(!abandoned_result.Paths().empty());
    for (auto const& path : abandoned_result.Paths())
    {
        auto const& md = path.Metadata();
        BOOST_CHECK(md.pre_endgame.success_code == SuccessCode::WallClockLimitReached);
        BOOST_CHECK_EQUAL(md.LatestPathPoint().size(), static_cast<Eigen::Index>(num_vars));
        BOOST_CHECK_EQUAL(md.pre_endgame.wall_clock_limit_seconds, 1e-9);
    }
    BOOST_CHECK(!abandoned_result.WasStoppedEarly());

    cfg.max_path_wall_clock_duration = 3600;
    zd.Set(cfg);
    auto const generous_result = zd.Solve();
    for (auto const& path : generous_result.Paths())
    {
        auto const& md = path.Metadata();
        BOOST_CHECK(md.pre_endgame.success_code == SuccessCode::Success);
        BOOST_CHECK_EQUAL(md.pre_endgame.wall_clock_limit_seconds, 3600);
    }
}

/**
A budget on the WHOLE solve reads exactly as an interrupt does.  A budget that is gone before
the first path begins leaves every path NeverStarted and the solver reporting that it was cut
short; the paths carry no per-path budget, since none was set.  A generous one changes nothing.
The in-flight case, a path abandoned partway because the solve budget ran out, is the next test's.
*/
BOOST_AUTO_TEST_CASE(a_whole_solve_wall_clock_budget_reads_as_an_interrupt)
{
    using namespace bertini;
    using namespace tracking;

    auto sys = system::Precon::GriewankOsborn();
    auto zd = algorithm::ZeroDimSolver<TrackerT, decltype(sys)>(sys);
    zd.DefaultSetup();

    auto cfg = zd.Get<algorithm::ZeroDimConfig>();
    cfg.max_solve_wall_clock_duration = 1e-9;
    zd.Set(cfg);
    auto const out_of_time_result = zd.Solve();

    BOOST_CHECK(out_of_time_result.WasStoppedEarly());
    BOOST_CHECK_EQUAL(out_of_time_result.NumPathsNeverStarted(), out_of_time_result.Paths().size());
    for (auto const& path : out_of_time_result.Paths())
    {
        auto const& md = path.Metadata();
        BOOST_CHECK(md.pre_endgame.success_code == SuccessCode::NeverStarted);
        BOOST_CHECK_EQUAL(md.pre_endgame.wall_clock_limit_seconds, 0);
    }

    cfg.max_solve_wall_clock_duration = 3600;
    zd.Set(cfg);
    auto const generous_result = zd.Solve();
    BOOST_CHECK(!generous_result.WasStoppedEarly());
    BOOST_CHECK_EQUAL(generous_result.NumPathsNeverStarted(), 0u);
    for (auto const& path : generous_result.Paths())
        BOOST_CHECK(path.Metadata().pre_endgame.success_code == SuccessCode::Success);
}

// Sleeps, at the first step of the path it watches, for as long as it is told.  It makes a
// whole-solve budget run out while that path is partway to the endgame boundary, on a machine of any
// speed: the budget has only to outlast the start of the solve.
struct SleepsAtItsFirstStep : public bertini::Observer<TrackerT>
{
    std::chrono::duration<double> how_long;
    bool has_slept = false;
    explicit SleepsAtItsFirstStep(std::chrono::duration<double> duration) : how_long(duration) {}
    bertini::ObserveResult Observe(bertini::AnyEvent const& e) override
    {
        using EmitterT = bertini::tracking::TrackerTraits<TrackerT>::EventEmitterType;
        if (!has_slept && dynamic_cast<bertini::tracking::SuccessfulStep<EmitterT> const*>(&e))
        {
            has_slept = true;
            std::this_thread::sleep_for(how_long);
        }
        return bertini::ObserveResult::KeepObserving;
    }
};

/**
A whole-solve budget that runs out while paths are being tracked cuts them, and a path it cut reads
as interrupted, ExternallyTerminated, wherever it is read: in either stage of its metadata, and in
its record, which before ADR-0126 said WallClockLimitReached for a path cut on its way to the
endgame boundary.  The solve says it was stopped early.  The same on one thread and on four: path 0
sleeps past the budget at its first step, so it is cut on its track to the boundary; the paths other
threads are tracking then may be cut too, and the paths not yet begun are never started.
*/
BOOST_AUTO_TEST_CASE(a_path_the_whole_solve_budget_cuts_reads_as_interrupted_in_its_metadata_and_its_record)
{
    using namespace bertini;
    using namespace tracking;
    using SolverT = algorithm::ZeroDimSolver<TrackerT, System>;

    double const budget_seconds = 0.5;
    for (unsigned num_threads : {1u, 4u})
    {
        BOOST_TEST_CONTEXT(num_threads << " threads")
        {
            auto sys = system::Precon::GriewankOsborn();
            SolverT zd(sys);
            zd.DefaultSetup();
            auto cfg = zd.Get<algorithm::ZeroDimConfig>();
            cfg.num_threads = num_threads;
            cfg.max_solve_wall_clock_duration = budget_seconds;
            zd.Set(cfg);

            SolverT::PathObserverOptions path_zero_only;
            path_zero_only.paths = [](std::size_t index){ return index == 0; };
            path_zero_only.store = false;
            zd.ObservePaths<SleepsAtItsFirstStep>("sleeps",
                [budget_seconds](){ return std::make_shared<SleepsAtItsFirstStep>(std::chrono::duration<double>(budget_seconds + 0.1)); },
                path_zero_only);

            auto const directory = bertini::test::ScratchRoot() / ("b2_whole_solve_budget_records_" + std::to_string(num_threads));
            std::filesystem::remove_all(directory);
            zd.RecordTo(std::make_shared<records::RecordsDirectory>(directory));

            auto const result = zd.Solve();
            BOOST_CHECK(result.WasStoppedEarly());

            auto const paths = result.Paths();
            BOOST_REQUIRE(!paths.empty());
            BOOST_CHECK(paths[0].Metadata().pre_endgame.success_code == SuccessCode::ExternallyTerminated);
            for (auto const& path : paths)
            {
                auto const& md = path.Metadata();
                BOOST_TEST_CONTEXT("path " << md.path_index)
                {
                    BOOST_CHECK(md.pre_endgame.success_code != SuccessCode::WallClockLimitReached);
                    BOOST_CHECK(md.endgame.success_code != SuccessCode::WallClockLimitReached);
                }
            }

            // the row of path 0 says what its metadata says
            bool found_the_record = false;
            for (auto const& row : zd.Records()->PathRows(result.RunId()))
            {
                if (row.at("path_index").to_number<std::int64_t>() != 0)
                    continue;
                found_the_record = true;
                BOOST_CHECK_EQUAL(std::string(row.at("pre_endgame.success_code").as_string()), "ExternallyTerminated");
                BOOST_CHECK_EQUAL(row.at("pre_endgame.success_code_number").to_number<std::int64_t>(),
                                  static_cast<std::int64_t>(paths[0].Metadata().pre_endgame.success_code));
            }
            BOOST_CHECK(found_the_record);
        }
    }
}

/**
A solve told to track one path leaves the others NotSelected.  They are not paths a stop kept from
starting, so none is counted as never started, the solve is not cut short, and the report counts
them apart from the paths it was asked to track.
*/
BOOST_AUTO_TEST_CASE(paths_a_solve_was_told_not_to_track_are_not_selected_rather_than_never_started)
{
    using namespace bertini;
    using namespace tracking;

    auto sys = system::Precon::GriewankOsborn();
    auto zd = algorithm::ZeroDimSolver<TrackerT, decltype(sys)>(sys);
    zd.DefaultSetup();
    zd.SetPathsToTrack({1});

    auto const result = zd.Solve();
    BOOST_REQUIRE_GT(result.Paths().size(), 2u);
    for (auto const& path : result.Paths())
    {
        if (path.Index() == 1)
            BOOST_CHECK(path.Metadata().pre_endgame.success_code == SuccessCode::Success);
        else
        {
            BOOST_CHECK(path.Metadata().pre_endgame.success_code == SuccessCode::NotSelected);
            BOOST_CHECK(path.Metadata().endgame.success_code == SuccessCode::NotSelected);
        }
    }

    BOOST_CHECK_EQUAL(result.NumPathsNeverStarted(), 0u);
    BOOST_CHECK(!result.WasStoppedEarly());

    auto const report = result.Report();
    BOOST_CHECK_EQUAL(report.num_paths_not_selected, result.Paths().size() - 1);
    BOOST_CHECK_EQUAL(report.num_paths_tracked, 1u);
    BOOST_CHECK_EQUAL(report.num_finite_endpoints + report.num_nonsolutions + report.num_infinite
                          + report.num_failed,
                      report.num_paths_tracked);
    BOOST_CHECK_EQUAL(report.num_failed, 0u);
}

/// Asking a solver to track every path again tracks the paths an earlier solve left unselected.
BOOST_AUTO_TEST_CASE(a_later_solve_with_no_restriction_tracks_the_paths_an_earlier_one_did_not_select)
{
    using namespace bertini;
    using namespace tracking;

    auto sys = system::Precon::GriewankOsborn();
    auto zd = algorithm::ZeroDimSolver<TrackerT, decltype(sys)>(sys);
    zd.DefaultSetup();

    zd.SetPathsToTrack({1});
    auto const restricted_result = zd.Solve();
    BOOST_REQUIRE_GT(restricted_result.Report().num_paths_not_selected, 0u);

    zd.SetPathsToTrack({});
    auto const full_result = zd.Solve();
    for (auto const& path : full_result.Paths())
        BOOST_CHECK(path.Metadata().pre_endgame.success_code == SuccessCode::Success);
    BOOST_CHECK_EQUAL(full_result.Report().num_paths_not_selected, 0u);
    BOOST_CHECK_EQUAL(full_result.Report().num_paths_tracked, full_result.NumPaths());
}

BOOST_AUTO_TEST_SUITE_END()


// Path-crossing (midpath) detection and the re-track machinery (RunMidpathResolution).
//
// Two distinct paths landing on the same point at the endgame boundary is a probability-0 event:
// it signals a path crossing (under-resolved tracking), which the algorithm is supposed to detect
// and re-track.  These tests guard the two historical defects in that machinery:
//   * Bug 1: the check computed `same_start` with an inverted comparison, so a genuine crossing
//     (distinct starts, coincident boundary points) was flagged rerun==false and never re-tracked.
//   * Bug 2: the check, then an object, did not reset its pass flag / crossed-path list between
//     calls, so the resolve loop never saw a clean pass and operated on stale data.  The check is a
//     function now (PostProcessMidpath), which has nothing to keep between calls.
// The first three cases are deterministic (hand-built boundary + start data) so they always pass
// once the logic is correct, independent of tracker numerics.  The end-to-end "provoke a spurious
// crossing and watch it get resolved" scenario is exercised in the Python suite on the cyclic
// system (see python/test/zero_dim/crossed_paths_test.py), where a cyclic builder exists and the
// phenomenon is documented (ADR-0017); the C++ wiring case below just confirms a clean solve
// reports no crossings and the new accessors work.
BOOST_AUTO_TEST_SUITE(crossed_paths, * boost::unit_test::label("ambient_threads"))

using bertini::complex_dbl;
using bertini::Vec;
using bertini::SuccessCode;
using MidpathConfig = bertini::algorithm::MidpathConfig;
using MetadataT = bertini::algorithm::ZeroDimMetaData<complex_dbl>;

    // Minimal stand-in providing just the StartPoint<ComplexT>(index) interface the check needs, so
    // the test controls both the boundary points and the start points.
    struct MockStartSystem
    {
        std::vector<Vec<complex_dbl>> pts;

        template<typename ComplexT>
        Vec<ComplexT> StartPoint(unsigned long long i) const
        {
            return pts[i].template cast<ComplexT>();
        }
    };

    Vec<complex_dbl> Pt(complex_dbl a, complex_dbl b)
    {
        Vec<complex_dbl> v(2);
        v << a, b;
        return v;
    }

    // The metadata of paths whose tracks to the boundary all succeeded.
    bertini::algorithm::SolnCont<MetadataT> TracksThatSucceeded(std::size_t num_paths)
    {
        bertini::algorithm::SolnCont<MetadataT> metadata(num_paths);
        for (auto& path : metadata)
            path.pre_endgame.success_code = SuccessCode::Success;
        return metadata;
    }


// Bug 1: two coincident boundary points from DISTINCT start points is a genuine crossing -- it must
// be detected (the check finds crossed paths) and both involved paths must be flagged for
// re-tracking (rerun==true).
BOOST_AUTO_TEST_CASE(distinct_starts_coincident_endpoints_are_rerun)
{
    // paths 0 and 1 land on (essentially) the same boundary point; path 2 is elsewhere.
    auto p = Pt(1.0, 1.0);
    auto p_nudged = Pt(1.0 + 1e-9, 1.0 - 1e-9);
    auto p_far = Pt(5.0, 5.0);
    bertini::algorithm::SolnCont<Vec<complex_dbl>> boundary{p, p_nudged, p_far};

    MockStartSystem starts{{Pt(1.0, 0.0), Pt(2.0, 0.0), Pt(3.0, 0.0)}}; // all distinct

    auto const crossed = bertini::algorithm::PostProcessMidpath(boundary, TracksThatSucceeded(3), starts, MidpathConfig());

    BOOST_REQUIRE_EQUAL(crossed.size(), 2u); // paths 0 and 1
    for (auto const& c : crossed)
    {
        BOOST_CHECK(c.Index() == 0 || c.Index() == 1);
        BOOST_CHECK(c.IsToBeTrackedAgain()); // distinct starts -> genuine crossing -> must re-track
    }
}


// Two coincident boundary points that began at the SAME start point are not a crossing to re-track:
// the crossing is still detected but rerun must be false.
BOOST_AUTO_TEST_CASE(same_start_coincident_endpoints_are_not_rerun)
{
    auto p = Pt(1.0, 1.0);
    auto p_nudged = Pt(1.0 + 1e-9, 1.0 - 1e-9);
    auto p_far = Pt(5.0, 5.0);
    bertini::algorithm::SolnCont<Vec<complex_dbl>> boundary{p, p_nudged, p_far};

    // paths 0 and 1 share a start point.
    MockStartSystem starts{{Pt(1.0, 0.0), Pt(1.0, 0.0), Pt(3.0, 0.0)}};

    auto const crossed = bertini::algorithm::PostProcessMidpath(boundary, TracksThatSucceeded(3), starts, MidpathConfig());

    BOOST_REQUIRE_EQUAL(crossed.size(), 2u);
    for (auto const& c : crossed)
        BOOST_CHECK(!c.IsToBeTrackedAgain()); // same start -> not a re-trackable crossing
}


// Bug 2: a check that finds a crossing leaves nothing behind: a check of clean data after it finds
// no crossings.
BOOST_AUTO_TEST_CASE(a_check_holds_nothing_from_the_check_before_it)
{
    auto p = Pt(1.0, 1.0);
    auto p_nudged = Pt(1.0 + 1e-9, 1.0 - 1e-9);
    auto p_far = Pt(5.0, 5.0);
    MockStartSystem starts{{Pt(1.0, 0.0), Pt(2.0, 0.0), Pt(3.0, 0.0)}};

    bertini::algorithm::SolnCont<Vec<complex_dbl>> crossing{p, p_nudged, p_far};
    BOOST_CHECK(!bertini::algorithm::PostProcessMidpath(crossing, TracksThatSucceeded(3), starts, MidpathConfig()).empty());

    // now clean (all-distinct) data: no crossings
    bertini::algorithm::SolnCont<Vec<complex_dbl>> clean{Pt(1.0, 1.0), Pt(5.0, 5.0), Pt(9.0, 9.0)};
    BOOST_CHECK(bertini::algorithm::PostProcessMidpath(clean, TracksThatSucceeded(3), starts, MidpathConfig()).empty());
}


// Only the tracks that reached the boundary are compared: a track that failed is at no point there.
BOOST_AUTO_TEST_CASE(a_track_that_did_not_succeed_takes_no_part_in_the_check)
{
    auto p = Pt(1.0, 1.0);
    auto p_nudged = Pt(1.0 + 1e-9, 1.0 - 1e-9);
    auto p_far = Pt(5.0, 5.0);
    bertini::algorithm::SolnCont<Vec<complex_dbl>> boundary{p, p_nudged, p_far};
    MockStartSystem starts{{Pt(1.0, 0.0), Pt(2.0, 0.0), Pt(3.0, 0.0)}};

    auto metadata = TracksThatSucceeded(3);
    metadata[1].pre_endgame.success_code = SuccessCode::MinStepSizeReached;
    BOOST_CHECK(bertini::algorithm::PostProcessMidpath(boundary, metadata, starts, MidpathConfig()).empty());
}


// Wiring: a clean solve populates the midpath report (no crossings) and the boundary accessors work.
BOOST_AUTO_TEST_CASE(clean_solve_reports_no_crossings)
{
    using namespace bertini;
    using TrackerT = tracking::DoublePrecisionTracker;

    auto sys = system::Precon::GriewankOsborn();
    auto zd = bertini::algorithm::ZeroDimSolver<TrackerT, decltype(sys)>(sys);
    bertini::testing::SelectTheEndgame(zd, bertini::algorithm::Endgame::Cauchy);
    zd.DefaultSetup();
    auto const result = zd.Solve();

    auto const& report = result.MidpathReport();
    BOOST_CHECK(report.passed);
    BOOST_CHECK_EQUAL(report.num_crossings_detected, 0u);
    BOOST_CHECK_EQUAL(report.num_resolve_attempts, 0u);
    std::size_t num_at_the_boundary = 0;
    for (auto const& path : result.Paths())
    {
        BOOST_CHECK(path.Metadata().midpath == bertini::algorithm::MidpathMetaData{});   // nothing found, nothing tracked again
        if (path.Tracks().PreEndgame().EndpointInternalCoordinates().size() != 0)
            ++num_at_the_boundary;
    }
    BOOST_CHECK_GT(num_at_the_boundary, 0u);
}



// A planted crossing (the C++ twin of python/test/zero_dim/crossed_paths_test.py): a cubic
// homotopy (x - a(t))(x - 1)(x + 2) whose curved root a(t) = 1 + 1/10 + 10 (t - 9/10)^2 passes
// within 1/10 of the flat root 1 at t = 9/10 -- exactly where one Euler step of size 1/10 from
// t = 1 lands -- so with a loose tolerance the curved path jumps onto the flat one.  Holds the
// solver and what its Solve() returned, configured with the given number of crossed-path
// re-track attempts, and optionally recording to the given records directory.
struct PlantedCrossing
{
    using TrackerT = bertini::tracking::DoublePrecisionTracker;
    using SolverT  = bertini::algorithm::HomotopySolver<TrackerT, bertini::System>;

    bertini::System H, target;
    bertini::SampCont<bertini::complex_mp> start_points;
    std::unique_ptr<bertini::start_system::UserStartSystem> start;
    std::unique_ptr<SolverT> solver;
    SolverT::ResultT result;   ///< What the solver's solve returned.

    explicit PlantedCrossing(unsigned resolve_attempts,
                             std::shared_ptr<bertini::records::RecordsDirectory> records = nullptr,
                             std::function<void(SolverT&)> before_solving = nullptr)
    {
        using namespace bertini;
        using namespace bertini::node;
        using bertini::mpq_rational;
        auto x = Variable::Make("x");
        auto t = Variable::Make("t");
        auto R = [](long n, long d){ return std::static_pointer_cast<Node>(Rational::Make(n, d, 0, 1)); };

        auto t0 = R(9, 10);
        auto a_of_t = R(1, 1) + R(1, 10) + R(10, 1) * pow(t - t0, 2);
        H.AddVariableGroup(VariableGroup{x});
        H.AddFunction((x - a_of_t) * (x - R(1, 1)) * (x + R(2, 1)));
        H.AddPathVariable(t);

        auto a_at_0 = R(92, 10);                                   // 1 + 1/10 + 10 (9/10)^2
        target.AddVariableGroup(VariableGroup{x});
        target.AddFunction((x - a_at_0) * (x - R(1, 1)) * (x + R(2, 1)));

        for (auto v : {complex_mp("1.2"), complex_mp(1), complex_mp(-2)})   // the t = 1 roots
        {
            Vec<complex_mp> p(1); p(0) = v;
            start_points.push_back(p);
        }
        start  = std::make_unique<start_system::UserStartSystem>(target, start_points);
        solver = std::make_unique<SolverT>(H, target);
        bertini::testing::SelectTheEndgame(*solver, bertini::algorithm::Endgame::Cauchy);
        solver->DefaultSetup();

        auto tracker_config = solver->template Get<tracking::TrackerConfig>();
        tracker_config.predictor = tracking::Predictor::Euler;
        solver->template Set<tracking::TrackerConfig>(tracker_config);
        auto stepping = solver->template Get<tracking::SteppingConfig>();
        stepping.initial_step_size = mpq_rational(1, 10);
        stepping.max_step_size     = mpq_rational(1, 10);
        solver->template Set<tracking::SteppingConfig>(stepping);

        auto tol = solver->template Get<algorithm::TolerancesConfig>();
        tol.newton_before_endgame = 1e-3;
        tol.newton_during_endgame = 1e-4;
        solver->template Set<algorithm::TolerancesConfig>(tol);

        auto zdc = solver->template Get<algorithm::ZeroDimConfig>();
        zdc.max_num_crossed_path_resolve_attempts = resolve_attempts;
        solver->template Set<algorithm::ZeroDimConfig>(zdc);

        if (records)
            solver->RecordTo(std::move(records));

        if (before_solving)
            before_solving(*solver);

        result = solver->Solve(*start);
    }
};



// b2#365: a path whose crossing was detected but NOT resolved carries crossing_unresolved in its
// metadata, so a consumer need not parse the warning to learn that its Success codes are not to
// be trusted.  With re-tracking enabled and the crossing resolved, no path carries the flag.
BOOST_AUTO_TEST_CASE(unresolved_crossing_is_flagged_on_the_affected_paths)
{
    PlantedCrossing detect_only(0);
    auto const& report = detect_only.result.MidpathReport();
    BOOST_REQUIRE(!report.passed);
    BOOST_REQUIRE(report.num_crossings_detected > 0u);

    std::set<unsigned long long> crossed(report.crossed_path_indices.begin(), report.crossed_path_indices.end());
    for (auto const& path : detect_only.result.Paths())
    {
        auto const& midpath = path.Metadata().midpath;
        BOOST_CHECK_EQUAL(midpath.crossing_unresolved, crossed.count(path.Index()) > 0);
        BOOST_CHECK_EQUAL(midpath.crossing_detected, crossed.count(path.Index()) > 0);
        BOOST_CHECK_EQUAL(midpath.num_times_tracked_again, 0u);    // told not to track again
    }

    PlantedCrossing resolved(2);
    auto const& report2 = resolved.result.MidpathReport();
    BOOST_CHECK(report2.num_crossings_detected > 0u);        // the same crossing was seen ...
    if (report2.passed)                                       // ... and, once resolved, nobody is flagged
        for (auto const& path : resolved.result.Paths())
            BOOST_CHECK(!path.Metadata().midpath.crossing_unresolved);

    // each path the first check found was found, and tracked again at least once, as many times as
    // the report's rounds at most
    for (auto const index : report2.crossed_path_indices)
    {
        auto const& midpath = resolved.result.Paths()[index].Metadata().midpath;
        BOOST_CHECK(midpath.crossing_detected);
        BOOST_CHECK_GE(midpath.num_times_tracked_again, 1u);
        BOOST_CHECK_LE(midpath.num_times_tracked_again, report2.num_resolve_attempts);
    }
}


// A path that is tracked again after a crossing has the observers of every attempt at it, oldest
// first, and Get gives the last attempt's: the one its solution came from (ADR-0095).
BOOST_AUTO_TEST_CASE(a_path_tracked_again_keeps_the_observers_of_every_attempt)
{
    using TrackerT = PlantedCrossing::TrackerT;
    struct CountsSteps : public bertini::Observer<TrackerT>
    {
        unsigned steps = 0;
        bertini::ObserveResult Observe(bertini::AnyEvent const& e) override
        {
            using EmitterT = bertini::tracking::TrackerTraits<TrackerT>::EventEmitterType;
            if (dynamic_cast<bertini::tracking::SuccessfulStep<EmitterT> const*>(&e))
                ++steps;
            return bertini::ObserveResult::KeepObserving;
        }
    };

    // (the first pass runs on these threads unless BERTINI_NUM_THREADS says otherwise; a path is
    // tracked again on the solving thread)
    for (unsigned num_threads : {1u, 3u})
    {
        bertini::algorithm::PathObserverKey<CountsSteps> key;
        PlantedCrossing resolved(2, nullptr, [&key, num_threads](PlantedCrossing::SolverT& solver)
        {
            auto cfg = solver.Get<bertini::algorithm::ZeroDimConfig>();
            cfg.num_threads = num_threads;
            solver.Set(cfg);
            key = solver.ObservePaths<CountsSteps>("steps");
        });

        auto const& result = resolved.result;
        auto const& report = result.MidpathReport();
        BOOST_REQUIRE(report.num_crossings_detected > 0u);
        BOOST_REQUIRE(report.num_resolve_attempts > 0u);

        std::set<std::size_t> crossed(report.crossed_path_indices.begin(), report.crossed_path_indices.end());
        bool some_path_was_tracked_again = false;
        for (std::size_t i = 0; i < result.Paths().size(); ++i)
        {
            BOOST_TEST_CONTEXT(num_threads << " thread(s), path " << i)
            {
                auto const path = result.Paths()[i];
                BOOST_REQUIRE_GE(path.NumAttempts(), 1u);
                if (crossed.count(i) == 0)
                    BOOST_CHECK_EQUAL(path.NumAttempts(), 1u);
                some_path_was_tracked_again = some_path_was_tracked_again || path.NumAttempts() > 1;

                // each attempt has an observer of its own, which heard that attempt
                for (std::size_t k = 0; k < path.NumAttempts(); ++k)
                    BOOST_CHECK_GT(path.Attempt(k).Get(key).steps, 0u);
                // the path's observer is the last attempt's, and that attempt gave the metadata
                BOOST_CHECK_EQUAL(&path.Get(key), &path.Attempt(path.NumAttempts() - 1).Get(key));
                BOOST_CHECK_NO_THROW(path.Attempt(path.NumAttempts() - 1).Metadata());
                if (path.NumAttempts() > 1)
                {
                    BOOST_CHECK_NE(&path.Attempt(0).Get(key), &path.Get(key));
                    BOOST_CHECK_THROW(path.Attempt(0).Metadata(), bertini::InvalidOperation);
                }
                BOOST_CHECK_THROW(path.Attempt(path.NumAttempts()), bertini::InvalidArgument);
            }
        }
        BOOST_CHECK(some_path_was_tracked_again);
    }
}



// A records directory of its own for each test here, emptied first so a rerun starts clean.
std::filesystem::path FreshCrossingRecords(std::string const& name)
{
    auto path = bertini::test::ScratchRoot() / ("b2_crossing_records_" + name);
    std::filesystem::remove_all(path);
    return path;
}

// The midpath lines of a run's file, oldest first.
std::vector<boost::json::object> MidpathLines(bertini::records::RecordsDirectory const& records, std::string const& run_id)
{
    std::vector<boost::json::object> lines;
    for (auto const& line : records.RunFile(run_id))
        if (std::string(line.at("kind").as_string()) == "midpath")
            lines.push_back(line);
    return lines;
}

// The indices a midpath line lists under \p field.
std::set<std::size_t> IndicesInTheLine(boost::json::object const& line, char const* field)
{
    std::set<std::size_t> indices;
    for (auto const& i : line.at(field).as_array())
        indices.insert(static_cast<std::size_t>(i.to_number<std::int64_t>()));
    return indices;
}



// b2#365: the crossing verdict reaches the record, not just the live solver.  The check can only
// reach a verdict once every path is at the boundary, which is after each path wrote its row, so
// the verdict is in the run's file, in the midpath line, and no path is written twice.
BOOST_AUTO_TEST_CASE(an_unresolved_crossing_is_written_into_the_midpath_line)
{
    auto const dir = FreshCrossingRecords("flagged");
    PlantedCrossing detect_only(0, std::make_shared<bertini::records::RecordsDirectory>(dir));

    auto const& report = detect_only.result.MidpathReport();
    BOOST_REQUIRE(!report.passed);
    BOOST_REQUIRE(report.num_crossings_detected > 0u);
    std::set<std::size_t> crossed(report.crossed_path_indices.begin(), report.crossed_path_indices.end());

    auto const& records = *detect_only.solver->Records();
    auto const midpath = MidpathLines(records, detect_only.result.RunId());
    BOOST_REQUIRE_EQUAL(midpath.size(), 1u);
    BOOST_CHECK(IndicesInTheLine(midpath.front(), "crossing_unresolved") == crossed);
    BOOST_CHECK(IndicesInTheLine(midpath.front(), "crossing_detected") == crossed);

    // each path has one row, and a flagged path still tracked without incident, so its coarse
    // status is unchanged: the midpath line is what says the endpoint cannot be vouched for
    auto const rows = records.PathRows(detect_only.result.RunId());
    BOOST_REQUIRE_EQUAL(rows.size(), detect_only.result.Paths().size());
    for (auto const& row : rows)
        if (crossed.count(static_cast<std::size_t>(row.at("path_index").to_number<std::int64_t>())))
            BOOST_CHECK_EQUAL(std::string(row.at("status").as_string()), "success");
}


// b2#365 asks for the report itself too, so a directory can be asked whether a run's check passed
// without reconstructing it from the paths.
BOOST_AUTO_TEST_CASE(the_crossing_check_itself_is_recorded_once_per_run)
{
    auto const dir = FreshCrossingRecords("report");
    PlantedCrossing detect_only(0, std::make_shared<bertini::records::RecordsDirectory>(dir));

    auto const& report = detect_only.result.MidpathReport();
    auto const midpath = MidpathLines(*detect_only.solver->Records(), detect_only.result.RunId());

    BOOST_REQUIRE_EQUAL(midpath.size(), 1u);
    BOOST_CHECK_EQUAL(midpath.front().at("passed").as_bool(), report.passed);
    BOOST_CHECK_EQUAL(midpath.front().at("num_crossings_detected").as_int64(),
                      static_cast<std::int64_t>(report.num_crossings_detected));
    BOOST_CHECK_EQUAL(midpath.front().at("num_resolve_attempts").as_int64(),
                      static_cast<std::int64_t>(report.num_resolve_attempts));
    BOOST_CHECK_EQUAL(midpath.front().at("crossed_path_indices").as_array().size(),
                      report.crossed_path_indices.size());
}


// b2#365: a run answered from the record is no more trusting than the run that computed it, and
// is the same in every field: a solve that recalls every path reads the check's outcome from the
// midpath line, and compares no pair of paths.
BOOST_AUTO_TEST_CASE(a_recalled_path_remembers_that_its_crossing_was_never_resolved)
{
    auto const dir = FreshCrossingRecords("recall");
    bertini::SetGlobalSeed(2027);
    PlantedCrossing first(0, std::make_shared<bertini::records::RecordsDirectory>(dir));
    BOOST_REQUIRE(!first.result.MidpathReport().passed);

    bertini::SetGlobalSeed(2027);   // the same script again: the same seed, so the same ask (ADR-0130)
    PlantedCrossing again(0, std::make_shared<bertini::records::RecordsDirectory>(dir));
    BOOST_REQUIRE_EQUAL(again.result.RunId(), first.result.RunId());   // the same ask
    BOOST_REQUIRE_EQUAL(again.result.NumPathsRecalled(), again.result.Paths().size());

    bertini::test::CheckRecalledEqualsComputed(first.result, again.result);
    BOOST_CHECK_EQUAL(MidpathLines(*again.solver->Records(), again.result.RunId()).size(), 1u);   // nothing new was found
}


// A path tracked again after a crossing is recalled as the solve that computed it left it: the row
// of its last attempt, and the check's findings (which paths crossed, how often each was tracked
// again, that the crossing was resolved) from the midpath line.
BOOST_AUTO_TEST_CASE(a_path_tracked_again_after_a_crossing_is_recalled_as_it_was_computed)
{
    auto const dir = FreshCrossingRecords("recall_resolved");
    bertini::SetGlobalSeed(2027);
    PlantedCrossing first(2, std::make_shared<bertini::records::RecordsDirectory>(dir));
    BOOST_REQUIRE(first.result.MidpathReport().num_resolve_attempts > 0u);
    bool some_path_was_tracked_again = false;
    for (auto const& metadata : first.result.PathMetadata())
        some_path_was_tracked_again = some_path_was_tracked_again || metadata.midpath.num_times_tracked_again > 0;
    BOOST_REQUIRE(some_path_was_tracked_again);

    bertini::SetGlobalSeed(2027);
    PlantedCrossing again(2, std::make_shared<bertini::records::RecordsDirectory>(dir));
    BOOST_REQUIRE_EQUAL(again.result.RunId(), first.result.RunId());
    BOOST_REQUIRE_EQUAL(again.result.NumPathsRecalled(), again.result.Paths().size());

    bertini::test::CheckRecalledEqualsComputed(first.result, again.result);
    // the path tracked again has a row for each attempt, and the last counts
    BOOST_CHECK_GT(again.solver->Records()->PathRows(again.result.RunId()).size(), again.result.Paths().size());
}



// One path of the parameter homotopy H(x,t) = x^2 - (9 - 5t) -- t = 1 roots +/-2, t = 0 roots
// +/-3 -- from a GIVEN start point, recording into `dir`.
struct GivenStartSolve
{
    using TrackerT = bertini::tracking::DoublePrecisionTracker;
    using SolverT  = bertini::algorithm::HomotopySolver<TrackerT, bertini::System>;

    bertini::System H, target;
    bertini::SampCont<bertini::complex_mp> start_points;
    std::unique_ptr<bertini::start_system::UserStartSystem> start;
    std::unique_ptr<SolverT> solver;
    SolverT::ResultT result;   ///< What the solver's solve returned.

    GivenStartSolve(bertini::complex_mp const& from, std::filesystem::path const& dir)
    {
        using namespace bertini;
        auto x = Variable::Make("x");
        auto t = Variable::Make("t");
        H.AddVariableGroup(VariableGroup{x});
        H.AddFunction(x*x - (9 - 5*t));
        H.AddPathVariable(t);
        target.AddVariableGroup(VariableGroup{x});
        target.AddFunction(x*x - 9);

        Vec<complex_mp> p(1); p(0) = from;
        start_points.push_back(p);
        start  = std::make_unique<start_system::UserStartSystem>(target, start_points);
        solver = std::make_unique<SolverT>(H, target);
        solver->DefaultSetup();
        solver->RecordTo(std::make_shared<records::RecordsDirectory>(dir));
        result = solver->Solve(*start);
    }

    bertini::complex_dbl Endpoint() const
    {
        return bertini::complex_dbl(result.Paths()[0].Endpoint()(0));
    }
};



// The same homotopy tracked from DIFFERENT given start points is a different computation, so a
// records directory holding the first must not answer the second with the first's endpoints.
// Before the start system's own identity joined the ask, the second solve was the same ask and was
// recalled: tracked from -2 it came back at +3.
BOOST_AUTO_TEST_CASE(different_given_start_points_are_different_asks)
{
    auto const dir = FreshCrossingRecords("given_starts");
    GivenStartSolve from_plus(bertini::complex_mp(2), dir);
    GivenStartSolve from_minus(bertini::complex_mp(-2), dir);

    BOOST_CHECK_NE(from_plus.result.RunId(), from_minus.result.RunId());
    BOOST_CHECK_EQUAL(from_minus.result.NumPathsRecalled(), 0u);
    BOOST_CHECK_SMALL(std::abs(from_plus.Endpoint()  - bertini::complex_dbl( 3, 0)), 1e-8);
    BOOST_CHECK_SMALL(std::abs(from_minus.Endpoint() - bertini::complex_dbl(-3, 0)), 1e-8);
}


// ... and the same given start points are still the same ask, answered from the record.
BOOST_AUTO_TEST_CASE(the_same_given_start_points_are_still_recalled)
{
    auto const dir = FreshCrossingRecords("given_starts_again");
    bertini::SetGlobalSeed(2027);
    GivenStartSolve first(bertini::complex_mp(2), dir);
    bertini::SetGlobalSeed(2027);   // the same script again: the same seed, so the same ask (ADR-0130)
    GivenStartSolve again(bertini::complex_mp(2), dir);

    BOOST_CHECK_EQUAL(again.result.RunId(), first.result.RunId());
    BOOST_CHECK_EQUAL(again.result.NumPathsRecalled(), 1u);
    BOOST_CHECK_SMALL(std::abs(again.Endpoint() - first.Endpoint()), 1e-14);
}


// The identity is of the points' exact values: two start points that differ by a hair are
// different start data, and the identity does not depend on anything but the points.
BOOST_AUTO_TEST_CASE(given_start_identity_is_exact)
{
    using namespace bertini;
    System target;
    auto x = Variable::Make("x");
    target.AddVariableGroup(VariableGroup{x});
    target.AddFunction(x*x - 9);

    auto identity_from = [&](complex_mp const& v) {
        SampCont<complex_mp> pts;
        Vec<complex_mp> p(1); p(0) = v;
        pts.push_back(p);
        return start_system::UserStartSystem(target, pts).GivenStartIdentity();
    };
    // 2 and 2 + 2^-40: a small difference, exactly representable at any working precision
    complex_mp a(2), b(complex_dbl(2.0 + std::ldexp(1.0, -40), 0.0));

    BOOST_CHECK(!identity_from(a).empty());
    BOOST_CHECK_EQUAL(identity_from(a), identity_from(complex_mp(2)));
    BOOST_CHECK_NE(identity_from(a), identity_from(b));
}


// A run whose check passed says so in its own record: absence of a midpath record has to keep
// meaning "the check did not run", or a solve cut short reads as a clean bill of health.
BOOST_AUTO_TEST_CASE(a_clean_solve_records_a_crossing_check_that_passed)
{
    using namespace bertini;
    auto const dir = FreshCrossingRecords("clean");

    auto sys = system::Precon::GriewankOsborn();
    auto zd = bertini::algorithm::ZeroDimSolver<tracking::DoublePrecisionTracker,
                  decltype(sys)>(sys);
    bertini::testing::SelectTheEndgame(zd, bertini::algorithm::Endgame::Cauchy);
    zd.DefaultSetup();
    zd.RecordTo(std::make_shared<records::RecordsDirectory>(dir));
    auto const result = zd.Solve();

    BOOST_REQUIRE(result.MidpathReport().passed);

    auto const midpath = MidpathLines(*zd.Records(), result.RunId());
    BOOST_REQUIRE_EQUAL(midpath.size(), 1u);
    BOOST_CHECK(midpath.front().at("passed").as_bool());
    BOOST_CHECK_EQUAL(midpath.front().at("num_crossings_detected").as_int64(), 0);
    BOOST_CHECK(midpath.front().at("crossing_unresolved").as_array().empty());

    // and no path is written twice, since none was tracked again
    BOOST_CHECK_EQUAL(zd.Records()->PathRows(result.RunId()).size(), result.Paths().size());
}


// b2#409: the singular values of the target Jacobian at each endpoint are kept, largest first,
// so a caller can read a numerical rank at a tolerance of its own choosing instead of trusting one
// fixed threshold.  Since b2#645 they are the functions' own (one per function, without the patch's
// rows), at the endpoint's unit representative, and condition_number_internal_coords is made from them as the
// conjugate patch at the endpoint would: max(s_1, 1) / min(s_n, 1).
BOOST_AUTO_TEST_CASE(endpoint_singular_values_are_the_spectrum_behind_the_condition_number)
{
    using namespace bertini;
    using TrackerT = tracking::DoublePrecisionTracker;
    auto x = Variable::Make("x");

    auto solve = [&](std::shared_ptr<node::Node> f)
    {
        System sys;
        sys.AddVariableGroup(VariableGroup{x});
        sys.AddFunction(f);
        auto zd = bertini::algorithm::ZeroDimSolver<TrackerT, System>(sys);
        bertini::testing::SelectTheEndgame(zd, bertini::algorithm::Endgame::Cauchy);
        zd.DefaultSetup();
        auto const result_zd = zd.Solve();
        // the metadata is copied out: the result does not outlive this function
        std::vector<algorithm::ZeroDimMetaData<complex_dbl>> metadata;
        for (auto const& path : result_zd.Paths())
            metadata.push_back(path.Metadata());
        return metadata;
    };

    // two simple roots: a full-rank Jacobian everywhere, modest condition numbers
    for (auto const& m : solve(x*x - 1))
    {
        if (m.endgame.success_code != SuccessCode::Success) continue;
        BOOST_REQUIRE_EQUAL(m.endgame.singular_values_internal_coords.size(), 1);          // one function
        BOOST_CHECK(m.endgame.singular_values_internal_coords(0) > 0);
        auto const s = m.endgame.singular_values_internal_coords(0);
        BOOST_CHECK_CLOSE(m.endgame.condition_number_internal_coords, std::max(s, 1.0) / std::min(s, 1.0), 1e-9);
        BOOST_CHECK_LT(m.endgame.condition_number_internal_coords, 1e6);
        BOOST_CHECK(!m.solution.is_singular);
    }

    // a double root: the singular value collapses, and the classification agrees
    bool saw_collapse = false;
    for (auto const& m : solve((x - 1) * (x - 1)))
    {
        if (m.endgame.success_code != SuccessCode::Success) continue;
        BOOST_REQUIRE_EQUAL(m.endgame.singular_values_internal_coords.size(), 1);
        if (m.endgame.singular_values_internal_coords(0) < 1e-3)
            saw_collapse = true;
        BOOST_CHECK(m.solution.is_singular);
    }
    BOOST_CHECK(saw_collapse);
}


// b2#645, b2#653: an endpoint's condition number does not depend on the random patch.  For x^2 + 1,
// homogenized to x^2 + h^2, the functions' Jacobian at a root's unit representative is (2h, 2x), of
// norm exactly 2, so the condition number is 2 on every seed; on the random patch it ranged from 1.02
// to 8155 over seeds 0 to 1999 (seed 136 the worst).  In the user's coordinates the Jacobian is 2x,
// one by one, of singular value |2x| = 2, so that condition number is 1.  The seeds are the ones
// whose patches were nearly degenerate at a root (b2#605).
BOOST_AUTO_TEST_CASE(an_endpoints_condition_number_does_not_depend_on_the_patch)
{
    using namespace bertini;
    using TrackerT = tracking::DoublePrecisionTracker;
    auto x = Variable::Make("x");
    System sys;
    sys.AddVariableGroup(VariableGroup{x});
    sys.AddFunction(x*x + 1);

    for (unsigned seed : {136u, 1034u, 2113u, 51929u, 99735u, 0u, 1u})
    {
        SetGlobalSeed(seed);
        auto zd = algorithm::ZeroDimSolver<TrackerT, System>(sys);
        zd.DefaultSetup();
        auto const result = zd.Solve();
        for (auto const& path : result.Paths())
        {
            auto const& m = path.Metadata();
            BOOST_REQUIRE(m.endgame.success_code == SuccessCode::Success);
            BOOST_CHECK_CLOSE(m.endgame.condition_number_internal_coords, 2.0, 1e-10);
            BOOST_CHECK_CLOSE(m.endgame.singular_values_internal_coords(0), 2.0, 1e-10);
            BOOST_REQUIRE_EQUAL(m.endgame.singular_values_user_coords.size(), 1);
            BOOST_CHECK_CLOSE(m.endgame.singular_values_user_coords(0), 2.0, 1e-9);    // |2x| at x = +-i
            BOOST_CHECK_CLOSE(m.endgame.condition_number_user_coords, 1.0, 1e-10);
        }
    }
}


// b2#392, then #457: final_tolerance has ONE owner, the endgame -- the thing that achieves it.
// The solver kept a second copy and reconciled the two with a push whose rule ("whichever was set
// last wins") was invisible from either config.  Setting it is now just setting it: a solve does
// not revert it, DefaultSetup does not revert it, and the solver reads the endgame's value where
// it needs one of its own (the point-match and clustering tolerances).
BOOST_AUTO_TEST_CASE(final_tolerance_has_one_owner_and_nothing_reverts_it)
{
    using namespace bertini;
    using TrackerT = tracking::DoublePrecisionTracker;
    auto x = Variable::Make("x");
    System sys;
    sys.AddVariableGroup(VariableGroup{x});
    sys.AddFunction(x*x - 1);
    auto zd = bertini::algorithm::ZeroDimSolver<TrackerT, System>(sys);
    bertini::testing::SelectTheEndgame(zd, bertini::algorithm::Endgame::Cauchy);
    zd.DefaultSetup();

    // the solver has no copy of its own; where it needs the number, it reads the endgame's
    BOOST_CHECK_EQUAL(zd.DefaultPointMatchTolerance(), double(zd.Get<endgame::EndgameConfig>().final_tolerance));

    auto endgame_config = zd.Get<endgame::EndgameConfig>();
    endgame_config.final_tolerance = 1e-8;
    zd.Set(endgame_config);
    zd.Solve();
    BOOST_CHECK_CLOSE(double(zd.Get<endgame::EndgameConfig>().final_tolerance), 1e-8, 1e-9);
    BOOST_CHECK_CLOSE(zd.DefaultPointMatchTolerance(), 1e-8, 1e-9);

    // and setting up again does not quietly put the default back, because nothing hands one over
    zd.DefaultSetup();
    BOOST_CHECK_CLOSE(double(zd.Get<endgame::EndgameConfig>().final_tolerance), 1e-8, 1e-9);
}


// b2#457.  The tracker's own settings are a config, so a solve reaching them is the ordinary
// config surface rather than a method call on a sub-object.  DefaultSetup used to hand the
// tracker a hard-coded truncation threshold and predictor along with the phase tolerance it
// really does own, so a value set on the tracker was silently replaced.
BOOST_AUTO_TEST_CASE(the_trackers_own_settings_survive_the_solvers_setup)
{
    using namespace bertini;
    using namespace bertini::tracking;
    using TrackerT = DoublePrecisionTracker;
    auto x = Variable::Make("x");
    System sys;
    sys.AddVariableGroup(VariableGroup{x});
    sys.AddFunction(x*x - 1);
    auto zd = bertini::algorithm::ZeroDimSolver<TrackerT, System>(sys);
    bertini::testing::SelectTheEndgame(zd, bertini::algorithm::Endgame::Cauchy);
    zd.DefaultSetup();

    auto cfg = zd.Get<TrackerConfig>();
    cfg.path_truncation_threshold = 1e3;
    cfg.predictor = Predictor::HeunEuler;
    zd.Set(cfg);

    zd.DefaultSetup();
    BOOST_CHECK_EQUAL(zd.Get<TrackerConfig>().path_truncation_threshold, 1e3);
    BOOST_CHECK(zd.Get<TrackerConfig>().predictor == Predictor::HeunEuler);

    auto const result = zd.Solve();
    BOOST_CHECK_EQUAL(zd.Get<TrackerConfig>().path_truncation_threshold, 1e3);
    BOOST_CHECK(zd.Get<TrackerConfig>().predictor == Predictor::HeunEuler);
    BOOST_CHECK_EQUAL(NumPathsThatEndedAtASolution(result), 2ul);
}

/**
The midpath checker reads the SOLVER's MidpathConfig, not a copy of its own (b2#364).

The checker used to be the only holder of same_point_tolerance, which put the one setting
governing crossing detection outside every config list the solver publishes: no caller could
name it, and setting it meant reaching into the checker.  The solver holds it now and pushes it
into the checker at the start of each solve.  Checked by consequence rather than by reading the
value back -- a tolerance wide enough to call every pair of boundary points the same must make
the check report crossings on a solve that is otherwise clean.
*/
BOOST_AUTO_TEST_CASE(the_midpath_checker_reads_the_solvers_config)
{
    using namespace bertini;

    auto make_solver = [](){
        auto sys = system::Precon::GriewankOsborn();
        using Tk = TrackerT;
        auto zd = algorithm::ZeroDimSolver<Tk, decltype(sys)>(sys);
        zd.DefaultSetup();
        return zd;
    };

    {   // as it comes: distinct paths, no crossings reported
        auto zd = make_solver();
        auto const result = zd.Solve();
        BOOST_CHECK(result.MidpathReport().passed);
        BOOST_CHECK_EQUAL(result.MidpathReport().num_crossings_detected, 0u);
    }

    {   // the same solve, with a tolerance so wide that every pair coincides
        auto zd = make_solver();
        auto mp = zd.Get<algorithm::MidpathConfig>();
        mp.same_point_tolerance = 1e3;
        zd.Set<algorithm::MidpathConfig>(mp);   // on the SOLVER, never touching the checker
        // no re-track attempts, so the report is what the check SAW rather than what it fixed
        auto cfg = zd.Get<algorithm::ZeroDimConfig>();
        cfg.max_num_crossed_path_resolve_attempts = 0;
        zd.Set<algorithm::ZeroDimConfig>(cfg);
        auto const result = zd.Solve();
        BOOST_CHECK(!result.MidpathReport().passed);
        BOOST_CHECK_GT(result.MidpathReport().num_crossings_detected, 0u);
    }
}

BOOST_AUTO_TEST_SUITE_END()


// Solution-metadata classification (is_finite / is_real / is_singular / multiplicity) and the
// PostProcessing config knobs that drive it.  These pin the Bertini-1 behaviour: an endpoint is
// at infinity if the infinity norm of its dehomogenized coordinates exceeds
// endpoint_finite_threshold; real if the imaginary parts are below real_threshold; singular if it
// is a multiple endpoint or its condition number exceeds condition_number_threshold; and two
// endpoints are the same when their dehomogenized coordinates agree to
// final_tolerance * same_point_tolerance_multiplier (infinity norm).
BOOST_AUTO_TEST_SUITE(zero_dim_path_metadata, * boost::unit_test::label("ambient_threads"))

using TrackerT = bertini::tracking::DoublePrecisionTracker;
using PostProcessing = bertini::algorithm::PostProcessingConfig;

// tally the classification flags over the successfully-tracked endpoints
struct Counts { int success = 0, finite = 0, real = 0, singular = 0; };
template<typename PathsT>
Counts Tally(PathsT const& paths)
{
    Counts c;
    for (auto const& path : paths)
    {
        auto const& m = path.Metadata();
        if (m.endgame.success_code != bertini::SuccessCode::Success) continue;
        ++c.success;
        if (m.endpoint.is_finite)   ++c.finite;
        if (m.endpoint.is_real)     ++c.real;
        if (m.solution.is_singular) ++c.singular;
    }
    return c;
}

// x^2 - 1 -> roots +/-1: two finite, real, nonsingular solutions.
BOOST_AUTO_TEST_CASE(finite_real_nonsingular)
{
    using namespace bertini;
    System sys;
    auto x = Variable::Make("x");
    sys.AddVariableGroup(VariableGroup{x});
    sys.AddFunction(x*x - 1);

    auto zd = bertini::algorithm::ZeroDimSolver<TrackerT, decltype(sys)>(sys);
    bertini::testing::SelectTheEndgame(zd, bertini::algorithm::Endgame::Cauchy);
    zd.DefaultSetup();
    auto const result = zd.Solve();

    auto c = Tally(result.Paths());
    BOOST_CHECK_EQUAL(c.success, 2);
    BOOST_CHECK_EQUAL(c.finite, 2);
    BOOST_CHECK_EQUAL(c.real, 2);
    BOOST_CHECK_EQUAL(c.singular, 0);
    for (auto const& path : result.Paths())
        if (path.Metadata().endgame.success_code == SuccessCode::Success)
            BOOST_CHECK_EQUAL(path.Metadata().solution.multiplicity, 1);
}


// b2#536: a path has a cycle number exactly when its endgame succeeded, and it is at least 1.  A
// double root at (1, 1), a simple one at (-2, -1/2), and three paths to infinity, so that both
// kinds of path occur.
void CheckCycleNumbersExactlyWhereTheEndgameSucceeded(bertini::algorithm::Endgame which_endgame)
{
    using namespace bertini;
    SetGlobalSeed(7);
    System sys;
    auto x = Variable::Make("x");
    auto y = Variable::Make("y");
    sys.AddVariableGroup(VariableGroup{x, y});
    sys.AddFunction(pow(x - 1, 2) * (x + 2));
    sys.AddFunction(x * y - 1);

    auto zd = algorithm::ZeroDimSolver<TrackerT, decltype(sys)>(sys);
    testing::SelectTheEndgame(zd, which_endgame);
    zd.DefaultSetup();
    auto const result = zd.Solve();

    int with = 0, without = 0;
    for (auto const& path : result.Paths())
    {
        auto const& m = path.Metadata();
        bool const succeeded = m.endgame.success_code == SuccessCode::Success;
        BOOST_CHECK_MESSAGE(m.endgame.cycle_number.has_value() == succeeded,
            "path " << m.path_index << " ended " << m.endgame.success_code << " and "
            << (m.endgame.cycle_number ? "has" : "has no") << " cycle number");
        if (m.endgame.cycle_number)
        {
            BOOST_CHECK_GE(*m.endgame.cycle_number, 1u);
            ++with;
        }
        else
            ++without;
    }
    BOOST_CHECK_GT(with, 0);
    BOOST_CHECK_GT(without, 0);
}

BOOST_AUTO_TEST_CASE(a_path_has_a_cycle_number_exactly_when_its_cauchy_endgame_succeeded)
{
    CheckCycleNumbersExactlyWhereTheEndgameSucceeded(bertini::algorithm::Endgame::Cauchy);
}

BOOST_AUTO_TEST_CASE(a_path_has_a_cycle_number_exactly_when_its_power_series_endgame_succeeded)
{
    CheckCycleNumbersExactlyWhereTheEndgameSucceeded(bertini::algorithm::Endgame::PowerSeries);
}


// x^2 + 1 -> roots +/-i: two finite, NON-real, nonsingular solutions.
BOOST_AUTO_TEST_CASE(finite_complex_not_real)
{
    using namespace bertini;
    System sys;
    auto x = Variable::Make("x");
    sys.AddVariableGroup(VariableGroup{x});
    sys.AddFunction(x*x + 1);

    auto zd = bertini::algorithm::ZeroDimSolver<TrackerT, decltype(sys)>(sys);
    bertini::testing::SelectTheEndgame(zd, bertini::algorithm::Endgame::Cauchy);
    zd.DefaultSetup();
    auto const result = zd.Solve();

    auto c = Tally(result.Paths());
    BOOST_CHECK_EQUAL(c.success, 2);
    BOOST_CHECK_EQUAL(c.finite, 2);
    BOOST_CHECK_EQUAL(c.real, 0);     // +/- i are not real
    BOOST_CHECK_EQUAL(c.singular, 0);
}


// x^2 = 0 -> a double root at 0: singular (multiplicity 2, and ill-conditioned), finite, real.
BOOST_AUTO_TEST_CASE(singular_double_root)
{
    using namespace bertini;
    System sys;
    auto x = Variable::Make("x");
    sys.AddVariableGroup(VariableGroup{x});
    sys.AddFunction(x*x);

    auto zd = bertini::algorithm::ZeroDimSolver<TrackerT, decltype(sys)>(sys);
    bertini::testing::SelectTheEndgame(zd, bertini::algorithm::Endgame::Cauchy);
    zd.DefaultSetup();
    auto const result = zd.Solve();

    auto c = Tally(result.Paths());
    BOOST_CHECK(c.success >= 1);                 // the endgame should reach the singular endpoint
    BOOST_CHECK_EQUAL(c.singular, c.success);    // every successful endpoint here is singular
    BOOST_CHECK_EQUAL(c.finite, c.success);      // ... and finite (at 0)
    if (c.success == 2)                          // both paths clustered -> multiplicity 2
        for (auto const& path : result.Paths())
            if (path.Metadata().endgame.success_code == SuccessCode::Success)
                BOOST_CHECK_EQUAL(path.Metadata().solution.multiplicity, 2);
}


// endpoint_finite_threshold is actually applied: lower it below the solutions' norm and the
// finite roots get classified as at infinity.
BOOST_AUTO_TEST_CASE(endpoint_finite_threshold_is_applied)
{
    using namespace bertini;
    System sys;
    auto x = Variable::Make("x");
    sys.AddVariableGroup(VariableGroup{x});
    sys.AddFunction(x*x - 1);                    // roots +/-1, infinity norm 1

    auto zd = bertini::algorithm::ZeroDimSolver<TrackerT, decltype(sys)>(sys);
    bertini::testing::SelectTheEndgame(zd, bertini::algorithm::Endgame::Cauchy);
    zd.DefaultSetup();
    auto pp = zd.Get<PostProcessing>();
    pp.endpoint_finite_threshold = 0.5;          // 1 > 0.5 -> "at infinity"
    zd.Set(pp);
    auto const result = zd.Solve();

    auto c = Tally(result.Paths());
    BOOST_CHECK_EQUAL(c.success, 2);
    BOOST_CHECK_EQUAL(c.finite, 0);              // the lowered threshold reclassifies both as infinite
}


// condition_number_threshold is actually applied: lower it below the (well-conditioned) roots'
// condition number and they get classified as singular.
BOOST_AUTO_TEST_CASE(condition_number_threshold_is_applied)
{
    using namespace bertini;
    System sys;
    auto x = Variable::Make("x");
    sys.AddVariableGroup(VariableGroup{x});
    sys.AddFunction(x*x - 1);                    // simple, well-conditioned roots

    auto zd = bertini::algorithm::ZeroDimSolver<TrackerT, decltype(sys)>(sys);
    bertini::testing::SelectTheEndgame(zd, bertini::algorithm::Endgame::Cauchy);
    zd.DefaultSetup();
    auto pp = zd.Get<PostProcessing>();
    pp.condition_number_threshold = 1e-3;        // any condition number exceeds this
    zd.Set(pp);
    auto const result = zd.Solve();

    auto c = Tally(result.Paths());
    BOOST_CHECK_EQUAL(c.success, 2);
    BOOST_CHECK_EQUAL(c.singular, 2);            // reclassified singular purely by the lowered threshold
}


// REGRESSION: endpoints landing ON a positive-dimensional component must classify singular.
// Their Jacobian is provably rank-deficient (spectral condition number effectively infinite),
// but the tracker's RUNNING condition estimate -- which used to be what ClassifySingular
// compared against the threshold -- can report such endpoints as well-conditioned (~1e3),
// silently classifying them nonsingular.  The metadata condition number is now the
// spectral-norm value of the target Jacobian AT the endpoint.
//
// V(s*y, s*z, x+2y+3z-5) with s = x^2+y^2+z^2-1: V(F) = the line {y=z=0} union the sphere
// {s=0}; cut by the plane, the square system has ONE isolated nonsingular solution (5,0,0)
// plus a whole conic (sphere ∩ plane) of non-isolated solutions that paths land on.
BOOST_AUTO_TEST_CASE(endpoint_on_positive_dimensional_component_is_singular)
{
    using namespace bertini;
    System sys;
    auto x = Variable::Make("x"), y = Variable::Make("y"), z = Variable::Make("z");
    sys.AddVariableGroup(VariableGroup{x, y, z});
    auto s = x*x + y*y + z*z - 1;
    sys.AddFunction(s*y);
    sys.AddFunction(s*z);
    sys.AddFunction(x + 2*y + 3*z - 5);          // misses the sphere ∩ line points

    auto zd = bertini::algorithm::ZeroDimSolver<TrackerT, decltype(sys)>(sys);
    bertini::testing::SelectTheEndgame(zd, bertini::algorithm::Endgame::Cauchy);
    zd.DefaultSetup();
    auto const result = zd.Solve();

    unsigned on_sphere = 0, isolated = 0;
    for (auto const& path : result.Paths())
    {
        auto const& m = path.Metadata();
        if (m.endgame.success_code != SuccessCode::Success || !m.endpoint.is_finite)
            continue;
        const auto p = path.Endpoint();
        const double sphere_residual =
            abs(p(0)*p(0) + p(1)*p(1) + p(2)*p(2) - 1.0);

        if (sphere_residual < 1e-5)
        {
            // on the sphere: a non-isolated endpoint.  It must be singular, and singular BY
            // CONDITION NUMBER (not merely by path multiplicity) -- the spectral condition
            // number of a rank-deficient Jacobian exceeds any sane threshold.
            ++on_sphere;
            BOOST_CHECK(m.solution.is_singular);
            BOOST_CHECK_GT(m.endgame.condition_number_internal_coords, 1e8);
        }
        else if (abs(p(0) - 5.0) < 1e-6 && abs(p(1)) < 1e-6 && abs(p(2)) < 1e-6)
        {
            // the line ∩ plane point: genuinely isolated and well-conditioned.
            ++isolated;
            BOOST_CHECK(!m.solution.is_singular);
            BOOST_CHECK_LT(m.endgame.condition_number_internal_coords, 1e8);
        }
    }
    BOOST_CHECK_GE(on_sphere, 1u);               // the junk paths must actually be exercised
    BOOST_CHECK_EQUAL(isolated, 1u);
}


// the PostProcessing config round-trips through Get/Set.
BOOST_AUTO_TEST_CASE(postprocessing_config_roundtrip)
{
    using namespace bertini;
    System sys;
    auto x = Variable::Make("x");
    sys.AddVariableGroup(VariableGroup{x});
    sys.AddFunction(x*x - 1);

    auto zd = bertini::algorithm::ZeroDimSolver<TrackerT, decltype(sys)>(sys);
    bertini::testing::SelectTheEndgame(zd, bertini::algorithm::Endgame::Cauchy);
    zd.DefaultSetup();

    auto pp = zd.Get<PostProcessing>();
    pp.endpoint_finite_threshold       = 12345.0;
    pp.same_point_tolerance_multiplier = 7.0;
    pp.condition_number_threshold      = 99.0;
    pp.real_threshold                  = 1e-3;
    zd.Set(pp);

    auto pp2 = zd.Get<PostProcessing>();
    BOOST_CHECK_CLOSE(pp2.endpoint_finite_threshold,       12345.0, 1e-10);
    BOOST_CHECK_CLOSE(pp2.same_point_tolerance_multiplier, 7.0,     1e-10);
    BOOST_CHECK_CLOSE(pp2.condition_number_threshold,      99.0,    1e-10);
    BOOST_CHECK_CLOSE(pp2.real_threshold,                  1e-3,    1e-10);
}


// the PostProcessing defaults match Bertini 1 (guards against the inverted endpoint-finite default
// that used to ship, 1e-5 instead of 1e5).
BOOST_AUTO_TEST_CASE(postprocessing_config_defaults_match_bertini1)
{
    bertini::algorithm::PostProcessingConfig pp;
    BOOST_CHECK_CLOSE(pp.endpoint_finite_threshold,       1e5,  1e-8);
    BOOST_CHECK_CLOSE(pp.same_point_tolerance_multiplier, 10.0, 1e-8);
    BOOST_CHECK_CLOSE(pp.condition_number_threshold,      1e8,  1e-8);
    BOOST_CHECK_CLOSE(pp.real_threshold,                  1e-8, 1e-8);
}


// Observe a whole zero-dim solve: AlgorithmStarted once, a PathStarted/PathComplete
// pair per path, AlgorithmComplete once.  The observer attaches to the ZeroDim itself
// (the AnyZeroDim emitter), not to the tracker.

struct ZeroDimLifecycleCounter : public bertini::Observer<bertini::algorithm::AnyZeroDim>
{
    int started = 0, completed = 0, path_begin = 0, path_end = 0;

    bertini::ObserveResult Observe(bertini::AnyEvent const& e) override
    {
        using namespace bertini::algorithm;
        if (dynamic_cast<const AlgorithmStarted<AnyZeroDim>*>(&e))        ++started;
        else if (dynamic_cast<const AlgorithmComplete<AnyZeroDim>*>(&e))  ++completed;
        else if (dynamic_cast<const PathStarted<AnyZeroDim>*>(&e))      ++path_begin;
        else if (dynamic_cast<const PathComplete<AnyZeroDim>*>(&e))       ++path_end;
        return bertini::ObserveResult::KeepObserving;
    }
};


BOOST_AUTO_TEST_CASE(zerodim_emits_lifecycle_events)
{
    using namespace bertini;
    using namespace tracking;

    auto sys = system::Precon::GriewankOsborn();
    auto zd = bertini::algorithm::ZeroDimSolver<TrackerT,
                                 decltype(sys)>(sys);
    bertini::testing::SelectTheEndgame(zd, bertini::algorithm::Endgame::Cauchy);
    zd.DefaultSetup();

    ZeroDimLifecycleCounter counter;
    zd.AddObserver(counter);   // attaches to the ZeroDim (accepts an AnyZeroDim observer)

    zd.Solve();

    BOOST_CHECK_EQUAL(counter.started,   1);
    BOOST_CHECK_EQUAL(counter.completed, 1);
    BOOST_CHECK_GT(counter.path_begin, 0);
    BOOST_CHECK_EQUAL(counter.path_begin, counter.path_end);  // every path that began also completed
}


BOOST_AUTO_TEST_CASE(an_algorithm_is_observable_through_its_type_erased_base)
{
    using namespace bertini;
    using namespace tracking;

    auto sys = system::Precon::GriewankOsborn();
    auto zd = bertini::algorithm::ZeroDimSolver<TrackerT,
                                 decltype(sys)>(sys);
    bertini::testing::SelectTheEndgame(zd, bertini::algorithm::Endgame::Cauchy);
    zd.DefaultSetup();

    // being watchable is a property of being an algorithm: a caller holding nothing but
    // AnyAlgorithm can attach, without knowing which algorithm it has or how it is templated
    algorithm::AnyAlgorithm& any = zd;

    ZeroDimLifecycleCounter counter;
    any.AddObserver(counter);

    any.Run();

    BOOST_CHECK_EQUAL(counter.started,   1);
    BOOST_CHECK_EQUAL(counter.completed, 1);
    BOOST_CHECK_GT(counter.path_begin, 0);

    // and one observer list, not two: removing through the base detaches what the base attached
    any.RemoveObserver(counter);
    any.Run();
    BOOST_CHECK_EQUAL(counter.started, 1);
}


BOOST_AUTO_TEST_CASE(a_completed_path_reports_how_it_ended)
{
    using namespace bertini;
    using namespace tracking;

    struct OutcomeCollector : public bertini::AnyObserver
    {
        std::map<std::size_t, SuccessCode> outcomes;

        bertini::ObserveResult Observe(bertini::AnyEvent const& e) override
        {
            using namespace bertini::algorithm;
            if (auto const* done = dynamic_cast<const PathComplete<AnyZeroDim>*>(&e))
                outcomes[done->PathIndex()] = done->Outcome();
            return bertini::ObserveResult::KeepObserving;
        }
    };

    auto sys = system::Precon::GriewankOsborn();
    auto zd = bertini::algorithm::ZeroDimSolver<TrackerT,
                                 decltype(sys)>(sys);
    bertini::testing::SelectTheEndgame(zd, bertini::algorithm::Endgame::Cauchy);
    zd.DefaultSetup();

    OutcomeCollector collector;
    zd.AddObserver(collector);
    auto const result = zd.Solve();
    zd.RemoveObserver(collector);

    BOOST_CHECK_EQUAL(collector.outcomes.size(), result.Paths().size());

    // what the event said, as each path finished, is what the solver recorded for it -- a
    // watcher can tally outcomes live instead of reading metadata a worker is still writing.
    // Not every path of this system succeeds; that it ends SOMEWHERE definite is the point.
    for (auto const& [index, said] : collector.outcomes)
    {
        auto const& recorded = result.Paths()[index].Metadata();
        auto const wrote = recorded.pre_endgame.success_code == SuccessCode::Success
                         ? recorded.endgame.success_code
                         : recorded.pre_endgame.success_code;
        BOOST_CHECK(said == wrote);
        BOOST_CHECK(said != SuccessCode::NeverStarted);
    }
}


BOOST_AUTO_TEST_CASE(zerodim_rejects_a_tracker_observer)
{
    using namespace bertini;
    using namespace tracking;

    auto sys = system::Precon::GriewankOsborn();
    auto zd = bertini::algorithm::ZeroDimSolver<TrackerT,
                                 decltype(sys)>(sys);
    bertini::testing::SelectTheEndgame(zd, bertini::algorithm::Endgame::Cauchy);

    // a tracker observer is for a tracker, not the ZeroDim -> rejected
    GoryDetailLogger<TrackerT> tracker_observer;
    BOOST_CHECK_THROW(zd.AddObserver(tracker_observer), bertini::IncompatibleObserver);
}


// --- ZeroDimSolver feasibility + square-up behaviors (the new in-scope features) ----------------

// A pleasant SQUARE system solves directly, with no randomization.
BOOST_AUTO_TEST_CASE(square_system_solves_without_randomization)
{
    using namespace bertini;
    using namespace tracking;

    auto x = Variable::Make("x");
    auto y = Variable::Make("y");
    System sys;
    sys.AddVariableGroup(VariableGroup{x, y});
    sys.AddFunction(x*x + y*y - 1);   // unit circle
    sys.AddFunction(x - y);           // meets the line x = y in two points

    auto zd = bertini::algorithm::ZeroDimSolver<AMPTracker, System>(sys);
    bertini::testing::SelectTheEndgame(zd, bertini::algorithm::Endgame::Cauchy);
    BOOST_CHECK(!zd.WasRandomized());
    auto const result = zd.Solve();
    BOOST_CHECK_EQUAL(NumPathsThatEndedAtASolution(result), 2u);
}

// An OVER-determined system is squared up by randomization, and the extraneous solutions the
// squaring introduces are filtered out -- finite_solutions returns only the genuine roots.
BOOST_AUTO_TEST_CASE(overdetermined_system_is_squared_and_filtered)
{
    using namespace bertini;
    using namespace tracking;

    auto x = Variable::Make("x");
    auto y = Variable::Make("y");
    System sys;
    sys.AddVariableGroup(VariableGroup{x, y});
    sys.AddFunction(x*x + y*y - 2);   // three equations, two variables -> over-determined
    sys.AddFunction(x - y);
    sys.AddFunction(x*y - 1);
    // the only common (genuine) solutions are (1,1) and (-1,-1).

    auto zd = bertini::algorithm::ZeroDimSolver<AMPTracker, System>(sys);
    bertini::testing::SelectTheEndgame(zd, bertini::algorithm::Endgame::Cauchy);
    BOOST_CHECK(zd.WasRandomized());
    auto const result = zd.Solve();

    // the randomized (square) system had MORE endpoints than genuine solutions ...
    BOOST_CHECK_GT(result.NumPaths(), 2u);
    // ... but after filtering against the original system, exactly the two genuine roots remain.
    BOOST_CHECK_EQUAL(NumPathsThatEndedAtASolution(result), 2u);
    bool has_pp = false, has_nn = false;
    for (auto const& path : result.Paths())
    {
        if (!path.EndedAtASolution())
            continue;
        auto const p = path.Endpoint();
        auto a = complex_dbl(p(0)), b = complex_dbl(p(1));
        if (std::abs(a - complex_dbl(1))  < 1e-6 && std::abs(b - complex_dbl(1))  < 1e-6) has_pp = true;
        if (std::abs(a - complex_dbl(-1)) < 1e-6 && std::abs(b - complex_dbl(-1)) < 1e-6) has_nn = true;
    }
    BOOST_CHECK(has_pp);
    BOOST_CHECK(has_nn);

    // the filtered-out points are flagged is_nonsolution (not is_finite=false) and surfaced by
    // Paths().Nonsolutions(); they stay geometrically finite.  How many of the squaring's extra roots land
    // finite vs. diverge is RNG-dependent, so assert the ROBUST invariants, not an exact count:
    unsigned num_nonsol = 0;
    for (auto const& path : result.Paths())
        if (path.Metadata().endpoint.is_nonsolution) { ++num_nonsol; BOOST_CHECK(path.Metadata().endpoint.is_finite); }   // a nonsolution is finite
    BOOST_CHECK_EQUAL(num_nonsol, result.Paths().Nonsolutions().size());
    BOOST_CHECK_EQUAL(result.Report().num_nonsolutions, num_nonsol);
    // every path ended at a genuine finite solution or at a finite nonsolution, or it did not end
    // at a finite point (at infinity, or failed): the counts partition the paths.
    BOOST_CHECK_EQUAL(NumPathsThatEndedAtASolution(result) + result.Paths().Nonsolutions().size()
                          + result.Paths().Infinite().size() + result.Paths().Failed().size(),
                      result.NumPaths());
}

// An UNDER-determined system has a positive-dimensional solution set, so ZeroDimSolver refuses it
// at construction with a helpful error (ConsistencyCheck).
BOOST_AUTO_TEST_CASE(underdetermined_system_raises)
{
    using namespace bertini;
    using namespace tracking;

    auto x = Variable::Make("x");
    auto y = Variable::Make("y");
    System sys;
    sys.AddVariableGroup(VariableGroup{x, y});
    sys.AddFunction(x*x + y*y - 1);   // one equation, two variables -> under-determined

    BOOST_CHECK_THROW(
        (algorithm::ZeroDimSolver<TrackerT, System>(sys)),
        std::runtime_error);
}

// A system that is SQUARE by equation count but whose variety is still positive-dimensional (here a
// repeated equation) is rejected by the generic-point Jacobian rank check.
BOOST_AUTO_TEST_CASE(positive_dimensional_square_system_raises)
{
    using namespace bertini;
    using namespace tracking;

    auto x = Variable::Make("x");
    auto y = Variable::Make("y");
    System sys;
    sys.AddVariableGroup(VariableGroup{x, y});
    sys.AddFunction(x*y);   // two copies: square count (2 eqns, 2 vars) but {xy = 0} is a curve
    sys.AddFunction(x*y);

    BOOST_CHECK_THROW(
        (algorithm::ZeroDimSolver<TrackerT, System>(sys)),
        std::runtime_error);
}


// b2#403, end to end: a declaration made on the system the caller wrote survives the solver's own
// preparation -- clone, homogenize, patch, and the homotopy built from all of it -- and governs
// both the tracker's truncation and the final classification.
//
// {x^2 - 1, v - 100} has solutions (+/-1, 100), and the thresholds are lowered to 10 so that v
// exceeds them.  Lowering the threshold rather than raising the coordinate is deliberate: a
// coordinate far out in USER space is a point near the hyperplane at infinity in the patch the
// solver tracks in, so a genuinely enormous v makes the path hard to track and the test would be
// measuring numerical difficulty rather than the question it is asking.  At v = 100 the tracking
// is easy and the only thing standing between the run and two finite real roots is the verdict.
BOOST_AUTO_TEST_CASE(an_auxiliary_coordinate_is_not_evidence_that_a_solution_ran_off_to_infinity)
{
    auto solve_it = [](bool v_is_auxiliary) {
        auto x = bertini::node::Variable::Make("x");
        auto v = bertini::node::Variable::Make("v");
        bertini::System sys;
        sys.AddVariableGroup(bertini::VariableGroup{x, v});
        sys.AddFunction(x*x - 1);
        sys.AddFunction(v - bertini::node::Rational::Make(100, 1, 0, 1));
        if (v_is_auxiliary)
            sys.SetAuxiliaryCoordinates({1});

        auto zd = bertini::algorithm::ZeroDimSolver<TrackerT, bertini::System>(sys);
        bertini::testing::SelectTheEndgame(zd, bertini::algorithm::Endgame::Cauchy);

        zd.DefaultSetup();

        // the truncation threshold is the solver's setting, given after DefaultSetup
        auto tracker_config = zd.template Get<bertini::tracking::TrackerConfig>();
        tracker_config.path_truncation_threshold = 10;
        zd.template Set<bertini::tracking::TrackerConfig>(tracker_config);

        auto post = zd.template Get<PostProcessing>();
        post.endpoint_finite_threshold = 10;
        zd.template Set<PostProcessing>(post);

        BOOST_REQUIRE_EQUAL(zd.template Get<bertini::tracking::TrackerConfig>().path_truncation_threshold, 10);
        auto const result = zd.Solve();
        return Tally(result.Paths());
    };

    auto const plain = solve_it(false);
    BOOST_CHECK_EQUAL(plain.finite, 0);

    auto const with_aux = solve_it(true);
    BOOST_CHECK_EQUAL(with_aux.success, 2);
    BOOST_CHECK_EQUAL(with_aux.finite, 2);
    BOOST_CHECK_EQUAL(with_aux.real, 2);
}




namespace {
// Katsura-n: n+1 unknowns u_0..u_n, with u_{-k} = u_k and u_k = 0 for k > n.  Its roots are
// nonsingular and of moderate size: a well-conditioned polynomial system.
bertini::System Katsura(int n)
{
    using namespace bertini;
    std::vector<std::shared_ptr<node::Variable>> u;
    VariableGroup group;
    for (int k = 0; k <= n; ++k)
    {
        u.push_back(node::Variable::Make("u" + std::to_string(k)));
        group.push_back(u.back());
    }
    auto U = [&](int k) -> std::shared_ptr<node::Node> {
        k = std::abs(k);
        if (k > n)
            return node::Integer::Make(0);
        return u[k];
    };

    System sys;
    std::shared_ptr<node::Node> sum = u[0] - node::Integer::Make(1);
    for (int k = 1; k <= n; ++k)
        sum = sum + 2*u[k];
    sys.AddFunction(sum);
    for (int m = 0; m < n; ++m)
    {
        std::shared_ptr<node::Node> f = -u[m];
        for (int i = -n; i <= n; ++i)
            if (std::abs(i) <= n && std::abs(m - i) <= n)
                f = f + U(i)*U(m - i);
        sys.AddFunction(f);
    }
    sys.AddVariableGroup(group);
    return sys;
}

// How many paths of a default solve of Katsura-n succeeded, and how many of those did their endgame
// in double precision from start to finish.
std::pair<unsigned, unsigned> SucceededAndInDouble(bertini::algorithm::Endgame which_endgame, int n, unsigned seed)
{
    using namespace bertini;
    using AMPTracker = tracking::AMPTracker;
    SetGlobalSeed(seed);
    algorithm::ZeroDimSolver<AMPTracker, System> zd(Katsura(n));
    testing::SelectTheEndgame(zd, which_endgame);
    zd.DefaultSetup();
    auto const result = zd.Solve();
    unsigned succeeded = 0, in_double = 0;
    for (auto const& path : result.Paths())
    {
        auto const& m = path.Metadata();
        if (m.endgame.success_code != SuccessCode::Success)
            continue;
        ++succeeded;
        if (m.MaxPrecisionUsed() == DoublePrecision())
            ++in_double;
    }
    return {succeeded, in_double};
}
}


/**
A well-conditioned polynomial solve does its endgames in double precision (b2#580, b2#617).

Its sample refinements used to ask AMP criterion C whether double could carry Newton to the sample
tolerance, about 1e-13; with C's safety digits the answer was no at condition numbers as low as 25,
before a second step, though Newton in double gets there.  So a path stayed in double only if its
samples happened to arrive already that accurate, and on Katsura-8 more than half did their endgames
in multiple precision.  A refinement now runs Newton and lets convergence decide.
*/
BOOST_AUTO_TEST_CASE(a_well_conditioned_solve_does_its_endgames_in_double)
{
    using namespace bertini;
    for (unsigned seed : {1u, 7u})
    {
        BOOST_TEST_CONTEXT("seed " << seed)
        {
            auto const ps = SucceededAndInDouble(algorithm::Endgame::PowerSeries, 5, seed);
            BOOST_CHECK_EQUAL(ps.first, 32u);
            BOOST_CHECK_EQUAL(ps.second, ps.first);

            auto const cauchy = SucceededAndInDouble(algorithm::Endgame::Cauchy, 5, seed);
            BOOST_CHECK_EQUAL(cauchy.first, 32u);
            BOOST_CHECK_EQUAL(cauchy.second, cauchy.first);
        }
    }
}


/**
A final tolerance finer than double resolves raises the endgame's precision, and is met (b2#617).

Raising precision for the final tolerance rests on a sample refinement that does not reach it: with
refinement measured rather than predicted, a tolerance that double cannot reach must still fail to
converge there, and send the endgame to more digits.  A refinement target set by the precision alone
(Bertini 1's, 10^-(P-4)) would never fail, and a Cauchy solve asked for 1e-20 stayed in double and
lost every path.
*/
BOOST_AUTO_TEST_CASE(a_final_tolerance_beyond_double_raises_the_endgames_precision)
{
    using namespace bertini;
    using AMPTracker = tracking::AMPTracker;

    auto check = [](auto& zd) {
        auto eg = zd.template Get<endgame::EndgameConfig>();
        eg.final_tolerance = 1e-20;
        zd.Set(eg);
        auto const result = zd.Solve();
        unsigned succeeded = 0;
        for (auto const& path : result.Paths())
        {
            auto const& m = path.Metadata();
            if (m.endgame.success_code != SuccessCode::Success)
                continue;
            ++succeeded;
            BOOST_CHECK_GT(m.MaxPrecisionUsed(), DoublePrecision());
            // the roots of x^3 = 2, y^2 = 3x, to 20 digits: relative residuals
            auto const point = path.Endpoint();
            complex_mp const px(point(0)), py(point(1));
            BOOST_CHECK_LE(static_cast<double>(abs(px*px*px/2 - 1)), 1e-19);
            BOOST_CHECK_LE(static_cast<double>(abs(py*py/(3*px) - 1)), 1e-19);
        }
        BOOST_CHECK_EQUAL(succeeded, 6u);
    };

    auto x = node::Variable::Make("x");
    auto y = node::Variable::Make("y");
    System sys;
    sys.AddFunction(pow(x,3) - 2);
    sys.AddFunction(pow(y,2) - 3*x);
    sys.AddVariableGroup(VariableGroup{x, y});

    SetGlobalSeed(3);
    algorithm::ZeroDimSolver<AMPTracker, System> ps(sys);
    ps.DefaultSetup();
    BOOST_TEST_CONTEXT("power series") { check(ps); }

    SetGlobalSeed(3);
    algorithm::ZeroDimSolver<AMPTracker, System> cauchy(sys);
    testing::SelectTheEndgame(cauchy, algorithm::Endgame::Cauchy);
    cauchy.DefaultSetup();
    BOOST_TEST_CONTEXT("Cauchy") { check(cauchy); }
}

BOOST_AUTO_TEST_SUITE_END()


// What a solve computes is returned by Solve(), and the solver keeps none of it.
BOOST_AUTO_TEST_SUITE(zero_dim_results_leave_the_solver, * boost::unit_test::label("ambient_threads"))

using TrackerT = bertini::tracking::DoublePrecisionTracker;
using SolverT = bertini::algorithm::ZeroDimSolver<TrackerT, bertini::System>;

BOOST_AUTO_TEST_CASE(a_solver_has_no_partial_result_before_a_solve_and_after_one_that_returned)
{
    auto sys = bertini::system::Precon::GriewankOsborn();
    SolverT zd(sys);
    bertini::testing::SelectTheEndgame(zd, bertini::algorithm::Endgame::Cauchy);
    zd.DefaultSetup();

    BOOST_CHECK(!zd.HasPartialResult());
    BOOST_CHECK_THROW(zd.PartialResult(), bertini::InvalidOperation);

    auto const result = zd.Solve();
    BOOST_CHECK_GT(result.NumPaths(), 0u);
    BOOST_CHECK(!zd.HasPartialResult());
    BOOST_CHECK_THROW(zd.PartialResult(), bertini::InvalidOperation);
}


BOOST_AUTO_TEST_CASE(a_result_outlives_its_solver)
{
    // the endpoint of the first path that ended at a solution
    auto const first_endpoint_at_a_solution = [](SolverT::ResultT const& result_zd)
    {
        for (auto const& path : result_zd.Paths())
            if (path.EndedAtASolution())
                return path.Endpoint();
        return bertini::Vec<bertini::complex_dbl>();
    };

    std::optional<SolverT::ResultT> result;
    std::size_t num_finite = 0;
    bertini::Vec<bertini::complex_dbl> first_point;
    {
        auto sys = bertini::system::Precon::GriewankOsborn();
        SolverT zd(sys);
        bertini::testing::SelectTheEndgame(zd, bertini::algorithm::Endgame::Cauchy);
        zd.DefaultSetup();
        result.emplace(zd.Solve());
        num_finite = NumPathsThatEndedAtASolution(*result);
        first_point = first_endpoint_at_a_solution(*result);
    }   // the solver and the system it solved are gone

    BOOST_REQUIRE_GT(num_finite, 0u);
    BOOST_CHECK_EQUAL(NumPathsThatEndedAtASolution(*result), num_finite);
    BOOST_CHECK(first_endpoint_at_a_solution(*result) == first_point);
    BOOST_CHECK_EQUAL(result->Paths().size(), result->NumPaths());
    BOOST_CHECK_EQUAL(result->Report().num_finite_endpoints, num_finite);
    BOOST_CHECK_NO_THROW(result->Paths()[0].Metadata());
}


BOOST_AUTO_TEST_CASE(two_solves_on_one_solver_give_results_that_do_not_affect_each_other)
{
    auto sys = bertini::system::Precon::GriewankOsborn();
    SolverT zd(sys);
    bertini::testing::SelectTheEndgame(zd, bertini::algorithm::Endgame::Cauchy);
    zd.DefaultSetup();

    auto const first = zd.Solve();
    BOOST_REQUIRE_GT(first.NumPaths(), 1u);
    std::vector<bertini::Vec<bertini::complex_dbl>> first_endpoints;   // copies, to compare with later
    for (auto const& path : first.Paths())
        first_endpoints.push_back(path.EndpointInternalCoordinates());
    BOOST_CHECK(!first.WasStoppedEarly());
    BOOST_CHECK_EQUAL(first.NumPathsNeverStarted(), 0u);

    zd.SetPathsToTrack({0});    // the second solve tracks one path and leaves the rest
    auto const second = zd.Solve();

    BOOST_CHECK(second.Paths()[0].Metadata().pre_endgame.success_code == bertini::SuccessCode::Success);
    BOOST_CHECK(second.Paths()[1].Metadata().pre_endgame.success_code == bertini::SuccessCode::NotSelected);
    BOOST_CHECK_EQUAL(second.Paths()[1].EndpointInternalCoordinates().size(), 0);

    // the first, read after the second has run, is as it was returned
    BOOST_CHECK(!first.WasStoppedEarly());
    BOOST_CHECK_EQUAL(first.NumPathsNeverStarted(), 0u);
    BOOST_CHECK(first.Paths()[1].Metadata().pre_endgame.success_code != bertini::SuccessCode::NotSelected);
    BOOST_REQUIRE_EQUAL(first.Paths().size(), first_endpoints.size());
    for (std::size_t i = 0; i < first_endpoints.size(); ++i)
        BOOST_CHECK(first.Paths()[i].EndpointInternalCoordinates() == first_endpoints[i]);
}


BOOST_AUTO_TEST_CASE(run_through_the_type_erased_base_returns_a_result_that_says_what_the_typed_one_does)
{
    auto sys = bertini::system::Precon::GriewankOsborn();
    SolverT zd(sys);
    bertini::testing::SelectTheEndgame(zd, bertini::algorithm::Endgame::Cauchy);
    zd.DefaultSetup();

    auto const typed = zd.Solve();

    bertini::algorithm::AnyZeroDim& any = zd;
    auto const erased = any.Run();
    BOOST_REQUIRE(erased);
    auto const* as_zero_dim = dynamic_cast<bertini::algorithm::AnyZeroDimResult const*>(erased.get());
    BOOST_REQUIRE(as_zero_dim);
    BOOST_CHECK_EQUAL(as_zero_dim->NumPaths(), typed.NumPaths());
    BOOST_CHECK_EQUAL(as_zero_dim->WasStoppedEarly(), typed.WasStoppedEarly());
    BOOST_CHECK(!as_zero_dim->WasRecorded());   // not recording

    // and the typed result is recovered from it
    BOOST_CHECK(dynamic_cast<SolverT::ResultT const*>(erased.get()) != nullptr);
}


struct CompletionResultCollector : public bertini::Observer<bertini::algorithm::AnyZeroDim>
{
    int completed = 0;                         ///< How many AlgorithmComplete events came.
    bool had_a_result = false;                 ///< Whether the last one carried a result.
    unsigned long long num_paths = 0;          ///< That result's path count.

    bertini::ObserveResult Observe(bertini::AnyEvent const& e) override
    {
        using namespace bertini::algorithm;
        if (auto const* done = dynamic_cast<AlgorithmComplete<AnyZeroDim> const*>(&e))
        {
            ++completed;
            auto const* result = dynamic_cast<AnyZeroDimResult const*>(done->Result());
            had_a_result = result != nullptr;
            if (result)
                num_paths = result->NumPaths();
        }
        return bertini::ObserveResult::KeepObserving;
    }
};

BOOST_AUTO_TEST_CASE(the_completion_event_carries_the_result)
{
    auto sys = bertini::system::Precon::GriewankOsborn();
    SolverT zd(sys);
    bertini::testing::SelectTheEndgame(zd, bertini::algorithm::Endgame::Cauchy);
    zd.DefaultSetup();

    CompletionResultCollector collector;
    zd.AddObserver(collector);
    auto const result = zd.Solve();
    zd.RemoveObserver(collector);

    BOOST_CHECK_EQUAL(collector.completed, 1);
    BOOST_REQUIRE(collector.had_a_result);
    BOOST_CHECK_EQUAL(collector.num_paths, result.NumPaths());
}


// {x y - 1, (x - 1)^2 (x + 1)} has two finite solutions, (1,1) of multiplicity 2 and (-1,-1), and its
// other paths end at infinity or fail.
BOOST_AUTO_TEST_CASE(a_path_and_the_solution_it_ended_at_name_each_other)
{
    using namespace bertini;

    auto x = node::Variable::Make("x");
    auto y = node::Variable::Make("y");
    System sys;
    sys.AddFunction(x*y - 1);
    sys.AddFunction(pow(x - 1, 2) * (x + 1));
    sys.AddVariableGroup(VariableGroup{x, y});

    SolverT zd(sys);
    bertini::testing::SelectTheEndgame(zd, bertini::algorithm::Endgame::Cauchy);
    zd.DefaultSetup();
    auto const result = zd.Solve();

    auto const solutions = result.Solutions();
    BOOST_REQUIRE_EQUAL(solutions.size(), 2u);

    std::size_t num_ended_at_a_solution = 0;
    bool some_path_did_not = false;
    for (auto const& path : result.Paths())
    {
        auto const& m = path.Metadata();
        bool const finite_solution = m.endgame.success_code == SuccessCode::Success
                                     && m.endpoint.is_finite && !m.endpoint.is_nonsolution;
        BOOST_CHECK_EQUAL(path.EndedAtASolution(), finite_solution);
        if (!path.EndedAtASolution())
        {
            some_path_did_not = true;
            continue;
        }
        ++num_ended_at_a_solution;
        auto const solution = path.Solution();
        BOOST_REQUIRE_LT(solution.Index(), solutions.size());

        // the path ended where its solution is
        BOOST_CHECK_SMALL(static_cast<double>((path.Endpoint() - solution.Point()).template lpNorm<Eigen::Infinity>()), 1e-5);

        // and the solution names the path back
        bool is_among_its_solutions_paths = false;
        for (auto const& other : solution.Paths())
            if (other.Index() == path.Index())
                is_among_its_solutions_paths = true;
        BOOST_CHECK(is_among_its_solutions_paths);
    }
    BOOST_CHECK(some_path_did_not);

    std::size_t num_named = 0;
    bool some_solution_is_multiple = false;
    for (auto const& solution : solutions)
    {
        auto const paths = solution.Paths();
        BOOST_REQUIRE(!paths.empty());
        num_named += paths.size();
        some_solution_is_multiple = some_solution_is_multiple || paths.size() > 1;

        BOOST_CHECK(paths.front().Metadata().solution.is_solution_representative);
        BOOST_CHECK_EQUAL(static_cast<std::size_t>(paths.front().Metadata().solution.multiplicity), paths.size());
        for (std::size_t place = 2; place < paths.size(); ++place)
            BOOST_CHECK_LT(paths[place - 1].Index(), paths[place].Index());   // after the representative, in path order
        for (auto const& path : paths)
            BOOST_CHECK_EQUAL(path.Solution().Index(), solution.Index());
    }
    BOOST_CHECK(some_solution_is_multiple);
    BOOST_CHECK_EQUAL(num_named, num_ended_at_a_solution);
}

BOOST_AUTO_TEST_CASE(there_is_no_solution_or_path_past_the_last)
{
    auto sys = bertini::system::Precon::GriewankOsborn();
    SolverT zd(sys);
    bertini::testing::SelectTheEndgame(zd, bertini::algorithm::Endgame::Cauchy);
    zd.DefaultSetup();
    auto const result = zd.Solve();

    auto const num_solutions = result.Solutions().size();
    BOOST_CHECK_NO_THROW(result.Solutions()[num_solutions - 1].Paths());
    BOOST_CHECK_THROW(result.Solutions()[num_solutions], bertini::InvalidArgument);
    BOOST_CHECK_NO_THROW(result.Paths()[result.NumPaths() - 1].HowItEnded());
    BOOST_CHECK_THROW(result.Paths()[result.NumPaths()], bertini::InvalidArgument);
}


BOOST_AUTO_TEST_CASE(how_a_path_ended_is_read_from_its_endgame_code_and_its_endpoint)
{
    using bertini::SuccessCode;
    using bertini::algorithm::PathEnding;
    using MetadataT = bertini::algorithm::ZeroDimMetaData<bertini::complex_dbl>;

    auto ended = [](SuccessCode code, bool is_finite, bool is_nonsolution)
    {
        MetadataT m;
        m.endgame.success_code = code;
        m.endpoint.is_finite = is_finite;
        m.endpoint.is_nonsolution = is_nonsolution;
        return bertini::algorithm::HowPathEnded(m);
    };

    BOOST_CHECK(ended(SuccessCode::Success, true, false) == PathEnding::Solution);
    BOOST_CHECK(ended(SuccessCode::Success, true, true) == PathEnding::Nonsolution);
    BOOST_CHECK(ended(SuccessCode::Success, false, true) == PathEnding::Nonsolution);
    BOOST_CHECK(ended(SuccessCode::Success, false, false) == PathEnding::Infinite);
    BOOST_CHECK(ended(SuccessCode::GoingToInfinity, false, false) == PathEnding::Infinite);
    BOOST_CHECK(ended(SuccessCode::SecurityMaxNormReached, false, false) == PathEnding::Infinite);
    BOOST_CHECK(ended(SuccessCode::NotSelected, false, false) == PathEnding::NotSelected);
    BOOST_CHECK(ended(SuccessCode::NeverStarted, false, false) == PathEnding::Failed);
    BOOST_CHECK(ended(SuccessCode::ExternallyTerminated, false, false) == PathEnding::Failed);
    BOOST_CHECK(ended(SuccessCode::MaxNumStepsTaken, false, false) == PathEnding::Failed);
    BOOST_CHECK(ended(SuccessCode::CycleNumTooHigh, false, false) == PathEnding::Failed);
}


// {x y - 1, (x - 1)^2 (x + 1)} has paths that end at solutions and paths that end at infinity; a restricted
// solve of it also has paths that were not selected.
BOOST_AUTO_TEST_CASE(how_each_path_ended_agrees_with_the_report_and_with_the_solution_it_ended_at)
{
    using namespace bertini;
    using algorithm::PathEnding;

    auto x = node::Variable::Make("x");
    auto y = node::Variable::Make("y");
    System sys;
    sys.AddFunction(x*y - 1);
    sys.AddFunction(pow(x - 1, 2) * (x + 1));
    sys.AddVariableGroup(VariableGroup{x, y});

    SolverT zd(sys);
    bertini::testing::SelectTheEndgame(zd, bertini::algorithm::Endgame::Cauchy);
    zd.DefaultSetup();

    auto check = [](SolverT::ResultT const& result)
    {
        std::map<PathEnding, unsigned long long> count;
        for (auto const& path : result.Paths())
        {
            auto const ending = path.HowItEnded();
            ++count[ending];
            BOOST_CHECK(ending == algorithm::HowPathEnded(path.Metadata()));
            if (path.EndedAtASolution())
                BOOST_CHECK(ending == PathEnding::Solution);
        }

        auto const report = result.Report();
        BOOST_CHECK_EQUAL(count[PathEnding::Solution], report.num_finite_endpoints);
        BOOST_CHECK_EQUAL(count[PathEnding::Nonsolution], report.num_nonsolutions);
        BOOST_CHECK_EQUAL(count[PathEnding::Infinite], report.num_infinite);
        BOOST_CHECK_EQUAL(count[PathEnding::Failed], report.num_failed);
        BOOST_CHECK_EQUAL(count[PathEnding::NotSelected], report.num_paths_not_selected);
        return count;
    };

    auto const result = zd.Solve();
    auto const count = check(result);
    BOOST_CHECK_GT(count.at(PathEnding::Solution), 0u);
    BOOST_CHECK_GT(count.at(PathEnding::Infinite), 0u);

    zd.SetPathsToTrack({0});
    auto const restricted_result = zd.Solve();
    auto const restricted_count = check(restricted_result);
    BOOST_CHECK_EQUAL(restricted_count.at(PathEnding::NotSelected), restricted_result.NumPaths() - 1);
}

// The report's counts of solutions are counts of distinct solutions, as long as the collections of
// distinct solutions: a double root is one singular solution, though two paths end at it.
BOOST_AUTO_TEST_CASE(the_reports_solution_counts_are_counts_of_distinct_solutions)
{
    using namespace bertini;

    auto x = node::Variable::Make("x");
    auto y = node::Variable::Make("y");
    System sys;
    sys.AddFunction(x*y - 1);
    sys.AddFunction(pow(x - 1, 2) * (x + 1));
    sys.AddVariableGroup(VariableGroup{x, y});

    SolverT zd(sys);
    bertini::testing::SelectTheEndgame(zd, bertini::algorithm::Endgame::Cauchy);
    zd.DefaultSetup();
    auto const result = zd.Solve();
    auto const report = result.Report();

    BOOST_CHECK_EQUAL(report.num_finite_endpoints, 3u);   // x = 1 twice, x = -1 once
    BOOST_CHECK_EQUAL(report.num_finite_solutions, 2u);
    BOOST_CHECK_EQUAL(report.num_finite_solutions, result.Solutions().size());
    BOOST_CHECK_EQUAL(report.num_real,             result.Solutions().Real().size());
    BOOST_CHECK_EQUAL(report.num_singular,         result.Solutions().Singular().size());
    BOOST_CHECK_EQUAL(report.num_real,             2u);
    BOOST_CHECK_EQUAL(report.num_singular,         1u);   // the double root, once
}

BOOST_AUTO_TEST_SUITE_END()


// A HomotopySolver is made from its homotopy and target and keeps them; each solve is given its
// start points, so one solver serves many solves.
BOOST_AUTO_TEST_SUITE(one_homotopy_solver_serves_many_solves, * boost::unit_test::label("ambient_threads"))

using TrackerT = bertini::tracking::AMPTracker;
using SolverT = bertini::algorithm::HomotopySolver<TrackerT, bertini::System>;
using StartPointsT = bertini::SampCont<bertini::complex_mp>;

// H(x,t) = x^2 - (9 - 5 t): its solutions at t = 1 are +2 and -2, and at t = 0 they are +3 and -3.
struct SquareRootOfNineFromFour
{
    bertini::System homotopy;   ///< x^2 - (9 - 5 t), with path variable t
    bertini::System target;     ///< x^2 - 9
    bertini::System start;      ///< x^2 - 4

    SquareRootOfNineFromFour()
    {
        auto x = bertini::node::Variable::Make("x");
        auto t = bertini::node::Variable::Make("t");
        homotopy.AddVariableGroup(bertini::VariableGroup{x});
        homotopy.AddFunction(x*x - (9 - 5*t));
        homotopy.AddPathVariable(t);
        target.AddVariableGroup(bertini::VariableGroup{x});
        target.AddFunction(x*x - 9);
        start.AddVariableGroup(bertini::VariableGroup{x});
        start.AddFunction(x*x - 4);
    }

    static StartPointsT StartPoints(std::vector<int> const& values)
    {
        StartPointsT points;
        for (auto const value : values)
            points.push_back(bertini::Vec<bertini::complex_mp>::Constant(1, bertini::complex_mp(value)));
        return points;
    }
};

// The real part of each path's endpoint, in path order; not a number for a path that has no endpoint.
std::vector<double> RealPartsOfEndpoints(SolverT::ResultT const& result)
{
    std::vector<double> real_parts;
    for (auto const& path : result.Paths())
        real_parts.push_back(path.HasEndpoint() ? static_cast<double>(real(path.Endpoint()(0)))
                                                : std::numeric_limits<double>::quiet_NaN());
    return real_parts;
}


BOOST_AUTO_TEST_CASE(each_solve_is_given_its_start_points_and_the_solver_has_none_between_solves)
{
    SquareRootOfNineFromFour problem;
    SolverT solver(problem.homotopy, problem.target);
    bertini::testing::SelectTheEndgame(solver, bertini::algorithm::Endgame::Cauchy);

    BOOST_CHECK(!solver.HasStartSystem());
    BOOST_CHECK_THROW(solver.StartSystem(), bertini::InvalidOperation);

    auto const from_both = solver.Solve(SquareRootOfNineFromFour::StartPoints({2, -2}));
    BOOST_CHECK(!solver.HasStartSystem());

    auto const from_the_negative_one = solver.Solve(SquareRootOfNineFromFour::StartPoints({-2}));
    BOOST_CHECK(!solver.HasStartSystem());

    BOOST_REQUIRE_EQUAL(from_both.NumPaths(), 2u);
    BOOST_REQUIRE_EQUAL(from_the_negative_one.NumPaths(), 1u);
    auto const both = RealPartsOfEndpoints(from_both);
    BOOST_CHECK_SMALL(both[0] - 3.0, 1e-10);
    BOOST_CHECK_SMALL(both[1] + 3.0, 1e-10);
    BOOST_CHECK_SMALL(RealPartsOfEndpoints(from_the_negative_one)[0] + 3.0, 1e-10);
    BOOST_CHECK_EQUAL(solver.NumPaths(), 1u);   // of the solve last begun
}


BOOST_AUTO_TEST_CASE(a_second_solve_from_the_same_start_points_gives_the_same_endpoints_bit_for_bit)
{
    SquareRootOfNineFromFour problem;
    SolverT solver(problem.homotopy, problem.target);
    bertini::testing::SelectTheEndgame(solver, bertini::algorithm::Endgame::Cauchy);
    auto const start_points = SquareRootOfNineFromFour::StartPoints({2, -2});

    auto const first = solver.Solve(start_points);
    auto const in_between = solver.Solve(SquareRootOfNineFromFour::StartPoints({-2}));
    auto const second = solver.Solve(start_points);

    BOOST_REQUIRE_EQUAL(in_between.NumPaths(), 1u);
    BOOST_REQUIRE_EQUAL(first.NumPaths(), second.NumPaths());
    for (std::size_t path = 0; path < first.NumPaths(); ++path)
        BOOST_CHECK(first.Paths()[path].EndpointInternalCoordinates() == second.Paths()[path].EndpointInternalCoordinates());
}


BOOST_AUTO_TEST_CASE(the_solver_keeps_its_homotopy_and_target_after_the_ones_it_was_made_from_are_gone)
{
    std::optional<SolverT> solver;
    {
        SquareRootOfNineFromFour problem;
        solver.emplace(problem.homotopy, problem.target);
        bertini::testing::SelectTheEndgame(*solver, bertini::algorithm::Endgame::Cauchy);
    }   // the systems the solver was made from are gone

    auto const result = solver->Solve(SquareRootOfNineFromFour::StartPoints({2}));
    BOOST_REQUIRE_EQUAL(result.NumPaths(), 1u);
    BOOST_CHECK_SMALL(RealPartsOfEndpoints(result)[0] - 3.0, 1e-10);
    BOOST_CHECK_EQUAL(solver->TargetSystem().NumVariables(), 1u);
}


BOOST_AUTO_TEST_CASE(a_start_system_gives_the_start_points_as_a_list_of_points_does)
{
    SquareRootOfNineFromFour problem;
    SolverT solver(problem.homotopy, problem.target);
    bertini::testing::SelectTheEndgame(solver, bertini::algorithm::Endgame::Cauchy);
    auto const start_points = SquareRootOfNineFromFour::StartPoints({2, -2});

    auto const from_points = solver.Solve(start_points);
    auto const from_a_start_system = solver.Solve(bertini::start_system::UserStartSystem(problem.target, start_points));

    BOOST_REQUIRE_EQUAL(from_points.NumPaths(), from_a_start_system.NumPaths());
    for (std::size_t path = 0; path < from_points.NumPaths(); ++path)
        BOOST_CHECK(from_points.Paths()[path].EndpointInternalCoordinates() == from_a_start_system.Paths()[path].EndpointInternalCoordinates());
}


BOOST_AUTO_TEST_CASE(run_which_takes_nothing_is_refused_by_a_solver_that_is_given_its_start_points)
{
    SquareRootOfNineFromFour problem;
    SolverT solver(problem.homotopy, problem.target);
    bertini::testing::SelectTheEndgame(solver, bertini::algorithm::Endgame::Cauchy);
    BOOST_CHECK_THROW(solver.Run(), bertini::InvalidOperation);
}


BOOST_AUTO_TEST_CASE(a_path_the_start_points_do_not_have_is_refused_when_the_solve_begins)
{
    SquareRootOfNineFromFour problem;
    SolverT solver(problem.homotopy, problem.target);
    bertini::testing::SelectTheEndgame(solver, bertini::algorithm::Endgame::Cauchy);

    solver.SetPathsToTrack({5});   // the solver has no start points yet, so it cannot know
    BOOST_CHECK_THROW(solver.Solve(SquareRootOfNineFromFour::StartPoints({2, -2})), std::out_of_range);

    solver.SetPathsToTrack({1});
    auto const result = solver.Solve(SquareRootOfNineFromFour::StartPoints({2, -2}));
    BOOST_CHECK(result.Paths()[0].Metadata().pre_endgame.success_code == bertini::SuccessCode::NotSelected);
    BOOST_CHECK_SMALL(RealPartsOfEndpoints(result)[1] + 3.0, 1e-10);
}


BOOST_AUTO_TEST_CASE(a_zero_dim_solver_which_builds_its_start_system_refuses_such_a_path_at_once)
{
    using ZeroDimSolverT = bertini::algorithm::ZeroDimSolver<TrackerT, bertini::System>;
    auto sys = bertini::system::Precon::GriewankOsborn();
    ZeroDimSolverT zd(sys);
    bertini::testing::SelectTheEndgame(zd, bertini::algorithm::Endgame::Cauchy);
    BOOST_CHECK(zd.HasStartSystem());
    auto const one_past_the_last_path = static_cast<std::size_t>(zd.NumPaths());
    BOOST_CHECK_THROW(zd.SetPathsToTrack({one_past_the_last_path}), std::out_of_range);
}


BOOST_AUTO_TEST_CASE(a_result_reports_the_adaptive_precision_bounds_its_paths_were_tracked_with)
{
    SquareRootOfNineFromFour problem;
    SolverT solver(problem.homotopy, problem.target);
    bertini::testing::SelectTheEndgame(solver, bertini::algorithm::Endgame::Cauchy);
    auto const result = solver.Solve(SquareRootOfNineFromFour::StartPoints({2, -2}));

    BOOST_REQUIRE(result.AdaptivePrecisionBoundsUsed().has_value());
    auto const& bounds = *result.AdaptivePrecisionBoundsUsed();
    BOOST_CHECK_EQUAL(bounds.degree_bound.StatedValue(), 2.0);
    BOOST_CHECK_EQUAL(bounds.linear_solve_error_bound.StatedValue(), 1.0);
    BOOST_CHECK_GE(bounds.coefficient_bound.StatedValue(), 9.0 - 1.0);   // x^2 - 9 at t = 0, |x| = 1
    BOOST_CHECK_EQUAL(bounds.function_eval_error_bound.StatedValue(), 2.0 * bounds.coefficient_bound.StatedValue());
}


BOOST_AUTO_TEST_CASE(a_bound_the_caller_chose_is_the_one_the_result_reports)
{
    SquareRootOfNineFromFour problem;
    SolverT solver(problem.homotopy, problem.target);
    bertini::testing::SelectTheEndgame(solver, bertini::algorithm::Endgame::Cauchy);
    auto config = solver.Get<bertini::tracking::AdaptiveMultiplePrecisionConfig>();
    config.coefficient_bound = 50;
    solver.Set(config);

    auto const result = solver.Solve(SquareRootOfNineFromFour::StartPoints({2}));
    BOOST_CHECK_EQUAL(result.AdaptivePrecisionBoundsUsed()->coefficient_bound.StatedValue(), 50.0);
    BOOST_CHECK_EQUAL(result.AdaptivePrecisionBoundsUsed()->function_eval_error_bound.StatedValue(), 100.0);
}


BOOST_AUTO_TEST_CASE(the_bounds_a_solve_works_out_do_not_depend_on_what_was_drawn_before_it)
{
    SquareRootOfNineFromFour problem;
    SolverT solver(problem.homotopy, problem.target);
    bertini::testing::SelectTheEndgame(solver, bertini::algorithm::Endgame::Cauchy);
    auto const start_points = SquareRootOfNineFromFour::StartPoints({2, -2});

    bertini::SetGlobalSeed(5);
    auto const first = solver.Solve(start_points);
    bertini::SetGlobalSeed(5);                          // the same solve asked again, as a script run again
    for (int ii = 0; ii < 10; ++ii)
        bertini::RandomUnit<bertini::complex_dbl>();   // draws between the seed and the solve
    auto const second = solver.Solve(start_points);

    BOOST_CHECK_EQUAL(first.AdaptivePrecisionBoundsUsed()->coefficient_bound.StatedValue(),
                      second.AdaptivePrecisionBoundsUsed()->coefficient_bound.StatedValue());
}


BOOST_AUTO_TEST_CASE(the_bounds_a_solve_works_out_are_the_same_on_one_thread_and_on_four)
{
    SquareRootOfNineFromFour problem;
    auto const start_points = SquareRootOfNineFromFour::StartPoints({2, -2});

    auto solve_on = [&](unsigned num_threads) {
        SolverT solver(problem.homotopy, problem.target);
        bertini::testing::SelectTheEndgame(solver, bertini::algorithm::Endgame::Cauchy);
        auto zdc = solver.Get<bertini::algorithm::ZeroDimConfig>();
        zdc.num_threads = num_threads;
        solver.Set(zdc);
        bertini::SetGlobalSeed(9);
        return solver.Solve(start_points);
    };
    auto const serial = solve_on(1);
    auto const threaded = solve_on(4);

    BOOST_CHECK_EQUAL(serial.AdaptivePrecisionBoundsUsed()->coefficient_bound.StatedValue(),
                      threaded.AdaptivePrecisionBoundsUsed()->coefficient_bound.StatedValue());
    for (std::size_t path = 0; path < serial.NumPaths(); ++path)
        BOOST_CHECK(serial.Paths()[path].EndpointInternalCoordinates() == threaded.Paths()[path].EndpointInternalCoordinates());
}


BOOST_AUTO_TEST_CASE(every_result_has_the_id_of_its_ask_whether_or_not_it_was_recorded)
{
    SquareRootOfNineFromFour problem;
    SolverT solver(problem.homotopy, problem.target);
    bertini::testing::SelectTheEndgame(solver, bertini::algorithm::Endgame::Cauchy);

    bertini::SetGlobalSeed(13);
    auto const from_both = solver.Solve(SquareRootOfNineFromFour::StartPoints({2, -2}));
    auto const from_both_asked_twice = solver.Solve(SquareRootOfNineFromFour::StartPoints({2, -2}));
    auto const from_one = solver.Solve(SquareRootOfNineFromFour::StartPoints({2}));
    bertini::SetGlobalSeed(13);
    auto const from_both_again = solver.Solve(SquareRootOfNineFromFour::StartPoints({2, -2}));

    BOOST_CHECK(!from_both.WasRecorded());
    BOOST_CHECK_EQUAL(from_both.RunId().size(), 16u);
    BOOST_CHECK_EQUAL(from_both.RunId(), from_both_again.RunId());         // the same ask, after the same master seed
    BOOST_CHECK_NE(from_both.RunId(), from_both_asked_twice.RunId());      // asked a second time: another seed, another run
    BOOST_CHECK_NE(from_both.RunId(), from_one.RunId());                   // other start points, another ask
}


BOOST_AUTO_TEST_CASE(a_result_says_which_gamma_its_homotopy_had_when_the_solver_built_the_homotopy)
{
    using ZeroDimSolverT = bertini::algorithm::ZeroDimSolver<TrackerT, bertini::System>;
    auto sys = bertini::system::Precon::GriewankOsborn();
    ZeroDimSolverT zd(sys);
    bertini::testing::SelectTheEndgame(zd, bertini::algorithm::Endgame::Cauchy);
    auto const built = zd.Solve();
    BOOST_REQUIRE(built.KnowsItsGamma());
    BOOST_REQUIRE(built.GammaUsed().IsStated());
    BOOST_CHECK_SMALL(static_cast<double>(abs(built.GammaUsed().StatedValue().AtPrecision(30))) - 1.0, 1e-25);   // the gamma trick: modulus one
}


BOOST_AUTO_TEST_CASE(a_result_refuses_to_say_the_gamma_of_a_homotopy_the_caller_built_as_a_system)
{
    SquareRootOfNineFromFour problem;
    SolverT solver(problem.homotopy, problem.target);
    bertini::testing::SelectTheEndgame(solver, bertini::algorithm::Endgame::Cauchy);
    auto const result = solver.Solve(SquareRootOfNineFromFour::StartPoints({2}));
    BOOST_CHECK(!result.KnowsItsGamma());
    BOOST_CHECK_THROW(result.GammaUsed(), bertini::InvalidOperation);

    BOOST_CHECK(!result.KnowsItsStart());
    BOOST_CHECK_THROW(result.StartSystemDigest(), bertini::InvalidOperation);
    BOOST_CHECK_THROW(result.StartParameters(), bertini::InvalidOperation);
    BOOST_CHECK_THROW(result.MovedParameters(), bertini::InvalidOperation);

    SolverT told(problem.homotopy, problem.target, problem.start, bertini::Gamma::None());   // as MakeStraightLineHomotopy built it
    bertini::testing::SelectTheEndgame(told, bertini::algorithm::Endgame::Cauchy);
    auto const told_result = told.Solve(SquareRootOfNineFromFour::StartPoints({2}));
    BOOST_REQUIRE(told_result.KnowsItsGamma());
    BOOST_CHECK(told_result.GammaUsed().IsNone());
    BOOST_REQUIRE(told_result.KnowsItsStart());
    BOOST_CHECK_EQUAL(told_result.StartSystemDigest(), problem.start.ContentDigest().Hex());
    BOOST_CHECK(told_result.MovedParameters().IsEmpty());   // two systems: the whole system moved, and no parameter
    BOOST_CHECK_THROW(SolverT(problem.homotopy, problem.target, problem.start, bertini::Gamma::Random()), bertini::InvalidArgument);
}


BOOST_AUTO_TEST_CASE(a_solve_at_fixed_precision_reports_no_adaptive_precision_bounds)
{
    using DoubleSolverT = bertini::algorithm::HomotopySolver<bertini::tracking::DoublePrecisionTracker, bertini::System>;
    SquareRootOfNineFromFour problem;
    DoubleSolverT solver(problem.homotopy, problem.target);
    bertini::testing::SelectTheEndgame(solver, bertini::algorithm::Endgame::Cauchy);
    bertini::SampCont<bertini::complex_dbl> start_points{bertini::Vec<bertini::complex_dbl>::Constant(1, 2.0)};
    auto const result = solver.Solve(start_points);
    BOOST_CHECK(!result.AdaptivePrecisionBoundsUsed().has_value());
}

BOOST_AUTO_TEST_SUITE_END()


// A HomotopySolver for a family's parameter homotopy: built once, and each solve gives the start
// points, the values they solve and the values at the target.
BOOST_AUTO_TEST_SUITE(a_parameter_homotopy_solver_serves_a_sweep, * boost::unit_test::label("ambient_threads"))

using TrackerT = bertini::tracking::AMPTracker;
using SolverT = bertini::algorithm::HomotopySolver<TrackerT, bertini::System>;
using bertini::ParameterValues;
using bertini::ExactNumber;

// x^2 - s: its solutions are the two square roots of s.
struct SquareRoots
{
    std::shared_ptr<bertini::node::Variable> x = bertini::node::Variable::Make("x");
    std::shared_ptr<bertini::node::Variable> s = bertini::node::Variable::Make("s");
    bertini::System family;

    SquareRoots()
    {
        family.AddVariableGroup(bertini::VariableGroup{x});
        family.AddParameter(s);
        family.AddFunction(x*x - s);
    }

    ParameterValues At(long value) const { return ParameterValues{{s, ExactNumber(value)}}; }

    static bertini::SampCont<bertini::complex_mp> Points(std::vector<int> const& values)
    {
        bertini::SampCont<bertini::complex_mp> points;
        for (auto const value : values)
            points.push_back(bertini::Vec<bertini::complex_mp>::Constant(1, bertini::complex_mp(value)));
        return points;
    }
};

// The real parts of the endpoints, in the user's coordinates, sorted.
std::vector<double> SortedRealParts(SolverT::ResultT const& result)
{
    std::vector<double> parts;
    for (auto const& path : result.Paths())
        if (path.HasEndpoint())
            parts.push_back(static_cast<double>(real(path.Endpoint()(0))));
    std::sort(parts.begin(), parts.end());
    return parts;
}

bool SameNumber(ExactNumber const& u, ExactNumber const& v) { return u.AtPrecision(60) == v.AtPrecision(60); }


BOOST_AUTO_TEST_CASE(one_solver_moves_the_same_start_points_to_each_target_of_a_sweep)
{
    SquareRoots roots;
    SolverT solver(bertini::MakeParameterHomotopyAsGiven(roots.family, bertini::Gamma::None()));
    bertini::testing::SelectTheEndgame(solver, bertini::algorithm::Endgame::Cauchy);
    for (long target : {9, 16, 25})
    {
        auto const result = solver.Solve(SquareRoots::Points({2, -2}), roots.At(4), roots.At(target));
        auto const parts = SortedRealParts(result);
        double const root = std::sqrt(static_cast<double>(target));
        BOOST_REQUIRE_EQUAL(parts.size(), 2u);
        BOOST_CHECK_SMALL(parts[0] + root, 1e-10);
        BOOST_CHECK_SMALL(parts[1] - root, 1e-10);
        BOOST_CHECK(SameNumber(result.Parameters().Value(roots.s), ExactNumber(target)));
    }
}


BOOST_AUTO_TEST_CASE(a_result_says_its_values_what_moved_its_gamma_and_its_start_system)
{
    SquareRoots roots;
    SolverT solver(bertini::MakeParameterHomotopyAsGiven(roots.family, bertini::Gamma::None()));
    bertini::testing::SelectTheEndgame(solver, bertini::algorithm::Endgame::Cauchy);
    auto const result = solver.Solve(SquareRoots::Points({2, -2}), roots.At(4), roots.At(9));

    BOOST_REQUIRE(result.KnowsItsStart());
    BOOST_CHECK(SameNumber(result.StartParameters().Value(roots.s), ExactNumber(4)));
    BOOST_CHECK(SameNumber(result.Parameters().Value(roots.s), ExactNumber(9)));
    BOOST_REQUIRE_EQUAL(result.MovedParameters().symbols.size(), 1u);
    BOOST_CHECK(result.MovedParameters().symbols[0] == roots.s);
    BOOST_CHECK(result.GammaUsed().IsNone());
    BOOST_CHECK_EQUAL(result.StartSystemDigest(), roots.family.Specialize(roots.At(4)).ContentDigest().Hex());
    BOOST_CHECK_EQUAL(result.TargetSystem().ContentDigest().Hex(), roots.family.Specialize(roots.At(9)).ContentDigest().Hex());
    BOOST_CHECK_EQUAL(result.Paths()[1].Start().index, 1u);
    BOOST_CHECK(result.Paths()[1].Start().run_id.empty());   // points given bare
}


BOOST_AUTO_TEST_CASE(a_solve_from_an_earlier_result_starts_at_its_solutions_and_its_values)
{
    SquareRoots roots;
    SolverT solver(bertini::MakeParameterHomotopyAsGiven(roots.family, bertini::Gamma::None()));
    bertini::testing::SelectTheEndgame(solver, bertini::algorithm::Endgame::Cauchy);
    auto const at_nine = solver.Solve(SquareRoots::Points({2, -2}), roots.At(4), roots.At(9));
    auto const at_sixteen = solver.Solve(at_nine, roots.At(16));

    BOOST_CHECK(SameNumber(at_sixteen.StartParameters().Value(roots.s), ExactNumber(9)));
    auto const parts = SortedRealParts(at_sixteen);
    BOOST_REQUIRE_EQUAL(parts.size(), 2u);
    BOOST_CHECK_SMALL(parts[0] + 4.0, 1e-10);
    BOOST_CHECK_SMALL(parts[1] - 4.0, 1e-10);
    for (std::size_t path = 0; path < at_sixteen.NumPaths(); ++path)
    {
        auto const start = at_sixteen.Paths()[path].Start();
        BOOST_CHECK_EQUAL(start.run_id, at_nine.RunId());
        BOOST_CHECK_EQUAL(start.index, path);   // solution `path` of the earlier result
    }
}


BOOST_AUTO_TEST_CASE(a_random_gamma_is_drawn_for_each_solve_from_the_seed)
{
    SquareRoots roots;
    SolverT solver(bertini::MakeParameterHomotopyAsGiven(roots.family, bertini::Gamma::Random()));
    bertini::testing::SelectTheEndgame(solver, bertini::algorithm::Endgame::Cauchy);

    bertini::SetGlobalSeed(21);
    auto const first = solver.Solve(SquareRoots::Points({2, -2}), roots.At(4), roots.At(9));
    bertini::SetGlobalSeed(21);
    auto const again = solver.Solve(SquareRoots::Points({2, -2}), roots.At(4), roots.At(9));
    bertini::SetGlobalSeed(22);
    auto const other_seed = solver.Solve(SquareRoots::Points({2, -2}), roots.At(4), roots.At(9));

    BOOST_REQUIRE(first.GammaUsed().IsStated());
    auto const gamma = first.GammaUsed().StatedValue().AtPrecision(30);
    BOOST_CHECK_SMALL(static_cast<double>(abs(gamma)) - 1.0, 1e-25);
    BOOST_CHECK(gamma == again.GammaUsed().StatedValue().AtPrecision(30));
    BOOST_CHECK(gamma != other_seed.GammaUsed().StatedValue().AtPrecision(30));
    auto const parts = SortedRealParts(first);
    BOOST_REQUIRE_EQUAL(parts.size(), 2u);
    BOOST_CHECK_SMALL(parts[1] - 3.0, 1e-10);
}


BOOST_AUTO_TEST_CASE(points_in_the_family_s_own_coordinates_are_brought_onto_a_projectivized_homotopy_s_patch)
{
    SquareRoots roots;
    SolverT solver(bertini::MakeParameterHomotopyProjectivized(roots.family, bertini::Gamma::None()));
    bertini::testing::SelectTheEndgame(solver, bertini::algorithm::Endgame::Cauchy);
    BOOST_CHECK_EQUAL(solver.Homotopy().NumVariables(), 2u);   // x and its homogenizing coordinate
    auto const result = solver.Solve(SquareRoots::Points({2, -2}), roots.At(4), roots.At(9));
    auto const parts = SortedRealParts(result);
    BOOST_REQUIRE_EQUAL(parts.size(), 2u);
    BOOST_CHECK_SMALL(parts[0] + 3.0, 1e-10);
    BOOST_CHECK_SMALL(parts[1] - 3.0, 1e-10);
}


BOOST_AUTO_TEST_CASE(each_kind_of_solver_refuses_the_other_kind_of_solve)
{
    SquareRoots roots;
    SolverT for_a_family(bertini::MakeParameterHomotopyAsGiven(roots.family, bertini::Gamma::None()));
    bertini::testing::SelectTheEndgame(for_a_family, bertini::algorithm::Endgame::Cauchy);
    BOOST_CHECK_THROW(for_a_family.Solve(SquareRoots::Points({2})), bertini::InvalidOperation);

    one_homotopy_solver_serves_many_solves::SquareRootOfNineFromFour problem;
    SolverT for_a_system(problem.homotopy, problem.target);
    bertini::testing::SelectTheEndgame(for_a_system, bertini::algorithm::Endgame::Cauchy);
    BOOST_CHECK_THROW(for_a_system.Solve(SquareRoots::Points({2}), roots.At(4), roots.At(9)), bertini::InvalidOperation);
}


BOOST_AUTO_TEST_CASE(a_zero_dim_solve_of_a_member_says_the_member_s_values_and_that_no_parameter_moved)
{
    SquareRoots roots;
    using ZeroDimSolverT = bertini::algorithm::ZeroDimSolver<TrackerT, bertini::System>;
    ZeroDimSolverT zd(roots.family.Specialize(roots.At(9)));
    bertini::testing::SelectTheEndgame(zd, bertini::algorithm::Endgame::Cauchy);
    auto const result = zd.Solve();

    BOOST_CHECK(SameNumber(result.Parameters().Value(roots.s), ExactNumber(9)));
    BOOST_REQUIRE(result.KnowsItsStart());
    BOOST_CHECK_EQUAL(result.StartParameters().NumValues(), 0u);   // the start system it built has no parameters
    BOOST_CHECK(result.MovedParameters().IsEmpty());
    BOOST_CHECK_EQUAL(result.StartSystemDigest().size(), 64u);
}


BOOST_AUTO_TEST_CASE(a_parameter_homotopy_solve_is_the_same_on_one_thread_and_on_four)
{
    SquareRoots roots;
    auto solve_on = [&](unsigned num_threads) {
        SolverT solver(bertini::MakeParameterHomotopyAsGiven(roots.family, bertini::Gamma::Random()));
        bertini::testing::SelectTheEndgame(solver, bertini::algorithm::Endgame::Cauchy);
        auto zdc = solver.Get<bertini::algorithm::ZeroDimConfig>();
        zdc.num_threads = num_threads;
        solver.Set(zdc);
        bertini::SetGlobalSeed(31);
        return solver.Solve(SquareRoots::Points({2, -2}), roots.At(4), roots.At(9));
    };
    auto const serial = solve_on(1);
    auto const threaded = solve_on(4);
    for (std::size_t path = 0; path < serial.NumPaths(); ++path)
        BOOST_CHECK(serial.Paths()[path].EndpointInternalCoordinates() == threaded.Paths()[path].EndpointInternalCoordinates());
}

BOOST_AUTO_TEST_SUITE_END()


// A parameter homotopy whose slice moves is finished by either endgame (#694).  The Cauchy endgame
// goes around its circles on the homotopy with its path variable substituted, t = c + e^w, which
// a moving slice takes like any other block.
BOOST_AUTO_TEST_SUITE(a_moving_slice_is_finished_by_either_endgame, * boost::unit_test::label("ambient_threads"))

using bertini::ParameterValues;

// The unit circle x^2 + y^2 - 1, with a slice L of one linear form.
struct CircleWithASlice
{
    std::shared_ptr<bertini::node::Variable> x = bertini::node::Variable::Make("x");
    std::shared_ptr<bertini::node::Variable> y = bertini::node::Variable::Make("y");
    bertini::VariableGroup variables{x, y};
    bertini::System family;

    CircleWithASlice()
    {
        family.AddVariableGroup(variables);
        family.AddFunction(x*x + y*y - 1);
        family.AddSlice(Line(0, 1, 0), "L");
    }

    /// The line a*x + b*y + c = 0.
    bertini::Slice Line(int a, int b, int c) const
    {
        bertini::Mat<bertini::complex_mp> coefficients(1, 3);
        coefficients << bertini::complex_mp(a), bertini::complex_mp(b), bertini::complex_mp(c);
        return bertini::Slice::FromCoefficients(variables, coefficients);
    }

    ParameterValues On(bertini::Slice const& line) const { return ParameterValues{{family.SliceNamed("L"), line}}; }

    /// The two points where the line y = 0 meets the circle.
    static bertini::SampCont<bertini::complex_mp> OnTheLineYIsZero()
    {
        bertini::SampCont<bertini::complex_mp> points;
        for (int x : {1, -1})
        {
            bertini::Vec<bertini::complex_mp> p(2);
            p << bertini::complex_mp(x), bertini::complex_mp(0);
            points.push_back(p);
        }
        return points;
    }
};

template <typename TrackerT>
auto SolveToALine(bertini::algorithm::Endgame which_endgame, bertini::Gamma const& gamma, bertini::Slice const& target_line)
{
    CircleWithASlice circle;
    bertini::algorithm::HomotopySolver<TrackerT, bertini::System> solver(bertini::MakeParameterHomotopyAsGiven(circle.family, gamma));
    bertini::testing::SelectTheEndgame(solver, which_endgame);
    bertini::SetGlobalSeed(694);
    return solver.Solve(CircleWithASlice::OnTheLineYIsZero(), circle.On(circle.Line(0, 1, 0)), circle.On(target_line));
}

// The endpoints of a result, in the user's coordinates as doubles, sorted by real part and then imaginary.
template <typename ResultT>
std::vector<std::vector<bertini::complex_dbl>> SortedEndpoints(ResultT const& result)
{
    std::vector<std::vector<bertini::complex_dbl>> points;
    for (auto const& path : result.Paths())
    {
        if (!path.HasEndpoint())
            continue;
        auto const endpoint = path.Endpoint();
        std::vector<bertini::complex_dbl> p;
        for (Eigen::Index k = 0; k < endpoint.size(); ++k)
            p.push_back(bertini::complex_dbl(endpoint(k)));
        points.push_back(p);
    }
    auto by_parts = [](auto const& u, auto const& v) {
        for (std::size_t k = 0; k < u.size(); ++k)
        {
            if (std::abs(u[k].real() - v[k].real()) > 1e-6) return u[k].real() < v[k].real();
            if (std::abs(u[k].imag() - v[k].imag()) > 1e-6) return u[k].imag() < v[k].imag();
        }
        return false;
    };
    std::sort(points.begin(), points.end(), by_parts);
    return points;
}

template <typename TrackerT>
void CheckTheEndgamesAgreeOnTheLineXIsZero(bertini::Gamma const& gamma)
{
    CircleWithASlice circle;
    auto const x_is_zero = circle.Line(1, 0, 0);
    auto const cauchy = SolveToALine<TrackerT>(bertini::algorithm::Endgame::Cauchy, gamma, x_is_zero);
    auto const power_series = SolveToALine<TrackerT>(bertini::algorithm::Endgame::PowerSeries, gamma, x_is_zero);

    for (auto const* result : {&cauchy, &power_series})
        for (auto const& path : result->Paths())
            BOOST_CHECK_EQUAL(path.Metadata().endgame.success_code, bertini::SuccessCode::Success);

    auto const from_cauchy = SortedEndpoints(cauchy);
    auto const from_power_series = SortedEndpoints(power_series);
    BOOST_REQUIRE_EQUAL(from_cauchy.size(), 2u);
    BOOST_REQUIRE_EQUAL(from_power_series.size(), 2u);
    for (std::size_t ii = 0; ii < 2; ++ii)
        for (std::size_t k = 0; k < 2; ++k)
            BOOST_CHECK_SMALL(std::abs(from_cauchy[ii][k] - from_power_series[ii][k]), 1e-10);
    // the line x = 0 meets the circle at (0, -1) and (0, 1)
    BOOST_CHECK_SMALL(std::abs(from_cauchy[0][0]), 1e-10);
    BOOST_CHECK_SMALL(std::abs(from_cauchy[0][1] + 1.0), 1e-10);
    BOOST_CHECK_SMALL(std::abs(from_cauchy[1][0]), 1e-10);
    BOOST_CHECK_SMALL(std::abs(from_cauchy[1][1] - 1.0), 1e-10);
}


BOOST_AUTO_TEST_CASE(the_endgames_agree_in_double_precision)
{
    CheckTheEndgamesAgreeOnTheLineXIsZero<bertini::tracking::DoublePrecisionTracker>(bertini::Gamma::None());
    CheckTheEndgamesAgreeOnTheLineXIsZero<bertini::tracking::DoublePrecisionTracker>(bertini::Gamma::Random());
}

BOOST_AUTO_TEST_CASE(the_endgames_agree_at_adaptive_precision)
{
    CheckTheEndgamesAgreeOnTheLineXIsZero<bertini::tracking::AMPTracker>(bertini::Gamma::None());
    CheckTheEndgamesAgreeOnTheLineXIsZero<bertini::tracking::AMPTracker>(bertini::Gamma::Random());
}

// The line y = 1 is tangent to the circle at (0, 1): both paths end there, and x is about the
// square root of t near the end, so each path has cycle number 2.
BOOST_AUTO_TEST_CASE(a_path_to_a_tangent_line_gets_its_cycle_number_from_either_endgame)
{
    CircleWithASlice circle;
    for (auto which_endgame : {bertini::algorithm::Endgame::Cauchy, bertini::algorithm::Endgame::PowerSeries})
    {
        BOOST_TEST_CONTEXT((which_endgame == bertini::algorithm::Endgame::Cauchy ? "Cauchy" : "power series"))
        {
            auto const result = SolveToALine<bertini::tracking::AMPTracker>(which_endgame, bertini::Gamma::None(), circle.Line(0, 1, -1));
            BOOST_REQUIRE_EQUAL(result.Paths().size(), 2u);
            for (auto const& path : result.Paths())
            {
                BOOST_CHECK_EQUAL(path.Metadata().endgame.success_code, bertini::SuccessCode::Success);
                BOOST_CHECK(path.Metadata().endgame.cycle_number == 2u);
                BOOST_REQUIRE(path.HasEndpoint());
                auto const endpoint = path.Endpoint();
                BOOST_CHECK_SMALL(std::abs(bertini::complex_dbl(endpoint(0))), 1e-8);
                BOOST_CHECK_SMALL(std::abs(bertini::complex_dbl(endpoint(1)) - 1.0), 1e-8);
            }
        }
    }
}

BOOST_AUTO_TEST_SUITE_END()



// A result is complete when every path was run and none failed, and no crossing was left
// unresolved.  The synthetic cases, crossings among them, are in zero_dim_solve_report; these are
// real solves.
BOOST_AUTO_TEST_SUITE(a_result_says_whether_it_is_complete, * boost::unit_test::label("ambient_threads"))

// {(x - 1)(x + 2), x y - 1}: four paths, two to the nonsingular solutions (1, 1) and (-2, -1/2)
// and two to infinity.
bertini::System TwoSolutionsAndTwoPathsToInfinity()
{
    using namespace bertini;
    auto x = Variable::Make("x");
    auto y = Variable::Make("y");
    bertini::System sys;
    sys.AddFunction((x - 1) * (x + 2));
    sys.AddFunction(x * y - 1);
    sys.AddVariableGroup(VariableGroup{x, y});
    return sys;
}

// The result and its report say the same, through the typed result and through the base every
// result of a zero-dimensional solve shares.
template<typename ResultT>
bool IsCompleteAsEveryReaderSaysIt(ResultT const& result_zd)
{
    bertini::algorithm::AnyZeroDimResult const& any = result_zd;
    BOOST_CHECK_EQUAL(any.IsComplete(), result_zd.IsComplete());
    BOOST_CHECK_EQUAL(result_zd.Report().is_complete, result_zd.IsComplete());
    return result_zd.IsComplete();
}

BOOST_AUTO_TEST_CASE(a_solve_whose_paths_went_to_infinity_or_to_solutions_is_complete)
{
    bertini::SetGlobalSeed(20261231);
    auto sys = TwoSolutionsAndTwoPathsToInfinity();
    auto zd = bertini::algorithm::ZeroDimSolver<TrackerT, bertini::System>(sys);
    zd.DefaultSetup();
    auto const result = zd.Solve();

    BOOST_REQUIRE_EQUAL(result.Report().num_finite_solutions, 2u);
    BOOST_REQUIRE_EQUAL(result.Report().num_infinite, 2u);
    BOOST_CHECK(IsCompleteAsEveryReaderSaysIt(result));
}

// With the endgame off, a path to a singular endpoint fails (ADR-0125).
BOOST_AUTO_TEST_CASE(a_solve_with_a_failed_path_is_not_complete)
{
    using namespace bertini;
    auto x = Variable::Make("x");
    auto y = Variable::Make("y");
    bertini::System double_root;
    double_root.AddFunction(pow(x - 1, 2));
    double_root.AddFunction(y - 3);
    double_root.AddVariableGroup(VariableGroup{x, y});

    bertini::SetGlobalSeed(20261231);
    auto zd = bertini::algorithm::ZeroDimSolver<TrackerT, bertini::System>(double_root);
    bertini::testing::SelectTheEndgame(zd, bertini::algorithm::Endgame::None);
    zd.DefaultSetup();
    auto const result = zd.Solve();

    BOOST_REQUIRE_GT(result.Report().num_failed, 0u);
    BOOST_CHECK(!IsCompleteAsEveryReaderSaysIt(result));
}

BOOST_AUTO_TEST_CASE(a_solve_told_to_track_only_some_paths_is_not_complete)
{
    bertini::SetGlobalSeed(20261231);
    auto sys = TwoSolutionsAndTwoPathsToInfinity();
    auto zd = bertini::algorithm::ZeroDimSolver<TrackerT, bertini::System>(sys);
    zd.DefaultSetup();
    zd.SetPathsToTrack({2});
    auto const result = zd.Solve();

    // nothing failed: the paths it was not told to track are what make it incomplete
    BOOST_REQUIRE_EQUAL(result.Report().num_failed, 0u);
    BOOST_REQUIRE_EQUAL(result.Report().num_paths_not_selected, 3u);
    BOOST_CHECK(!IsCompleteAsEveryReaderSaysIt(result));
}

BOOST_AUTO_TEST_CASE(a_stopped_solve_is_not_complete)
{
    bertini::SetGlobalSeed(20261231);
    auto sys = TwoSolutionsAndTwoPathsToInfinity();
    auto zd = bertini::algorithm::ZeroDimSolver<TrackerT, bertini::System>(sys);
    zd.DefaultSetup();

    bertini::ScopedStopRequest guard;    // clears any stale request, and again on the way out
    bertini::RequestStop();
    auto const result = zd.Solve();

    BOOST_REQUIRE(result.WasStoppedEarly());
    BOOST_CHECK(!IsCompleteAsEveryReaderSaysIt(result));
}

BOOST_AUTO_TEST_SUITE_END()

} // namespace zero_dim_tests
