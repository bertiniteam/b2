//This file is part of Bertini 2.
//
//tracker_test.cpp is free software: you can redistribute it and/or modify
//it under the terms of the GNU General Public License as published by
//the Free Software Foundation, either version 3 of the License, or
//(at your option) any later version.
//
//tracker_test.cpp is distributed in the hope that it will be useful,
//but WITHOUT ANY WARRANTY; without even the implied warranty of
//MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
//GNU General Public License for more details.
//
//You should have received a copy of the GNU General Public License
//along with tracker_test.cpp.  If not, see <http://www.gnu.org/licenses/>.
//
// Copyright(C) Bertini2 Development Team
//
// See <http://www.gnu.org/licenses/> for a copy of the license,
// as well as COPYING.  Bertini2 is provided with permitted
// additional terms in the b2/licenses/ directory.

#include <algorithm>
#include <chrono>
#include <functional>
#include <new>
#include <random>
#include <set>
#include <vector>

#include <boost/test/unit_test.hpp>
#include <boost/math/constants/constants.hpp>
#include "bertini2/random.hpp"
#include "bertini2/system/start_systems.hpp"
#include "bertini2/trackers/tracker.hpp"
#include "bertini2/trackers/observers.hpp"
#include "bertini2/records/solver_recording.hpp"   // CanonicalName, for readable test messages

extern double threshold_clearance_d;
extern bertini::real_mp threshold_clearance_mp;
extern unsigned TRACKING_TEST_MPFR_DEFAULT_DIGITS;

// This file's helpers and tests, in a namespace of their own so that test files can share a
// translation unit (unity batches, ADR-0106).
namespace amp_tracker_test_tests {






BOOST_AUTO_TEST_SUITE(AMP_tracker_basics)

using System = bertini::System;
using Variable = bertini::node::Variable;

using Var = std::shared_ptr<Variable>;

using VariableGroup = bertini::VariableGroup;


using complex_dbl = std::complex<double>;
using mpfr = bertini::complex_mp;
using real_mp = bertini::real_mp;


template<typename NumT> using Vec = bertini::Vec<NumT>;
template<typename NumT> using Mat = bertini::Mat<NumT>;

using bertini::DefaultPrecision;
BOOST_AUTO_TEST_CASE(minstepsize)
{
    DefaultPrecision(30);
    using namespace bertini::tracking;
    real_mp remaining_time("1e-10");

    BOOST_CHECK_EQUAL(MinStepSizeForPrecision(16, remaining_time),real_mp("1e-23"));

    BOOST_CHECK_CLOSE(MinStepSizeForPrecision(40, remaining_time),real_mp("1e-47"), real_mp("1e-28"));
}


BOOST_AUTO_TEST_CASE(mindigits)
{
    DefaultPrecision(30);
    using namespace bertini::tracking;

    real_mp remaining_time("1e-30");
    real_mp min_stepsize("1e-35");
    real_mp max_stepsize("1e-33");

    auto digits = MinDigitsForStepsizeInterval(min_stepsize, max_stepsize, remaining_time);

    BOOST_CHECK_EQUAL(digits, 8);
}

    // The digit counts exactly as they were computed before CeilOfLog10 and StepCreditedDigitsB:
    // every logarithm by MPFR at the value's precision.
    unsigned MinDigitsForStepsizeIntervalByMpfr(real_mp const& min_stepsize, real_mp const& max_stepsize, real_mp const& time_to_go)
    {
        using namespace bertini::tracking;
        return std::max(MinDigitsForLogOfStepsize(-log10(min_stepsize), time_to_go),
                        MinDigitsForLogOfStepsize(-log10(max_stepsize), time_to_go));
    }

    int StepCreditedDigitsBByMpfr(double base, double p_plus_1, unsigned N, real_mp const& min_stepsize)
    {
        return static_cast<int>(ceil( base - p_plus_1 * double(-log10(min_stepsize)) / N ));
    }

    // Values where the ceiling of a logarithm is decided by rounding, and ordinary ones: powers of ten and
    // their neighbours one unit in the last place away, one tenth as the tracker makes it from the
    // stepping config's rational, the steps 0.1 * 2^k that the default factors produce, the times left
    // 1 - k/10, and pseudo-random values over many decades.
    std::vector<real_mp> HardValues(unsigned digits)
    {
        std::vector<real_mp> values;
        for (int k = -30; k <= 5; ++k)
        {
            real_mp p = pow(real_mp(10), k);
            values.push_back(p);
            real_mp above = p, below = p;
            mpfr_nextabove(above.backend().data());
            mpfr_nextbelow(below.backend().data());
            values.push_back(above);
            values.push_back(below);
        }
        const real_mp tenth(bertini::mpq_rational(1, 10), digits);
        values.push_back(tenth);
        for (int k = 0; k <= 40; ++k)
            values.push_back(tenth / pow(real_mp(2), k));
        for (int k = 0; k < 10; ++k)
            values.push_back(real_mp(1) - real_mp(k) * tenth);
        std::mt19937 gen(42);
        std::uniform_real_distribution<double> exponent(-40.0, 3.0);
        for (int k = 0; k < 300; ++k)
            values.push_back(pow(real_mp(10), real_mp(exponent(gen))));
        return values;
    }

// CeilOfLog10 gives the integer MPFR's log10 gives, at the value's precision, for values within an ulp
// of a power of ten, where the double fast path declines and the remembered value is consulted.  The
// precisions alternate, so a remembered answer cannot be reused at the wrong one.  One tenth, the default
// largest step, has ceil(-log10) = 1 at every precision: rounding it to p bits moves its logarithm by less
// than half a unit in the last place of 1, so MPFR's log10 of it is exactly -1.
BOOST_AUTO_TEST_CASE(ceiling_of_log10_near_powers_of_ten_is_mpfrs)
{
    using namespace bertini::tracking;
    for (unsigned digits : {16u, 25u, 16u, 20u, 50u, 20u})
    {
        DefaultPrecision(digits);
        const real_mp tenth(bertini::mpq_rational(1, 10), digits);
        auto const found = CeilOfLog10(tenth, true);
        BOOST_REQUIRE(found);
        BOOST_CHECK_EQUAL(*found, ceil(-log10(tenth)).convert_to<long>());
        BOOST_CHECK_EQUAL(*found, 1);
        BOOST_CHECK_EQUAL(*CeilOfLog10(tenth, true), *found);   // again, from the remembered value

        for (int k = -20; k <= 3; ++k)
        {
            real_mp p = pow(real_mp(10), k), above, below;
            above = p; below = p;
            mpfr_nextabove(above.backend().data());
            mpfr_nextbelow(below.backend().data());
            for (real_mp const* x : {&p, &above, &below})
                for (bool negate : {false, true})
                {
                    auto const c = CeilOfLog10(*x, negate);
                    BOOST_REQUIRE(c);
                    BOOST_CHECK_EQUAL(*c, negate ? ceil(-log10(*x)).convert_to<long>() : ceil(log10(*x)).convert_to<long>());
                }
        }
    }
}

// The digit counts are the integers they were, over values chosen to be hard, at several precisions.
BOOST_AUTO_TEST_CASE(digit_counts_from_stepsizes_are_unchanged)
{
    using namespace bertini::tracking;
    for (unsigned digits : {16u, 20u, 25u, 30u, 50u})
    {
        DefaultPrecision(digits);
        auto const values = HardValues(digits);
        unsigned checked = 0;
        for (std::size_t i = 0; i < values.size(); ++i)
        {
            // as the tracker forms them: min = step / 2, max = min(2 step, 1/10), time left = values[j]
            const real_mp step = values[i];
            const real_mp min_stepsize = step / 2;
            const real_mp max_stepsize = std::min(real_mp(step * 2), real_mp(bertini::mpq_rational(1, 10), digits));
            const real_mp time_to_go = values[(i * 7 + 3) % values.size()];
            BOOST_CHECK_EQUAL(MinDigitsForStepsizeInterval(min_stepsize, max_stepsize, time_to_go),
                              MinDigitsForStepsizeIntervalByMpfr(min_stepsize, max_stepsize, time_to_go));
            BOOST_CHECK_EQUAL(MinDigitsForStepsizeInterval(step, step, time_to_go),
                              MinDigitsForStepsizeIntervalByMpfr(step, step, time_to_go));
            for (double base : {12.0, 16.0, 17.5, 23.25})
                for (unsigned N : {1u, 2u, 3u})
                    BOOST_CHECK_EQUAL(StepCreditedDigitsB(base, 5.0, N, step), StepCreditedDigitsBByMpfr(base, 5.0, N, step));
            ++checked;
        }
        BOOST_CHECK_GT(checked, 400u);
    }
}

BOOST_AUTO_TEST_CASE(AMP_tracker_track_linear)
{
    DefaultPrecision(30);
    using namespace bertini::tracking;

    Var y = Variable::Make("y");
    Var t = Variable::Make("t");

    System sys;

    VariableGroup v{y};

    sys.AddFunction(y-t);
    sys.AddPathVariable(t);
    sys.AddVariableGroup(v);

    auto AMP = bertini::tracking::AMPConfigFrom(sys);

    bertini::tracking::AMPTracker tracker(sys);


    SteppingConfig stepping_preferences;
    NewtonConfig newton_preferences;


    tracker.Setup(Predictor::Euler,
                  1e-5,
                    1e5,
                    stepping_preferences,
                    newton_preferences);

    tracker.PrecisionSetup(AMP);

    mpfr t_start(1);
    mpfr t_end(0);

    Vec<mpfr> y_start(1);
    y_start << mpfr(1);

    Vec<mpfr> y_end;

    tracker.TrackPath(y_end,
                      t_start, t_end, y_start);

    BOOST_CHECK_EQUAL(y_end.size(),1);
    BOOST_CHECK(abs(y_end(0)-mpfr(0)) < 1e-5);

}







BOOST_AUTO_TEST_CASE(AMP_tracker_track_quadratic)
{
    DefaultPrecision(30);
    using namespace bertini::tracking;

    Var y = Variable::Make("y");
    Var t = Variable::Make("t");

    System sys;

    VariableGroup v{y};

    sys.AddFunction(y-pow(t,2));
    sys.AddPathVariable(t);
    sys.AddVariableGroup(v);

    auto AMP = bertini::tracking::AMPConfigFrom(sys);

    bertini::tracking::AMPTracker tracker(sys);


    SteppingConfig stepping_preferences;
    NewtonConfig newton_preferences;


    tracker.Setup(Predictor::Euler,
                  1e-5,
                    1e5,
                    stepping_preferences,
                    newton_preferences);

    tracker.PrecisionSetup(AMP);

    mpfr t_start(1);
    mpfr t_end(-1);

    Vec<mpfr> y_start(1);
    y_start << mpfr(1);

    Vec<mpfr> y_end;

    tracker.TrackPath(y_end,
                      t_start, t_end, y_start);

    BOOST_CHECK_EQUAL(y_end.size(),1);
    BOOST_CHECK(abs(y_end(0)-mpfr(1)) < 1e-5);
}



BOOST_AUTO_TEST_CASE(AMP_tracker_track_decic)
{
    DefaultPrecision(30);
    using namespace bertini::tracking;

    Var y = Variable::Make("y");
    Var t = Variable::Make("t");

    System sys;

    VariableGroup v{y};

    sys.AddFunction(y-pow(t,10));
    sys.AddPathVariable(t);
    sys.AddVariableGroup(v);

    auto AMP = bertini::tracking::AMPConfigFrom(sys);

    bertini::tracking::AMPTracker tracker(sys);


    SteppingConfig stepping_preferences;
    NewtonConfig newton_preferences;


    tracker.Setup(Predictor::Euler,
                    1e-5,
                    1e5,
                    stepping_preferences,
                    newton_preferences);

    tracker.PrecisionSetup(AMP);

    mpfr t_start(1);
    mpfr t_end(-2);

    Vec<mpfr> y_start(1);
    y_start << mpfr(1);

    Vec<mpfr> y_end;

    tracker.TrackPath(y_end,
                      t_start, t_end, y_start);

    BOOST_CHECK_EQUAL(y_end.size(),1);
    BOOST_CHECK(abs(y_end(0)-mpfr("1024.0")) < 1e-5);

}




BOOST_AUTO_TEST_CASE(AMP_tracker_track_square_root)
{
    DefaultPrecision(30);
    using namespace bertini::tracking;

    Var x = Variable::Make("x");
    Var y = Variable::Make("y");
    Var t = Variable::Make("t");

    System sys;

    VariableGroup v{x,y};

    sys.AddFunction(x-t);
    sys.AddFunction(pow(y,2)-x);
    sys.AddPathVariable(t);
    sys.AddVariableGroup(v);

    auto AMP = bertini::tracking::AMPConfigFrom(sys);

    bertini::tracking::AMPTracker tracker(sys);


    SteppingConfig stepping_preferences;
    NewtonConfig newton_preferences;


    tracker.Setup(Predictor::Euler,
                    1e-5,
                    1e5,
                    stepping_preferences,
                    newton_preferences);

    tracker.PrecisionSetup(AMP);

    mpfr t_start(1);
    mpfr t_end(0);

    Vec<mpfr> start_point(2);
    Vec<mpfr> end_point;

    bertini::SuccessCode tracking_success;


    start_point << mpfr(1), mpfr(1);
    tracking_success = tracker.TrackPath(end_point,
                      t_start, t_end, start_point);

    BOOST_CHECK(tracking_success==bertini::SuccessCode::Success);
    BOOST_CHECK_EQUAL(end_point.size(),2);
    BOOST_CHECK(abs(end_point(0)-mpfr(0)) < 1e-5);
    BOOST_CHECK(abs(end_point(1)-mpfr(0)) < 1e-5);


    start_point << mpfr(1), mpfr(-1);
    tracking_success = tracker.TrackPath(end_point,
                      t_start, t_end, start_point);

    BOOST_CHECK(tracking_success==bertini::SuccessCode::Success);
    BOOST_CHECK_EQUAL(end_point.size(),2);
    BOOST_CHECK(abs(end_point(0)-mpfr(0)) < 1e-5);
    BOOST_CHECK(abs(end_point(1)-mpfr(0)) < 1e-5);

    t_start = mpfr(-1);
    start_point << mpfr(-1), mpfr(0,-1);
    tracking_success = tracker.TrackPath(end_point,
                      t_start, t_end, start_point);

    BOOST_CHECK(tracking_success==bertini::SuccessCode::Success);
    BOOST_CHECK_EQUAL(end_point.size(),2);
    BOOST_CHECK(abs(end_point(0)-mpfr(0)) < 1e-5);
    BOOST_CHECK(abs(end_point(1)-mpfr(0)) < 1e-5);

    start_point << mpfr(-1), mpfr(0,1);
    tracking_success = tracker.TrackPath(end_point,
                      t_start, t_end, start_point);

    BOOST_CHECK(tracking_success==bertini::SuccessCode::Success);
    BOOST_CHECK_EQUAL(end_point.size(),2);
    BOOST_CHECK(abs(end_point(0)-mpfr(0)) < 1e-5);
    BOOST_CHECK(abs(end_point(1)-mpfr(0)) < 1e-5);
}




/*
1.  Goal:  Handle a singular start point?
Expected Behavior:  Doesn't start tracking.
System:
  f = x^2 + (1-t)*x;
  g = y^2 + (1-t)*y;
Start t:   1
Start point:  (0,0)
End t:   0
End point:  N/A
*/
BOOST_AUTO_TEST_CASE(AMP_tracker_doesnt_start_from_singular_start_point)
{
    DefaultPrecision(30);
    using namespace bertini::tracking;

    Var x = Variable::Make("x");
    Var y = Variable::Make("y");
    Var t = Variable::Make("t");

    System sys;

    VariableGroup v{x,y};

    sys.AddFunction(pow(x,2) + (1-t)*x);
    sys.AddFunction(pow(y,2) + (1-t)*y);
    sys.AddPathVariable(t);
    sys.AddVariableGroup(v);

    auto AMP = bertini::tracking::AMPConfigFrom(sys);

    bertini::tracking::AMPTracker tracker(sys);


    SteppingConfig stepping_preferences;
    NewtonConfig newton_preferences;


    tracker.Setup(Predictor::Euler,
                    1e-5,
                    1e5,
                    stepping_preferences,
                    newton_preferences);

    tracker.PrecisionSetup(AMP);

    mpfr t_start(1);
    mpfr t_end(0);

    Vec<mpfr> start_point(2);
    Vec<mpfr> end_point;

    bertini::SuccessCode tracking_success;


    start_point << mpfr(0), mpfr(0);
    tracking_success = tracker.TrackPath(end_point,
                      t_start, t_end, start_point);

    BOOST_CHECK(tracking_success==bertini::SuccessCode::SingularStartPoint);
    BOOST_CHECK_EQUAL(end_point.size(),0);
}



BOOST_AUTO_TEST_CASE(AMP_tracker_tracking_DOES_SOMETHING_PREDICTABLE_from_near_to_singular_start_point)
{
    DefaultPrecision(30);
    using namespace bertini::tracking;

    Var x = Variable::Make("x");
    Var y = Variable::Make("y");
    Var t = Variable::Make("t");

    System sys;

    VariableGroup v{x,y};

    sys.AddFunction(pow(x,2) + (1-t)*x);
    sys.AddFunction(pow(y,2) + (1-t)*y);
    sys.AddPathVariable(t);
    sys.AddVariableGroup(v);

    auto AMP = bertini::tracking::AMPConfigFrom(sys);

    bertini::tracking::AMPTracker tracker(sys);


    SteppingConfig stepping_preferences;
    NewtonConfig newton_preferences;

    stepping_preferences.max_num_steps = 1e2;

    tracker.Setup(Predictor::Euler,
                    1e-5,
                    1e5,
                    stepping_preferences,
                    newton_preferences);

    tracker.PrecisionSetup(AMP);

    mpfr t_start(1);
    mpfr t_end(0);

    Vec<mpfr> start_point(2);
    Vec<mpfr> end_point;

    bertini::SuccessCode tracking_success;

    start_point << mpfr("1e-28"), mpfr("1e-28");
    tracking_success = tracker.TrackPath(end_point,
                      t_start, t_end, start_point);

    BOOST_CHECK(tracking_success!=bertini::SuccessCode::Success && tracking_success!=bertini::SuccessCode::NeverStarted);
    BOOST_CHECK_EQUAL(end_point.size(),0);
}



/*
2.  Goal:  Make sure we can handle a simple, mixed (x,y in both polynomials), nonhomogeneous system.
Expected Behavior:  Success.
System:
  f = x^2 + (1-t)*x - 1;
 g = y^2 + (1-t)*x*y - 2;
Start t:  1
Start point:  (1, 1.414)
End t:  0
End point:  (6.180339887498949e-01, 1.138564265110173e+00)
(Using Bertini default tracking tolerances.)
*/
BOOST_AUTO_TEST_CASE(AMP_simple_nonhomogeneous_system_trackable_initialprecision16)
{
    DefaultPrecision(16);
    using namespace bertini::tracking;

    Var x = Variable::Make("x");
    Var y = Variable::Make("y");
    Var t = Variable::Make("t");

    System sys;

    VariableGroup v{x,y};

    sys.AddFunction(pow(x,2) + (1-t)*x - 1);
    sys.AddFunction(pow(y,2) + (1-t)*x*y - 2);
    sys.AddPathVariable(t);
    sys.AddVariableGroup(v);

    auto AMP = bertini::tracking::AMPConfigFrom(sys);

    bertini::tracking::AMPTracker tracker(sys);


    SteppingConfig stepping_preferences;
    NewtonConfig newton_preferences;


    tracker.Setup(Predictor::Euler,
                    1e-5,
                    1e5,
                    stepping_preferences,
                    newton_preferences);

    tracker.PrecisionSetup(AMP);

    mpfr t_start(1);
    mpfr t_end(0);

    Vec<mpfr> start_point(2);
    Vec<mpfr> end_point;

    bertini::SuccessCode tracking_success;


    start_point << mpfr(1), mpfr("1.41421356237309504880168872421");
    tracking_success = tracker.TrackPath(end_point,
                      t_start, t_end, start_point);

    BOOST_CHECK(tracking_success==bertini::SuccessCode::Success);
    BOOST_CHECK_EQUAL(end_point.size(),2);
    BOOST_CHECK(abs(end_point(0)-mpfr("6.180339887498949e-01")) < 1e-5);
    BOOST_CHECK(abs(end_point(1)-mpfr("1.138564265110173e+00")) < 1e-5);
}



BOOST_AUTO_TEST_CASE(AMP_simple_nonhomogeneous_system_trackable_initialprecision30_tighter_track_tol)
{
    DefaultPrecision(30);
    using namespace bertini::tracking;

    Var x = Variable::Make("x");
    Var y = Variable::Make("y");
    Var t = Variable::Make("t");

    System sys;

    VariableGroup v{x,y};

    sys.AddFunction(pow(x,2) + (1-t)*x - 1);
    sys.AddFunction(pow(y,2) + (1-t)*x*y - 2);
    sys.AddPathVariable(t);
    sys.AddVariableGroup(v);

    auto AMP = bertini::tracking::AMPConfigFrom(sys);

    bertini::tracking::AMPTracker tracker(sys);


    SteppingConfig stepping_preferences;
    NewtonConfig newton_preferences;

    newton_preferences.max_num_newton_iterations = 6;

    tracker.Setup(Predictor::Euler,
                    1e-30,
                    1e5,
                    stepping_preferences,
                    newton_preferences);

    tracker.PrecisionSetup(AMP);

    mpfr t_start(1);
    mpfr t_end(0);

    DefaultPrecision(30);
    Vec<mpfr> start_point(2);
    Vec<mpfr> end_point;

    bertini::SuccessCode tracking_success;


    start_point << mpfr(1), mpfr("1.41421356237309504880168872421");
    tracking_success = tracker.TrackPath(end_point,
                      t_start, t_end, start_point);

    DefaultPrecision(40);

    Vec<mpfr> true_solution(2);
    true_solution <<  mpfr("0.61803398874989484820458683436563811772030918"), mpfr("1.13856426511017256414753784441721594451116198");


    BOOST_CHECK(tracking_success==bertini::SuccessCode::Success);
    BOOST_CHECK_EQUAL(end_point.size(),2);
    BOOST_CHECK(abs(end_point(0)-true_solution(0)) < 1e-30);
    BOOST_CHECK(abs(end_point(1)-true_solution(1)) < 1e-30);

    BOOST_CHECK( (end_point - true_solution).norm() < 1e-30);
}



BOOST_AUTO_TEST_CASE(AMP_simple_nonhomogeneous_system_trackable_initialprecision30)
{
    DefaultPrecision(30);
    using namespace bertini::tracking;

    Var x = Variable::Make("x");
    Var y = Variable::Make("y");
    Var t = Variable::Make("t");

    System sys;

    VariableGroup v{x,y};

    sys.AddFunction(pow(x,2) + (1-t)*x - 1);
    sys.AddFunction(pow(y,2) + (1-t)*x*y - 2);
    sys.AddPathVariable(t);
    sys.AddVariableGroup(v);

    auto AMP = bertini::tracking::AMPConfigFrom(sys);

    bertini::tracking::AMPTracker tracker(sys);


    SteppingConfig stepping_preferences;
    NewtonConfig newton_preferences;


    tracker.Setup(Predictor::Euler,
                    1e-5,
                    1e5,
                    stepping_preferences,
                    newton_preferences);

    tracker.PrecisionSetup(AMP);

    mpfr t_start(1);
    mpfr t_end(0);

    Vec<mpfr> start_point(2);
    Vec<mpfr> end_point;

    bertini::SuccessCode tracking_success;
    tracker.PrecisionPreservation(true);

    start_point << mpfr(1), mpfr("1.414");
    tracking_success = tracker.TrackPath(end_point,
                      t_start, t_end, start_point);

    BOOST_CHECK_EQUAL(DefaultPrecision(),30);
    BOOST_CHECK(tracking_success==bertini::SuccessCode::Success);
    BOOST_CHECK_EQUAL(end_point.size(),2);
    BOOST_CHECK(abs(end_point(0)-mpfr("6.180339887498949e-01")) < 1e-5);
    BOOST_CHECK(abs(end_point(1)-mpfr("1.138564265110173e+00")) < 1e-5);
}



BOOST_AUTO_TEST_CASE(AMP_simple_nonhomogeneous_system_trackable_initialprecision100)
{
    DefaultPrecision(100);
    using namespace bertini::tracking;

    Var x = Variable::Make("x");
    Var y = Variable::Make("y");
    Var t = Variable::Make("t");

    System sys;

    VariableGroup v{x,y};

    sys.AddFunction(pow(x,2) + (1-t)*x - 1);
    sys.AddFunction(pow(y,2) + (1-t)*x*y - 2);
    sys.AddPathVariable(t);
    sys.AddVariableGroup(v);



    bertini::tracking::AMPTracker tracker(sys);


    SteppingConfig stepping_preferences;
    NewtonConfig newton_preferences;


    tracker.Setup(Predictor::Euler,
                    1e-5,
                    1e5,
                    stepping_preferences,
                    newton_preferences);
    tracker.PrecisionPreservation(true);
    auto AMP = bertini::tracking::AMPConfigFrom(sys);
    tracker.PrecisionSetup(AMP);

    mpfr t_start(1);
    mpfr t_end(0);

    Vec<mpfr> start_point(2);
    Vec<mpfr> end_point;

    bertini::SuccessCode tracking_success;


    start_point << mpfr(1), mpfr("1.414");
    tracking_success = tracker.TrackPath(end_point,
                      t_start, t_end, start_point);

    BOOST_CHECK_EQUAL(DefaultPrecision(),100);
    BOOST_CHECK(tracking_success==bertini::SuccessCode::Success);
    BOOST_CHECK_EQUAL(end_point.size(),2);
    BOOST_CHECK(abs(end_point(0)-mpfr("6.180339887498949e-01")) < 1e-5);
    BOOST_CHECK(abs(end_point(1)-mpfr("1.138564265110173e+00")) < 1e-5);
}







/*
5.  Goal:  Fail when running into a singularity.
Expected Behavior:  Path failure near t=0.5.
Note:  There's a parameter in this system, which depends on the path variable.  This implicitly checks that functionality.
System:
  s= -1*(1-t) + 1*t;
 f = x^2-s;
 g = y^2-s;
Start t:  1
Start point:  (1,1)
End t:  0
End point:  N/A (Path should fail at t=0.5)
*/
BOOST_AUTO_TEST_CASE(AMP_tracker_fails_with_singularity_on_path)
{
    DefaultPrecision(30);
    using namespace bertini::tracking;

    Var x = Variable::Make("x");
    Var y = Variable::Make("y");
    Var t = Variable::Make("t");

    auto s = -1*(1-t) + 1*t;

    System sys;

    VariableGroup v{x,y};

    sys.AddFunction(pow(x,2) - s);
    sys.AddFunction(pow(y,2) - s);
    sys.AddPathVariable(t);
    sys.AddVariableGroup(v);



    bertini::tracking::AMPTracker tracker(sys);


    SteppingConfig stepping_preferences;
    NewtonConfig newton_preferences;


    tracker.Setup(Predictor::Euler,
                    1e-5,
                    1e5,
                    stepping_preferences,
                    newton_preferences);
    tracker.PrecisionPreservation(true);
    auto AMP = bertini::tracking::AMPConfigFrom(sys);
    tracker.PrecisionSetup(AMP);

    mpfr t_start(1);
    mpfr t_end(0);

    Vec<mpfr> start_point(2);
    Vec<mpfr> end_point;

    start_point << mpfr(1), mpfr(1);
    bertini::SuccessCode tracking_success = tracker.TrackPath(end_point,
                      t_start, t_end, start_point);

    BOOST_CHECK(tracking_success!=bertini::SuccessCode::Success);
    BOOST_CHECK_EQUAL(DefaultPrecision(),30);
}


// has two solutions:
//
// 1.
// x = -0.61803398874989484820458683
// y = 1.6180339887498948482045868
//
// 2.
// x = 0.16180339887498948482045868
// y = -0.6180339887498948482045868



BOOST_AUTO_TEST_CASE(AMP_track_total_degree_start_system)
{
    using namespace bertini::tracking;
    DefaultPrecision(30);

    Var x = Variable::Make("x");
    Var y = Variable::Make("y");
    Var t = Variable::Make("t");

    System sys;

    VariableGroup v{x,y};

    sys.AddVariableGroup(v);

    sys.AddFunction(x*y+1);
    sys.AddFunction(x+y-1);
    sys.Homogenize();
    sys.AutoPatch();

    BOOST_CHECK(sys.IsHomogeneous());
    BOOST_CHECK(sys.IsPatched());



    auto TD = bertini::start_system::TotalDegreeBinomial(sys);
    TD.Homogenize();
    BOOST_CHECK(TD.IsHomogeneous());
    BOOST_CHECK(TD.IsPatched());

    auto final_system = (1-t)*sys + t*TD;
    final_system.AddPathVariable(t);

    auto tracker = AMPTracker(final_system);
    SteppingConfig stepping_preferences;
    NewtonConfig newton_preferences;
    tracker.Setup(Predictor::Euler,
                    1e-5, 1e5,
                    stepping_preferences, newton_preferences);

    tracker.PrecisionSetup(bertini::tracking::AMPConfigFrom(final_system));
    tracker.PrecisionPreservation(true);
    mpfr t_start(1), t_end(0);
    std::vector<Vec<mpfr> > solutions;
    for (unsigned ii = 0; ii < TD.NumStartPoints(); ++ii)
    {
        auto start_point = TD.StartPoint<mpfr>(ii);

        Vec<mpfr> result;
        bertini::SuccessCode tracking_success = tracker.TrackPath(result,t_start,t_end,start_point);
        BOOST_CHECK(tracking_success==bertini::SuccessCode::Success);
        BOOST_CHECK_EQUAL(DefaultPrecision(),30);
        solutions.push_back(final_system.DehomogenizePoint(result));
    }

    Vec<mpfr> solution_1(2);
    solution_1 << mpfr("-0.61803398874989484820458683","0"), mpfr("1.6180339887498948482045868","0");

    Vec<mpfr> solution_2(2);
    solution_2 << mpfr("1.6180339887498948482045868","0"), mpfr("-0.6180339887498948482045868","0");

    unsigned num_occurences(0);
    for (auto s : solutions)
    {
        if ( (s-solution_1).norm() < real_mp("1e-5"))
            num_occurences++;
    }
    BOOST_CHECK_EQUAL(num_occurences,1);

    num_occurences = 0;
    for (auto s : solutions)
    {
        if ( (s-solution_2).norm() < real_mp("1e-5"))
            num_occurences++;
    }
    BOOST_CHECK_EQUAL(num_occurences,1);
}



std::vector<Vec<mpfr> > track_total_degree(bertini::tracking::AMPTracker const& tracker, bertini::start_system::TotalDegreeBinomial const& TD)
{
    [[maybe_unused]] auto initial_precision = DefaultPrecision();
    using namespace bertini::tracking;
    mpfr t_start(1), t_end(0);
    std::vector<Vec<mpfr> > solutions;
    for (unsigned ii = 0; ii < TD.NumStartPoints(); ++ii)
    {
        auto start_point = TD.StartPoint<mpfr>(ii);

        Vec<mpfr> result;
        bertini::SuccessCode tracking_success;

        tracking_success = tracker.TrackPath(result,t_start,t_end,start_point);
        BOOST_CHECK(tracking_success==bertini::SuccessCode::Success);
        solutions.push_back(tracker.GetSystem().DehomogenizePoint(result));
    }

    return solutions;
}

BOOST_AUTO_TEST_CASE(AMP_track_TD_functionalized)
{
    using namespace bertini::tracking;
    DefaultPrecision(30);

    Var x = Variable::Make("x");
    Var y = Variable::Make("y");
    Var t = Variable::Make("t");

    System sys;

    VariableGroup v{x,y};

    sys.AddVariableGroup(v);

    sys.AddFunction(x*y+1);
    sys.AddFunction(x+y-1);
    sys.Homogenize();
    sys.AutoPatch();

    BOOST_CHECK(sys.IsHomogeneous());
    BOOST_CHECK(sys.IsPatched());



    auto TD = bertini::start_system::TotalDegreeBinomial(sys);
    TD.Homogenize();
    BOOST_CHECK(TD.IsHomogeneous());
    BOOST_CHECK(TD.IsPatched());

    auto final_system = (1-t)*sys + t*TD;
    final_system.AddPathVariable(t);

    auto tracker = AMPTracker(final_system);
    SteppingConfig stepping_preferences;
    NewtonConfig newton_preferences;
    tracker.Setup(Predictor::Euler,
                    1e-5, 1e5,
                    stepping_preferences, newton_preferences);

    auto AMP = bertini::tracking::AMPConfigFrom(final_system);
    tracker.PrecisionSetup(AMP);
    tracker.PrecisionPreservation(true);
    auto solutions = track_total_degree(tracker, TD);

    BOOST_CHECK_EQUAL(DefaultPrecision(),30);
    Vec<mpfr> solution_1(2);
    solution_1 << mpfr("-0.61803398874989484820458683","0"), mpfr("1.6180339887498948482045868","0");

    Vec<mpfr> solution_2(2);
    solution_2 << mpfr("1.6180339887498948482045868","0"), mpfr("-0.6180339887498948482045868","0");

    unsigned num_occurences(0);
    for (auto s : solutions)
    {
        if ( (s-solution_1).norm() < real_mp("1e-5"))
            num_occurences++;
    }
    BOOST_CHECK_EQUAL(num_occurences,1);

    num_occurences = 0;
    for (auto s : solutions)
    {
        if ( (s-solution_2).norm() < real_mp("1e-5"))
            num_occurences++;
    }
    BOOST_CHECK_EQUAL(num_occurences,1);
}


BOOST_AUTO_TEST_CASE(AMP_tracker_track_circle_line_RKF45)
{
    // Regression test: RKF45 + AMPTracker used to throw MinimizeTrackingCost
    // because AdjustAMPStepSuccess capped max_precision at current_precision_,
    // collapsing the scan window to a single value that failed criterion B.
    DefaultPrecision(30);
    using namespace bertini::tracking;

    Var x = Variable::Make("x");
    Var y = Variable::Make("y");
    Var t = Variable::Make("t");

    System sys;
    VariableGroup v{x, y};
    sys.AddVariableGroup(v);
    sys.AddPathVariable(t);
    sys.AddFunction(t * (pow(x, 2) - 1) + (1 - t) * (pow(x, 2) + pow(y, 2) - 4));
    sys.AddFunction(t * (y - 1) + (1 - t) * (2 * x + 5 * y));

    auto AMP = bertini::tracking::AMPConfigFrom(sys);

    bertini::tracking::AMPTracker tracker(sys);
    SteppingConfig stepping_preferences;
    NewtonConfig newton_preferences;

    tracker.Setup(Predictor::RKF45,
                  1e-5,
                  1e5,
                  stepping_preferences,
                  newton_preferences);
    tracker.PrecisionSetup(AMP);

    mpfr t_start(1);
    mpfr t_end(0);

    Vec<mpfr> start_point(2);
    start_point << mpfr(1), mpfr(1);

    Vec<mpfr> end_point;
    bertini::SuccessCode tracking_success;
    tracking_success = tracker.TrackPath(end_point, t_start, t_end, start_point);

    BOOST_CHECK(tracking_success == bertini::SuccessCode::Success);
    BOOST_CHECK_EQUAL(end_point.size(), 2);
}


BOOST_AUTO_TEST_CASE(arithmetic_cost_double_precision_is_one)
{
    using namespace bertini::tracking;
    BOOST_CHECK_EQUAL(ArithmeticCost(bertini::DoublePrecision()), 1.0);
}

BOOST_AUTO_TEST_CASE(arithmetic_cost_increases_with_precision)
{
    using namespace bertini::tracking;
    BOOST_CHECK_GT(ArithmeticCost(30), 1.0);
    BOOST_CHECK_GT(ArithmeticCost(100), ArithmeticCost(30));
}

// StepsizeSatisfyingCriterionB(p, digits_B=50, newton=2, predictor=0) = 10^(-(50-p)*2).
// At p<=40 this is <= 1e-20, well below min_stepsize=1e-5, so those precisions are
// skipped.  Only p=50 survives (stepsize=1), so that must be the result.
BOOST_AUTO_TEST_CASE(minimize_tracking_cost_skips_precision_below_min_stepsize)
{
    DefaultPrecision(50);
    using namespace bertini::tracking;

    unsigned new_precision = 0;
    real_mp new_stepsize("0");
    real_mp min_stepsize("1e-5");
    real_mp max_stepsize("1");

    MinimizeTrackingCost(new_precision, new_stepsize,
                         bertini::DoublePrecision(), min_stepsize,
                         50u, max_stepsize,
                         50u, 2u, 0u);

    BOOST_CHECK_EQUAL(new_precision, 50u);
    BOOST_CHECK(new_stepsize >= min_stepsize);
}

// With min_stepsize=2, max_precision=30, digits_B=30, newton=2:
// criterion B gives at most stepsize=1 (at p=30), which is < 2, so nothing passes.
BOOST_AUTO_TEST_CASE(minimize_tracking_cost_throws_when_no_precision_satisfies_min_stepsize)
{
    DefaultPrecision(30);
    using namespace bertini::tracking;

    unsigned new_precision = 0;
    real_mp new_stepsize("0");
    real_mp min_stepsize("2");
    real_mp max_stepsize("10");

    BOOST_CHECK_THROW(
        MinimizeTrackingCost(new_precision, new_stepsize,
                             bertini::DoublePrecision(), min_stepsize,
                             30u, max_stepsize,
                             30u, 2u, 0u),
        std::runtime_error
    );
}

// Regression test for the AMP stepping deadlock (b2 #410).
//
// MinimizeTrackingCost throws when no (precision, stepsize) pair anywhere in the
// allowed window satisfies criterion B.  Both AMP adjusters catch that throw and
// report FailedToSelectPrecisionAndStepsize -- but the throw happens BEFORE either
// value is assigned, so current_precision_ and current_stepsize_ survive the failed
// step untouched.  The stepping loop used to treat that code like any other failed
// step and simply try again; with nothing changed, the retry was bit-identical, and
// TrackPath never returned.  Observed in the wild: 750k failed steps at a frozen
// precision of 20 and a frozen stepsize, one core pegged, no progress, forever.
//
// Here the window is emptied on purpose -- a tracking tolerance demanding ~40 digits
// against maximum_precision = 20 -- so no valid pair exists.  TrackPath must RETURN.
// The timeout is the regression guard: without the fix this case hangs rather than
// fails, which would wedge CI instead of reporting.
BOOST_AUTO_TEST_CASE(amp_tracker_terminates_when_no_precision_stepsize_pair_exists,
                     * boost::unit_test::timeout(60))
{
    DefaultPrecision(16);
    using namespace bertini::tracking;

    Var x = Variable::Make("x");
    Var y = Variable::Make("y");
    Var t = Variable::Make("t");

    System sys;
    VariableGroup v{x, y};
    sys.AddVariableGroup(v);
    sys.AddPathVariable(t);
    sys.AddFunction(t * (pow(x, 2) - 1) + (1 - t) * (pow(x, 2) + pow(y, 2) - 4));
    sys.AddFunction(t * (y - 1) + (1 - t) * (2 * x + 5 * y));

    auto AMP = bertini::tracking::AMPConfigFrom(sys);
    AMP.maximum_precision = 20;   // ceiling BELOW the digits the tolerance demands

    bertini::tracking::AMPTracker tracker(sys);
    SteppingConfig stepping_preferences;
    NewtonConfig newton_preferences;

    tracker.Setup(Predictor::Euler,
                  1e-40,          // ~40 digits required; the ceiling is 20
                  1e5,
                  stepping_preferences,
                  newton_preferences);
    tracker.PrecisionSetup(AMP);

    mpfr t_start(1);
    mpfr t_end(0);

    Vec<mpfr> start_point(2);
    start_point << mpfr(1), mpfr(1);

    Vec<mpfr> end_point;
    auto tracking_success = tracker.TrackPath(end_point, t_start, t_end, start_point);

    // The point of the test: it comes back at all, and it comes back a failure.
    BOOST_CHECK(tracking_success != bertini::SuccessCode::Success);
    BOOST_CHECK(tracking_success == bertini::SuccessCode::FailedToSelectPrecisionAndStepsize);
}

// The predicate the stepping loop consults.  A terminal code is one for which the
// tracker took no corrective action, so retrying repeats the identical step.
BOOST_AUTO_TEST_CASE(terminal_step_codes_are_exactly_the_ones_that_adjust_nothing)
{
    using namespace bertini::tracking;

    BOOST_CHECK(StepFailureIsTerminal(bertini::SuccessCode::FailedToSelectPrecisionAndStepsize));

    // every one of these leaves the tracker adjusted, so the loop may retry
    BOOST_CHECK(!StepFailureIsTerminal(bertini::SuccessCode::Success));
    BOOST_CHECK(!StepFailureIsTerminal(bertini::SuccessCode::HigherPrecisionNecessary));
    BOOST_CHECK(!StepFailureIsTerminal(bertini::SuccessCode::FailedToConverge));
    BOOST_CHECK(!StepFailureIsTerminal(bertini::SuccessCode::MatrixSolveFailure));
    BOOST_CHECK(!StepFailureIsTerminal(bertini::SuccessCode::MatrixSolveFailureFirstPartOfPrediction));
}

BOOST_AUTO_TEST_CASE(set_start_precision_overrides_to_higher_precision)
{
    DefaultPrecision(16);
    using namespace bertini::tracking;

    Var y = Variable::Make("y");
    Var t = Variable::Make("t");

    System sys;
    VariableGroup v{y};
    sys.AddFunction(y - t);
    sys.AddPathVariable(t);
    sys.AddVariableGroup(v);

    auto AMP = bertini::tracking::AMPConfigFrom(sys);
    bertini::tracking::AMPTracker tracker(sys);

    SteppingConfig stepping_preferences;
    NewtonConfig newton_preferences;
    tracker.Setup(Predictor::Euler, 1e-5, 1e5, stepping_preferences, newton_preferences);
    tracker.PrecisionSetup(AMP);
    tracker.SetStartPrecision(30);

    Vec<mpfr> y_start(1);
    y_start << mpfr(1);
    mpfr t_start(1), t_end(0);
    Vec<mpfr> y_end;

    auto code = tracker.TrackPath(y_end, t_start, t_end, y_start);
    BOOST_CHECK(code == bertini::SuccessCode::Success);
    BOOST_CHECK(abs(y_end(0) - mpfr(0)) < 1e-5);
}


// Tracked from all ones at t = 1.  Cube root: y in (1-t)(y^3 - 2) + t(y^3 - 1), to the cube
// root of 2 at t = 0, a smooth path that drops to double on its own.  Square root: (x, y) in
// x^2 - t, y - x, toward the double root at t = 0; the Jacobian's condition grows like 1/x, so
// a track to t = 1e-20 at tracking tolerance 1e-12 ends in multiple precision (30 digits),
// where the condition estimate uses the multiprecision probe direction.  (One unknown would
// not do: a 1x1 Jacobian has condition number 1.  And at a loose tolerance the corrector
// accepts points well off the path near the root, so the track never needs the digits.)
struct TestHomotopy
{
    enum class Kind { CubeRoot, SquareRoot };

    Var x = Variable::Make("x");
    Var y = Variable::Make("y");
    Var t = Variable::Make("t");
    System sys;
    double tracking_tolerance;
    mpfr t_end;

    explicit TestHomotopy(Kind kind = Kind::CubeRoot)
        : tracking_tolerance(kind == Kind::CubeRoot ? 1e-5 : 1e-12),
          t_end(kind == Kind::CubeRoot ? mpfr(0) : mpfr("1e-20"))
    {
        if (kind == Kind::CubeRoot)
        {
            sys.AddFunction((1 - t) * (pow(y, 3) - 2) + t * (pow(y, 3) - 1));
            sys.AddVariableGroup(VariableGroup{y});
        }
        else
        {
            sys.AddFunction(pow(x, 2) - t);
            sys.AddFunction(y - x);
            sys.AddVariableGroup(VariableGroup{x, y});
        }
        sys.AddPathVariable(t);
    }

    // Every tracker made here draws the same condition-number probe direction: the same seed,
    // at the same precision.
    bertini::tracking::AMPTracker MakeTracker() const
    {
        using namespace bertini::tracking;
        DefaultPrecision(30);
        bertini::ReseedThisThread(20261005);
        AMPTracker tracker(sys);
        tracker.Setup(Predictor::RKF45, tracking_tolerance, 1e5, SteppingConfig(), NewtonConfig());
        tracker.PrecisionSetup(AMPConfigFrom(sys));
        return tracker;
    }
};

// Everything a track leaves behind that a caller can read: the code, the step count, the
// precision, the step size, the latest condition-number estimate (which is computed from the
// probe direction) and the endpoint, compared bit for bit and precision for precision.
struct TrackOutcome
{
    bertini::SuccessCode code;
    unsigned steps;
    unsigned precision;
    real_mp stepsize;
    double condition_number;
    Vec<mpfr> endpoint;
};

TrackOutcome Track(bertini::tracking::AMPTracker const& tracker, unsigned start_digits,
                   mpfr const& t_end)
{
    DefaultPrecision(start_digits);
    Vec<mpfr> start(tracker.NumVariables());
    for (Eigen::Index ii = 0; ii < start.size(); ++ii)
        start(ii) = mpfr(1);
    Vec<mpfr> endpoint;
    auto code = tracker.TrackPath(endpoint, mpfr(1), t_end, start);
    return { code, tracker.NumTotalStepsTaken(), tracker.Precision(),
             tracker.CurrentStepsize(), static_cast<double>(tracker.LatestConditionNumber()),
             endpoint };
}

void CheckIdentical(TrackOutcome const& a, TrackOutcome const& b)
{
    BOOST_CHECK(a.code == b.code);
    BOOST_CHECK_EQUAL(a.steps, b.steps);
    BOOST_CHECK_EQUAL(a.precision, b.precision);
    BOOST_CHECK_EQUAL(a.condition_number, b.condition_number);
    BOOST_CHECK_EQUAL(a.stepsize.precision(), b.stepsize.precision());
    BOOST_CHECK(a.stepsize == b.stepsize);
    BOOST_REQUIRE_EQUAL(a.endpoint.size(), b.endpoint.size());
    for (Eigen::Index ii = 0; ii < a.endpoint.size(); ++ii)
    {
        BOOST_CHECK_EQUAL(a.endpoint(ii).precision(), b.endpoint(ii).precision());
        BOOST_CHECK(a.endpoint(ii) == b.endpoint(ii));
    }
}



/**
A track's result does not depend on what the tracker tracked before it (#378).

A tracker is reused path after path -- by the zero-dim solver on each thread, by every
endgame, and by anyone driving one by hand.  Until 4.0 the first step of a track was built at
the precision the PREVIOUS track ended in, and kept that precision, so the same path tracked
by the same tracker gave different bits depending on its predecessor; a threaded solve, where
the scheduler picks each thread's predecessors, was irreproducible.  Every pairing of where the
previous track ended and where this one starts: above, at and below it, double and not.
*/
BOOST_AUTO_TEST_CASE(a_track_does_not_depend_on_the_track_before_it)
{
    using Kind = TestHomotopy::Kind;
    // (digits the previous track starts at, digits this track starts at)
    std::vector<std::pair<unsigned, unsigned>> const pairings{
        {60, 16}, {60, 30}, {16, 30}, {30, 16}, {30, 60}, {40, 30},
        // below the 30 digits the probe direction was drawn at: a drop that rounds it
        {20, 30}, {20, 60}, {20, 16}};

    // the cube root ends in double; the square root, stopped just short of its double root,
    // ends in multiple precision
    for (auto const kind : {Kind::CubeRoot, Kind::SquareRoot})
    {
        TestHomotopy h(kind);
        mpfr const& t_end = h.t_end;

        for (auto const& [before_digits, digits] : pairings)
        {
            BOOST_TEST_CONTEXT((kind == Kind::CubeRoot ? "cube root" : "square root")
                               << ", previous track starts at " << before_digits
                               << " digits, this one at " << digits)
            {
                auto used = h.MakeTracker();
                // preserved, the previous track ends where it started -- elsewhere than this one
                used.PrecisionPreservation(true);
                auto const before = Track(used, before_digits, mpfr(0.5));
                used.PrecisionPreservation(false);
                BOOST_REQUIRE(before.code == bertini::SuccessCode::Success);
                BOOST_REQUIRE_NE(before.precision, digits);

                auto const after_another = Track(used, digits, t_end);

                auto fresh = h.MakeTracker();
                auto const first_ever = Track(fresh, digits, t_end);

                BOOST_CHECK(first_ever.code == bertini::SuccessCode::Success);
                if (kind == Kind::SquareRoot)   // the premise of this half
                    BOOST_CHECK_GT(first_ever.precision, 16u);
                CheckIdentical(after_another, first_ever);
            }
        }
    }
}


// The precision, the time and the point after each successful step.
struct StepRecorder : public bertini::Observer<bertini::tracking::AMPTracker>
{
    using Emitter = bertini::tracking::TrackerTraits<bertini::tracking::AMPTracker>::EventEmitterType;

    std::vector<unsigned> precisions; ///< The working precision after each successful step.
    std::vector<bertini::complex_mp> times; ///< The time after each successful step.
    std::vector<Vec<bertini::complex_mp>> points; ///< The point after each successful step.
    bertini::SuccessCode code = bertini::SuccessCode::NeverStarted; ///< How the track ended, set by whoever tracked.

    bertini::ObserveResult Observe(bertini::AnyEvent const& e) override
    {
        if (auto p = dynamic_cast<const bertini::tracking::SuccessfulStep<Emitter>*>(&e))
        {
            precisions.push_back(p->Get().Precision());
            times.push_back(p->Get().CurrentTime());
            points.push_back(p->Get().CurrentPoint());
        }
        return bertini::ObserveResult::KeepObserving;
    }
};

// Checks that two tracks took the same steps: the same precision at each, and the same time
// and point, bit for bit and precision for precision.
void CheckSameSteps(StepRecorder const& a, StepRecorder const& b)
{
    BOOST_REQUIRE_EQUAL(a.precisions.size(), b.precisions.size());
    for (std::size_t step = 0; step < a.precisions.size(); ++step)
    {
        BOOST_TEST_CONTEXT("step " << step)
        {
            BOOST_CHECK_EQUAL(a.precisions[step], b.precisions[step]);
            BOOST_CHECK_EQUAL(bertini::Precision(a.times[step]), bertini::Precision(b.times[step]));
            BOOST_CHECK(a.times[step] == b.times[step]);
            BOOST_REQUIRE_EQUAL(a.points[step].size(), b.points[step].size());
            for (Eigen::Index ii = 0; ii < a.points[step].size(); ++ii)
            {
                BOOST_CHECK_EQUAL(bertini::Precision(a.points[step](ii)), bertini::Precision(b.points[step](ii)));
                BOOST_CHECK(a.points[step](ii) == b.points[step](ii));
            }
        }
    }
}

// The cyclic 4-roots system, homogenized and patched, joined by a straight line to a binomial
// start system.  Its solutions form curves, so its paths end at singular points, where the
// adaptive precision rule chooses precisions by criterion B, which reads the order of the
// predictor.
struct CyclicFourHomotopy
{
    System target;
    bertini::start_system::TotalDegreeBinomial start;
    System homotopy;

    CyclicFourHomotopy()
    {
        DefaultPrecision(30);
        // the streams ReseedThisThread gives are derived from the global seed
        bertini::SetGlobalSeed(20270101);
        bertini::ReseedThisThread(0);
        std::vector<Var> const x{ Variable::Make("x0"), Variable::Make("x1"),
                                  Variable::Make("x2"), Variable::Make("x3") };
        target.AddVariableGroup(VariableGroup{ x[0], x[1], x[2], x[3] });
        for (unsigned length = 1; length < 4; ++length)
        {
            std::shared_ptr<bertini::node::Node> function;
            for (unsigned first = 0; first < 4; ++first)
            {
                std::shared_ptr<bertini::node::Node> product = x[first];
                for (unsigned k = 1; k < length; ++k)
                    product = product * x[(first + k) % 4];
                function = function ? function + product : product;
            }
            target.AddFunction(function);
        }
        target.AddFunction(x[0] * x[1] * x[2] * x[3] - 1);
        target.Homogenize();
        target.AutoPatch();

        start = bertini::start_system::TotalDegreeBinomial(target);
        start.Homogenize();
        homotopy = bertini::MakeStraightLineHomotopy(target, start,
                       bertini::Gamma::Value(bertini::ExactNumber(bertini::complex_mp("0.6", "0.8"))), "t");
    }
};

// An adaptive tracker built in memory in which every byte was set to a given value first, so
// that a member its constructor does not write holds that value rather than whatever the
// memory held before.  Set up with RKF45, the default predictor.
class TrackerInFilledMemory
{
public:
    TrackerInFilledMemory(System const& sys, double tracking_tolerance, unsigned char fill)
        : storage_(::operator new(sizeof(bertini::tracking::AMPTracker), Alignment()))
    {
        using namespace bertini::tracking;
        // Through a volatile pointer: a compiler may drop plain stores to memory that an object's
        // constructor is about to take over, since the object's life has not begun.
        auto* const bytes = static_cast<unsigned char volatile*>(storage_);
        for (std::size_t ii = 0; ii < sizeof(AMPTracker); ++ii)
            bytes[ii] = fill;
        DefaultPrecision(30);
        bertini::ReseedThisThread(20261005);
        tracker_ = new (storage_) AMPTracker(sys);
        tracker_->Setup(Predictor::RKF45, tracking_tolerance, 1e5, SteppingConfig(), NewtonConfig());
        tracker_->PrecisionSetup(AMPConfigFrom(sys));
    }

    ~TrackerInFilledMemory()
    {
        tracker_->~AMPTracker();
        ::operator delete(storage_, Alignment());
    }

    TrackerInFilledMemory(TrackerInFilledMemory const&) = delete;
    TrackerInFilledMemory& operator=(TrackerInFilledMemory const&) = delete;

    bertini::tracking::AMPTracker& Get() { return *tracker_; }

private:
    static std::align_val_t Alignment() { return std::align_val_t(alignof(bertini::tracking::AMPTracker)); }

    void* storage_;
    bertini::tracking::AMPTracker* tracker_ = nullptr;
};


/**
A track does not depend on the memory its tracker was built in.

The precision rule reads the order of the predictor.  It was once copied into a member of the
tracker that was written only when the predictor was changed, so a tracker built with the
default predictor, RKF45, and set up with it read whatever its memory held: zero in fresh
memory, anything in reused memory.  Two identical solves in one process then left double
precision for 20 digits in one and 30 in the other, at the same step of the same path.  Here
one path is tracked by trackers built in memory filled with different bytes, and compared step
by step with a tracker that was given another predictor before RKF45.  With the order read as
zero, this path leaves double for 30 digits rather than 20.
*/
BOOST_AUTO_TEST_CASE(a_track_does_not_depend_on_the_memory_its_tracker_was_built_in)
{
    using namespace bertini::tracking;
    CyclicFourHomotopy const h;
    double const tracking_tolerance = 1e-8;

    auto TrackAndRecord = [&h](AMPTracker& tracker, unsigned start_index)
    {
        auto recorder = std::make_shared<StepRecorder>();
        tracker.AddObserver(recorder);
        DefaultPrecision(16);   // the start point is in double, as the solver's are
        auto const start_point = h.start.StartPoint<mpfr>(start_index);
        Vec<mpfr> endpoint;
        recorder->code = tracker.TrackPath(endpoint, mpfr(1), mpfr(0), start_point);
        tracker.RemoveObserver(*recorder);
        return recorder;
    };

    DefaultPrecision(30);
    bertini::ReseedThisThread(20261005);
    AMPTracker given_another_predictor_first(h.homotopy);
    given_another_predictor_first.SetPredictor(Predictor::Euler);
    given_another_predictor_first.Setup(Predictor::RKF45, tracking_tolerance, 1e5, SteppingConfig(), NewtonConfig());
    given_another_predictor_first.PrecisionSetup(AMPConfigFrom(h.homotopy));

    std::vector<unsigned char> const fills{0x00, 0xFF, 0x5A};
    std::vector<std::unique_ptr<TrackerInFilledMemory>> built;
    for (auto const fill : fills)
        built.push_back(std::make_unique<TrackerInFilledMemory>(h.homotopy, tracking_tolerance, fill));

    // a path on which the order of the predictor decides a precision
    unsigned const start_index = 6;
    auto const reference = TrackAndRecord(given_another_predictor_first, start_index);
    BOOST_REQUIRE(!reference->precisions.empty());
    BOOST_CHECK_GT(*std::max_element(reference->precisions.begin(), reference->precisions.end()), 16u);
    for (std::size_t which = 0; which < fills.size(); ++which)
    {
        BOOST_TEST_CONTEXT("memory filled with " << static_cast<unsigned>(fills[which]))
        {
            auto const record = TrackAndRecord(built[which]->Get(), start_index);
            BOOST_CHECK(record->code == reference->code);
            CheckSameSteps(*record, *reference);
        }
    }
}


/**
The step size is held at the tracker's working precision.

An assignment takes its source's precision (preserve_related_precision), so a step size
assigned from a number of another precision carries that precision into every product it
enters.  Checked after tracks that end in double and in multiple precision, each after a
predecessor at another precision.
*/
BOOST_AUTO_TEST_CASE(the_step_size_is_at_the_working_precision_after_a_track)
{
    using Kind = TestHomotopy::Kind;
    for (auto const kind : {Kind::CubeRoot, Kind::SquareRoot})
    {
        TestHomotopy h(kind);
        mpfr const& t_end = h.t_end;
        auto tracker = h.MakeTracker();
        for (unsigned digits : {60u, 30u, 16u, 40u, 16u, 20u})
        {
            BOOST_TEST_CONTEXT((kind == Kind::CubeRoot ? "cube root" : "square root")
                               << ", starting at " << digits << " digits")
            {
                auto const outcome = Track(tracker, digits, t_end);
                BOOST_REQUIRE(outcome.code == bertini::SuccessCode::Success);
                BOOST_CHECK_EQUAL(outcome.stepsize.precision(), outcome.precision);
            }
        }
    }
}


/**
A track leaves the thread's precision as it found it (#119).

The adaptive tracker sets the thread's precision as it changes its own; it used to leave it at the
precision the track ended at, so what the caller made next came out at that precision.  Checked
on tracks whose precision ends above where it started (the square root, from double) and below
(the cube root, which ends in double).
*/
BOOST_AUTO_TEST_CASE(a_track_leaves_the_thread_precision_as_it_found_it)
{
    using Kind = TestHomotopy::Kind;
    for (auto const kind : {Kind::CubeRoot, Kind::SquareRoot})
    {
        TestHomotopy h(kind);
        auto tracker = h.MakeTracker();
        for (unsigned digits : {16u, 30u, 60u})
        {
            BOOST_TEST_CONTEXT((kind == Kind::CubeRoot ? "cube root" : "square root")
                               << ", starting at " << digits << " digits")
            {
                auto const outcome = Track(tracker, digits, h.t_end);   // sets the thread's precision to digits
                BOOST_REQUIRE(outcome.code == bertini::SuccessCode::Success);
                BOOST_CHECK_EQUAL(bertini::ThreadPrecision(), digits);
                // the premise: the track ended elsewhere
                if (kind == Kind::SquareRoot && digits == 16u)
                    BOOST_CHECK_GT(outcome.precision, digits);
                if (kind == Kind::CubeRoot && digits > 16u)
                    BOOST_CHECK_LT(outcome.precision, digits);
            }
        }
    }
}



// x^2 + (1-t)x, y^2 + (1-t)y.  At t = 1 the start point (0, 0) is a double root: its refinement
// raises the precision until it gives up with SingularStartPoint, so the track fails during its
// initialization.  At t = 1/2 the point (-1/2, -1/2) is a regular root, tracked to t = 1/4.
struct SingularAndRegularStarts
{
    Var x = Variable::Make("x");
    Var y = Variable::Make("y");
    Var t = Variable::Make("t");
    System sys;

    SingularAndRegularStarts()
    {
        sys.AddFunction(pow(x, 2) + (1 - t) * x);
        sys.AddFunction(pow(y, 2) + (1 - t) * y);
        sys.AddPathVariable(t);
        sys.AddVariableGroup(VariableGroup{x, y});
    }

    bertini::tracking::AMPTracker MakeTracker() const
    {
        using namespace bertini::tracking;
        AMPTracker tracker(sys);
        tracker.Setup(Predictor::RKF45, 1e-5, 1e5, SteppingConfig(), NewtonConfig());
        tracker.PrecisionSetup(AMPConfigFrom(sys));
        return tracker;
    }

    static bertini::SuccessCode TrackSingular(bertini::tracking::AMPTracker const& tracker)
    {
        DefaultPrecision(30);
        Vec<mpfr> start(2);
        start << mpfr(0), mpfr(0);
        Vec<mpfr> end;
        return tracker.TrackPath(end, mpfr(1), mpfr(0), start);
    }

    static bertini::SuccessCode TrackRegular(bertini::tracking::AMPTracker const& tracker)
    {
        DefaultPrecision(16);
        Vec<mpfr> start(2);
        start << mpfr("-0.5"), mpfr("-0.5");
        Vec<mpfr> end;
        return tracker.TrackPath(end, mpfr("0.5"), mpfr("0.25"), start);
    }
};



/**
A precision recorder attached once reports every track.

Each recorder starts afresh when a track begins and stays attached, so after a track whose
start-point refinement raised the precision, the next track, which raises nothing, says so.
*/
BOOST_AUTO_TEST_CASE(a_precision_recorder_attached_once_reports_every_track)
{
    using namespace bertini::tracking;
    SingularAndRegularStarts h;
    auto tracker = h.MakeTracker();
    FirstPrecisionRecorder<AMPTracker> first;
    MinMaxPrecisionRecorder<AMPTracker> min_max;
    tracker.AddObserver(first);
    tracker.AddObserver(min_max);

    BOOST_REQUIRE(SingularAndRegularStarts::TrackSingular(tracker) == bertini::SuccessCode::SingularStartPoint);
    BOOST_CHECK(first.DidPrecisionIncrease());
    BOOST_CHECK_EQUAL(first.StartPrecision(), 30u);
    BOOST_CHECK_EQUAL(min_max.MinPrecision(), 30u);
    BOOST_CHECK_GT(min_max.MaxPrecision(), 30u);

    BOOST_REQUIRE(SingularAndRegularStarts::TrackRegular(tracker) == bertini::SuccessCode::Success);
    BOOST_CHECK(!first.DidPrecisionIncrease());
    BOOST_CHECK_EQUAL(first.StartPrecision(), 16u);
    BOOST_CHECK_EQUAL(min_max.MinPrecision(), 16u);
    BOOST_CHECK_EQUAL(min_max.MaxPrecision(), 16u);
}


/**
A track whose initialization fails is recorded as itself, not as the track before it.

The start-point refinement comes before TrackingStarted, and a failed refinement ends the track
before TrackingStarted is ever sent.  The record starts at the track's Initializing event, so a
recorder that saw an earlier track reports the failed one exactly as a fresh recorder does.
*/
BOOST_AUTO_TEST_CASE(a_track_that_fails_to_initialize_is_recorded_as_itself)
{
    using namespace bertini::tracking;
    SingularAndRegularStarts h;

    auto used = h.MakeTracker();
    FirstPrecisionRecorder<AMPTracker> used_first;
    MinMaxPrecisionRecorder<AMPTracker> used_min_max;
    used.AddObserver(used_first);
    used.AddObserver(used_min_max);
    BOOST_REQUIRE(SingularAndRegularStarts::TrackRegular(used) == bertini::SuccessCode::Success);
    BOOST_REQUIRE(SingularAndRegularStarts::TrackSingular(used) == bertini::SuccessCode::SingularStartPoint);

    auto fresh = h.MakeTracker();
    FirstPrecisionRecorder<AMPTracker> fresh_first;
    MinMaxPrecisionRecorder<AMPTracker> fresh_min_max;
    fresh.AddObserver(fresh_first);
    fresh.AddObserver(fresh_min_max);
    BOOST_REQUIRE(SingularAndRegularStarts::TrackSingular(fresh) == bertini::SuccessCode::SingularStartPoint);

    BOOST_CHECK_EQUAL(used_first.DidPrecisionIncrease(), fresh_first.DidPrecisionIncrease());
    BOOST_CHECK_EQUAL(used_first.StartPrecision(), fresh_first.StartPrecision());
    BOOST_CHECK_EQUAL(used_first.NextPrecision(), fresh_first.NextPrecision());
    BOOST_CHECK(used_first.TimeOfIncrease() == fresh_first.TimeOfIncrease());
    BOOST_CHECK_EQUAL(used_min_max.MinPrecision(), fresh_min_max.MinPrecision());
    BOOST_CHECK_EQUAL(used_min_max.MaxPrecision(), fresh_min_max.MaxPrecision());
}


BOOST_AUTO_TEST_CASE(set_start_precision_clear_restores_default_behavior)
{
    DefaultPrecision(30);
    using namespace bertini::tracking;

    Var y = Variable::Make("y");
    Var t = Variable::Make("t");

    System sys;
    VariableGroup v{y};
    sys.AddFunction(y - t);
    sys.AddPathVariable(t);
    sys.AddVariableGroup(v);

    auto AMP = bertini::tracking::AMPConfigFrom(sys);
    bertini::tracking::AMPTracker tracker(sys);

    SteppingConfig stepping_preferences;
    NewtonConfig newton_preferences;
    tracker.Setup(Predictor::Euler, 1e-5, 1e5, stepping_preferences, newton_preferences);
    tracker.PrecisionSetup(AMP);
    tracker.SetStartPrecision(50);
    tracker.SetStartPrecision(); // clear override

    Vec<mpfr> y_start(1);
    y_start << mpfr(1);
    mpfr t_start(1), t_end(0);
    Vec<mpfr> y_end;

    auto code = tracker.TrackPath(y_end, t_start, t_end, y_start);
    BOOST_CHECK(code == bertini::SuccessCode::Success);
    BOOST_CHECK(abs(y_end(0) - mpfr(0)) < 1e-5);
}


/**
A bare tracker honours a stop request, with no solver anywhere in sight.

The request is a fact about the process rather than about any one object, and tracking is
where it gets noticed -- between steps, which is the only place it can be noticed without
preempting mid-step.  A user driving a tracker directly is assumed to know what they are
doing; they get the same behaviour a solver gets, because it is the same check.
*/
BOOST_AUTO_TEST_CASE(a_stop_request_stops_a_bare_tracker)
{
    using namespace bertini::tracking;
    using Var = std::shared_ptr<bertini::node::Variable>;
    using Variable = bertini::node::Variable;
    using bertini::System;
    using bertini::VariableGroup;

    Var y = Variable::Make("y");
    Var t = Variable::Make("t");

    System sys;
    sys.AddFunction(y - t);
    sys.AddPathVariable(t);
    sys.AddVariableGroup(VariableGroup{y});

    AMPTracker tracker(sys);
    tracker.Setup(Predictor::Euler, 1e-5, 1e5, SteppingConfig(), NewtonConfig());
    tracker.PrecisionSetup(bertini::tracking::AMPConfigFrom(sys));

    bertini::Vec<bertini::complex_mp> start(1), result;
    start << bertini::complex_mp(1);

    bertini::ScopedStopRequest guard;
    bertini::RequestStop();

    auto const code = tracker.TrackPath(result, bertini::complex_mp(1),
                                        bertini::complex_mp("0.1"), start);

    BOOST_CHECK(code == bertini::SuccessCode::ExternallyTerminated);

    // and with the request withdrawn, the identical track succeeds
    bertini::ClearStopRequest();
    auto const after = tracker.TrackPath(result, bertini::complex_mp(1),
                                         bertini::complex_mp("0.1"), start);
    BOOST_CHECK(after == bertini::SuccessCode::Success);
}

/**
A bare tracker honours a wall-clock deadline with no solver anywhere.  A deadline already in
the past stops the track at its first step boundary with WallClockLimitReached and the
tracker still says where it was -- at the start, having taken no steps.  Clearing the
deadline makes the identical track succeed, and a generous deadline does not bite.
*/
BOOST_AUTO_TEST_CASE(a_wall_clock_deadline_stops_a_bare_tracker)
{
    using namespace bertini::tracking;
    using Var = std::shared_ptr<bertini::node::Variable>;
    using Variable = bertini::node::Variable;
    using bertini::System;
    using bertini::VariableGroup;

    Var y = Variable::Make("y");
    Var t = Variable::Make("t");

    System sys;
    sys.AddFunction(y - t);
    sys.AddPathVariable(t);
    sys.AddVariableGroup(VariableGroup{y});

    AMPTracker tracker(sys);
    tracker.Setup(Predictor::Euler, 1e-5, 1e5, SteppingConfig(), NewtonConfig());
    tracker.PrecisionSetup(bertini::tracking::AMPConfigFrom(sys));

    bertini::Vec<bertini::complex_mp> start(1), result;
    start << bertini::complex_mp(1);

    BOOST_CHECK(!tracker.MaxWallClockTime().has_value());
    tracker.SetMaxWallClockTime(std::chrono::steady_clock::now() - std::chrono::seconds(1));
    BOOST_CHECK(tracker.MaxWallClockTime().has_value());

    auto const code = tracker.TrackPath(result, bertini::complex_mp(1),
                                        bertini::complex_mp("0.1"), start);
    BOOST_CHECK(code == bertini::SuccessCode::WallClockLimitReached);
    BOOST_CHECK_EQUAL(tracker.NumTotalStepsTaken(), 0u);
    BOOST_CHECK(abs(tracker.CurrentTime() - bertini::complex_mp(1)) < 1e-30);
    BOOST_CHECK((tracker.CurrentPoint() - start).norm() < 1e-30);

    tracker.ClearMaxWallClockTime();
    BOOST_CHECK(!tracker.MaxWallClockTime().has_value());
    auto const after = tracker.TrackPath(result, bertini::complex_mp(1),
                                         bertini::complex_mp("0.1"), start);
    BOOST_CHECK(after == bertini::SuccessCode::Success);

    tracker.SetMaxWallClockDuration(std::chrono::hours(1));
    auto const generous = tracker.TrackPath(result, bertini::complex_mp(1),
                                            bertini::complex_mp("0.1"), start);
    BOOST_CHECK(generous == bertini::SuccessCode::Success);
    tracker.ClearMaxWallClockTime();
}


/**
SuccessCode::NeverStarted is a DEFAULT, never a verdict, and callers depend on that: a solve
records nothing for a path whose code reads NeverStarted, counts it as unreached, and reports
itself cut short on account of it.  A tracker that returned it would make a path that WAS
attempted look like one nobody got to -- silently, since the value is a legal SuccessCode.

Nothing returns it today.  This pins that by ending a track every way a track can end, and
checking that no route produces it.  The codes themselves are not asserted one by one, which
would pin the tracker's choice of diagnosis rather than the invariant; what is asserted is the
invariant, plus that the scenarios really did end in several different ways, so the test cannot
pass by doing nothing.
*/
BOOST_AUTO_TEST_CASE(a_tracker_never_returns_never_started)
{
    using namespace bertini::tracking;
    using Variable = bertini::node::Variable;
    using bertini::System;
    using bertini::VariableGroup;
    using bertini::SuccessCode;
    using Cmp = bertini::complex_mp;

    // One homotopy in y and t, built fresh per scenario (a tracker holds a reference to its
    // system, and these systems differ).
    auto one_variable_system = [](int which)
    {
        auto y = Variable::Make("y");
        auto t = Variable::Make("t");
        System sys;
        if (which == 0)
            sys.AddFunction(y - t);              // the well-behaved path, y(t) = t
        else if (which == 1)
            sys.AddFunction(y*y - t + 1);        // y=0 at t=1 is a SINGULAR start (dy = 2y = 0)
        else
            sys.AddFunction(y*t - 1);            // y(t) = 1/t, off to infinity as t -> 0
        sys.AddPathVariable(t);
        sys.AddVariableGroup(VariableGroup{y});
        return sys;
    };

    auto track = [&one_variable_system](int which, Cmp const& start_value, Cmp const& endtime,
                                        std::function<void(AMPTracker&)> const& configure)
    {
        auto sys = one_variable_system(which);
        AMPTracker tracker(sys);
        tracker.Setup(Predictor::RKF45, 1e-5, 1e5, SteppingConfig(), NewtonConfig());
        tracker.PrecisionSetup(bertini::tracking::AMPConfigFrom(sys));
        if (configure)
            configure(tracker);

        bertini::Vec<Cmp> start(1), result;
        start << start_value;
        return tracker.TrackPath(result, Cmp(1), endtime, start);
    };

    std::vector<SuccessCode> observed;

    // a track that simply works
    observed.push_back(track(0, Cmp(1), Cmp("0.1"), nullptr));

    // out of steps
    observed.push_back(track(0, Cmp(1), Cmp("0.1"), [](AMPTracker& tr){
        auto stepping = tr.Get<SteppingConfig>();
        stepping.max_num_steps = 1;
        tr.Set<SteppingConfig>(stepping);
    }));

    // the step size floor is already above the step it wants to take
    observed.push_back(track(0, Cmp(1), Cmp("0.1"), [](AMPTracker& tr){
        auto stepping = tr.Get<SteppingConfig>();
        stepping.min_step_size = 1.0;
        tr.Set<SteppingConfig>(stepping);
    }));

    // asked for more digits than the precision ceiling allows
    observed.push_back(track(0, Cmp(1), Cmp("0.1"), [](AMPTracker& tr){
        tr.SetTrackingTolerance(1e-60);
        auto amp = tr.Get<AdaptiveMultiplePrecisionConfig>();
        amp.maximum_precision = 20;
        tr.Set<AdaptiveMultiplePrecisionConfig>(amp);
    }));

    // a singular start point, refused by the initial refinement
    observed.push_back(track(1, Cmp(0), Cmp("0.1"), nullptr));

    // a path running off to infinity, under ADAPTIVE precision: it does not get to the
    // truncation threshold, because chasing y = 1/t toward the pole escalates precision until
    // the ceiling stops it first.  Truncation itself is covered below, with a fixed-precision
    // tracker, which cannot escalate.
    observed.push_back(track(2, Cmp(1), Cmp(0), [](AMPTracker& tr){
        tr.SetInfiniteTruncationTolerance(10.0);
    }));

    // somebody asked us to stop
    {
        bertini::ScopedStopRequest guard;
        bertini::RequestStop();
        observed.push_back(track(0, Cmp(1), Cmp("0.1"), nullptr));
    }

    // the wall-clock deadline is already behind us
    observed.push_back(track(0, Cmp(1), Cmp("0.1"), [](AMPTracker& tr){
        tr.SetMaxWallClockTime(std::chrono::steady_clock::now() - std::chrono::seconds(1));
    }));

    // and the other initialization path: a fixed-precision tracker, working and out of steps
    for (unsigned max_steps : {100000u, 1u})
    {
        auto y = Variable::Make("y");
        auto t = Variable::Make("t");
        System sys;
        sys.AddFunction(y - t);
        sys.AddPathVariable(t);
        sys.AddVariableGroup(VariableGroup{y});

        DoublePrecisionTracker tracker(sys);
        tracker.Setup(Predictor::RKF45, double(1e-5), double(1e5), SteppingConfig(), NewtonConfig());
        auto stepping = tracker.Get<SteppingConfig>();
        stepping.max_num_steps = max_steps;
        tracker.Set<SteppingConfig>(stepping);

        bertini::Vec<bertini::complex_dbl> start(1), result;
        start << bertini::complex_dbl(1);
        observed.push_back(tracker.TrackPath(result, bertini::complex_dbl(1),
                                             bertini::complex_dbl(0.1), start));
    }

    // truncation: y = 1/t past the threshold, in fixed precision so nothing escalates
    {
        auto y = Variable::Make("y");
        auto t = Variable::Make("t");
        System sys;
        sys.AddFunction(y*t - 1);
        sys.AddPathVariable(t);
        sys.AddVariableGroup(VariableGroup{y});

        DoublePrecisionTracker tracker(sys);
        tracker.Setup(Predictor::RKF45, double(1e-5), double(1e5), SteppingConfig(), NewtonConfig());
        tracker.SetInfiniteTruncationTolerance(10.0);

        bertini::Vec<bertini::complex_dbl> start(1), result;
        start << bertini::complex_dbl(1);
        observed.push_back(tracker.TrackPath(result, bertini::complex_dbl(1),
                                             bertini::complex_dbl(0), start));
    }

    for (auto code : observed)
    {
        BOOST_TEST_MESSAGE("ended as " << bertini::records::CanonicalName(code));
        BOOST_CHECK(code != SuccessCode::NeverStarted);
    }

    // the scenarios really did end differently, so the checks above mean something
    std::set<SuccessCode> distinct(observed.begin(), observed.end());
    BOOST_CHECK_GE(distinct.size(), 4u);
    BOOST_CHECK(distinct.count(SuccessCode::Success) == 1);          // at least one worked
    BOOST_CHECK(distinct.size() > 1);                                // and at least one did not
}


// The time after each successful step, as a double.
struct StepTimeRecorder : public bertini::Observer<bertini::tracking::AMPTracker>
{
    using Emitter = bertini::tracking::TrackerTraits<bertini::tracking::AMPTracker>::EventEmitterType;

    std::vector<double> times; ///< The real part of the time after each successful step.

    bertini::ObserveResult Observe(bertini::AnyEvent const& e) override
    {
        if (auto p = dynamic_cast<const bertini::tracking::SuccessfulStep<Emitter>*>(&e))
            times.push_back(static_cast<double>(real(p->Get().CurrentTime())));
        return bertini::ObserveResult::KeepObserving;
    }
};


// The complex time after each successful step.
struct ComplexStepTimeRecorder : public bertini::Observer<bertini::tracking::AMPTracker>
{
    using Emitter = bertini::tracking::TrackerTraits<bertini::tracking::AMPTracker>::EventEmitterType;

    std::vector<bertini::complex_mp> times; ///< The time after each successful step.

    bertini::ObserveResult Observe(bertini::AnyEvent const& e) override
    {
        if (auto p = dynamic_cast<const bertini::tracking::SuccessfulStep<Emitter>*>(&e))
            times.push_back(p->Get().CurrentTime());
        return bertini::ObserveResult::KeepObserving;
    }
};


/**
On the log-polar homotopy H(x, e^w) a circle about t = 0 is a straight segment in w, so a tracker
going around it never leaves the circle (b2#542).  Tracked in t, the same loop was a polygon of
chords that dipped toward the singular point.

x^3 = t has a branch point of cycle number 3 at t = 0: once around the circle |t| = r takes the
cube root x = r^(1/3) to r^(1/3) e^(2 pi i/3), and every step stays at |t| = r.
*/
BOOST_AUTO_TEST_CASE(a_circle_on_the_log_polar_homotopy_stays_on_the_circle)
{
    using namespace bertini::tracking;
    using Cmp = bertini::complex_mp;
    using Rmp = bertini::real_mp;
    DefaultPrecision(30);

    auto x = Variable::Make("x");
    auto t = Variable::Make("t");
    System H;
    H.AddFunction(pow(x, 3) - t);
    H.AddPathVariable(t);
    H.AddVariableGroup(VariableGroup{x});

    auto w = Variable::Make("w");
    System Hw = H.SubstitutePathVariable(w, exp(std::static_pointer_cast<bertini::node::Node>(w)));

    AMPTracker tracker(Hw);
    tracker.Setup(Predictor::RKF45, 1e-8, 1e5, SteppingConfig(), NewtonConfig());
    tracker.PrecisionSetup(AMPConfigFrom(H));   // the bounds of the polynomial in x, as the endgame does

    Rmp const r("1e-4");
    Rmp const pi = boost::math::constants::pi<Rmp>();
    Cmp const w_start(log(r), Rmp(0)), w_end(log(r), 2*pi);
    bertini::Vec<Cmp> start(1), end_point;
    start << Cmp(pow(r, Rmp(1)/3));

    ComplexStepTimeRecorder recorder;
    tracker.AddObserver(recorder);
    auto code = tracker.TrackPath(end_point, w_start, w_end, start);
    tracker.RemoveObserver(recorder);

    BOOST_REQUIRE(code == bertini::SuccessCode::Success);
    BOOST_REQUIRE_GT(recorder.times.size(), 3u);
    for (auto const& wk : recorder.times)
    {
        Rmp const radius = abs(exp(wk));
        // on the circle to rounding: this track stays in double precision, whose rounding is
        // 1.1e-16; a chord between samples 120 degrees apart dips to half the radius
        BOOST_CHECK_SMALL(static_cast<double>(abs(radius - r) / r), 1e-15);
    }
    Cmp const expected = pow(r, Rmp(1)/3) * exp(Cmp(Rmp(0), 2*pi/3));
    BOOST_CHECK_SMALL(static_cast<double>(abs(end_point(0) - expected) / abs(expected)), 1e-7);
}


/**
Every step a track takes is at most max_step_size, the first one included (b2#508).

A track opened with initial_step_size whatever max_step_size said, and max_step_size bounded only
the step's growth after that: a track asked for steps of at most 1/1000 opened with the default
1/10, crossing in one step the stretch its caller had asked it to cross in a hundred.
*/
BOOST_AUTO_TEST_CASE(every_step_is_at_most_the_max_step_size_the_first_included)
{
    using namespace bertini::tracking;
    using Cmp = bertini::complex_mp;
    DefaultPrecision(30);

    auto y = Variable::Make("y");
    auto t = Variable::Make("t");
    System sys;
    sys.AddFunction(y - t);
    sys.AddPathVariable(t);
    sys.AddVariableGroup(VariableGroup{y});

    AMPTracker tracker(sys);
    SteppingConfig stepping;
    stepping.max_step_size = bertini::mpq_rational(1, 1000);
    stepping.max_num_steps = 10000;
    tracker.Setup(Predictor::RKF45, 1e-5, 1e5, stepping, NewtonConfig());
    tracker.PrecisionSetup(AMPConfigFrom(sys));

    StepTimeRecorder recorder;
    tracker.AddObserver(recorder);
    bertini::Vec<Cmp> start(1), end_point;
    start << Cmp(1);
    auto code = tracker.TrackPath(end_point, Cmp(1), Cmp(0), start);
    tracker.RemoveObserver(recorder);

    BOOST_CHECK(code == bertini::SuccessCode::Success);
    BOOST_REQUIRE(!recorder.times.empty());
    double before = 1;
    for (double after : recorder.times)
    {
        BOOST_CHECK_LE(before - after, 1e-3 * (1 + 1e-12));
        before = after;
    }
}



namespace {
// What a track of y = t did: how it ended, the time after each step, and where it stopped.
struct LandedTrack
{
    bertini::SuccessCode code;               ///< How the track ended.
    std::vector<bertini::complex_mp> times;  ///< The time after each successful step.
    bertini::complex_mp end_time;            ///< The tracker's time when the track ended.
};

// Track y = t from start to end in double precision, with steps of at most max_step: y = t is a line,
// so every step but the last is max_step.
LandedTrack TrackLineInSteps(bertini::complex_mp const& start, bertini::complex_mp const& end,
                             bertini::mpq_rational const& max_step)
{
    using namespace bertini::tracking;
    auto y = Variable::Make("y");
    auto t = Variable::Make("t");
    System sys;
    sys.AddFunction(y - t);
    sys.AddPathVariable(t);
    sys.AddVariableGroup(VariableGroup{y});

    AMPTracker tracker(sys);
    SteppingConfig stepping;
    stepping.max_step_size = max_step;
    stepping.initial_step_size = max_step;
    stepping.max_num_steps = 10000;
    tracker.Setup(Predictor::RKF45, 1e-5, 1e5, stepping, NewtonConfig());
    tracker.PrecisionSetup(AMPConfigFrom(sys));

    ComplexStepTimeRecorder recorder;
    tracker.AddObserver(recorder);
    bertini::Vec<bertini::complex_mp> start_point(1), end_point;
    start_point << start;
    auto code = tracker.TrackPath(end_point, start, end, start_point);
    tracker.RemoveObserver(recorder);
    return {code, recorder.times, tracker.CurrentTime()};
}
}


/**
A track ends exactly at the end time it was given, wherever that is (b2#617).

The time used to be the sum of the steps, and the track stopped once that sum was within a unit of
rounding of the end: tracking from 7 to 7 + i in sevenths stopped 2.8e-17 short, and returned the
point at that time.
*/
BOOST_AUTO_TEST_CASE(a_track_ends_exactly_at_its_end_time)
{
    using Cmp = bertini::complex_mp;
    using bertini::mpq_rational;
    DefaultPrecision(16);

    bertini::real_mp const arc = 2 * boost::math::constants::pi<bertini::real_mp>() / 3;
    struct Case { Cmp start; Cmp end; mpq_rational step; char const* what; };
    std::vector<Case> const cases{
        {Cmp(7, 0), Cmp(7, 1), mpq_rational(1, 7), "7 to 7 + i in sevenths"},
        {Cmp(1), Cmp(0), mpq_rational(1, 10), "1 to 0 in tenths"},
        {Cmp(-3, 0), Cmp(-3, 0) + Cmp(0, arc), mpq_rational(1, 4), "an arc of a circle in log-polar time"},
        {Cmp(-30, 1), Cmp(-30, 1) + Cmp(0, arc), mpq_rational(1, 3), "the same, deep in an endgame"},
    };

    for (auto const& c : cases)
    {
        BOOST_TEST_CONTEXT(c.what)
        {
            auto const track = TrackLineInSteps(c.start, c.end, c.step);
            BOOST_CHECK(track.code == bertini::SuccessCode::Success);
            BOOST_REQUIRE(!track.times.empty());
            BOOST_CHECK(track.times.back() == c.end);
            BOOST_CHECK(track.end_time == c.end);
        }
    }
}


/**
When steps divide the interval, rounding can leave a remainder of a few units of rounding after the
last full step.  That remainder is folded into the last step, which lands on the end; a remainder the
precision can resolve is a step of its own, as before (b2#617).

Taken as a step of its own, a remainder at the size of rounding is a step the precision cannot tell
apart from the time it starts at.
*/
BOOST_AUTO_TEST_CASE(a_remainder_the_size_of_rounding_is_not_a_step_of_its_own)
{
    using Cmp = bertini::complex_mp;
    using bertini::mpq_rational;
    DefaultPrecision(16);

    double const third = 2 * boost::math::constants::pi<double>() / 9;   // a third of an arc of a circle, a double
    Cmp const start(-3, 7);                                                // |t| about 7.6, as deep in an endgame's turns
    auto const three_thirds_and = [&](double remainder){ return start + Cmp(0, 3 * third + remainder); };

    struct Case { double remainder; unsigned steps; char const* what; };
    std::vector<Case> const cases{
        {0,     3, "steps that divide the interval"},
        {2e-15, 3, "a remainder of about one unit of rounding"},
        {1e-14, 3, "a remainder of five units of rounding"},
        {1e-9,  4, "a remainder the precision resolves"},
        {1e-3,  4, "a remainder of a thousandth"},
    };

    for (auto const& c : cases)
    {
        BOOST_TEST_CONTEXT(c.what)
        {
            auto const end = three_thirds_and(c.remainder);
            auto const track = TrackLineInSteps(start, end, mpq_rational(third));
            BOOST_CHECK(track.code == bertini::SuccessCode::Success);
            BOOST_CHECK_EQUAL(track.times.size(), c.steps);
            BOOST_CHECK(track.end_time == end);
        }
    }
}



/**
Refining a point on the path at a fixed time runs Newton and lets convergence decide (b2#580, b2#617).

In double, toward 1e-15, AMP criterion C asks for more than double's sixteen digits, and refinement
used to answer HigherPrecisionNecessary before its second step.  Newton in double reaches it: from
1.41 on x^2 = 2 a few steps take x to sqrt(2) within a unit of rounding.  A tolerance that double
cannot reach fails to converge, which a caller can measure and act on.
*/
BOOST_AUTO_TEST_CASE(refining_at_a_fixed_time_is_decided_by_convergence)
{
    using namespace bertini::tracking;
    DefaultPrecision(16);

    auto x = Variable::Make("x");
    auto t = Variable::Make("t");
    System sys;
    sys.AddFunction(x*x - t - 1);   // x^2 = 2 at t = 1
    sys.AddPathVariable(t);
    sys.AddVariableGroup(VariableGroup{x});

    AMPTracker tracker(sys);
    tracker.Setup(Predictor::RKF45, 1e-5, 1e5, SteppingConfig(), NewtonConfig());
    tracker.PrecisionSetup(AMPConfigFrom(sys));

    bertini::Vec<complex_dbl> start(1), refined;
    start << complex_dbl(1.41);
    auto const code = tracker.RefineAtTime(refined, start, complex_dbl(1), 1e-15, 6);
    BOOST_CHECK(code == bertini::SuccessCode::Success);
    BOOST_CHECK_EQUAL(tracker.Precision(), bertini::DoublePrecision());
    BOOST_CHECK_LE(std::abs(refined(0) - std::sqrt(2.0)), 4e-16);
    BOOST_CHECK_LT(tracker.LatestNormOfStep(), 1e-15);

    auto const beyond = tracker.RefineAtTime(refined, start, complex_dbl(1), 1e-30, 6);
    BOOST_CHECK(beyond == bertini::SuccessCode::FailedToConverge);
    BOOST_CHECK_EQUAL(tracker.Precision(), bertini::DoublePrecision());
}

BOOST_AUTO_TEST_SUITE_END()

} // namespace amp_tracker_test_tests
