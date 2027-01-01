//This file is part of Bertini 2.
//
//path_observers.cpp is free software: you can redistribute it and/or modify
//it under the terms of the GNU General Public License as published by
//the Free Software Foundation, either version 3 of the License, or
//(at your option) any later version.
//
//path_observers.cpp is distributed in the hope that it will be useful,
//but WITHOUT ANY WARRANTY; without even the implied warranty of
//MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
//GNU General Public License for more details.
//
//You should have received a copy of the GNU General Public License
//along with path_observers.cpp.  If not, see <http://www.gnu.org/licenses/>.
//
// Copyright(C) Bertini2 Development Team
//
// See <http://www.gnu.org/licenses/> for a copy of the license,
// as well as COPYING.  Bertini2 is provided with permitted
// additional terms in the b2/licenses/ directory.

#include <boost/test/unit_test.hpp>

#include <memory>
#include <string>
#include <vector>

#include "bertini2/random.hpp"
#include "bertini2/trackers/amp_tracker.hpp"
#include "bertini2/trackers/fixed_precision_tracker.hpp"
#include "bertini2/trackers/observers.hpp"

extern double threshold_clearance_d;
extern bertini::real_mp threshold_clearance_mp;
extern unsigned TRACKING_TEST_MPFR_DEFAULT_DIGITS;

// This file's helpers and tests, in a namespace of their own so that test files can share a
// translation unit (unity batches, ADR-0106).
namespace path_observers_tests {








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


BOOST_AUTO_TEST_CASE(accumulate_single_path_square_root)
{
    DefaultPrecision(16);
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


    AMPPathAccumulator<AMPTracker> path_accumulator;
    PrecisionAccumulator<AMPTracker> precision_accumulator;

    tracker.AddObserver(path_accumulator);
    tracker.AddObserver(precision_accumulator);

    start_point << mpfr(1), mpfr(1);
    [[maybe_unused]] bertini::SuccessCode tracking_success = tracker.TrackPath(end_point,
                      t_start, t_end, start_point);
}




BOOST_AUTO_TEST_CASE(some_other_thing_square_root)
{
    DefaultPrecision(16);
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

    [[maybe_unused]] bertini::SuccessCode tracking_success;

    GoryDetailLogger<AMPTracker> tons_of_detail;

    tracker.AddObserver(tons_of_detail);

    start_point << mpfr(1), mpfr(1);
    tracking_success = tracker.TrackPath(end_point,
                      t_start, t_end, start_point);

}



BOOST_AUTO_TEST_CASE(union_of_observers)
{
    DefaultPrecision(16);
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
    start_point << mpfr(1), mpfr(1);

    Vec<mpfr> end_point;

    bertini::MultiObserver<AMPTracker, GoryDetailLogger> agglomeration;
    tracker.AddObserver(agglomeration);


    [[maybe_unused]] bertini::SuccessCode tracking_success = tracker.TrackPath(end_point,
                      t_start, t_end, start_point);

}






// ---------------------------------------------------------------------------
// Observer-dispatch refactor (#255): self-unsubscribe via return value, and
// subscribing a new observer from inside Observe() (the "meta-observer" trick).
// ---------------------------------------------------------------------------

using bertini::AnyEvent;
using bertini::ObserveResult;
using bertini::tracking::AMPTracker;
using EmitterT = bertini::tracking::TrackerTraits<AMPTracker>::EventEmitterType;

// Counts every event it receives, and keeps observing forever.
template<class TrackerT>
struct CountingObserver : public bertini::Observer<TrackerT>
{
    int count = 0;
    ObserveResult Observe(AnyEvent const&) override
    {
        ++count;
        return ObserveResult::KeepObserving;
    }
};

// Counts events, but asks to be unsubscribed after the very first one.
template<class TrackerT>
struct OneShotObserver : public bertini::Observer<TrackerT>
{
    int count = 0;
    ObserveResult Observe(AnyEvent const&) override
    {
        ++count;
        return ObserveResult::Unsubscribe;
    }
};

// On TrackingStarted, attaches `child` to the emitting tracker; on TrackingEnded,
// detaches it.  Both happen from inside Observe(), exercising deferred mutation.
template<class TrackerT>
struct MetaObserver : public bertini::Observer<TrackerT>
{
    CountingObserver<TrackerT> child;
    bool saw_started = false;
    bool saw_ended   = false;

    ObserveResult Observe(AnyEvent const& e) override
    {
        if (auto p = dynamic_cast<const bertini::tracking::TrackingStarted<EmitterT>*>(&e))
        {
            saw_started = true;
            p->Get().AddObserver(child);   // deferred: child won't see THIS event
        }
        else if (auto p = dynamic_cast<const bertini::tracking::TrackingEnded<EmitterT>*>(&e))
        {
            saw_ended = true;
            p->Get().RemoveObserver(child);
        }
        return ObserveResult::KeepObserving;
    }
};


// builds the square-root system into `sys`, ready for a tracker.
static void BuildSquareRootSystem(System& sys)
{
    Var x = Variable::Make("x");
    Var y = Variable::Make("y");
    Var t = Variable::Make("t");

    VariableGroup v{x,y};
    sys.AddFunction(x-t);
    sys.AddFunction(pow(y,2)-x);
    sys.AddPathVariable(t);
    sys.AddVariableGroup(v);
}


BOOST_AUTO_TEST_CASE(self_unsubscribe_via_return_value)
{
    DefaultPrecision(16);
    using namespace bertini::tracking;

    System sys;
    BuildSquareRootSystem(sys);
    AMPTracker tracker(sys);
    tracker.Setup(Predictor::Euler, 1e-5, 1e5, SteppingConfig(), NewtonConfig());
    tracker.PrecisionSetup(AMPConfigFrom(sys));

    OneShotObserver<AMPTracker> one_shot;
    tracker.AddObserver(one_shot);

    Vec<mpfr> start_point(2);
    start_point << mpfr(1), mpfr(1);
    Vec<mpfr> end_point;
    [[maybe_unused]] auto code = tracker.TrackPath(end_point, mpfr(1), mpfr(0), start_point);

    // it returned Unsubscribe on the first event, so it must have been dropped
    // before the second event was ever emitted.
    BOOST_CHECK_EQUAL(one_shot.count, 1);
}


BOOST_AUTO_TEST_CASE(meta_observer_attaches_child_mid_dispatch)
{
    DefaultPrecision(16);
    using namespace bertini::tracking;

    System sys;
    BuildSquareRootSystem(sys);
    AMPTracker tracker(sys);
    tracker.Setup(Predictor::Euler, 1e-5, 1e5, SteppingConfig(), NewtonConfig());
    tracker.PrecisionSetup(AMPConfigFrom(sys));

    MetaObserver<AMPTracker> meta;
    tracker.AddObserver(meta);

    Vec<mpfr> start_point(2);
    start_point << mpfr(1), mpfr(1);
    Vec<mpfr> end_point;
    [[maybe_unused]] auto code = tracker.TrackPath(end_point, mpfr(1), mpfr(0), start_point);

    BOOST_CHECK(meta.saw_started);
    BOOST_CHECK(meta.saw_ended);
    // the child was attached during TrackingStarted and saw the events that
    // followed (steps, precision changes, ...) up to and including TrackingEnded.
    BOOST_CHECK_GT(meta.child.count, 0);
}


// an observer that declares it observes some unrelated type
struct ForeignThing {};


BOOST_AUTO_TEST_CASE(incompatible_observer_is_rejected)
{
    DefaultPrecision(16);
    using namespace bertini::tracking;

    System sys;
    BuildSquareRootSystem(sys);
    AMPTracker tracker(sys);

    // an observer whose ObservedKind() is not the tracker (nor the wildcard)
    CountingObserver<ForeignThing> wrong;
    BOOST_CHECK_THROW(tracker.AddObserver(wrong), bertini::IncompatibleObserver);

    // the right kind attaches fine
    CountingObserver<AMPTracker> right;
    BOOST_CHECK_NO_THROW(tracker.AddObserver(right));
}


BOOST_AUTO_TEST_CASE(owning_observer_outlives_caller_reference)
{
    DefaultPrecision(16);
    using namespace bertini::tracking;

    System sys;
    BuildSquareRootSystem(sys);
    AMPTracker tracker(sys);
    tracker.Setup(Predictor::Euler, 1e-5, 1e5, SteppingConfig(), NewtonConfig());
    tracker.PrecisionSetup(AMPConfigFrom(sys));

    auto obs = std::make_shared<CountingObserver<AMPTracker>>();
    std::weak_ptr<CountingObserver<AMPTracker>> weak = obs;

    tracker.AddObserver(std::static_pointer_cast<bertini::AnyObserver>(obs));

    // caller forgets its reference: the tracker co-owns the observer, so it must
    // stay alive and keep observing -- "attach it and forget it", no dangling.
    obs.reset();
    BOOST_CHECK(!weak.expired());

    Vec<mpfr> start_point(2);
    start_point << mpfr(1), mpfr(1);
    Vec<mpfr> end_point;
    BOOST_CHECK_NO_THROW(tracker.TrackPath(end_point, mpfr(1), mpfr(0), start_point));
    BOOST_CHECK_GT(weak.lock()->count, 0);

    // detaching releases the tracker's ownership -> the observer is destroyed
    tracker.RemoveObserver(*weak.lock());
    BOOST_CHECK(weak.expired());
}


// Counts the corrector's two kinds of failure.
template<typename TrackerT>
struct CorrectorFailureCounter : public bertini::Observer<TrackerT>
{
    using Emitter = typename bertini::tracking::TrackerTraits<TrackerT>::EventEmitterType;

    unsigned matrix_solve_failures = 0;   ///< CorrectorMatrixSolveFailure events heard.
    unsigned failures_to_converge = 0;    ///< CorrectorFailedToConverge events heard.

    bertini::ObserveResult Observe(bertini::AnyEvent const& e) override
    {
        if (dynamic_cast<const bertini::tracking::CorrectorMatrixSolveFailure<Emitter>*>(&e))
            ++matrix_solve_failures;
        else if (dynamic_cast<const bertini::tracking::CorrectorFailedToConverge<Emitter>*>(&e))
            ++failures_to_converge;
        return bertini::ObserveResult::KeepObserving;
    }
};

// Tracks y^2 = t + 1 from t = 1 to 0 with one Newton iteration a step and steps of up to 1/2, so
// that Newton fails to converge on the large steps, and returns what the corrector announced.  The
// Jacobian, 2y, is never singular on the path (y goes from sqrt(2) to 1), so no failure is a
// failure to solve a linear system.
template<typename TrackerT, typename ComplexT>
CorrectorFailureCounter<TrackerT> CorrectorFailuresOnLargeSteps()
{
    using namespace bertini::tracking;

    Var y = Variable::Make("y");
    Var t = Variable::Make("t");
    System sys;
    sys.AddFunction(y*y - t - 1);
    sys.AddPathVariable(t);
    sys.AddVariableGroup(VariableGroup{y});

    TrackerT tracker(sys);
    SteppingConfig stepping;
    stepping.initial_step_size = bertini::mpq_rational(1, 2);
    stepping.max_step_size = bertini::mpq_rational(1, 2);
    NewtonConfig newton;
    newton.min_num_newton_iterations = 1;
    newton.max_num_newton_iterations = 1;
    tracker.Setup(Predictor::Euler, 1e-8, 1e5, stepping, newton);
    if constexpr (TrackerTraits<TrackerT>::IsAdaptivePrec)
        tracker.PrecisionSetup(AMPConfigFrom(sys));

    CorrectorFailureCounter<TrackerT> counter;
    tracker.AddObserver(counter);
    Vec<ComplexT> start(1), end_point;
    using std::sqrt;
    start << sqrt(ComplexT(2));
    auto const code = tracker.TrackPath(end_point, ComplexT(1), ComplexT(0), start);
    tracker.RemoveObserver(counter);
    BOOST_CHECK(code == bertini::SuccessCode::Success);
    return counter;
}

/**
Newton's running out of iterations in the corrector is announced as CorrectorFailedToConverge, and
CorrectorMatrixSolveFailure only when a Jacobian could not be factored (b2#647).  Every corrector
failure used to be announced as a matrix-solve failure, which sent a reader of the events looking
for a singular Jacobian on a path whose Jacobian was fine.
*/
BOOST_AUTO_TEST_CASE(a_corrector_that_does_not_converge_says_so)
{
    DefaultPrecision(30);
    using namespace bertini::tracking;

    auto const in_double = CorrectorFailuresOnLargeSteps<DoublePrecisionTracker, complex_dbl>();
    auto const in_multiple = CorrectorFailuresOnLargeSteps<MultiplePrecisionTracker, mpfr>();
    auto const adaptive = CorrectorFailuresOnLargeSteps<AMPTracker, mpfr>();
    for (auto const& counts : {std::make_pair(in_double.failures_to_converge, in_double.matrix_solve_failures),
                               std::make_pair(in_multiple.failures_to_converge, in_multiple.matrix_solve_failures),
                               std::make_pair(adaptive.failures_to_converge, adaptive.matrix_solve_failures)})
    {
        BOOST_CHECK_GT(counts.first, 0u);
        BOOST_CHECK_EQUAL(counts.second, 0u);
    }
}


// Everything an observer can read from a tracker, as read at one event.
struct TrackerReading
{
    std::string event;          ///< Which event it was read at.
    unsigned precision;         ///< The working precision.
    mpfr time;                  ///< The current time.
    Vec<mpfr> point;            ///< The current point.
    Vec<mpfr> tangent;          ///< The tangent at the current point.
    mpfr delta_t;               ///< The increment of the latest step.  It has a NaN part until a step computes it.
    real_mp stepsize;           ///< The current step size.
    double condition_number;    ///< The latest condition-number estimate.  NaN until a step computes it.
    double error_estimate;      ///< The latest error estimate.  NaN until a step computes it.
    double norm_of_step;        ///< The norm of the latest Newton step.  NaN until a step computes it.
    unsigned steps_taken;       ///< The steps taken so far in this track.
};

// Whether a step increment was not computed: a part is NaN.
bool IsStepIncrementNotComputed(mpfr const& delta_t)
{
    using std::isnan;
    return isnan(delta_t.real()) || isnan(delta_t.imag());
}

// Checks two readings are the same, bit for bit and precision for precision.  A value not
// computed is NaN, and two of them are the same.
void CheckSameReading(TrackerReading const& a, TrackerReading const& b)
{
    using bertini::IsSameValueOrBothNotComputed;
    BOOST_TEST_CONTEXT(a.event)
    {
        BOOST_CHECK_EQUAL(a.event, b.event);
        BOOST_CHECK_EQUAL(a.precision, b.precision);
        BOOST_CHECK(a.time == b.time);
        BOOST_CHECK_EQUAL(bertini::Precision(a.time), bertini::Precision(b.time));
        BOOST_CHECK(a.point == b.point);
        BOOST_CHECK(a.tangent == b.tangent);
        BOOST_CHECK(IsSameValueOrBothNotComputed(real_mp(a.delta_t.real()), real_mp(b.delta_t.real())));
        BOOST_CHECK(IsSameValueOrBothNotComputed(real_mp(a.delta_t.imag()), real_mp(b.delta_t.imag())));
        BOOST_CHECK(a.stepsize == b.stepsize);
        BOOST_CHECK(IsSameValueOrBothNotComputed(a.condition_number, b.condition_number));
        BOOST_CHECK(IsSameValueOrBothNotComputed(a.error_estimate, b.error_estimate));
        BOOST_CHECK(IsSameValueOrBothNotComputed(a.norm_of_step, b.norm_of_step));
        BOOST_CHECK_EQUAL(a.steps_taken, b.steps_taken);
    }
}

// Checks that each value of the latest step reads NaN until the track has computed it.  The
// readings are at Initializing, TrackingStarted and each NewStep.  The step increment is computed
// just before the first NewStep.  The adaptive tracker refines the start point before
// TrackingStarted, and that correction computes the condition number and the norm of the Newton
// step; a fixed-precision tracker computes them in its first step.  Only an adaptive-precision
// prediction by an embedded method computes an error estimate, so a fixed-precision tracker never has one.
template<typename TrackerT>
void CheckNothingIsReadBeforeItIsComputed(std::vector<TrackerReading> const& readings)
{
    using std::isnan;
    bool const is_adaptive = bertini::tracking::TrackerTraits<TrackerT>::IsAdaptivePrec;
    BOOST_REQUIRE_GE(readings.size(), 4u);
    BOOST_REQUIRE_EQUAL(readings[0].event, "Initializing");
    BOOST_REQUIRE_EQUAL(readings[1].event, "TrackingStarted");
    BOOST_REQUIRE_EQUAL(readings[2].event, "NewStep");
    BOOST_REQUIRE_EQUAL(readings[3].event, "NewStep");

    BOOST_TEST_CONTEXT("Initializing")
    {
        BOOST_CHECK(IsStepIncrementNotComputed(readings[0].delta_t));
        BOOST_CHECK(isnan(readings[0].condition_number));
        BOOST_CHECK(isnan(readings[0].error_estimate));
        BOOST_CHECK(isnan(readings[0].norm_of_step));
    }
    BOOST_TEST_CONTEXT("TrackingStarted")
    {
        BOOST_CHECK(IsStepIncrementNotComputed(readings[1].delta_t));
        BOOST_CHECK_EQUAL(isnan(readings[1].condition_number), !is_adaptive);
        BOOST_CHECK(isnan(readings[1].error_estimate));
        BOOST_CHECK_EQUAL(isnan(readings[1].norm_of_step), !is_adaptive);
    }
    BOOST_TEST_CONTEXT("the first NewStep")
    {
        BOOST_CHECK(!IsStepIncrementNotComputed(readings[2].delta_t));
        BOOST_CHECK_EQUAL(isnan(readings[2].condition_number), !is_adaptive);
        BOOST_CHECK(isnan(readings[2].error_estimate));
        BOOST_CHECK_EQUAL(isnan(readings[2].norm_of_step), !is_adaptive);
    }
    for (std::size_t ii = 3; ii < readings.size(); ++ii)
        BOOST_TEST_CONTEXT("NewStep after " << ii - 2 << " steps")
        {
            BOOST_CHECK(!IsStepIncrementNotComputed(readings[ii].delta_t));
            BOOST_CHECK(!isnan(readings[ii].condition_number));
            BOOST_CHECK_EQUAL(isnan(readings[ii].error_estimate), !is_adaptive);
            BOOST_CHECK(!isnan(readings[ii].norm_of_step));
        }
}

// Reads the tracker at each Initializing, TrackingStarted and NewStep event.
template<typename TrackerT>
struct StartOfTrackReader : public bertini::Observer<TrackerT>
{
    using Emitter = typename bertini::tracking::TrackerTraits<TrackerT>::EventEmitterType;
    using BaseComplexT = typename bertini::tracking::TrackerTraits<TrackerT>::BaseComplexT;

    std::vector<TrackerReading> readings; ///< What was read, in the order of the events.

    bertini::ObserveResult Observe(bertini::AnyEvent const& e) override
    {
        using namespace bertini::tracking;
        if (auto p = dynamic_cast<const Initializing<Emitter, BaseComplexT>*>(&e))
            Read("Initializing", p->Get());
        else if (auto p = dynamic_cast<const TrackingStarted<Emitter>*>(&e))
            Read("TrackingStarted", p->Get());
        else if (auto p = dynamic_cast<const NewStep<Emitter>*>(&e))
            Read("NewStep", p->Get());
        return bertini::ObserveResult::KeepObserving;
    }

private:
    void Read(std::string const& event, Emitter const& tracker)
    {
        auto const point = tracker.CurrentPoint();
        auto const tangent = tracker.CurrentTangent();
        TrackerReading reading{ event, tracker.Precision(), mpfr(tracker.CurrentTime()),
                                Vec<mpfr>(point.size()), Vec<mpfr>(tangent.size()), mpfr(tracker.DeltaT()),
                                real_mp(tracker.CurrentStepsize()),
                                static_cast<double>(tracker.LatestConditionNumber()),
                                static_cast<double>(tracker.LatestErrorEstimate()),
                                static_cast<double>(tracker.LatestNormOfStep()),
                                tracker.NumTotalStepsTaken() };
        for (Eigen::Index ii = 0; ii < point.size(); ++ii)
            reading.point(ii) = mpfr(point(ii));
        for (Eigen::Index ii = 0; ii < tangent.size(); ++ii)
            reading.tangent(ii) = mpfr(tangent(ii));
        readings.push_back(reading);
    }
};

// Tracks (x, y) in x^2 - t, y - x from (1, 1) at t = 1.  With \p leave_state_first, the tracker
// first tracks toward the double root, to t = 1e-20, which leaves it at a raised precision (the
// adaptive tracker), a large condition number and a small step.  Then it tracks to t = 1/2 with an
// observer, and what the observer read is returned.
template<typename TrackerT, typename ComplexT>
std::vector<TrackerReading> ReadingsOfATrack(bool leave_state_first)
{
    using namespace bertini::tracking;
    DefaultPrecision(30);
    bertini::SetGlobalSeed(20270101);
    bertini::ReseedThisThread(0);

    Var x = Variable::Make("x");
    Var t = Variable::Make("t");
    Var y = Variable::Make("y");
    System sys;
    sys.AddFunction(pow(x, 2) - t);
    sys.AddFunction(y - x);
    sys.AddVariableGroup(VariableGroup{x, y});
    sys.AddPathVariable(t);

    TrackerT tracker(sys);
    tracker.Setup(Predictor::RKF45, 1e-12, 1e5, SteppingConfig(), NewtonConfig());
    if constexpr (TrackerTraits<TrackerT>::IsAdaptivePrec)
        tracker.PrecisionSetup(AMPConfigFrom(sys));

    Vec<ComplexT> start(2), end_point;
    start << ComplexT(1), ComplexT(1);
    if (leave_state_first)
        tracker.TrackPath(end_point, ComplexT(1), ComplexT(1e-20), start);

    StartOfTrackReader<TrackerT> reader;
    tracker.AddObserver(reader);
    auto const code = tracker.TrackPath(end_point, ComplexT(1), ComplexT(0.5), start);
    tracker.RemoveObserver(reader);
    BOOST_CHECK(code == bertini::SuccessCode::Success);
    return reader.readings;
}

// Checks that a track read after another track reads as the same track on a fresh tracker.
template<typename TrackerT, typename ComplexT>
void CheckReadingsDoNotDependOnTheTrackBefore()
{
    auto const after_another = ReadingsOfATrack<TrackerT, ComplexT>(true);
    auto const first_ever = ReadingsOfATrack<TrackerT, ComplexT>(false);
    BOOST_REQUIRE_EQUAL(after_another.size(), first_ever.size());
    BOOST_REQUIRE_GE(after_another.size(), 3u);
    for (std::size_t ii = 0; ii < after_another.size(); ++ii)
        CheckSameReading(after_another[ii], first_ever[ii]);
    BOOST_TEST_CONTEXT("after another track")
    {
        CheckNothingIsReadBeforeItIsComputed<TrackerT>(after_another);
    }
    BOOST_TEST_CONTEXT("on a fresh tracker")
    {
        CheckNothingIsReadBeforeItIsComputed<TrackerT>(first_ever);
    }
}

/**
What an observer reads at the start of a track is the track's own, never what the track before
left on the tracker (b2#699).  Initializing was sent before the tracker took the new start, so
it read the time, the point, the precision and the step counts of the track before, and the
step metadata (condition number, error estimate, norm of the Newton step) and the step
increment were those of the track before until a step of the new track wrote them.  Until the
track computes each of them, it reads NaN, never 0.
*/
BOOST_AUTO_TEST_CASE(an_observer_at_the_start_of_a_track_reads_nothing_of_the_track_before)
{
    using namespace bertini::tracking;
    BOOST_TEST_CONTEXT("double precision")
    {
        CheckReadingsDoNotDependOnTheTrackBefore<DoublePrecisionTracker, complex_dbl>();
    }
    BOOST_TEST_CONTEXT("multiple precision")
    {
        CheckReadingsDoNotDependOnTheTrackBefore<MultiplePrecisionTracker, mpfr>();
    }
    BOOST_TEST_CONTEXT("adaptive precision")
    {
        CheckReadingsDoNotDependOnTheTrackBefore<AMPTracker, mpfr>();
    }
}


BOOST_AUTO_TEST_SUITE_END()

} // namespace path_observers_tests
