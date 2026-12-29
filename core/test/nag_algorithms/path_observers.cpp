//This file is part of Bertini 2.
//
//test/nag_algorithms/path_observers.cpp is free software: you can redistribute it and/or modify
//it under the terms of the GNU General Public License as published by
//the Free Software Foundation, either version 3 of the License, or
//(at your option) any later version.
//
//test/nag_algorithms/path_observers.cpp is distributed in the hope that it will be useful,
//but WITHOUT ANY WARRANTY; without even the implied warranty of
//MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
//GNU General Public License for more details.
//
//You should have received a copy of the GNU General Public License
//along with test/nag_algorithms/path_observers.cpp.  If not, see <http://www.gnu.org/licenses/>.
//
// Copyright(C) Bertini2 Development Team
//
// See <http://www.gnu.org/licenses/> for a copy of the license,
// as well as COPYING.  Bertini2 is provided with permitted
// additional terms in the b2/licenses/ directory.

/**
\file test/nag_algorithms/path_observers.cpp

\brief An observer asked for on each path hears its path, and only its path, however the solve
is run (ADR-0095, #530, #507).
*/

#include <atomic>
#include <cstdlib>
#include <map>
#include <memory>
#include <string>
#include <thread>
#include <utility>
#include <vector>

#include <boost/test/unit_test.hpp>
#include <boost/serialization/string.hpp>
#include <boost/serialization/vector.hpp>

#include "bertini2/random.hpp"
#include "bertini2/nag_algorithms/zero_dim_solve.hpp"
#include "bertini2/endgames.hpp"
#include "bertini2/system/start_systems.hpp"

// This file's helpers and tests, in a namespace of their own so that test files can share a
// translation unit (unity batches, ADR-0106).
namespace path_observers_tests {

BOOST_AUTO_TEST_SUITE(path_observers, * boost::unit_test::label("slow"))


using namespace bertini;
using Amp = tracking::AMPTracker;
using Cauchy = endgame::EndgameSelector<Amp>::Cauchy;
using PowerSeries = endgame::EndgameSelector<Amp>::PSEG;
template<typename EndgameT>
using ZD = algorithm::ZeroDimSolver<Amp, EndgameT, System>;

// cyclic-4: 24 paths, a positive-dimensional solution set, so the endgames work and precision moves.
System Cyclic4()
{
    std::vector<std::shared_ptr<node::Variable>> z;
    for (int i = 0; i < 4; ++i)
        z.push_back(node::Variable::Make("pz" + std::to_string(i)));
    System sys;
    using Nd = std::shared_ptr<node::Node>;
    for (int k = 1; k < 4; ++k)
    {
        Nd total;
        for (int i = 0; i < 4; ++i)
        {
            Nd term = z[i];
            for (int j = 1; j < k; ++j)
                term = term * z[(i + j) % 4];
            total = total ? total + term : term;
        }
        sys.AddFunction(total);
    }
    sys.AddFunction(z[0] * z[1] * z[2] * z[3] - 1);
    sys.AddVariableGroup(VariableGroup(z.begin(), z.end()));
    return sys;
}

template<typename EndgameT>
void SetUp(ZD<EndgameT>& zd, unsigned num_threads)
{
    zd.DefaultSetup();
    auto cfg = zd.template Get<algorithm::ZeroDimConfig>();
    cfg.num_threads = num_threads;
    zd.Set(cfg);
}

// A tracker observer, written as any other: the time and precision of every successful step, and
// the highest precision it saw.
struct Steps : public Observer<Amp>
{
    std::vector<std::string> record;
    unsigned highest_precision = 0;

    ObserveResult Observe(AnyEvent const& e) override
    {
        using namespace tracking;
        if (auto s = dynamic_cast<SuccessfulStep<Amp> const*>(&e))
        {
            std::ostringstream line;
            line.precision(40);
            line << s->Get().CurrentTime() << " @" << s->Get().Precision();
            record.push_back(line.str());
        }
        else if (auto t = dynamic_cast<TrackingStarted<Amp> const*>(&e))
            highest_precision = std::max(highest_precision, t->Get().Precision());
        else if (auto c = dynamic_cast<PrecisionChanged<Amp> const*>(&e))
            highest_precision = std::max({highest_precision, c->Previous(), c->Next()});
        return ObserveResult::KeepObserving;
    }
};

// An endgame observer: how many times the endgame ran, and how many of its events were heard.
template<typename EndgameT>
struct EndgameRuns : public Observer<EndgameT>
{
    unsigned runs = 0;
    unsigned events = 0;

    ObserveResult Observe(AnyEvent const& e) override
    {
        ++events;
        if (dynamic_cast<endgame::Initializing<EndgameT> const*>(&e))
            ++runs;
        return ObserveResult::KeepObserving;
    }
};

// An observer of anything: which of the tracker and the endgame it heard, in the order heard.
template<typename EndgameT>
struct Both : public AnyObserver
{
    std::string order;      // 't' for a tracker's start of a track, 'e' for an endgame's start of a run

    ObserveResult Observe(AnyEvent const& e) override
    {
        if (dynamic_cast<tracking::TrackingStarted<Amp> const*>(&e))
            order += 't';
        else if (dynamic_cast<endgame::Initializing<EndgameT> const*>(&e))
            order += 'e';
        return ObserveResult::KeepObserving;
    }
};

// A tracker observer that says how to send it between ranks, as everything else b2 sends does.
struct Sendable : public Observer<Amp>
{
    std::vector<std::string> record;
    unsigned count = 0;
    ObserveResult Observe(AnyEvent const&) override { ++count; return ObserveResult::KeepObserving; }

    template<class Archive>
    void serialize(Archive& ar, unsigned const)
    {
        ar & record;
        ar & count;
    }
};

// What the three observers held for every path of one solve.
struct Seen
{
    std::vector<std::vector<std::string>> steps;
    std::vector<unsigned> highest_precision, max_precision_used, endgame_runs, endgame_events;
    std::vector<std::string> order;
    std::vector<SuccessCode> pre_endgame_code;
};

template<typename EndgameT>
Seen SolveAndSee(unsigned num_threads)
{
    SetGlobalSeed(20261223);
    auto sys = Cyclic4();
    ZD<EndgameT> zd(sys);
    SetUp(zd, num_threads);

    auto steps = zd.template ObservePaths<Steps>("steps");
    auto runs = zd.template ObservePaths<EndgameRuns<EndgameT>>("runs");
    auto both = zd.template ObservePaths<Both<EndgameT>>("both");
    auto const result = zd.Solve();

    Seen seen;
    auto const& md = result.PathMetadata();
    for (std::size_t i = 0; i < md.size(); ++i)
    {
        auto const path = result.Path(i);
        BOOST_CHECK_EQUAL(path.Index(), i);
        BOOST_CHECK_GE(path.NumAttempts(), 1u);
        seen.steps.push_back(path.Get(steps).record);
        seen.highest_precision.push_back(path.Get(steps).highest_precision);
        seen.max_precision_used.push_back(md[i].max_precision_used);
        seen.endgame_runs.push_back(path.Get(runs).runs);
        seen.endgame_events.push_back(path.Get(runs).events);
        seen.order.push_back(path.Get(both).order);
        seen.pre_endgame_code.push_back(md[i].pre_endgame_success_code);
    }
    return seen;
}

template<typename EndgameT>
void CheckSameWhateverTheThreads()
{
    auto const serial = SolveAndSee<EndgameT>(1);
    BOOST_REQUIRE_EQUAL(serial.steps.size(), 24u);

    unsigned paths_with_an_endgame = 0;
    for (std::size_t i = 0; i < serial.steps.size(); ++i)
    {
        BOOST_TEST_CONTEXT("path " << i)
        {
            BOOST_CHECK(!serial.steps[i].empty());
            // the observer heard every track of its path, and of no other: what it saw is what
            // the solver's own per-path recorder put in the metadata
            BOOST_CHECK_EQUAL(serial.highest_precision[i], serial.max_precision_used[i]);
            // the endgame runs once for a path that reached it, and not at all otherwise
            bool const reached = serial.pre_endgame_code[i] == SuccessCode::Success;
            BOOST_CHECK_EQUAL(serial.endgame_runs[i], reached ? 1u : 0u);
            // one observer on both: the track to the boundary, then the endgame, then its tracks
            BOOST_REQUIRE(!serial.order[i].empty());
            BOOST_CHECK_EQUAL(serial.order[i][0], 't');
            if (reached)
            {
                BOOST_REQUIRE_GE(serial.order[i].size(), 3u);
                BOOST_CHECK_EQUAL(serial.order[i][1], 'e');
                BOOST_CHECK_EQUAL(serial.order[i][2], 't');
                ++paths_with_an_endgame;
            }
        }
    }
    BOOST_CHECK_GT(paths_with_an_endgame, 0u);

    for (unsigned num_threads : {2u, 4u})
    {
        auto const threaded = SolveAndSee<EndgameT>(num_threads);
        BOOST_REQUIRE_EQUAL(threaded.steps.size(), serial.steps.size());
        for (std::size_t i = 0; i < serial.steps.size(); ++i)
        {
            BOOST_TEST_CONTEXT(num_threads << " threads, path " << i)
            {
                BOOST_CHECK(threaded.steps[i] == serial.steps[i]);
                BOOST_CHECK_EQUAL(threaded.highest_precision[i], serial.highest_precision[i]);
                BOOST_CHECK_EQUAL(threaded.endgame_runs[i], serial.endgame_runs[i]);
                BOOST_CHECK_EQUAL(threaded.endgame_events[i], serial.endgame_events[i]);
                BOOST_CHECK_EQUAL(threaded.order[i], serial.order[i]);
            }
        }
    }
}



// The heart of it: a tracker observer, an endgame observer and an observer of both, asked for on
// each path, hold the same for every path on 1, 2 and 4 threads.
BOOST_AUTO_TEST_CASE(each_path_is_heard_the_same_on_any_number_of_threads_cauchy)
{
    CheckSameWhateverTheThreads<Cauchy>();
}

BOOST_AUTO_TEST_CASE(each_path_is_heard_the_same_on_any_number_of_threads_power_series)
{
    CheckSameWhateverTheThreads<PowerSeries>();
}


// A second solve starts from nothing: what is stored is about the last solve only, and the
// tracker carries no observer over from the first.
BOOST_AUTO_TEST_CASE(a_second_solve_stores_the_same_again)
{
    for (unsigned num_threads : {1u, 3u})
    {
        SetGlobalSeed(7);
        auto sys = Cyclic4();
        ZD<Cauchy> zd(sys);
        SetUp(zd, num_threads);
        auto steps = zd.ObservePaths<Steps>("steps");

        auto const first_result = zd.Solve();
        std::vector<std::vector<std::string>> first;
        for (std::size_t i = 0; i < 24; ++i)
            first.push_back(first_result.Path(i).Get(steps).record);

        auto const second_result = zd.Solve();
        for (std::size_t i = 0; i < 24; ++i)
            BOOST_TEST_CONTEXT(num_threads << " threads, path " << i)
            {
                BOOST_CHECK_EQUAL(second_result.Path(i).NumAttempts(), 1u);
                BOOST_CHECK(second_result.Path(i).Get(steps).record == first[i]);
                // the first result is as it was when it was returned
                BOOST_CHECK(first_result.Path(i).Get(steps).record == first[i]);
            }
    }
}


// Which paths, whether to store, and what is said when there is nothing to give.
BOOST_AUTO_TEST_CASE(selection_and_storing_are_the_solvers_and_a_missing_observer_says_why)
{
    for (unsigned num_threads : {1u, 4u})
    {
        SetGlobalSeed(7);
        auto sys = Cyclic4();
        ZD<Cauchy> zd(sys);
        SetUp(zd, num_threads);

        ZD<Cauchy>::PathObserverOptions two_paths;
        two_paths.paths = [](std::size_t i){ return i == 3 || i == 17; };
        auto some = zd.ObservePaths<Steps>("some", two_paths);

        // not stored: it still hears its path, which the count it shares shows
        auto heard = std::make_shared<std::atomic<unsigned>>(0);
        struct Counts : public Observer<Amp>
        {
            std::shared_ptr<std::atomic<unsigned>> heard;
            ObserveResult Observe(AnyEvent const&) override { ++*heard; return ObserveResult::KeepObserving; }
        };
        ZD<Cauchy>::PathObserverOptions not_stored;
        not_stored.store = false;
        auto unstored = zd.ObservePaths<Counts>("unstored",
            [heard](){ auto c = std::make_shared<Counts>(); c->heard = heard; return c; }, not_stored);

        auto const result = zd.Solve();

        BOOST_CHECK(!result.Path(3).Get(some).record.empty());
        BOOST_CHECK(!result.Path(17).Get(some).record.empty());
        BOOST_CHECK(result.Path(3).Get("some") != nullptr);     // by name, whatever its type
        BOOST_CHECK_EXCEPTION(result.Path(5).Get(some), InvalidOperation,
            [](InvalidOperation const& e){ return std::string(e.what()).find("path 5 was not selected for observer 'some'") != std::string::npos; });

        BOOST_CHECK_GT(heard->load(), 24u);
        BOOST_CHECK_EXCEPTION(result.Path(3).Get(unstored), InvalidOperation,
            [](InvalidOperation const& e){ return std::string(e.what()).find("store = false") != std::string::npos; });

        BOOST_CHECK_THROW(result.Path(24), InvalidArgument);
        BOOST_CHECK_THROW(result.Path(3).Get("nobody"), InvalidArgument);

        // asked for after the solve: that result does not have it, and says so
        auto late = zd.ObservePaths<Steps>("late");
        BOOST_CHECK_EXCEPTION(result.Path(3).Get(late), InvalidArgument,
            [](InvalidArgument const& e){ return std::string(e.what()).find("was not asked for on each path in this solve") != std::string::npos; });

        // a path the solve was told not to track was not watched
        zd.SetPathsToTrack({3});
        auto const later_result = zd.Solve();
        BOOST_CHECK(!later_result.Path(3).Get(late).record.empty());
        BOOST_CHECK_EXCEPTION(later_result.Path(17).Get(late), InvalidOperation,
            [](InvalidOperation const& e){ return std::string(e.what()).find("path 17 was not tracked") != std::string::npos; });

        // a request that is stopped is not in the next result; a result keeps the requests it was made with
        zd.StopObservingPaths("late");
        BOOST_CHECK(!later_result.Path(3).Get(late).record.empty());
        auto const last_result = zd.Solve();
        BOOST_CHECK_THROW(last_result.Path(3).Get(late), InvalidArgument);
        BOOST_CHECK_EQUAL(zd.PathObserverRequests().size(), 2u);
    }
}


// on_path_complete is called once for each path, one call at a time on the thread that runs
// Solve(), with the path and its observer; then the observer is let go.
BOOST_AUTO_TEST_CASE(on_path_complete_gets_each_path_and_then_the_observer_is_released)
{
    for (unsigned num_threads : {1u, 4u})
    {
        SetGlobalSeed(7);
        auto sys = Cyclic4();
        ZD<Cauchy> zd(sys);
        SetUp(zd, num_threads);

        auto const solving_thread = std::this_thread::get_id();
        std::map<std::size_t, std::size_t> num_steps_by_path;
        std::vector<std::weak_ptr<AnyObserver>> given;
        bool on_another_thread = false;

        ZD<Cauchy>::PathObserverOptions options;
        options.on_path_complete = [&](ZD<Cauchy>::ResultT::PathView const& path)
        {
            on_another_thread = on_another_thread || std::this_thread::get_id() != solving_thread;
            auto const observer = path.Get("steps");
            given.push_back(observer);
            num_steps_by_path[path.Index()] = static_cast<Steps const&>(*observer).record.size();
            BOOST_CHECK(path.Metadata().path_index == path.Index());
        };
        auto steps = zd.ObservePaths<Steps>("steps", options);
        auto kept = zd.ObservePaths<Steps>("kept");     // another request on the same paths is not released
        auto const result = zd.Solve();

        BOOST_CHECK(!on_another_thread);
        BOOST_CHECK_EQUAL(num_steps_by_path.size(), 24u);
        for (std::size_t i = 0; i < 24; ++i)
            BOOST_TEST_CONTEXT(num_threads << " threads, path " << i)
            {
                BOOST_CHECK_EQUAL(num_steps_by_path.at(i), result.Path(i).Get(kept).record.size());
                BOOST_CHECK_EXCEPTION(result.Path(i).Get(steps), InvalidOperation,
                    [](InvalidOperation const& e){ return std::string(e.what()).find("released") != std::string::npos; });
            }
        for (auto const& observer : given)
            BOOST_CHECK(observer.expired());    // nothing holds it once the function has returned
    }
}


// An error in on_path_complete is not about one path's numbers, so it ends the solve and reaches
// the caller; the paths finished by then are kept (ADR-0092).
BOOST_AUTO_TEST_CASE(an_error_in_on_path_complete_ends_the_solve)
{
    for (unsigned num_threads : {1u, 4u})
    {
        SetGlobalSeed(7);
        auto sys = Cyclic4();
        ZD<Cauchy> zd(sys);
        SetUp(zd, num_threads);

        unsigned calls = 0;
        ZD<Cauchy>::PathObserverOptions options;
        options.on_path_complete = [&](ZD<Cauchy>::ResultT::PathView const&)
        {
            if (++calls == 5)
                throw std::logic_error("from on_path_complete");
        };
        zd.ObservePaths<Steps>("steps", options);
        BOOST_CHECK_EXCEPTION(zd.Solve(), std::logic_error,
            [](std::logic_error const& e){ return std::string(e.what()) == "from on_path_complete"; });
        BOOST_REQUIRE(zd.HasPartialResult());
        BOOST_CHECK(zd.PartialResult().WasStoppedEarly());
        BOOST_CHECK_GE(calls, 5u);

        // and the solver is fit for another solve
        zd.StopObservingPaths("steps");
        auto again = zd.ObservePaths<Steps>("again");
        auto const result = zd.Solve();
        BOOST_CHECK(!zd.HasPartialResult());
        BOOST_CHECK(!result.WasStoppedEarly());
        for (std::size_t i = 0; i < 24; ++i)
            BOOST_CHECK(!result.Path(i).Get(again).record.empty());
    }
}


// A request that cannot work is refused when it is made, not on the first path.
BOOST_AUTO_TEST_CASE(a_request_that_cannot_work_is_refused_when_made)
{
    SetGlobalSeed(7);
    auto sys = Cyclic4();
    ZD<Cauchy> zd(sys);
    zd.DefaultSetup();

    zd.ObservePaths<Steps>("steps");
    BOOST_CHECK_THROW(zd.ObservePaths<Steps>("steps"), InvalidArgument);      // the name is taken
    BOOST_CHECK_THROW(zd.ObservePaths<Steps>(""), InvalidArgument);

    ZD<Cauchy>::PathObserverOptions contradictory;
    contradictory.store = false;
    contradictory.on_path_complete = [](ZD<Cauchy>::ResultT::PathView const&){};
    BOOST_CHECK_THROW(zd.ObservePaths<Steps>("contradictory", contradictory), InvalidArgument);

    BOOST_CHECK_THROW(zd.ObservePaths<Steps>("null", [](){ return std::shared_ptr<Steps>(); }), InvalidArgument);

    // an observer of the other endgame, or of another tracker, observes nothing in this solver
    BOOST_CHECK_THROW(zd.ObservePaths<EndgameRuns<PowerSeries>>("other endgame"), IncompatibleObserver);
    struct OfDouble : public Observer<tracking::DoublePrecisionTracker>
    {
        ObserveResult Observe(AnyEvent const&) override { return ObserveResult::KeepObserving; }
    };
    BOOST_CHECK_THROW(zd.ObservePaths<OfDouble>("other tracker"), IncompatibleObserver);

    BOOST_CHECK_EQUAL(zd.PathObserverRequests().size(), 1u);
}


// An observer type with a serialize member can be sent between the ranks of an MPI solve: the
// request writes one into bytes, and reads the bytes into a fresh one.  A type without the member
// cannot, and the request says so; only an MPI solve that stores the observer minds.
BOOST_AUTO_TEST_CASE(an_observer_with_a_serialize_member_can_be_written_and_read_back)
{
    BOOST_CHECK(algorithm::IsSendableObserver<Sendable>::value);
    BOOST_CHECK(!algorithm::IsSendableObserver<Steps>::value);

    SetGlobalSeed(7);
    auto sys = Cyclic4();
    ZD<Cauchy> zd(sys);
    zd.DefaultSetup();
    zd.ObservePaths<Sendable>("sendable");
    zd.ObservePaths<Steps>("not sendable");

    auto const& request = zd.PathObserverRequestNamed("sendable");
    BOOST_REQUIRE(request.CanBeSent());
    BOOST_CHECK(!zd.PathObserverRequestNamed("not sendable").CanBeSent());

    auto const original = std::make_shared<Sendable>();
    original->record = {"a", "", "a longer one"};
    original->count = 17;
    auto const written = request.write(original);

    auto const fresh = request.make();
    request.read(fresh, written);
    auto const& read_back = static_cast<Sendable const&>(*fresh);
    BOOST_CHECK(read_back.record == original->record);
    BOOST_CHECK_EQUAL(read_back.count, 17u);
}


// An event is a type for each emitter type, and an observer for the wrong one attaches and hears
// nothing.  TypedObserver refuses such an observer when it is compiled; this is the rule it uses.
BOOST_AUTO_TEST_CASE(a_typed_observer_for_an_event_its_observable_never_emits_does_not_compile)
{
    using Double = tracking::DoublePrecisionTracker;
    using Multiple = tracking::MultiplePrecisionTracker;
    using DoubleEmitsAs = tracking::TrackerTraits<Double>::EventEmitterType;

    // a fixed-precision tracker emits as the base it shares, not as itself: the trap
    static_assert(!std::is_same<DoubleEmitsAs, Double>::value, "the premise");
    static_assert(CanEmitAs<Double, DoubleEmitsAs>, "the right spelling is accepted");
    static_assert(!CanEmitAs<Double, Double>, "SuccessfulStep<DoublePrecisionTracker> is refused");
    static_assert(CanEmitAs<Multiple, tracking::TrackerTraits<Multiple>::EventEmitterType>, "");
    static_assert(!CanEmitAs<Multiple, Multiple>, "");
    static_assert(!CanEmitAs<Double, tracking::TrackerTraits<Multiple>::EventEmitterType>, "another tracker's events are refused");

    // an adaptive tracker emits as itself
    static_assert(CanEmitAs<Amp, Amp>, "");
    static_assert(!CanEmitAs<Amp, DoubleEmitsAs>, "");

    // an endgame emits as itself, and its precision policy, a base of it, emits too
    static_assert(CanEmitAs<Cauchy, Cauchy>, "");
    static_assert(CanEmitAs<Cauchy, endgame::AMPEndgame>, "");
    static_assert(!CanEmitAs<Cauchy, PowerSeries>, "");

    // every zero-dim solver emits as the base they share
    static_assert(CanEmitAs<ZD<Cauchy>, algorithm::AnyZeroDim>, "");
    static_assert(CanEmitAs<algorithm::AnyZeroDim, algorithm::AnyZeroDim>, "");

    // and the observers b2 ships are written the right way, or this file would not have compiled
    tracking::PathDataCollector<Double> collector;
    BOOST_CHECK_EQUAL(collector.SubscribedEventTypes().size(), 2u);
}


// A copy of an observable has no observers.  One made to do part of the original's own work, such
// as a tracker an endgame copies to track a path's circles, forwards its events to the original's
// observers, and whoever watches the path's tracker hears the copy too.
BOOST_AUTO_TEST_CASE(a_copy_that_does_the_originals_work_forwards_its_events)
{
    struct Emitter : public Observable
    {
        void Emit(AnyEvent const& e) const { this->NotifyObservers(e); }
    };
    struct Loud : public AnyEvent {};
    struct Quiet : public AnyEvent {};
    struct HearsAll : public AnyObserver
    {
        std::vector<Observable const*> from;
        Observable const* now = nullptr;
        ObserveResult Observe(AnyEvent const&) override { from.push_back(now); return ObserveResult::KeepObserving; }
    };
    struct HearsLoud : public HearsAll
    {
        std::vector<std::type_index> SubscribedEventTypes() const override { return { typeid(Loud) }; }
    };

    Emitter original;
    HearsAll held_by_the_caller;                      // not owned by the observable
    auto owned = std::make_shared<HearsLoud>();       // owned by it, and subscribed to one event type
    original.AddObserver(held_by_the_caller);
    original.AddObserver(owned);

    Emitter copy(original);
    BOOST_CHECK(!copy.HasObservers());                // a copy starts with none, and forwards to nobody
    copy.ForwardEventsTo(original);
    BOOST_CHECK(copy.HasObservers());                 // so an emitter does not skip building its events

    HearsAll* listening[] = { &held_by_the_caller, owned.get() };
    auto emit = [&](Emitter const& emitter)
    {
        for (auto* observer : listening)
            observer->now = &emitter;
        emitter.Emit(Loud{});
        emitter.Emit(Quiet{});
    };
    emit(copy);
    BOOST_CHECK((held_by_the_caller.from == std::vector<Observable const*>{&copy, &copy}));   // both events, once each
    BOOST_CHECK((owned->from == std::vector<Observable const*>{&copy}));                      // its one type, once
    emit(original);                                   // the original is as it was, and does not forward back
    BOOST_CHECK_EQUAL(held_by_the_caller.from.size(), 4u);
    BOOST_CHECK_EQUAL(owned->from.size(), 2u);

    // nothing was copied: one attached to the original later is heard, and one removed is not
    HearsAll later;
    original.AddObserver(later);
    original.RemoveObserver(*owned);
    later.now = &copy;
    emit(copy);
    BOOST_CHECK_EQUAL(later.from.size(), 2u);
    BOOST_CHECK_EQUAL(owned->from.size(), 2u);

    // the copy's own observers hear it first, and the original's events do not reach them
    HearsAll of_the_copy;
    copy.AddObserver(of_the_copy);
    of_the_copy.now = &copy;
    emit(copy);
    emit(original);
    BOOST_CHECK_EQUAL(of_the_copy.from.size(), 2u);

    // a copy of a forwarding observable does not forward
    Emitter copy_of_the_copy(copy);
    BOOST_CHECK(!copy_of_the_copy.HasObservers());

    copy.RemoveObserver(of_the_copy);
    copy.StopForwardingEvents();
    BOOST_CHECK(!copy.HasObservers());
    auto const heard_so_far = held_by_the_caller.from.size();
    emit(copy);
    BOOST_CHECK_EQUAL(held_by_the_caller.from.size(), heard_so_far);

    // when the one forwarded to is destroyed first, the forwarding ends with it
    {
        HearsAll short_lived_observer;
        auto short_lived = std::make_unique<Emitter>();
        short_lived->AddObserver(short_lived_observer);
        Emitter forwarder;
        forwarder.ForwardEventsTo(*short_lived);
        BOOST_CHECK(forwarder.HasObservers());
        short_lived.reset();
        BOOST_CHECK(!forwarder.HasObservers());
        forwarder.Emit(Loud{});                         // goes nowhere, and touches nothing that is gone
        BOOST_CHECK(short_lived_observer.from.empty());
        BOOST_CHECK_NO_THROW(forwarder.ForwardEventsTo(original));   // and it can forward elsewhere
    }

    // no loops
    BOOST_CHECK_THROW(original.ForwardEventsTo(original), InvalidArgument);
    copy.ForwardEventsTo(original);
    BOOST_CHECK_THROW(original.ForwardEventsTo(copy), InvalidArgument);
    copy_of_the_copy.ForwardEventsTo(copy);
    BOOST_CHECK_THROW(original.ForwardEventsTo(copy_of_the_copy), InvalidArgument);
}


// A solve does not run with observers on its own tracker or endgame.  Only a serial solve would
// let them hear anything, and the number of threads is read when the solve starts, so it refuses
// on any number of threads.  And it leaves none behind.
BOOST_AUTO_TEST_CASE(a_solve_refuses_observers_on_its_own_tracker_and_endgame)
{
    for (unsigned num_threads : {1u, 4u})
    {
        SetGlobalSeed(7);
        auto sys = Cyclic4();
        ZD<Cauchy> zd(sys);
        SetUp(zd, num_threads);
        auto steps = zd.ObservePaths<Steps>("steps");

        Steps on_the_tracker;
        zd.GetTracker().AddObserver(on_the_tracker);
        BOOST_CHECK_EXCEPTION(zd.Solve(), InvalidOperation,
            [](InvalidOperation const& e){ return std::string(e.what()).find("this solver's tracker has observers attached") != std::string::npos; });
        BOOST_CHECK(on_the_tracker.record.empty());     // no path ran
        zd.GetTracker().RemoveObserver(on_the_tracker);

        EndgameRuns<Cauchy> on_the_endgame;
        zd.GetEndgame().AddObserver(on_the_endgame);
        BOOST_CHECK_EXCEPTION(zd.Solve(), InvalidOperation,
            [](InvalidOperation const& e){ return std::string(e.what()).find("this solver's endgame has observers attached") != std::string::npos; });
        zd.GetEndgame().RemoveObserver(on_the_endgame);

        auto const result = zd.Solve();
        BOOST_CHECK(!result.Path(0).Get(steps).record.empty());
        BOOST_CHECK(!zd.GetTracker().HasObservers());   // what a solve puts on, it takes off
        BOOST_CHECK(!zd.GetEndgame().HasObservers());
    }
}

BOOST_AUTO_TEST_SUITE_END()

} // namespace path_observers_tests
