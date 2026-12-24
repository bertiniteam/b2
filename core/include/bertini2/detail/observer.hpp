//This file is part of Bertini 2.
//
//bertini2/detail/observer.hpp is free software: you can redistribute it and/or modify
//it under the terms of the GNU General Public License as published by
//the Free Software Foundation, either version 3 of the License, or
//(at your option) any later version.
//
//bertini2/detail/observer.hpp is distributed in the hope that it will be useful,
//but WITHOUT ANY WARRANTY; without even the implied warranty of
//MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
//GNU General Public License for more details.
//
//You should have received a copy of the GNU General Public License
//along with bertini2/detail/observer.hpp.  If not, see <http://www.gnu.org/licenses/>.
//
// Copyright(C) Bertini2 Development Team
//
// See <http://www.gnu.org/licenses/> for a copy of the license,
// as well as COPYING.  Bertini2 is provided with permitted
// additional terms in the b2/licenses/ directory.

/**
\file bertini2/detail/observer.hpp

\brief Contains the observer base types.

\defgroup observer Observers

*/

#ifndef BERTINI_DETAIL_OBSERVER_HPP
#define BERTINI_DETAIL_OBSERVER_HPP

#include <tuple>
#include <type_traits>
#include <typeindex>
#include <utility>
#include <vector>

#include <boost/fusion/adapted/std_tuple.hpp>

#include <boost/fusion/algorithm/iteration/for_each.hpp>
#include <boost/fusion/include/for_each.hpp>

#include "bertini2/detail/events.hpp"

namespace bertini{


    /**
    \brief The result an observer returns from Observe(), telling the observable
    whether to keep sending it events.

    Returning `Unsubscribe` is the clean, dispatch-safe way for an observer to
    stop receiving events: the observable removes it *after* the current
    notification loop finishes (no mid-iteration mutation of the observer list).
    This replaces the old pattern of calling `RemoveObserver(*this)` from inside
    `Observe()`.
    */
    enum class ObserveResult { KeepObserving, Unsubscribe };


    /**
    \brief Strawman base class for Observer objects.

    \see Observer
    */
    class AnyObserver
    { BOOST_TYPE_INDEX_REGISTER_CLASS
    public:
        virtual ~AnyObserver() = default;

        /**
        \brief Observe the observable object being observed.  This is probably in response to NotifyObservers.

        This virtual function must be overridden by actual observers, defining how they observe the observable they are observing, probably filtering events and doing something specific for different ones.

        \param e The event which was emitted by the observed object.
        \return `ObserveResult::KeepObserving` to keep receiving events, or
                `ObserveResult::Unsubscribe` to ask the observable to drop this
                observer once the current notification finishes.
        */
        virtual ObserveResult Observe(AnyEvent const& e) = 0;

        /**
        \brief Declares which event types this observer wants to receive.

        Return a non-empty vector to opt into type-indexed dispatch: the observable will
        only call Observe() for events whose dynamic type exactly matches one of the
        returned type_index values.  Return an empty vector (the default) to receive
        every event — this is the correct choice for observers that handle many or all
        event types, and is the automatic behavior for Python-defined observers.
        */
        virtual std::vector<std::type_index> SubscribedEventTypes() const { return {}; }

        /**
        \brief The type this observer expects to observe.

        Used by Observable::AddObserver to reject attaching an observer to an
        incompatible observable (which would otherwise silently never fire).
        The default is `typeid(void)`, a wildcard meaning "attach me anywhere";
        Observer<ObservedT> reports `typeid(ObservedT)`.
        */
        virtual std::type_index ObservedKind() const { return typeid(void); }
    };


    /**
    \brief Actual observer type, which you should derive from to extract custom information from observable types.

    \tparam ObservedT The type of object the observer observes.
    \tparam RetT The type of object the observer returns when it visits.

    \see PrecisionAccumulator, GoryDetailLogger, MultiObserver
    */
    template<class ObservedT>
    class Observer : public AnyObserver
    { BOOST_TYPE_INDEX_REGISTER_CLASS
    public:
        virtual ~Observer() = default;

        std::type_index ObservedKind() const override { return typeid(ObservedT); }
    };




    /**
    \brief A class which can glob together observer types into a new, single observer type.

    If there are pre-existing observers for the object you wish to observe, rather than making one of each, and attaching each to the observable, you can make many things one.

    https://frinkiac.com/?q=many%20guns%20into%20five

    \tparam ObservedT The type of thing the observer types you are gluing together observe.  They must all observe the same type of object.
    \tparam ObserverTypes The already-existing observer types you are gluing together.  You can put as many of them together as you want!
    */
    template<class ObservedT, template<class> class... ObserverTypes>
    class MultiObserver : public Observer<ObservedT>
    {   BOOST_TYPE_INDEX_REGISTER_CLASS
    public:

        /**
        \brief Observe override which calls the overrides for the types you glued together.

        The bundle keeps observing as long as at least one of its children still
        wants events; it asks to unsubscribe only once every glued-in observer has
        returned Unsubscribe.

        \param e The emitted event which caused observation.
        */
        ObserveResult Observe(AnyEvent const& e) override
        {
            using namespace boost::fusion;
            bool keep = false;
            // Route through the AnyObserver interface: a glued-in observer may be a
            // TypedObserver, whose typed Observe(ConcreteEvent const&) overloads hide
            // the untyped Observe(AnyEvent const&) for ordinary name lookup.  The
            // virtual call reaches the right dispatcher in every case.
            auto f = [&e,&keep](auto &obs) {
                if (static_cast<AnyObserver&>(obs).Observe(e) == ObserveResult::KeepObserving)
                    keep = true;
            };
            for_each(observers_, f);
            return keep ? ObserveResult::KeepObserving : ObserveResult::Unsubscribe;
        }

        std::tuple<ObserverTypes<ObservedT>...> observers_;  ///< The held sub-observers, one per observer type.
        virtual ~MultiObserver() = default;
    };


    /**
    \brief The type an observable of type ObservedT emits its events as.

    An event is a type for each emitter type: `SuccessfulStep<EmitterT>`.  Most observables emit
    as themselves.  Some emit as a base they share with others, so that one event type serves
    them all: a fixed-precision tracker emits as `FixedPrecisionTracker<TrackerT>`.  Those say so
    by specializing this.

    It is what lets TypedObserver refuse, when it is compiled, an observer that listens for an
    event its observable never emits.  `SuccessfulStep<DoublePrecisionTracker>` is a type, and an
    observer for it attaches to a double-precision tracker without complaint, and hears nothing.
    */
    template<class ObservedT>
    struct EventEmitterOf
    {
        using type = ObservedT;  ///< The emitter type.
    };

    /**
    \brief Whether an observable of type ObservedT can emit an event whose emitter type is EmitterT.

    It can if that is the type it emits as, or a base of it other than itself, which is how a
    part shared by several observables emits (an adaptive endgame's precision policy, the base
    every zero-dim solver emits as).
    */
    template<class ObservedT, class EmitterT>
    constexpr bool CanEmitAs =
        std::is_same<EmitterT, typename EventEmitterOf<ObservedT>::type>::value
        || (std::is_base_of<EmitterT, ObservedT>::value && !std::is_same<EmitterT, ObservedT>::value);

    /**
    \brief CRTP base that turns an observer into a set of typed Observe() overloads.

    Instead of writing one `Observe(AnyEvent const&)` body full of `dynamic_cast`s
    (and a matching hand-written `SubscribedEventTypes()`), derive from this and
    provide one `ObserveResult OnEvent(ConcreteEvent const&)` overload per event you
    care about.  This helper:
      - implements `SubscribedEventTypes()` from `ConcreteEvents...`, so the
        observable routes only those exact event types here; and
      - implements the single `Observe(AnyEvent const&)` virtual once, doing the
        one downcast centrally and dispatching to the matching `OnEvent` overload on
        `Derived`.

    The per-event handler is named `OnEvent` (not an `Observe` overload) so it does
    not hide the `Observe(AnyEvent const&)` virtual -- keeping `Observe` the single
    dispatch entry point and avoiding -Woverloaded-virtual noise.

    The downcast stays a `dynamic_cast` (so the dispatch semantics are identical to
    the old hand-written observers), but it now lives in exactly one place rather
    than being copy-pasted into every observer body.

    \tparam Derived The concrete observer (CRTP).
    \tparam ObservedT The observed type (so this is still an Observer<ObservedT>).
    \tparam ConcreteEvents The exact event types to subscribe to, e.g.
            `TrackingStarted<EmitterT>`.  `Derived` must provide an
            `ObserveResult OnEvent(E const&)` overload for each one.
    */
    template<class Derived, class ObservedT, class... ConcreteEvents>
    class TypedObserver : public Observer<ObservedT>
    { BOOST_TYPE_INDEX_REGISTER_CLASS
    public:
        std::vector<std::type_index> SubscribedEventTypes() const override
        {
            static_assert((CanEmitAs<ObservedT, std::remove_cv_t<std::remove_reference_t<typename ConcreteEvents::HeldT>>> && ...),
                          "This observer listens for an event that the type it observes never emits, so it would hear "
                          "nothing: an event is a type for each emitter type, and this one's emitter type is not the one "
                          "ObservedT emits as.  For a tracker, write the event as "
                          "SuccessfulStep<typename TrackerTraits<TrackerT>::EventEmitterType>, not SuccessfulStep<TrackerT>.");
            return { std::type_index(typeid(ConcreteEvents))... };
        }

        ObserveResult Observe(AnyEvent const& e) override
        {
            ObserveResult result = ObserveResult::KeepObserving;
            bool matched = false;
            // try each subscribed type; the first whose dynamic type matches wins.
            (TryDispatch<ConcreteEvents>(e, result, matched), ...);
            return result;
        }

        virtual ~TypedObserver() = default;

    private:
        template<class Ev>
        void TryDispatch(AnyEvent const& e, ObserveResult& result, bool& matched)
        {
            if (matched)
                return;
            if (auto p = dynamic_cast<const Ev*>(&e))
            {
                matched = true;
                result = static_cast<Derived*>(this)->OnEvent(*p);
            }
        }
    };


}

#endif
