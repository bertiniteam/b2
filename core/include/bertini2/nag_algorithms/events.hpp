//This file is part of Bertini 2.
//
//nag_algorithms/events.hpp is free software: you can redistribute it and/or modify
//it under the terms of the GNU General Public License as published by
//the Free Software Foundation, either version 3 of the License, or
//(at your option) any later version.
//
//nag_algorithms/events.hpp is distributed in the hope that it will be useful,
//but WITHOUT ANY WARRANTY; without even the implied warranty of
//MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
//GNU General Public License for more details.
//
//You should have received a copy of the GNU General Public License
//along with nag_algorithms/events.hpp.  If not, see <http://www.gnu.org/licenses/>.
//
// Copyright(C) Bertini2 Development Team
//
// See <http://www.gnu.org/licenses/> for a copy of the license,
// as well as COPYING.  Bertini2 is provided with permitted
// additional terms in the b2/licenses/ directory.

/**
\file nag_algorithms/events.hpp

\brief Events emitted by the higher-level algorithms (e.g. ZeroDim) during a solve.

These are emitted on a non-templated emitter base (e.g. AnyZeroDim) so that a single
observer type can watch every templated instantiation of the algorithm.  An observer
recovers the concrete algorithm (and its full interface) from the event's Get(): in
C++ via dynamic_cast, in Python automatically via RTTI to the most-derived registered
type.
*/

#pragma once

#include "bertini2/detail/events.hpp"
#include "bertini2/detail/observable.hpp"   // Observable: the executing tracker is carried as one
#include "bertini2/common/config.hpp"       // SuccessCode: how a completed path ended
#include "bertini2/nag_algorithms/common/algorithm_base.hpp"   // AnyResult: what a finished algorithm carries

#include <cstddef>

namespace bertini {

    namespace algorithm {

        /**
        \brief Generic event for a numerical algebraic geometry algorithm.
        */
        ADD_BERTINI_EVENT_TYPE(AlgorithmEvent, ConstEvent);

        /**
        \brief The algorithm has begun (e.g. the whole zero-dim solve is starting).
        */
        ADD_BERTINI_EVENT_TYPE(AlgorithmStarted, AlgorithmEvent);

        /**
        \brief The algorithm has finished, carrying what it produced when it finished normally.
        */
        template<class ObservedT>
        class AlgorithmComplete : public AlgorithmEvent<ObservedT>
        { BOOST_TYPE_INDEX_REGISTER_CLASS
        public:
            /// The held-observer type the event carries.
            using HeldT = typename AlgorithmEvent<ObservedT>::HeldT;
            /**
            \brief Construct the event.
            \param obs The observed object emitting the event.
            \param result What the algorithm produced; null when it is ending on an error.
                          It must outlive the observers' handling of the event.
            */
            AlgorithmComplete(HeldT obs, AnyResult const* result = nullptr)
                : AlgorithmEvent<ObservedT>(obs), result_(result)
            {}

            /// \return What the algorithm produced, or null when it is ending on an error.  Valid during the handling of the event only.
            AnyResult const* Result() const { return result_; }

            virtual ~AlgorithmComplete() = default;
            AlgorithmComplete() = delete;
        private:
            AnyResult const* result_ = nullptr;
        };


        /**
        \brief The algorithm took some paths from the records instead of tracking them.

        Emitted once in a solve, after the recorded paths have been recalled and before the first
        path is tracked, and only when at least one path was recalled.  A watcher that counts the
        paths being tracked takes the recalled ones from the total here.
        */
        template<class ObservedT>
        class PathsRecalled : public AlgorithmEvent<ObservedT>
        { BOOST_TYPE_INDEX_REGISTER_CLASS
        public:
            /// The held-observer type the event carries.
            using HeldT = typename AlgorithmEvent<ObservedT>::HeldT;
            /**
            \brief Construct the event.
            \param obs The observed object emitting the event.
            \param num_recalled How many paths were recalled.
            */
            PathsRecalled(HeldT obs, unsigned long long num_recalled)
                : AlgorithmEvent<ObservedT>(obs), num_recalled_(num_recalled)
            {}

            /// \return How many paths the solve took from the records.
            unsigned long long NumRecalled() const { return num_recalled_; }

            virtual ~PathsRecalled() = default;
            PathsRecalled() = delete;
        private:
            unsigned long long num_recalled_;
        };

        /**
        \brief The algorithm is beginning work on one solution path, carrying its index.

        Between this and the matching PathComplete, the algorithm runs everything for
        that path -- the main homotopy track and any endgame sub-tracks -- so an
        observer can group them together as one complete solution path.
        */
        template<class ObservedT>
        class PathStarted : public AlgorithmEvent<ObservedT>
        { BOOST_TYPE_INDEX_REGISTER_CLASS
        public:
            /// The held-observer type the event carries.
            using HeldT = typename AlgorithmEvent<ObservedT>::HeldT;
            /**
            \brief Construct the event for the path at the given index.
            \param obs The observed object emitting the event.
            \param path_index The index of the solution path being started.
            \param tracker The tracker that will execute this path (see Tracker()); may be null.
            */
            PathStarted(HeldT obs, std::size_t path_index, Observable const* tracker = nullptr)
                : AlgorithmEvent<ObservedT>(obs), path_index_(path_index), tracker_(tracker)
            {}

            /// \return The index of the solution path this event concerns.
            std::size_t PathIndex() const { return path_index_; }

            /**
            \brief The tracker that actually executes this path.

            In a serial solve this is the solver's member tracker; in a threaded solve it is the
            thread-local tracker clone that owns the path (Observable copies inherit no observers,
            so the member tracker would see nothing).  A meta-observer that wants per-path tracking
            data must attach its sub-observer here, NOT to solver.GetTracker().  AddObserver is a
            const method, so observers can still be attached through this const handle.  May be null
            if the emitter supplied no tracker.
            */
            Observable const* Tracker() const { return tracker_; }

            virtual ~PathStarted() = default;
            PathStarted() = delete;
        private:
            std::size_t path_index_;
            Observable const* tracker_ = nullptr;
        };

        /**
        \brief The algorithm has finished work on one solution path, carrying its index.
        */
        template<class ObservedT>
        class PathComplete : public AlgorithmEvent<ObservedT>
        { BOOST_TYPE_INDEX_REGISTER_CLASS
        public:
            /// The held-observer type the event carries.
            using HeldT = typename AlgorithmEvent<ObservedT>::HeldT;
            /**
            \brief Construct the event for the path at the given index.
            \param obs The observed object emitting the event.
            \param path_index The index of the solution path that has completed.
            \param tracker The tracker that executed this path (see Tracker()); may be null.
            \param outcome How the path ended (see Outcome()).
            */
            PathComplete(HeldT obs, std::size_t path_index, Observable const* tracker = nullptr,
                         SuccessCode outcome = SuccessCode::Success)
                : AlgorithmEvent<ObservedT>(obs), path_index_(path_index), tracker_(tracker),
                  outcome_(outcome)
            {}

            /// \return The index of the solution path this event concerns.
            std::size_t PathIndex() const { return path_index_; }

            /// The tracker that executed this path -- see PathStarted::Tracker().  A meta-observer
            /// detaches its per-path sub-observer from this same tracker on PathComplete.
            Observable const* Tracker() const { return tracker_; }

            /**
            \brief How this path ended.

            The endgame's code for a path that reached the endgame, and the pre-endgame code for
            one that did not get that far -- in both cases the code already written to this path's
            own metadata slot.  Carried on the event so a watcher can tally outcomes as they
            happen, rather than reaching into metadata another thread is still filling in.

            Success here is not the same as a finite solution: classification (finite, at
            infinity, singular) happens after every path is done.
            */
            SuccessCode Outcome() const { return outcome_; }

            virtual ~PathComplete() = default;
            PathComplete() = delete;
        private:
            std::size_t path_index_;
            Observable const* tracker_ = nullptr;
            SuccessCode outcome_ = SuccessCode::Success;
        };

    } // namespace algorithm

} // namespace bertini
