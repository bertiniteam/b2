//This file is part of Bertini 2.
//
//nag_algorithms/path_observers.hpp is free software: you can redistribute it and/or modify
//it under the terms of the GNU General Public License as published by
//the Free Software Foundation, either version 3 of the License, or
//(at your option) any later version.
//
//nag_algorithms/path_observers.hpp is distributed in the hope that it will be useful,
//but WITHOUT ANY WARRANTY; without even the implied warranty of
//MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
//GNU General Public License for more details.
//
//You should have received a copy of the GNU General Public License
//along with nag_algorithms/path_observers.hpp.  If not, see <http://www.gnu.org/licenses/>.
//
// Copyright(C) Bertini2 Development Team
//
// See <http://www.gnu.org/licenses/> for a copy of the license,
// as well as COPYING.  Bertini2 is provided with permitted
// additional terms in the b2/licenses/ directory.

/**
\file nag_algorithms/path_observers.hpp

\brief What a solver keeps for the observers it makes for each path (ADR-0095).

An observer of a solve belongs to a path.  The solver is asked for a kind of observer, makes a
fresh one for each path it runs, attaches it to whatever tracker and endgame run that path, and
stores it with the path.  The observer is an ordinary one: it is told nothing about the path, the
name it is stored under, or the solve.  Those belong to the solver, which does the dispatching.
*/

#pragma once

#include "bertini2/detail/observer.hpp"
#include "bertini2/detail/observable.hpp"
#include "bertini2/common/error.hpp"

#include <boost/archive/binary_iarchive.hpp>
#include <boost/archive/binary_oarchive.hpp>

#include <cstddef>
#include <functional>
#include <memory>
#include <sstream>
#include <string>
#include <type_traits>
#include <typeindex>
#include <utility>
#include <vector>

namespace bertini {

    namespace algorithm {

        /**
        \brief What `ObservePaths` returns: the way to get one request's observer from a path.

        It carries the observer's type, so `result_zd.Paths()[i].Get(key)` returns that type with no cast
        where it is used, and two requests for the same type stay apart.

        \tparam ObserverT The observer type the request makes.
        */
        template<class ObserverT>
        struct PathObserverKey
        {
            std::size_t request_id = 0;  ///< Which request of the solver's this key is for.
        };

        /**
        \brief An observer made for one attempt at one path, with the request it was made for.
        */
        struct PathObserverSlot
        {
            std::size_t request_id = 0;             ///< The request this observer was made for.
            std::shared_ptr<AnyObserver> observer;  ///< The observer; null once it has been released.
            bool released = false;                  ///< Whether it was given to the request's function and then let go.
        };

        /// The observers made for one attempt at one path: one for each request that selected the path and stores.
        using PathObserverSet = std::vector<PathObserverSlot>;

        /**
        \brief One request for an observer on each path, as a solver keeps it.

        The solver that holds it adds what depends on its own types, such as the function called
        when a path is complete.
        */
        struct PathObserverRequest
        {
            std::size_t id = 0;       ///< This request's id, which its key carries.
            std::string name;         ///< The name the request was given.
            std::type_index type = typeid(void);  ///< The observer type the request makes.
            std::function<std::shared_ptr<AnyObserver>()> make;  ///< Makes a fresh observer.
            std::function<bool(std::size_t)> selects;  ///< Whether a path gets an observer; empty means every path.
            bool store = true;        ///< Whether the observer is stored with its path when the path ends.
            std::function<std::string(std::shared_ptr<AnyObserver> const&)> write;       ///< Writes an observer of this request into bytes, to send it to another rank; empty if it cannot be sent.
            std::function<void(std::shared_ptr<AnyObserver> const&, std::string const&)> read; ///< Reads those bytes into a fresh observer of this request; empty if it cannot be sent.

            /// \brief Whether an observer of this request can be sent from the rank that ran its path.
            bool CanBeSent() const { return write && read; }

            /// \brief Whether the path with this index gets an observer from this request.
            bool Selects(std::size_t path_index) const
            {
                return !selects || selects(path_index);
            }
        };

        /**
        \brief Whether an observer type can be sent between ranks: whether it has the
        `serialize(Archive&, unsigned)` member that everything else b2 sends has.

        The member has to be public.  Only an MPI solve asks, and only for an observer it stores.
        */
        template<class ObserverT, class = void>
        struct IsSendableObserver : std::false_type {};

        /// \cond
        template<class ObserverT>
        struct IsSendableObserver<ObserverT, std::void_t<decltype(
            std::declval<ObserverT&>().serialize(std::declval<boost::archive::binary_oarchive&>(), 0u))>> : std::true_type {};
        /// \endcond

        /// \brief Give a request the functions that write and read its observers, if ObserverT can be sent.
        template<class ObserverT>
        void SetHowToSend(PathObserverRequest& request)
        {
            if constexpr (IsSendableObserver<ObserverT>::value)
            {
                request.write = [](std::shared_ptr<AnyObserver> const& observer)
                {
                    std::ostringstream bytes(std::ios::binary);
                    {
                        boost::archive::binary_oarchive archive(bytes);
                        archive << static_cast<ObserverT const&>(*observer);
                    }
                    return bytes.str();
                };
                request.read = [](std::shared_ptr<AnyObserver> const& observer, std::string const& written)
                {
                    std::istringstream bytes(written, std::ios::binary);
                    boost::archive::binary_iarchive archive(bytes);
                    archive >> static_cast<ObserverT&>(*observer);
                };
            }
        }

        /**
        \brief Attach an observer to each of the given observables that can be observed as its kind.

        This is the check AddObserver already makes, asked first: an observer of trackers goes on the
        tracker, one of endgames on the endgame, and one that observes anything on both.

        \return How many of the observables it was attached to.
        */
        template<class... ObservableTs>
        unsigned AttachWhereItObserves(std::shared_ptr<AnyObserver> const& observer, ObservableTs const&... observables)
        {
            unsigned num_attached = 0;
            auto const kind = observer->ObservedKind();
            auto attach = [&](Observable const& observable)
            {
                if (observable.ObservableIsA(kind))
                {
                    observable.AddObserver(observer);
                    ++num_attached;
                }
            };
            (attach(observables), ...);
            return num_attached;
        }

        /// \brief Take an observer off each of the given observables; one it is not on is left as it is.
        template<class... ObservableTs>
        void DetachEverywhere(AnyObserver& observer, ObservableTs const&... observables)
        {
            (observables.RemoveObserver(observer), ...);
        }

    } // namespace algorithm

} // namespace bertini
