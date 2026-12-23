//This file is part of Bertini 2.
//
//producer.hpp is free software: you can redistribute it and/or modify
//it under the terms of the GNU General Public License as published by
//the Free Software Foundation, either version 3 of the License, or
//(at your option) any later version.
//
//producer.hpp is distributed in the hope that it will be useful,
//but WITHOUT ANY WARRANTY; without even the implied warranty of
//MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
//GNU General Public License for more details.
//
//You should have received a copy of the GNU General Public License
//along with producer.hpp.  If not, see <http://www.gnu.org/licenses/>.
//
// Copyright(C) Bertini2 Development Team
//
// See <http://www.gnu.org/licenses/> for a copy of the license,
// as well as COPYING.  Bertini2 is provided with permitted
// additional terms in the b2/licenses/ directory.

/**
\file producer.hpp

\brief Which software produced a record: name, version, and source commit, for the
`producer` field of run headers.

An archive read in ten years should say which binary wrote it.  The producer is
DESCRIPTIVE only.  What a build COMPUTES is a separate question, and part of every ask:
see ComputedBy.
*/

#pragma once

#include <string>

#include <boost/json.hpp>

namespace bertini {
namespace records {

/// \brief This build's package version (e.g. "3.0.0.dev7", from the VERSION file).
std::string ProducerVersion();

/// \brief The git commit this build came from ("<sha>", "<sha>-dirty", or "unknown"
/// for builds outside a git checkout, e.g. from a source tarball).
std::string ProducerCommit();

/**
\brief The producer object recorded in every run header.

\return `{"name": "bertini2", "version": <version>, "commit": <sha or "unknown">}`.
*/
boost::json::object ProducerInfo();

/**
\brief The number of the library's numerical behavior within one version.

Raise it in any commit after which some solve gives a different answer from before: a tracker or
endgame fix, a new default that is not a setting, a change in how a random direction is drawn.
A change that leaves results bit-identical does not count.  `the_behavior_number_moves_with_the_
behavior` fails when a set of reference solves changed and this did not; it cannot see every
change, so when in doubt, raise it.  An unneeded raise costs a recomputation, a missed one
returns an answer this build would not give (ADR-0090).
*/
constexpr unsigned BehaviorNumber = 2;

/**
\brief What computed an answer, as every ask carries it: `<version>/<BehaviorNumber>`.

Recall promises what THIS build would have computed, so an answer from another version, or from
before a change in behavior, is another ask's answer (#420).
\return The text, e.g. "5.0.0/1".
*/
std::string ComputedBy();

} // namespace records
} // namespace bertini
