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

/// \brief This build's full version, one per commit (e.g. "5.0.0.dev13+geac889280"; tools/b2_version.py, #623).
std::string ProducerVersion();

/// \brief The release line this build belongs to, the release being worked toward: the X.Y.Z of
/// the VERSION file, whatever follows it (e.g. "5.0.0").  Moves once per release, not with every commit.
std::string ReleaseLine();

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
constexpr unsigned BehaviorNumber = 25;

/**
\brief What computed an answer, as every ask carries it: `<release line>/<BehaviorNumber>`.

Recall promises what THIS build would have computed, so an answer from another release line, or
from before a change in behavior, is another ask's answer (#420).  The release line, not the
per-commit version: commits that leave results alone share answers, and one that changes them
raises BehaviorNumber (#623, ADR-0101).  The full version and the commit are in the producer.
\return The text, e.g. "5.0.0/24".
*/
std::string ComputedBy();

} // namespace records
} // namespace bertini
