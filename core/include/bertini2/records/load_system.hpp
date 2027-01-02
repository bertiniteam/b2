//This file is part of Bertini 2.
//
//load_system.hpp is free software: you can redistribute it and/or modify
//it under the terms of the GNU General Public License as published by
//the Free Software Foundation, either version 3 of the License, or
//(at your option) any later version.
//
//load_system.hpp is distributed in the hope that it will be useful,
//but WITHOUT ANY WARRANTY; without even the implied warranty of
//MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
//GNU General Public License for more details.
//
//You should have received a copy of the GNU General Public License
//along with load_system.hpp.  If not, see <http://www.gnu.org/licenses/>.
//
// Copyright(C) Bertini2 Development Team
//
// See <http://www.gnu.org/licenses/> for a copy of the license,
// as well as COPYING.  Bertini2 is provided with permitted
// additional terms in the b2/licenses/ directory.

/**
\file load_system.hpp

\brief Reloading an archived system from a records directory by its content digest.

The archive stores every system and homotopy a solve touched as a definition document
whose `encoding` member is the system's exact canonical encoding -- the digest preimage
(see SystemEncodingAsJson).  Loading is: fetch the document, decode the encoding
(System::FromCanonicalEncoding), check that the rebuilt system's digest is the digest
it was filed under, and intern it.  The digest check is the proof of fidelity: a loaded
system is the archived one, byte for byte in its identity, or the load fails.
*/

#pragma once

#include <memory>
#include <string>

#include "bertini2/records/records_directory.hpp"
#include "bertini2/system/gamma.hpp"
#include "bertini2/system/parameter_homotopy.hpp"
#include "bertini2/system/system.hpp"
#include "bertini2/system/start/user_start_system.hpp"

namespace bertini {
namespace records {

/**
\brief The canonical encoding text inside an archived system definition document.

\param definition_json The document as PutDefinition stored it (the output of
       SystemEncodingAsJson): a JSON object with an `encoding` string member.
\return The encoding text, exactly as archived.

Throws std::runtime_error if the document is not JSON or has no `encoding` string.
*/
std::string EncodingOfSystemDefinition(std::string const& definition_json);

/**
\brief Load the system archived under `digest_hex` in `directory`.

\param directory The records directory holding the `systems/` definition.
\param digest_hex The system's content digest, as the run header and the definition
       filename carry it (64 lowercase hex characters).
\return The interned representative of the rebuilt system: if an equal system is already
        alive in this process, THAT one comes back.

Throws std::runtime_error if no definition has that id, if the encoding cannot be read
(a version this build does not read, other canonicalization settings, damage), or if the
rebuilt system's digest differs from `digest_hex` -- the document was altered, or the
encoding no longer means what it meant when it was written.
*/
std::shared_ptr<const System> LoadSystem(RecordsDirectory const& directory, std::string const& digest_hex);

/**
\brief Load the parameter homotopy filed under `digest_hex` in `directory`.

\param directory The records directory holding the `parameter_homotopies/` definition.
\param digest_hex The homotopy's ParameterizedHomotopyDigest() in hex, as it was filed
       (FileParameterHomotopy).
\param gamma The gamma, of the kind the definition says; for a stated gamma, `Gamma::Value(g)` with
       the value the run recorded, which the definition does not hold.
\return The parameter homotopy made again (ParameterHomotopyFromDefinition), with no start and target.

Throws if no definition has that id, as ParameterHomotopyFromDefinition does, or if the homotopy made
again has another digest than `digest_hex`.
*/
ParameterHomotopy LoadParameterHomotopy(RecordsDirectory const& directory, std::string const& digest_hex,
                                        Gamma const& gamma);

/**
\brief A start system serving the start points a run recorded.

\param directory The records directory holding the `start_points/` definition.
\param id The definition's id, as the run header's `start_points` field carries it.
\param target The system the start system reports as its own.  Held by reference, so it must
       outlive the returned object.
\return A start system whose i-th point is the one path i started from, digit for digit.

Throws std::runtime_error if there is no such definition or it is not a list of points.
*/
std::shared_ptr<start_system::UserStartSystem> LoadStartPoints(RecordsDirectory const& directory, std::string const& id,
                                                    System const& target);

} // namespace records
} // namespace bertini
