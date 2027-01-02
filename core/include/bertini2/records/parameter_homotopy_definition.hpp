//This file is part of Bertini 2.
//
//parameter_homotopy_definition.hpp is free software: you can redistribute it and/or modify
//it under the terms of the GNU General Public License as published by
//the Free Software Foundation, either version 3 of the License, or
//(at your option) any later version.
//
//parameter_homotopy_definition.hpp is distributed in the hope that it will be useful,
//but WITHOUT ANY WARRANTY; without even the implied warranty of
//MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
//GNU General Public License for more details.
//
//You should have received a copy of the GNU General Public License
//along with parameter_homotopy_definition.hpp.  If not, see <http://www.gnu.org/licenses/>.
//
// Copyright(C) Bertini2 Development Team
//
// See <http://www.gnu.org/licenses/> for a copy of the license,
// as well as COPYING.  Bertini2 is provided with permitted
// additional terms in the b2/licenses/ directory.

/**
\file parameter_homotopy_definition.hpp

\brief The definition of a parameter homotopy in a records directory: one JSON document, with no
values in it, filed once under `definitions/parameter_homotopies/` by its digest, and the
parameter homotopy made again from it.
*/

#pragma once

#include <string>

#include "bertini2/records/records_directory.hpp"
#include "bertini2/system/gamma.hpp"
#include "bertini2/system/parameter_homotopy.hpp"

namespace bertini {
namespace records {

/// \brief The kind folder of `definitions/` that parameter homotopies are filed in.
constexpr char ParameterHomotopiesKind[] = "parameter_homotopies";

/**
\brief The definition of a parameter homotopy: a JSON document that holds no value.

Its members:

- `schema`: the first line of the encoding, `b2phenc/1`;
- `digest`: the homotopy's ParameterizedHomotopyDigest(), the SHA-256 of `encoding`;
- `family_digest`: the ParameterizedSystemDigest() of the family as given;
- `is_projectivized`, and `gamma`: `none`, `random` or `stated`, as the encoding says them;
- `family`: the readable view of the family as given, with no values (io::SystemPartsJson);
- `encoding`: ParameterHomotopy::ParameterizedHomotopyEncodingText(), the three systems with no values,
  from which the homotopy is made again.

Neither a start, nor a target, nor gamma's value (a stated one included) is in it: those are
recorded with each run.

\param homotopy The parameter homotopy.  Its values, if it has any, play no part.
\return The pretty-printed JSON document.
*/
std::string ParameterHomotopyDefinitionAsJson(ParameterHomotopy const& homotopy);

/**
\brief Make a parameter homotopy again from its definition.

\param definition_json The document ParameterHomotopyDefinitionAsJson wrote.
\param gamma The gamma, of the kind the definition says; for a stated gamma, `Gamma::Value(g)` with
       the value the run recorded.
\return The parameter homotopy, with no start and target.  \see ParameterHomotopy::FromParameterizedHomotopyEncoding
\throws ParseError if the document is not JSON, has no `encoding`, or its `digest` is not the
        SHA-256 of its `encoding`; and as ParameterHomotopy::FromParameterizedHomotopyEncoding does.
*/
ParameterHomotopy ParameterHomotopyFromDefinition(std::string const& definition_json, Gamma const& gamma);

/**
\brief File a parameter homotopy's definition in a records directory, once.

It goes to `definitions/parameter_homotopies/<2 hex>/parameter_homotopy-<digest>.json`.  Whether it
is there already is asked of that one filename, so filing costs the same however much the directory
holds (ADR-0091), and a definition already there is not rendered again.

\param directory The records directory.
\param homotopy The parameter homotopy.
\return Its digest, ParameterizedHomotopyDigest() in hex.
*/
std::string FileParameterHomotopy(RecordsDirectory& directory, ParameterHomotopy const& homotopy);

/**
\brief Whether the definition of a parameter homotopy is filed in a records directory.

\param directory The records directory.
\param digest_hex The homotopy's digest, ParameterizedHomotopyDigest() in hex.
\return Whether `definitions/parameter_homotopies/` holds it; only its one possible filename is looked at.
*/
bool HasParameterHomotopy(RecordsDirectory const& directory, std::string const& digest_hex);

} // namespace records
} // namespace bertini
