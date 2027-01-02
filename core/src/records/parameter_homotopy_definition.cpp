//This file is part of Bertini 2.
//
//parameter_homotopy_definition.cpp is free software: you can redistribute it and/or modify
//it under the terms of the GNU General Public License as published by
//the Free Software Foundation, either version 3 of the License, or
//(at your option) any later version.
//
//parameter_homotopy_definition.cpp is distributed in the hope that it will be useful,
//but WITHOUT ANY WARRANTY; without even the implied warranty of
//MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
//GNU General Public License for more details.
//
//You should have received a copy of the GNU General Public License
//along with parameter_homotopy_definition.cpp.  If not, see <http://www.gnu.org/licenses/>.
//
// Copyright(C) Bertini2 Development Team
//
// See <http://www.gnu.org/licenses/> for a copy of the license,
// as well as COPYING.  Bertini2 is provided with permitted
// additional terms in the b2/licenses/ directory.

/**
\file parameter_homotopy_definition.cpp

\brief The definition of a parameter homotopy in a records directory, and making the homotopy again
from it.
*/

#include "bertini2/records/parameter_homotopy_definition.hpp"
#include "bertini2/common/error.hpp"
#include "bertini2/detail/sha256.hpp"
#include "bertini2/io/json_writer.hpp"

#include <boost/json.hpp>

namespace bertini {
namespace records {

std::string ParameterHomotopyDefinitionAsJson(ParameterHomotopy const& homotopy)
{
    auto const encoding = homotopy.ParameterizedHomotopyEncodingText();
    auto const& family = homotopy.Family();
    // the family as given may be a member with values; the view is of the family without them
    auto const family_with_no_values = System::FromParameterizedSystemEncoding(family.ParameterizedSystemEncodingText());

    boost::json::object doc;
    doc["schema"] = ParameterHomotopyEncodingVersion;
    doc["digest"] = detail::Sha256(encoding).Hex();
    doc["family_digest"] = family.ParameterizedSystemDigest().Hex();
    doc["is_projectivized"] = homotopy.IsProjectivized();
    doc["gamma"] = homotopy.ChosenGamma().IsNone() ? "none" : (homotopy.ChosenGamma().IsRandom() ? "random" : "stated");
    doc["family"] = io::SystemPartsJson(family_with_no_values);
    doc["encoding"] = encoding;
    return PrettyPrintedJson(doc);
}


ParameterHomotopy ParameterHomotopyFromDefinition(std::string const& definition_json, Gamma const& gamma)
{
    boost::json::value doc;
    try
    {
        doc = boost::json::parse(definition_json);
    }
    catch (std::exception const& e)
    {
        throw ParseError(std::string("parameter homotopy definition: not JSON (") + e.what() + ")");
    }
    if (!doc.is_object())
        throw ParseError("parameter homotopy definition: not a JSON object");
    auto const* encoding = doc.get_object().if_contains("encoding");
    auto const* digest = doc.get_object().if_contains("digest");
    if (!encoding || !encoding->is_string() || !digest || !digest->is_string())
        throw ParseError("parameter homotopy definition: no \"encoding\" and \"digest\" strings in the document");
    std::string const text(encoding->get_string());
    if (detail::Sha256(text).Hex() != std::string(digest->get_string()))
        throw ParseError("parameter homotopy definition " + std::string(digest->get_string())
                         + ": its encoding's SHA-256 is another digest, so the document was altered");
    return ParameterHomotopy::FromParameterizedHomotopyEncoding(text, gamma);
}


std::string FileParameterHomotopy(RecordsDirectory& directory, ParameterHomotopy const& homotopy)
{
    auto const digest_hex = homotopy.ParameterizedHomotopyDigest().Hex();
    if (!directory.HasDefinition(digest_hex, ParameterHomotopiesKind))
        directory.PutDefinition(ParameterHomotopyDefinitionAsJson(homotopy), ParameterHomotopiesKind, digest_hex);
    return digest_hex;
}


bool HasParameterHomotopy(RecordsDirectory const& directory, std::string const& digest_hex)
{
    return directory.HasDefinition(digest_hex, ParameterHomotopiesKind);
}

} // namespace records
} // namespace bertini
