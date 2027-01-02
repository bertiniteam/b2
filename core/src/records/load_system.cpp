//This file is part of Bertini 2.
//
//load_system.cpp is free software: you can redistribute it and/or modify
//it under the terms of the GNU General Public License as published by
//the Free Software Foundation, either version 3 of the License, or
//(at your option) any later version.
//
//load_system.cpp is distributed in the hope that it will be useful,
//but WITHOUT ANY WARRANTY; without even the implied warranty of
//MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
//GNU General Public License for more details.
//
//You should have received a copy of the GNU General Public License
//along with load_system.cpp.  If not, see <http://www.gnu.org/licenses/>.
//
// Copyright(C) Bertini2 Development Team
//
// See <http://www.gnu.org/licenses/> for a copy of the license,
// as well as COPYING.  Bertini2 is provided with permitted
// additional terms in the b2/licenses/ directory.

/**
\file load_system.cpp

\brief Reloading an archived system: definition document -> canonical encoding ->
System, with the content digest as the acceptance test.
*/

#include "bertini2/records/load_system.hpp"
#include "bertini2/common/error.hpp"
#include "bertini2/records/parameter_homotopy_definition.hpp"
#include "bertini2/records/solver_recording.hpp"

#include <boost/json.hpp>

#include <stdexcept>

namespace bertini {
namespace records {

std::string EncodingOfSystemDefinition(std::string const& definition_json)
{
    boost::json::value doc;
    try
    {
        doc = boost::json::parse(definition_json);
    }
    catch (std::exception const& e)
    {
        throw ParseError(std::string("system definition: not JSON (") + e.what() + ")");
    }
    if (!doc.is_object())
        throw ParseError("system definition: not a JSON object");
    auto const* encoding = doc.get_object().if_contains("encoding");
    if (!encoding || !encoding->is_string())
        throw ParseError("system definition: no \"encoding\" string in the document");
    return std::string(encoding->get_string());
}

std::shared_ptr<const System> LoadSystem(RecordsDirectory const& directory, std::string const& digest_hex)
{
    auto const document = directory.GetDefinition(digest_hex);
    auto rebuilt = std::make_shared<System>(System::FromCanonicalEncoding(EncodingOfSystemDefinition(document)));
    auto const actual = rebuilt->ContentDigest().Hex();
    if (actual != digest_hex)
        throw ParseError("system definition " + digest_hex
            + ": the rebuilt system's content digest is " + actual
            + "; the document was altered, or its encoding no longer means what it meant when written");
    return InternSystem(rebuilt);
}

ParameterHomotopy LoadParameterHomotopy(RecordsDirectory const& directory, std::string const& digest_hex,
                                        Gamma const& gamma)
{
    auto remade = ParameterHomotopyFromDefinition(directory.GetDefinition(digest_hex), gamma);
    auto const actual = remade.ParameterizedHomotopyDigest().Hex();
    if (actual != digest_hex)
        throw ParseError("parameter homotopy definition " + digest_hex
            + ": the parameter homotopy made again from it has the digest " + actual
            + "; the document was altered, or its encoding no longer means what it meant when written");
    return remade;
}

namespace {

    template <typename ComplexT>
    std::shared_ptr<start_system::UserStartSystem> UserStartFrom(boost::json::array const& points, System const& target)
    {
        SampCont<ComplexT> decoded;
        for (auto const& p : points)
            decoded.push_back(DecodePoint<ComplexT>(p.as_array()));
        return std::make_shared<start_system::UserStartSystem>(target, decoded);
    }

} // unnamed namespace

std::shared_ptr<start_system::UserStartSystem> LoadStartPoints(RecordsDirectory const& directory, std::string const& id,
                                                    System const& target)
{
    auto const text = directory.GetDefinition(id);
    try
    {
        auto const doc = boost::json::parse(text);
        auto const& points = doc.at("points").as_array();
        if (doc.at("number_type").as_string() == "double")
            return UserStartFrom<complex_dbl>(points, target);
        return UserStartFrom<complex_mp>(points, target);
    }
    catch (std::exception const& e)
    {
        throw ParseError("definition " + id + " does not hold start points: " + e.what());
    }
}

} // namespace records
} // namespace bertini
