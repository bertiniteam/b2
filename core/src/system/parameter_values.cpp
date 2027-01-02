//This file is part of Bertini 2.
//
//parameter_values.cpp is free software: you can redistribute it and/or modify
//it under the terms of the GNU General Public License as published by
//the Free Software Foundation, either version 3 of the License, or
//(at your option) any later version.
//
//parameter_values.cpp is distributed in the hope that it will be useful,
//but WITHOUT ANY WARRANTY; without even the implied warranty of
//MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
//GNU General Public License for more details.
//
//You should have received a copy of the GNU General Public License
//along with parameter_values.cpp.  If not, see <http://www.gnu.org/licenses/>.
//
// Copyright(C) Bertini2 Development Team
//
// See <http://www.gnu.org/licenses/> for a copy of the license,
// as well as COPYING.  Bertini2 is provided with permitted
// additional terms in the b2/licenses/ directory.

/**
\file parameter_values.cpp

\brief The canonical text of parameter values (`b2valenc/1`), its digest, and its reader.
*/

#include "bertini2/system/parameter_values.hpp"
#include "bertini2/system/system.hpp"

#include "canonical_text_parts.hpp"

#include <boost/json.hpp>

#include <algorithm>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

namespace bertini {

namespace {

    using canonical_text::EmitName;
    using canonical_text::EmitComplexMatrix;
    using canonical_text::EmitVariableGroup;

    /// The one number of the kinds `int`, `rat`, `pi` and `e` that HaveTheSameValues calls equal to
    /// this one: an integer for an integer value, a rational for any other value, pi and e as they are.
    ExactNumber RepresentativeOfTheValue(ExactNumber const& number)
    {
        using K = ExactNumber::Kind;
        mpq_rational real, imaginary;
        switch (number.kind)
        {
            case K::Pi:
            case K::E:
            case K::Integer:
                return number;
            case K::Rational:
                real = number.rat_real;
                imaginary = number.rat_imag;
                break;
            case K::Complex:
                real = ExactRational(number.float_value.real());
                imaginary = ExactRational(number.float_value.imag());
                break;
        }
        if (imaginary == 0 && boost::multiprecision::denominator(real) == 1)
            return ExactNumber(mpz_int(boost::multiprecision::numerator(real)));
        return ExactNumber(real, imaginary);
    }

    /// A multiprecision number at the fewest digits that hold its value exactly.  It is exact at
    /// its own precision and stays exact at every higher one, so the fewest is found by halving.
    complex_mp AtTheFewestDigitsThatHoldIt(complex_mp const& z)
    {
        if (!mpfr_number_p(z.real().backend().data()) || !mpfr_number_p(z.imag().backend().data()))
            throw InvalidArgument("the canonical text of parameter values: a coefficient of a slice is not a finite "
                                  "number, and has no exact value to write");
        unsigned too_few = 0;
        unsigned enough = std::max(1u, static_cast<unsigned>(z.precision()));
        while (enough - too_few > 1)
        {
            unsigned const middle = too_few + (enough - too_few) / 2;
            if (complex_mp(z, middle) == z)
                enough = middle;
            else
                too_few = middle;
        }
        return complex_mp(z, enough);
    }

    /// How a slice-valued parameter is named in the text: by name, or without one by its place,
    /// then whether it is the whole slice or some rows of it.  Two handles have the same words
    /// exactly when they are == .
    std::string WordsForTheSliceParameter(SliceValuedParameter const& parameter)
    {
        std::ostringstream out;
        if (parameter.HasName())
        {
            out << "name ";
            EmitName(out, parameter.Name());
        }
        else
            out << "place " << parameter.Place();
        if (parameter.IsPart())
        {
            out << " rows " << parameter.PartRows().size();
            for (auto const row : parameter.PartRows())
                out << ' ' << row;
        }
        else
            out << " whole";
        return out.str();
    }

    /// The slice of \p family a text names by name, or by place when it has no name.
    SliceValuedParameter const& WholeSliceOfTheFamily(std::vector<SliceValuedParameter> const& slices,
                                                      std::string const* name, std::size_t const* place)
    {
        if (name)
        {
            for (auto const& slice : slices)
                if (slice.HasName() && slice.Name() == *name)
                    return slice;
            throw InvalidArgument("parameter values: the values give the slice '" + *name + "' a value, and the "
                                  "family has no slice of that name");
        }
        if (*place >= slices.size())
            throw InvalidArgument("parameter values: the values give the slice at place " + std::to_string(*place)
                                  + " a value, and the family has " + std::to_string(slices.size()) + " slices");
        auto const& whole = slices[*place];
        if (whole.HasName())
            throw InvalidArgument("parameter values: the values give the slice at place " + std::to_string(*place)
                                  + " a value by its place, and the family's slice there has the name '"
                                  + whole.Name() + "'");
        return whole;
    }

    /// The parameter symbol of \p family with this name.
    ParameterValues::Var const& ParameterOfTheFamily(VariableGroup const& parameters, std::string const& name)
    {
        auto const found = std::find_if(parameters.begin(), parameters.end(),
                                        [&name](ParameterValues::Var const& parameter) { return parameter->name() == name; });
        if (found == parameters.end())
            throw InvalidArgument("parameter values: the values give '" + name + "' a value, and the family has no "
                                  "parameter of that name");
        return *found;
    }

    /// A slice's coefficient matrix with each entry at the fewest digits that hold it exactly: the
    /// matrix the canonical text writes.
    Mat<complex_mp> AtTheFewestDigits(Mat<complex_mp> coefficients)
    {
        for (Eigen::Index r = 0; r < coefficients.rows(); ++r)
            for (Eigen::Index c = 0; c < coefficients.cols(); ++c)
                coefficients(r, c) = AtTheFewestDigitsThatHoldIt(coefficients(r, c));
        return coefficients;
    }

    /// A binary number that \p text says exactly, at the fewest digits that hold it.
    complex_mp ExactBinaryNumber(std::string const& real_text, std::string const& imaginary_text)
    {
        auto const real = RationalFromExactText(real_text);
        auto const imaginary = RationalFromExactText(imaginary_text);
        unsigned digits = 2;
        for (auto const* part : {&real, &imaginary})
        {
            mpz_int const denominator = boost::multiprecision::denominator(*part);
            if ((denominator & (denominator - 1)) != 0)
                throw ParseError("parameter values: a coefficient of a slice is a binary number, whose denominator "
                                 "is a power of 2, and '" + part->str() + "' is not");
            mpz_int const numerator = boost::multiprecision::numerator(*part);
            digits = std::max(digits, static_cast<unsigned>(mpz_sizeinbase(numerator.backend().data(), 2)) + 1);
        }
        real_mp real_part, imaginary_part;
        real_part.precision(digits);
        imaginary_part.precision(digits);
        mpfr_set_q(real_part.backend().data(), real.backend().data(), MPFR_RNDN);
        mpfr_set_q(imaginary_part.backend().data(), imaginary.backend().data(), MPFR_RNDN);
        complex_mp z;
        z.precision(digits);
        z.real(real_part);
        z.imag(imaginary_part);
        return AtTheFewestDigitsThatHoldIt(z);
    }

    /// A string member of a JSON object, or a ParseError that names it.
    std::string StringMember(boost::json::object const& json, char const* name)
    {
        auto const* member = json.if_contains(name);
        if (!member || !member->is_string())
            throw ParseError(std::string("parameter values: the JSON has no string `") + name + "`");
        return std::string(member->get_string());
    }

    /// The pair `[real, imaginary]` of strings, or a ParseError.
    std::pair<std::string, std::string> PairOfStrings(boost::json::value const& json)
    {
        if (!json.is_array() || json.get_array().size() != 2 || !json.get_array()[0].is_string()
            || !json.get_array()[1].is_string())
            throw ParseError("parameter values: a number is the pair [real, imaginary] of two strings");
        return {std::string(json.get_array()[0].get_string()), std::string(json.get_array()[1].get_string())};
    }

} // anonymous namespace


std::string ParameterValues::CanonicalEncodingText() const
{
    std::vector<std::pair<std::string, std::string>> symbol_lines;
    symbol_lines.reserve(values_.size());
    for (auto const& entry : values_)
    {
        std::ostringstream name;
        EmitName(name, entry.first->name());
        symbol_lines.emplace_back(entry.first->name(), name.str() + ' ' + RepresentativeOfTheValue(entry.second).CanonicalText());
    }
    std::sort(symbol_lines.begin(), symbol_lines.end());

    std::vector<std::pair<std::string, std::string>> slice_lines;
    slice_lines.reserve(slices_.size());
    for (auto const& entry : slices_)
    {
        Slice const& slice = entry.second;
        auto const coefficients = AtTheFewestDigits(slice.Coefficients());
        std::ostringstream line;
        auto const key = WordsForTheSliceParameter(entry.first);
        line << key << " variables ";
        EmitVariableGroup(line, slice.Variables());
        line << " homogeneous " << (slice.IsHomogeneous() ? 1 : 0) << " coefficients ";
        EmitComplexMatrix(line, coefficients);
        slice_lines.emplace_back(key, line.str());
    }
    std::sort(slice_lines.begin(), slice_lines.end());

    std::ostringstream out;
    out << ParameterValuesEncodingVersion << '\n';
    out << "symbols " << symbol_lines.size() << '\n';
    for (auto const& line : symbol_lines)
        out << line.second << '\n';
    out << "slices " << slice_lines.size() << '\n';
    for (auto const& line : slice_lines)
        out << line.second << '\n';
    return out.str();
}


detail::Digest256 ParameterValues::ContentDigest() const
{
    return detail::Sha256(CanonicalEncodingText());
}


ParameterValues ParameterValues::FromCanonicalEncoding(std::string const& text, System const& family)
{
    node::DecodingCursor cur(text);
    cur.Expect("b2valenc/");
    auto const version = "b2valenc/" + std::to_string(cur.ReadUnsigned());
    if (version != ParameterValuesEncodingVersion)
        throw ParseError("parameter values: version " + version + " is not readable by this build, which reads "
                         + ParameterValuesEncodingVersion);
    cur.Expect('\n');

    ParameterValues values;

    cur.Expect("symbols ");
    auto const num_symbols = cur.ReadUnsigned();
    cur.Expect('\n');
    auto const& parameters = family.Parameters();
    for (unsigned long long ii = 0; ii < num_symbols; ++ii)
    {
        auto const name = cur.ReadNetstring();
        cur.Expect(' ');
        auto const value = canonical_text::ReadExactNumber(cur);
        cur.Expect('\n');
        values.Set(ParameterOfTheFamily(parameters, name), value);
    }

    cur.Expect("slices ");
    auto const num_slices = cur.ReadUnsigned();
    cur.Expect('\n');
    auto const slices = family.Slices();
    for (unsigned long long ii = 0; ii < num_slices; ++ii)
    {
        auto const how_named = cur.ReadWord();
        cur.Expect(' ');
        SliceValuedParameter const* whole = nullptr;
        if (how_named == "name")
        {
            auto const name = cur.ReadNetstring();
            whole = &WholeSliceOfTheFamily(slices, &name, nullptr);
        }
        else if (how_named == "place")
        {
            auto const place = static_cast<std::size_t>(cur.ReadUnsigned());
            whole = &WholeSliceOfTheFamily(slices, nullptr, &place);
        }
        else
            cur.Fail("a slice-valued parameter is named by `name` or `place`");

        cur.Expect(' ');
        SliceValuedParameter parameter = *whole;
        auto const extent = cur.ReadWord();
        if (extent == "rows")
        {
            cur.Expect(' ');
            auto const num_rows = cur.ReadUnsigned();
            std::vector<unsigned> rows;
            for (unsigned long long jj = 0; jj < num_rows; ++jj)
            {
                cur.Expect(' ');
                rows.push_back(static_cast<unsigned>(cur.ReadUnsigned()));
            }
            parameter = whole->Rows(rows);
        }
        else if (extent != "whole")
            cur.Fail("a slice-valued parameter is followed by `whole` or `rows`");

        cur.Expect(" variables ");
        auto const variables = canonical_text::ReadVariableGroup(cur);
        cur.Expect(" homogeneous ");
        auto const homogeneous = cur.ReadUnsigned();
        cur.Expect(" coefficients ");
        auto const coefficients = canonical_text::ReadComplexMatrix(cur);
        cur.Expect('\n');
        if (static_cast<std::size_t>(coefficients.cols()) != variables.size() + 1)
            cur.Fail("a slice's coefficient matrix has one column for each of its variables and one more");
        values.Set(parameter, Slice::FromCoefficients(variables, coefficients, homogeneous == 1));
    }

    if (!cur.AtEnd())
        cur.Fail("trailing bytes after the parameter values");
    return values;
}


boost::json::object ParameterValues::AsJson() const
{
    // the order of the canonical text: symbols by name, slices by the words that name them
    std::vector<std::pair<std::string, ExactNumber const*>> symbols;
    for (auto const& entry : values_)
        symbols.emplace_back(entry.first->name(), &entry.second);
    std::sort(symbols.begin(), symbols.end(), [](auto const& a, auto const& b){ return a.first < b.first; });
    boost::json::object symbols_json;
    for (auto const& [name, value] : symbols)
    {
        auto const parts = RepresentativeOfTheValue(*value).ExactParts();
        symbols_json[name] = boost::json::array{boost::json::value(parts.first), boost::json::value(parts.second)};
    }

    std::vector<std::pair<std::string, std::pair<SliceValuedParameter, Slice> const*>> slices;
    for (auto const& entry : slices_)
        slices.emplace_back(WordsForTheSliceParameter(entry.first), &entry);
    std::sort(slices.begin(), slices.end(), [](auto const& a, auto const& b){ return a.first < b.first; });
    boost::json::array slices_json;
    for (auto const& [words, entry] : slices)
    {
        auto const& parameter = entry->first;
        auto const& slice = entry->second;
        boost::json::object one;
        if (parameter.HasName())
            one["name"] = parameter.Name();
        else
            one["place"] = static_cast<std::uint64_t>(parameter.Place());
        if (parameter.IsPart())
        {
            boost::json::array rows;
            for (auto const row : parameter.PartRows())
                rows.emplace_back(static_cast<std::uint64_t>(row));
            one["rows"] = std::move(rows);
        }
        boost::json::array variables;
        for (auto const& variable : slice.Variables())
            variables.emplace_back(variable->name());
        one["variables"] = std::move(variables);
        one["is_homogeneous"] = slice.IsHomogeneous();
        auto const coefficients = slice.Coefficients();
        boost::json::array matrix;
        for (Eigen::Index r = 0; r < coefficients.rows(); ++r)
        {
            boost::json::array row;
            for (Eigen::Index c = 0; c < coefficients.cols(); ++c)
                row.push_back(boost::json::array{
                    boost::json::value(ExactDecimalOrFractionText(ExactRational(coefficients(r, c).real()))),
                    boost::json::value(ExactDecimalOrFractionText(ExactRational(coefficients(r, c).imag())))});
            matrix.push_back(std::move(row));
        }
        one["coefficients"] = std::move(matrix);
        slices_json.push_back(std::move(one));
    }

    return boost::json::object{{"symbols", std::move(symbols_json)}, {"slices", std::move(slices_json)}};
}


ParameterValues ParameterValues::FromJson(boost::json::object const& json, System const& family)
{
    auto const* symbols = json.if_contains("symbols");
    auto const* slices = json.if_contains("slices");
    if (!symbols || !symbols->is_object() || !slices || !slices->is_array())
        throw ParseError("parameter values: the JSON has an object `symbols` and a list `slices`");

    ParameterValues values;
    auto const& parameters = family.Parameters();
    for (auto const& [name, value] : symbols->get_object())
    {
        auto const parts = PairOfStrings(value);
        values.Set(ParameterOfTheFamily(parameters, std::string(name)), ExactNumber::FromExactParts(parts.first, parts.second));
    }

    auto const slices_of_the_family = family.Slices();
    for (auto const& entry : slices->get_array())
    {
        if (!entry.is_object())
            throw ParseError("parameter values: each entry of `slices` is an object");
        auto const& one = entry.get_object();
        SliceValuedParameter const* whole = nullptr;
        if (one.contains("name"))
        {
            auto const name = StringMember(one, "name");
            whole = &WholeSliceOfTheFamily(slices_of_the_family, &name, nullptr);
        }
        else if (auto const* place = one.if_contains("place"); place && place->is_number())
        {
            auto const at = place->to_number<std::size_t>();
            whole = &WholeSliceOfTheFamily(slices_of_the_family, nullptr, &at);
        }
        else
            throw ParseError("parameter values: a slice-valued parameter has a `name` or a `place`");
        SliceValuedParameter parameter = *whole;
        if (auto const* rows = one.if_contains("rows"))
        {
            if (!rows->is_array())
                throw ParseError("parameter values: a slice's `rows` is a list of row indices");
            std::vector<unsigned> which;
            for (auto const& row : rows->get_array())
                which.push_back(row.to_number<unsigned>());
            parameter = whole->Rows(which);
        }

        auto const* variables_json = one.if_contains("variables");
        auto const* is_homogeneous = one.if_contains("is_homogeneous");
        auto const* coefficients_json = one.if_contains("coefficients");
        if (!variables_json || !variables_json->is_array() || !is_homogeneous || !is_homogeneous->is_bool()
            || !coefficients_json || !coefficients_json->is_array())
            throw ParseError("parameter values: a slice has `variables`, `is_homogeneous` and `coefficients`");
        VariableGroup variables;
        for (auto const& name : variables_json->get_array())
        {
            if (!name.is_string())
                throw ParseError("parameter values: a slice's variables are named by strings");
            variables.push_back(node::Variable::Make(std::string(name.get_string())));
        }
        auto const& rows_json = coefficients_json->get_array();
        Mat<complex_mp> coefficients(static_cast<Eigen::Index>(rows_json.size()),
                                     static_cast<Eigen::Index>(variables.size() + 1));
        for (std::size_t r = 0; r < rows_json.size(); ++r)
        {
            if (!rows_json[r].is_array() || rows_json[r].get_array().size() != variables.size() + 1)
                throw ParseError("parameter values: a slice's coefficient matrix has one column for each of its "
                                 "variables and one more");
            for (std::size_t c = 0; c <= variables.size(); ++c)
            {
                auto const parts = PairOfStrings(rows_json[r].get_array()[c]);
                coefficients(static_cast<Eigen::Index>(r), static_cast<Eigen::Index>(c)) =
                    ExactBinaryNumber(parts.first, parts.second);
            }
        }
        values.Set(parameter, Slice::FromCoefficients(variables, coefficients, is_homogeneous->get_bool()));
    }
    return values;
}

} // namespace bertini
