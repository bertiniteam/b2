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

    /// The exact rational value of a finite multiprecision number.
    mpq_rational ExactRational(real_mp const& x)
    {
        if (!mpfr_number_p(x.backend().data()))
            throw InvalidArgument("the canonical text of parameter values: a value is not a finite number, "
                                  "and has no exact value to write");
        if (mpfr_zero_p(x.backend().data()))
            return mpq_rational(0);
        mpz_int mantissa;
        auto const exponent = mpfr_get_z_2exp(mantissa.backend().data(), x.backend().data());
        mpz_int power_of_two(1);
        if (exponent >= 0)
        {
            mpz_mul_2exp(power_of_two.backend().data(), power_of_two.backend().data(), static_cast<mp_bitcnt_t>(exponent));
            return mpq_rational(mantissa * power_of_two);
        }
        mpz_mul_2exp(power_of_two.backend().data(), power_of_two.backend().data(), static_cast<mp_bitcnt_t>(-exponent));
        return mpq_rational(mantissa) / mpq_rational(power_of_two);
    }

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
        Mat<complex_mp> coefficients = slice.Coefficients();
        for (Eigen::Index r = 0; r < coefficients.rows(); ++r)
            for (Eigen::Index c = 0; c < coefficients.cols(); ++c)
                coefficients(r, c) = AtTheFewestDigitsThatHoldIt(coefficients(r, c));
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
        auto const found = std::find_if(parameters.begin(), parameters.end(),
                                        [&name](Var const& parameter) { return parameter->name() == name; });
        if (found == parameters.end())
            throw InvalidArgument("parameter values: the values give '" + name + "' a value, and the family has no "
                                  "parameter of that name");
        values.Set(*found, value);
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
        std::string name;
        if (how_named == "name")
        {
            name = cur.ReadNetstring();
            for (auto const& slice : slices)
                if (slice.HasName() && slice.Name() == name)
                    whole = &slice;
            if (!whole)
                throw InvalidArgument("parameter values: the values give the slice '" + name + "' a value, and the "
                                      "family has no slice of that name");
        }
        else if (how_named == "place")
        {
            auto const place = cur.ReadUnsigned();
            if (place >= slices.size())
                throw InvalidArgument("parameter values: the values give the slice at place " + std::to_string(place)
                                      + " a value, and the family has " + std::to_string(slices.size()) + " slices");
            whole = &slices[static_cast<std::size_t>(place)];
            if (whole->HasName())
                throw InvalidArgument("parameter values: the values give the slice at place " + std::to_string(place)
                                      + " a value by its place, and the family's slice there has the name '"
                                      + whole->Name() + "'");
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

} // namespace bertini
