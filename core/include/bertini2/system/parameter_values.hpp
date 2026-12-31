//This file is part of Bertini 2.
//
//parameter_values.hpp is free software: you can redistribute it and/or modify
//it under the terms of the GNU General Public License as published by
//the Free Software Foundation, either version 3 of the License, or
//(at your option) any later version.
//
//parameter_values.hpp is distributed in the hope that it will be useful,
//but WITHOUT ANY WARRANTY; without even the implied warranty of
//MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
//GNU General Public License for more details.
//
//You should have received a copy of the GNU General Public License
//along with parameter_values.hpp.  If not, see <http://www.gnu.org/licenses/>.
//
// Copyright(C) Bertini2 Development Team
//
// See <http://www.gnu.org/licenses/> for a copy of the license,
// as well as COPYING.  Bertini2 is provided with permitted
// additional terms in the b2/licenses/ directory.

/**
\file bertini2/system/parameter_values.hpp

\brief Values for some or all of a system's parameters.
*/

#pragma once

#include <initializer_list>
#include <memory>
#include <utility>
#include <vector>

#include "bertini2/mpfr_complex.hpp"
#include "bertini2/common/error.hpp"
#include "bertini2/function_tree.hpp"
#include "bertini2/system/exact_number.hpp"
#include "bertini2/system/slice.hpp"
#include "bertini2/system/slice_valued_parameter.hpp"

namespace bertini {

/**
\brief Values for some or all of a system's parameters: what System::Specialize and
System::SetParameterValues take.

A parameter is a Variable that has the parameter role in a system.  This class says which number
each of several parameters is to take.  It need not name every parameter of the system it is
handed to: the ones it leaves out keep whatever they had.

Each value is an ExactNumber: an integer or a rational, exact at every precision, or a
multiprecision number, kept as the binary number it is at the precision it arrives with.

A slice parameter (SliceValuedParameter) takes a Slice in the same way.

\code
ParameterValues values;
values.Set(a, mpq_rational(1, 3)).Set(b, complex_mp("0.37", "-1.21"));
System member = family.Specialize(values);
\endcode
*/
class ParameterValues
{
public:
    using Var = std::shared_ptr<node::Variable>;  ///< Shorthand for a shared pointer to a variable node.

    /// \brief Construct with no values.
    ParameterValues() = default;

    /// \brief Construct from parameter-value pairs.
    /// \param values The pairs, as `{{a, value_of_a}, {b, value_of_b}}`.
    /// \throws InvalidArgument if a parameter is null.
    ParameterValues(std::initializer_list<std::pair<Var, ExactNumber>> values)
    {
        for (auto const& v : values)
            Set(v.first, v.second);
    }

    /// \brief Construct from pairs of a slice parameter and the slice it is given.
    /// \param slices The pairs, as `{{L, another_slice}}`.
    ParameterValues(std::initializer_list<std::pair<SliceValuedParameter, Slice>> slices)
    {
        for (auto const& s : slices)
            Set(s.first, s.second);
    }

    /**
    \brief Give a parameter a value.  A parameter given a value twice keeps the second.

    \param parameter The parameter.
    \param value Its value, held exactly.  An integer, a rational or a multiprecision number
           converts to one.
    \return This object, so calls chain.
    \throws InvalidArgument if the parameter is null.
    */
    ParameterValues& Set(Var const& parameter, ExactNumber const& value)
    {
        if (!parameter)
            throw InvalidArgument("ParameterValues::Set: the parameter is null");
        for (auto& entry : values_)
            if (entry.first == parameter)
            {
                entry.second = value;
                return *this;
            }
        values_.emplace_back(parameter, value);
        return *this;
    }

    /// \brief Whether a parameter has a value here.
    /// \param parameter The parameter.
    /// \return Whether Set was called for it.
    bool HasValue(Var const& parameter) const
    {
        for (auto const& entry : values_)
            if (entry.first == parameter)
                return true;
        return false;
    }

    /// \brief The value a parameter has here.
    /// \param parameter The parameter.
    /// \return Its value, held exactly.
    /// \throws InvalidArgument if the parameter has no value here.
    ExactNumber const& Value(Var const& parameter) const
    {
        for (auto const& entry : values_)
            if (entry.first == parameter)
                return entry.second;
        throw InvalidArgument("ParameterValues::Value: no value was given for the parameter '"
                              + (parameter ? parameter->name() : std::string("(null)")) + "'");
    }

    /**
    \brief Give a slice parameter a slice.  A parameter given one twice keeps the second.

    \param parameter The slice parameter, from the System it belongs to.
    \param slice Its value: a slice of the parameter's variables with the parameter's dimension.
           The System it is given to checks that.
    \return This object, so calls chain.
    */
    ParameterValues& Set(SliceValuedParameter const& parameter, Slice const& slice)
    {
        for (auto& entry : slices_)
            if (entry.first == parameter)
            {
                entry.second = slice;
                return *this;
            }
        slices_.emplace_back(parameter, slice);
        return *this;
    }

    /// \brief Whether a slice parameter has a value here.
    /// \param parameter The slice parameter.
    /// \return Whether Set was called for it.
    bool HasValue(SliceValuedParameter const& parameter) const
    {
        for (auto const& entry : slices_)
            if (entry.first == parameter)
                return true;
        return false;
    }

    /// \brief The slice a slice parameter has here.
    /// \param parameter The slice parameter.
    /// \return Its value.
    /// \throws InvalidArgument if the parameter has no value here.
    Slice const& Value(SliceValuedParameter const& parameter) const
    {
        for (auto const& entry : slices_)
            if (entry.first == parameter)
                return entry.second;
        throw InvalidArgument("ParameterValues::Value: no slice was given for the slice parameter"
                              + (parameter.HasName() ? " '" + parameter.Name() + "'"
                                                     : " at place " + std::to_string(parameter.Place())));
    }

    /// \brief How many parameters have a value here, slice parameters included.
    /// \return The number of distinct parameters Set was called for.
    size_t NumValues() const { return values_.size() + slices_.size(); }

    /// \brief The slice parameters and their slices, in the order they were first given.
    /// \return The pairs.
    std::vector<std::pair<SliceValuedParameter, Slice>> const& SliceEntries() const { return slices_; }

    /// \brief The parameters and their values, in the order they were first given.
    /// \return The pairs.
    std::vector<std::pair<Var, ExactNumber>> const& Entries() const { return values_; }

private:
    std::vector<std::pair<Var, ExactNumber>> values_;  ///< The parameters and their values, in the order first given.
    std::vector<std::pair<SliceValuedParameter, Slice>> slices_;  ///< The slice parameters and their slices, in the order first given.
};

/**
\brief Whether two sets of parameter values give the same parameters the same values.

Decided by comparing the values as they were given, exactly: nothing is rounded and no tolerance
is used.  An integer equals the rational and the multiprecision number of its value.  Two slices
are the same when they are slices of the same variables with the same coefficients.  The order
the values were given in plays no part.

\param a One set of values.
\param b Another.
\return Whether every parameter with a value in one has the same value in the other.
*/
bool HaveTheSameValues(ParameterValues const& a, ParameterValues const& b);

/// Parameter values for each path of a solve: entry `k` is path `k`'s.
using ParameterValuesPerPath = std::vector<ParameterValues>;

} // namespace bertini
