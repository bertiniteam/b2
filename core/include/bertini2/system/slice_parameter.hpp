//This file is part of Bertini 2.
//
//slice_parameter.hpp is free software: you can redistribute it and/or modify
//it under the terms of the GNU General Public License as published by
//the Free Software Foundation, either version 3 of the License, or
//(at your option) any later version.
//
//slice_parameter.hpp is distributed in the hope that it will be useful,
//but WITHOUT ANY WARRANTY; without even the implied warranty of
//MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
//GNU General Public License for more details.
//
//You should have received a copy of the GNU General Public License
//along with slice_parameter.hpp.  If not, see <http://www.gnu.org/licenses/>.
//
// Copyright(C) Bertini2 Development Team
//
// See <http://www.gnu.org/licenses/> for a copy of the license,
// as well as COPYING.  Bertini2 is provided with permitted
// additional terms in the b2/licenses/ directory.

/**
\file bertini2/system/slice_parameter.hpp

\brief Provides bertini::SliceParameter, a parameter of a System whose values are slices.
*/

#pragma once

#include <cstddef>
#include <ostream>
#include <string>
#include <utility>

#include "bertini2/function_tree.hpp"

namespace bertini {

/**
\brief A parameter of a System whose values are slices.

A slice added to a System as a parameter (`System::AddSliceAsParameter`) is one.  It stands to a
`Slice` as a parameter symbol stands to a number: it says which parameter, and a `Slice` is a
value of it.  A System hands these out (`System::SliceParameters`, `System::SliceParameterNamed`);
`ParameterValues` is keyed by them.

**Which parameter it is.**  One that has a name is that name, in whatever System: the family, a
member, the homotopy built from them.  One without a name is its place among the System's slice
parameters, so after two Systems are combined it is taken again from the result.

\code
sliced.AddSliceAsParameter(witness_slice, "L");
auto L = sliced.SliceParameterNamed("L");
auto elsewhere = sliced.Specialize(ParameterValues{{L, another_slice}});
\endcode
*/
class SliceParameter
{
public:
    /**
    \brief Construct the handle to a slice parameter.  A System does this; a caller asks a System.

    \param name The parameter's name, empty when it has none.
    \param place Its place among the System's slice parameters, counted from 0.
    \param dimension The number of linear forms a value has.
    \param variables The variables a value is a slice of.
    */
    SliceParameter(std::string name, std::size_t place, unsigned dimension, VariableGroup variables)
        : name_(std::move(name)), place_(place), dimension_(dimension), variables_(std::move(variables))
    {}

    /// \brief The parameter's name.
    /// \return The name, empty when it has none.
    std::string const& Name() const { return name_; }

    /// \brief Whether the parameter has a name.
    /// \return Whether the name is not empty.
    bool HasName() const { return !name_.empty(); }

    /// \brief The parameter's place among its System's slice parameters.
    /// \return The place, counted from 0.
    std::size_t Place() const { return place_; }

    /// \brief The number of linear forms a value of this parameter has.
    /// \return The dimension.
    unsigned Dimension() const { return dimension_; }

    /// \brief The variables a value of this parameter is a slice of.
    /// \return The variables, in the System's order.
    VariableGroup const& Variables() const { return variables_; }

    /// \brief The number of variables a value of this parameter is a slice of.
    /// \return The count.
    unsigned NumVariables() const { return static_cast<unsigned>(variables_.size()); }

    /// \brief Whether two handles are the same parameter: the same name when either has one,
    /// and otherwise the same place.
    /// \param other The other handle.
    /// \return Whether they are the same parameter.
    bool operator==(SliceParameter const& other) const
    {
        if (HasName() || other.HasName())
            return name_ == other.name_;
        return place_ == other.place_;
    }

    /// \brief Whether two handles are different parameters.
    /// \param other The other handle.
    /// \return The negation of `==`.
    bool operator!=(SliceParameter const& other) const { return !(*this == other); }

private:
    std::string name_;        ///< the name, empty when it has none
    std::size_t place_;       ///< the place among the System's slice parameters
    unsigned dimension_;      ///< the number of linear forms a value has
    VariableGroup variables_; ///< the variables a value is a slice of
};

/// \brief Print a slice parameter as `<slice parameter L: 2 linear forms in x, y, z>`.
/// \param out The stream.
/// \param parameter The parameter.
/// \return The stream.
inline std::ostream& operator<<(std::ostream& out, SliceParameter const& parameter)
{
    out << "<slice parameter";
    if (parameter.HasName())
        out << ' ' << parameter.Name();
    out << ": " << parameter.Dimension() << " linear form" << (parameter.Dimension() == 1 ? "" : "s") << " in ";
    bool first = true;
    for (auto const& v : parameter.Variables())
    {
        if (!first)
            out << ", ";
        out << v->name();
        first = false;
    }
    return out << '>';
}

} // namespace bertini
