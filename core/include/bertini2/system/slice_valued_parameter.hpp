//This file is part of Bertini 2.
//
//slice_valued_parameter.hpp is free software: you can redistribute it and/or modify
//it under the terms of the GNU General Public License as published by
//the Free Software Foundation, either version 3 of the License, or
//(at your option) any later version.
//
//slice_valued_parameter.hpp is distributed in the hope that it will be useful,
//but WITHOUT ANY WARRANTY; without even the implied warranty of
//MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
//GNU General Public License for more details.
//
//You should have received a copy of the GNU General Public License
//along with slice_valued_parameter.hpp.  If not, see <http://www.gnu.org/licenses/>.
//
// Copyright(C) Bertini2 Development Team
//
// See <http://www.gnu.org/licenses/> for a copy of the license,
// as well as COPYING.  Bertini2 is provided with permitted
// additional terms in the b2/licenses/ directory.

/**
\file bertini2/system/slice_valued_parameter.hpp

\brief Provides bertini::SliceValuedParameter, a parameter of a System whose values are slices.
*/

#pragma once

#include <cstddef>
#include <ostream>
#include <string>
#include <utility>

#include "bertini2/function_tree.hpp"

namespace bertini {

/**
\brief A parameter of a System whose values are slices: the place in the System where a slice goes.

Every slice of a System is one (`System::AddSlice`, `System::AddSliceOfDimension`).  It stands to a
`Slice` as a `Variable` with the parameter role stands to a number: it has no coefficients in it,
it says which slice of the System is meant, and a `Slice` is a value of it.  A System hands these
out (`System::Slices`, `System::SliceNamed`); `ParameterValues` is keyed by them.

**Which one it is.**  One that has a name is that name, in whatever System: the family, a member,
the homotopy built from them.  One without a name is its place among the System's slices, so
after two Systems are combined it is taken again from the result.

\code
sliced.AddSlice(witness_slice, "L");
auto L = sliced.SliceNamed("L");
auto elsewhere = sliced.Specialize(ParameterValues{{L, another_slice}});
\endcode
*/
class SliceValuedParameter
{
public:
    /**
    \brief Construct the handle to a slice of a System.  A System does this; a caller asks a System.

    \param name The slice's name in the System, empty when it has none.
    \param place Its place among the System's slices, counted from 0.
    \param dimension The number of linear forms a value has.
    \param variables The variables a value is a slice of.
    */
    SliceValuedParameter(std::string name, std::size_t place, unsigned dimension, VariableGroup variables)
        : name_(std::move(name)), place_(place), dimension_(dimension), variables_(std::move(variables))
    {}

    /// \brief The name of the slice in its System.
    /// \return The name, empty when it has none.
    std::string const& Name() const { return name_; }

    /// \brief Whether the slice has a name in its System.
    /// \return Whether the name is not empty.
    bool HasName() const { return !name_.empty(); }

    /// \brief The place of the slice among its System's slices.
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

    /// \brief Whether two handles are the same slice of a System: the same name when either has
    /// one, and otherwise the same place.  It does not compare coefficients, which a handle has
    /// none of; two `Slice`s are compared for those.
    /// \param other The other handle.
    /// \return Whether they are the same parameter.
    bool operator==(SliceValuedParameter const& other) const
    {
        if (HasName() || other.HasName())
            return name_ == other.name_;
        return place_ == other.place_;
    }

    /// \brief Whether two handles are different slices of a System.
    /// \param other The other handle.
    /// \return The negation of `==`.
    bool operator!=(SliceValuedParameter const& other) const { return !(*this == other); }

private:
    std::string name_;        ///< the name, empty when it has none
    std::size_t place_;       ///< the place among the System's slices
    unsigned dimension_;      ///< the number of linear forms a value has
    VariableGroup variables_; ///< the variables a value is a slice of
};

/// \brief Print a slice-valued parameter as `<slice-valued parameter L: 2 linear forms in x, y, z>`.
/// \param out The stream.
/// \param parameter The parameter.
/// \return The stream.
inline std::ostream& operator<<(std::ostream& out, SliceValuedParameter const& parameter)
{
    out << "<slice-valued parameter";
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
