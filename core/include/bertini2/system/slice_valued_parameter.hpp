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
#include <vector>

#include "bertini2/common/error.hpp"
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

**Some of its linear forms.**  `L.Rows({1})` stands for the listed linear forms of the slice, in
that order, and takes a `Slice` of that many forms: the way to give one linear form of a slice
another value and leave the rest.

\code
sliced.AddSlice(witness_slice, "L");
auto L = sliced.SliceNamed("L");
auto elsewhere = sliced.Specialize(ParameterValues{{L, another_slice}});
auto one_form_replaced = sliced.Specialize(ParameterValues{{L.Rows({1}), another_linear}});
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

    /// \brief The number of linear forms a value given to this handle has: all of the slice's, or
    /// for a handle to some rows, that many.
    /// \return The dimension.
    unsigned Dimension() const { return is_part_ ? static_cast<unsigned>(rows_.size()) : dimension_; }

    /**
    \brief A handle to some of the slice's linear forms.

    \param rows Which linear forms, counted from 0, in the order their values will be given.
    \return The handle.  It takes a `Slice` of `rows.size()` linear forms.
    \throws InvalidArgument if no row is listed, a row is listed twice, or a row is not one of
            the slice's.
    \throws InvalidOperation if this handle is itself to some rows.
    */
    SliceValuedParameter Rows(std::vector<unsigned> const& rows) const
    {
        if (is_part_)
            throw InvalidOperation("SliceValuedParameter::Rows: this handle is already to some rows of a slice; "
                                   "take the rows from the handle to the whole slice");
        if (rows.empty())
            throw InvalidArgument("SliceValuedParameter::Rows: no row was listed");
        for (size_t ii = 0; ii < rows.size(); ++ii)
        {
            if (rows[ii] >= dimension_)
                throw InvalidArgument("SliceValuedParameter::Rows: row " + std::to_string(rows[ii])
                                      + " is not one of the slice's " + std::to_string(dimension_) + " linear forms");
            for (size_t jj = 0; jj < ii; ++jj)
                if (rows[jj] == rows[ii])
                    throw InvalidArgument("SliceValuedParameter::Rows: row " + std::to_string(rows[ii]) + " is listed twice");
        }
        SliceValuedParameter part(*this);
        part.is_part_ = true;
        part.rows_ = rows;
        return part;
    }

    /// \brief Whether this handle is to some rows of a slice, not the whole slice.
    /// \return Whether it came from `Rows`.
    bool IsPart() const { return is_part_; }

    /// \brief The rows a handle to some rows stands for.
    /// \return The rows, in the order their values are given; empty for a handle to a whole slice.
    std::vector<unsigned> const& PartRows() const { return rows_; }

    /// \brief The handle to the whole slice.
    /// \return This handle, or for a handle to some rows, the one it was taken from.
    SliceValuedParameter Whole() const
    {
        SliceValuedParameter whole(*this);
        whole.is_part_ = false;
        whole.rows_.clear();
        return whole;
    }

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
        if (is_part_ != other.is_part_ || rows_ != other.rows_)
            return false;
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
    unsigned dimension_;      ///< the number of linear forms the whole slice has
    VariableGroup variables_; ///< the variables a value is a slice of
    bool is_part_ = false;    ///< whether this handle is to some rows only
    std::vector<unsigned> rows_;  ///< those rows, for a handle to some rows
};

/// \brief Print a slice-valued parameter as `<slice-valued parameter L: 2 linear forms in x, y, z>`,
/// and a handle to some rows as `<rows 1 of slice-valued parameter L: 1 linear form in x, y, z>`.
/// \param out The stream.
/// \param parameter The parameter.
/// \return The stream.
inline std::ostream& operator<<(std::ostream& out, SliceValuedParameter const& parameter)
{
    out << '<';
    if (parameter.IsPart())
    {
        out << (parameter.PartRows().size() == 1 ? "row " : "rows ");
        for (std::size_t ii = 0; ii < parameter.PartRows().size(); ++ii)
            out << (ii ? ", " : "") << parameter.PartRows()[ii];
        out << " of ";
    }
    out << "slice-valued parameter";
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
