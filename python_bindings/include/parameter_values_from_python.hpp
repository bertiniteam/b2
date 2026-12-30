//This file is part of Bertini 2.
//
//python_bindings/include/parameter_values_from_python.hpp is free software: you can redistribute it and/or modify
//it under the terms of the GNU General Public License as published by
//the Free Software Foundation, either version 3 of the License, or
//(at your option) any later version.
//
//python_bindings/include/parameter_values_from_python.hpp is distributed in the hope that it will be useful,
//but WITHOUT ANY WARRANTY; without even the implied warranty of
//MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
//GNU General Public License for more details.
//
//You should have received a copy of the GNU General Public License
//along with python_bindings/include/parameter_values_from_python.hpp.  If not, see <http://www.gnu.org/licenses/>.
//
// Copyright(C) Bertini2 Development Team
//
// See <http://www.gnu.org/licenses/> for a copy of the license,
// as well as COPYING.  Bertini2 is provided with permitted
// additional terms in the b2/licenses/ directory.

/**
\file python_bindings/include/parameter_values_from_python.hpp

\brief Parameter values between Python and C++: from the four lists the Python layer builds, and
back as a dict keyed by the parameters.
*/

#pragma once

#include <boost/python.hpp>
#include <boost/python/stl_iterator.hpp>

#include <bertini2/system/parameter_values.hpp>
#include <bertini2/system/slice.hpp>
#include <bertini2/system/slice_valued_parameter.hpp>
#include <bertini2/system/exact_number.hpp>

namespace bertini {
namespace python {

/// \brief Parameter values from four Python lists: the parameter symbols and the value each is to
/// take, and the slice parameters and the slice each is to take.
/// \param parameters A list of Variables.
/// \param values A list of number nodes (Integer, Rational, Complex, Pi or E), one per parameter.
/// \param slice_parameters A list of SliceValuedParameters.
/// \param slices A list of Slices, one per slice parameter.
/// \return The values, as System::Specialize and System::SetParameterValues take them.
/// \throws InvalidArgument if a pair of lists differ in length.
inline ParameterValues ParameterValuesFromLists(boost::python::list const& parameters, boost::python::list const& values,
                                                boost::python::list const& slice_parameters, boost::python::list const& slices)
{
    std::vector<SliceValuedParameter> const the_slice_parameters{
        boost::python::stl_input_iterator<SliceValuedParameter>(slice_parameters),
        boost::python::stl_input_iterator<SliceValuedParameter>() };
    std::vector<Slice> const the_slices{
        boost::python::stl_input_iterator<Slice>(slices),
        boost::python::stl_input_iterator<Slice>() };
    if (the_slice_parameters.size() != the_slices.size())
        throw InvalidArgument("parameter values: " + std::to_string(the_slice_parameters.size()) + " slice parameters and "
                              + std::to_string(the_slices.size()) + " slices");
    std::vector<std::shared_ptr<node::Variable>> const the_parameters{
        boost::python::stl_input_iterator<std::shared_ptr<node::Variable>>(parameters),
        boost::python::stl_input_iterator<std::shared_ptr<node::Variable>>() };
    std::vector<std::shared_ptr<node::Node>> const the_values{
        boost::python::stl_input_iterator<std::shared_ptr<node::Node>>(values),
        boost::python::stl_input_iterator<std::shared_ptr<node::Node>>() };
    if (the_parameters.size() != the_values.size())
        throw InvalidArgument("parameter values: " + std::to_string(the_parameters.size()) + " parameters and "
                              + std::to_string(the_values.size()) + " values");
    ParameterValues result;
    for (size_t ii = 0; ii < the_parameters.size(); ++ii)
        result.Set(the_parameters[ii], ExactNumber::FromNode(the_values[ii]));
    for (size_t ii = 0; ii < the_slice_parameters.size(); ++ii)
        result.Set(the_slice_parameters[ii], the_slices[ii]);
    return result;
}

/// \brief Parameter values as a Python dict: each parameter symbol to its value as a number node,
/// then each slice parameter to its Slice, in the order they were set.
/// \param values The values.
/// \return The dict.
inline boost::python::dict ParameterValuesAsDict(ParameterValues const& values)
{
    boost::python::dict as_a_dict;
    for (auto const& entry : values.Entries())
        as_a_dict[entry.first] = entry.second.AsNode();
    for (auto const& entry : values.SliceEntries())
        as_a_dict[entry.first] = entry.second;
    return as_a_dict;
}

}} // namespaces
