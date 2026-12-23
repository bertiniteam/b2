//This file is part of Bertini 2.
//
//bertini2/common/numerical_error.hpp is free software: you can redistribute it and/or modify
//it under the terms of the GNU General Public License as published by
//the Free Software Foundation, either version 3 of the License, or
//(at your option) any later version.
//
//bertini2/common/numerical_error.hpp is distributed in the hope that it will be useful,
//but WITHOUT ANY WARRANTY; without even the implied warranty of
//MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
//GNU General Public License for more details.
//
//You should have received a copy of the GNU General Public License
//along with bertini2/common/numerical_error.hpp.  If not, see <http://www.gnu.org/licenses/>.
//
// Copyright(C) Bertini2 Development Team
//
// See <http://www.gnu.org/licenses/> for a copy of the license,
// as well as COPYING.  Bertini2 is provided with permitted
// additional terms in the b2/licenses/ directory.

/**
\file bertini2/common/numerical_error.hpp

\brief Tells an error in one path's arithmetic from every other error (ADR-0088).
*/

#ifndef BERTINI2_COMMON_NUMERICAL_ERROR_HPP
#define BERTINI2_COMMON_NUMERICAL_ERROR_HPP

#pragma once

#include <exception>
#include <stdexcept>
#include <string>

#include <boost/math/policies/error_handling.hpp>

#include "bertini2/common/error.hpp"

namespace bertini {

/**
\brief Whether an exception says that arithmetic went wrong: an overflow, an underflow, a division
by zero, an argument outside a function's domain, or a result that could not be evaluated or rounded.

Such an error belongs to the numbers it happened to, so in a solve it fails one path.  Every other
exception is about the program, and ends the solve; so do the other types in common/error.hpp.

\param e The exception.
\return True for bertini::NumericalError and for the arithmetic exceptions of the standard library, Boost.Math and Boost.Multiprecision.
*/
inline bool IsNumericalError(std::exception const& e)
{
    return dynamic_cast<NumericalError const*>(&e)
        || dynamic_cast<std::overflow_error const*>(&e)
        || dynamic_cast<std::underflow_error const*>(&e)
        || dynamic_cast<std::range_error const*>(&e)
        || dynamic_cast<std::domain_error const*>(&e)
        || dynamic_cast<boost::math::evaluation_error const*>(&e)
        || dynamic_cast<boost::math::rounding_error const*>(&e);
}

/**
\brief The message of a stored exception.
\param error The exception; must not be null.
\return Its what(), or a stand-in for something thrown that is not a std::exception.
*/
inline std::string ErrorMessage(std::exception_ptr const& error)
{
    try { std::rethrow_exception(error); }
    catch (std::exception const& e) { return e.what(); }
    catch (...) { return "an error of unknown type"; }
}

} // namespace bertini

#endif // include guard
