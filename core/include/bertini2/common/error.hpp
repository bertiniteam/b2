//This file is part of Bertini 2.
//
//bertini2/common/error.hpp is free software: you can redistribute it and/or modify
//it under the terms of the GNU General Public License as published by
//the Free Software Foundation, either version 3 of the License, or
//(at your option) any later version.
//
//bertini2/common/error.hpp is distributed in the hope that it will be useful,
//but WITHOUT ANY WARRANTY; without even the implied warranty of
//MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
//GNU General Public License for more details.
//
//You should have received a copy of the GNU General Public License
//along with bertini2/common/error.hpp.  If not, see <http://www.gnu.org/licenses/>.
//
// Copyright(C) Bertini2 Development Team
//
// See <http://www.gnu.org/licenses/> for a copy of the license,
// as well as COPYING.  Bertini2 is provided with permitted
// additional terms in the b2/licenses/ directory.


/**
\file bertini2/common/error.hpp

\brief The exceptions b2 throws, one type for each thing the person who sees it can do about it (ADR-0089).
*/

#ifndef BERTINI2_COMMON_ERROR_HPP
#define BERTINI2_COMMON_ERROR_HPP

#pragma once

#include <stdexcept>

namespace bertini {

/**
\brief The base of every exception type of b2's own.

Thrown itself only for what fits no type below, such as an error relayed from another MPI rank.
An index outside its range is a std::out_of_range, as everywhere in C++.
*/
struct Error : public std::runtime_error
{
    using std::runtime_error::runtime_error;
};

/// \brief An argument cannot be right: a point of the wrong size, a negative tolerance.  Pass a different one.
struct InvalidArgument : public Error
{
    using Error::Error;
};

/// \brief The arguments are fine, but this object does not allow this call in the state it is in:
/// patching a system that is not homogenized, or homogenizing it twice.  Do something else to the
/// object first, or use another.
struct InvalidOperation : public Error
{
    using Error::Error;
};

/// \brief The mathematics does not fit: a system that is not square, not polynomial, under-determined or
/// rank-deficient, given to an algorithm that needs it otherwise.  Use a different system or method.
struct UnsuitableSystem : public Error
{
    using Error::Error;
};

/// \brief Text or a file does not say what it should: an input file, JSON, a record.  Fix the text.
struct ParseError : public Error
{
    using Error::Error;
};

/// \brief A sensible request that b2 cannot do yet.
struct NotSupported : public Error
{
    using Error::Error;
};

/// \brief A bug in b2: something that no input should be able to cause.  Please report it.
struct InternalError : public Error
{
    using Error::Error;
};

/// \brief The computation failed on these numbers.  In a solve it fails its path only (ADR-0088).
struct NumericalError : public Error
{
    using Error::Error;
};

} // namespace bertini

#endif // include guard
