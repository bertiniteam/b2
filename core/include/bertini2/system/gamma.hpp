//This file is part of Bertini 2.
//
//gamma.hpp is free software: you can redistribute it and/or modify
//it under the terms of the GNU General Public License as published by
//the Free Software Foundation, either version 3 of the License, or
//(at your option) any later version.
//
//gamma.hpp is distributed in the hope that it will be useful,
//but WITHOUT ANY WARRANTY; without even the implied warranty of
//MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
//GNU General Public License for more details.
//
//You should have received a copy of the GNU General Public License
//along with gamma.hpp.  If not, see <http://www.gnu.org/licenses/>.
//
// Copyright(C) Bertini2 Development Team
//
// See <http://www.gnu.org/licenses/> for a copy of the license,
// as well as COPYING.  Bertini2 is provided with permitted
// additional terms in the b2/licenses/ directory.

/**
\file bertini2/system/gamma.hpp

\brief Provides bertini::Gamma, the choice of gamma a homotopy is built with.
*/

#pragma once

#include "bertini2/common/error.hpp"
#include "bertini2/system/exact_number.hpp"

namespace bertini {

/**
\brief The gamma a homotopy is built with: none, a random one, or a stated number.

A homotopy from a start to a target is `(1-t)*target + gamma*t*start`.  Which gamma is right
depends on what the two ends are, so a builder takes one of these and has no default:

- `Gamma::None()`: the straight segment, with no gamma anywhere in the arithmetic.  For a path
  between two members of one family, as in a parameter homotopy.
- `Gamma::Random()`: a random complex number of modulus one, the gamma trick.  For a start that
  is not a member of the target's family.
- `Gamma::Value(g)`: this number.  `Gamma::Value(1)` is `Gamma::None()`.

\code
auto homotopy = MakeStraightLineHomotopy(target, start, Gamma::Random());
\endcode
*/
class Gamma
{
public:
    /// \brief No gamma: the straight segment.
    /// \return The choice.
    static Gamma None() { return Gamma(Kind::None, ExactNumber(1)); }

    /// \brief A random gamma of modulus one, drawn where the homotopy that takes it says.
    /// \return The choice.
    static Gamma Random() { return Gamma(Kind::Random, ExactNumber(1)); }

    /**
    \brief A stated gamma.

    \param g The number.  The number 1 is no gamma at all, so `Value(1)` is `None()`.
    \return The choice.
    \throws InvalidArgument if \p g is zero, which would remove the start from the homotopy, or
            is pi or e, which no one means.
    */
    static Gamma Value(ExactNumber const& g)
    {
        if (g.kind == ExactNumber::Kind::Pi || g.kind == ExactNumber::Kind::E)
            throw InvalidArgument("Gamma::Value: gamma is an integer, a rational or a multiprecision number");
        if (IsTheNumber(g, 0))
            throw InvalidArgument("Gamma::Value: gamma is zero, which would remove the start system from the homotopy");
        if (IsTheNumber(g, 1))
            return None();
        return Gamma(Kind::Stated, g);
    }

    /// \brief Whether there is no gamma.
    /// \return Whether this is `None()`, or `Value(1)`.
    bool IsNone() const { return kind_ == Kind::None; }

    /// \brief Whether gamma is to be drawn.
    /// \return Whether this is `Random()`.
    bool IsRandom() const { return kind_ == Kind::Random; }

    /// \brief Whether gamma is a stated number other than 1.
    /// \return Whether this came from `Value(g)` with g not 1.
    bool IsStated() const { return kind_ == Kind::Stated; }

    /// \brief The stated number.
    /// \return The number given to `Value`.
    /// \throws InvalidOperation unless `IsStated()`.
    ExactNumber const& StatedValue() const
    {
        if (!IsStated())
            throw InvalidOperation("Gamma::StatedValue: this gamma is not a stated number");
        return value_;
    }

private:
    enum class Kind { None, Random, Stated };

    Gamma(Kind kind, ExactNumber value) : kind_(kind), value_(std::move(value)) {}

    /// Whether an exact number is this small integer, however it is held.
    static bool IsTheNumber(ExactNumber const& g, int n)
    {
        switch (g.kind)
        {
            case ExactNumber::Kind::Integer:  return g.int_value == n;
            case ExactNumber::Kind::Rational: return g.rat_real == n && g.rat_imag == 0;
            case ExactNumber::Kind::Complex:  return g.float_value.real() == n && g.float_value.imag() == 0;
            default:                          return false;
        }
    }

    Kind kind_;          ///< which of the three choices this is
    ExactNumber value_;  ///< the stated number, when there is one
};

} // namespace bertini
