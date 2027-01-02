//This file is part of Bertini 2.
//
//exact_number.hpp is free software: you can redistribute it and/or modify
//it under the terms of the GNU General Public License as published by
//the Free Software Foundation, either version 3 of the License, or
//(at your option) any later version.
//
//exact_number.hpp is distributed in the hope that it will be useful,
//but WITHOUT ANY WARRANTY; without even the implied warranty of
//MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
//GNU General Public License for more details.
//
//You should have received a copy of the GNU General Public License
//along with exact_number.hpp.  If not, see <http://www.gnu.org/licenses/>.
//
// Copyright(C) Bertini2 Development Team
//
// See <http://www.gnu.org/licenses/> for a copy of the license,
// as well as COPYING.  Bertini2 is provided with permitted
// additional terms in the b2/licenses/ directory.

/**
\file bertini2/system/exact_number.hpp

\brief A number held exactly, from which its value at any precision is made.
*/

#pragma once

#include <cstddef>
#include <memory>
#include <string>

#include <boost/serialization/access.hpp>

#include "bertini2/mpfr_complex.hpp"
#include "bertini2/mpfr_extensions.hpp"

namespace bertini {

namespace node { class Node; }

/**
\brief A number held exactly: an integer, a rational, a multiprecision literal, pi or e.

The value of an ExactNumber at a working precision is made from what it holds, so it is right to
every digit of whatever precision is asked for, and asking never changes the number:

- an integer and a rational are exact at every precision;
- pi and e are computed at the precision asked for;
- a multiprecision literal is the binary number it was given as, at the precision it arrived with,
  and that precision is the most it can give.

It is what a compiled program keeps for each constant in its functions (ExactConstant), and what a
system keeps for each parameter's value (ParameterValues, ExactParameterValue).

\code
ExactNumber third(mpq_rational(1, 3));          // exact at every precision
ExactNumber literal(complex_mp("0.37", "-1.21")); // exactly this binary number
\endcode
*/
struct ExactNumber
{
    /// \brief Which kind of number this is.
    enum class Kind : int { Integer, Rational, Complex, Pi, E };

    Kind kind = Kind::Integer;   ///< Which kind of number this is.
    mpz_int      int_value;      ///< Kind::Integer: the integer.
    mpq_rational rat_real;       ///< Kind::Rational: the real part.
    mpq_rational rat_imag;       ///< Kind::Rational: the imaginary part.
    complex_mp   float_value;    ///< Kind::Complex: the literal, at the precision it was given with.

    /// \brief Construct the integer zero.
    ExactNumber() = default;

    /// \brief Construct an integer.
    /// \param integer The integer.
    ExactNumber(mpz_int const& integer) : kind(Kind::Integer), int_value(integer) {}

    /// \brief Construct an integer.
    /// \param integer The integer.
    ExactNumber(long integer) : kind(Kind::Integer), int_value(integer) {}

    /// \brief Construct an integer.
    /// \param integer The integer.
    ExactNumber(int integer) : kind(Kind::Integer), int_value(integer) {}

    /// \brief Construct a rational number with real and imaginary parts.
    /// \param real The real part.
    /// \param imaginary The imaginary part.
    ExactNumber(mpq_rational const& real, mpq_rational const& imaginary = mpq_rational(0))
        : kind(Kind::Rational), rat_real(real), rat_imag(imaginary) {}

    /// \brief Construct from a multiprecision number: exactly the binary number it holds, kept at
    /// its own precision whatever precision new numbers are being made at.
    /// \param literal The number.
    ExactNumber(complex_mp const& literal);

    /// \brief The number pi.
    /// \return pi, computed at whatever precision it is asked for.
    static ExactNumber Pi() { ExactNumber n; n.kind = Kind::Pi; return n; }

    /// \brief The number e.
    /// \return e, computed at whatever precision it is asked for.
    static ExactNumber E() { ExactNumber n; n.kind = Kind::E; return n; }

    /// \brief The exact number a number node of the function tree holds.
    /// \param number An Integer, Rational, Complex, Pi or E node.
    /// \return The number, read from the node without evaluating it.
    /// \throws InvalidArgument if the node is not one of those: an expression is not a number.
    static ExactNumber FromNode(std::shared_ptr<const node::Node> const& number);

    /// \brief The number node of the function tree that holds this number.
    /// \return An Integer, Rational, Complex, Pi or E node.
    std::shared_ptr<node::Node> AsNode() const;

    /// Produce the number's value at the ambient working precision (ThreadPrecision), matching
    /// the corresponding number node's FreshEval exactly.  Definition + instantiations in the cpp.
    ///
    /// For an interval type the result ENCLOSES the number: an integer and a Complex literal
    /// are held exactly (a literal as stored, at its authored precision, never rounded to the
    /// working precision), and a rational, Pi and E are enclosed at the working precision.
    template<typename NumT> NumT Produce() const;

    /// Produce just the REAL value (for a slot inferred NumType::Real).  Only valid when IsReal().
    template<typename RealT> RealT ProduceReal() const;

    /// \brief The number's value as a multiprecision complex number at a stated precision.
    /// \param digits The precision, in digits.
    /// \return The value, at exactly that precision.
    complex_mp AtPrecision(unsigned digits) const;

    /// Whether this number is real-valued: Integer/Pi/E always; a Rational/Complex literal iff its
    /// imaginary part is exactly zero.  Drives NumType::Real inference for constant slots (ADR-0034).
    bool IsReal() const {
        switch (kind) {
            case Kind::Integer: case Kind::Pi: case Kind::E: return true;
            case Kind::Rational: return rat_imag == 0;
            case Kind::Complex:  return float_value.imag() == 0;
        }
        return false;
    }

    /// \brief Whether another ExactNumber holds exactly what this one does: the same kind and
    /// the same stored number.  Two Complex literals equal in value at different precisions are
    /// not the same (their values at a higher precision differ), consistent with ADR-0042.
    /// \param other The other number.
    /// \return Whether the two are identical.
    bool IsIdenticalTo(ExactNumber const& other) const;

    /// \brief An in-process hash of everything IsIdenticalTo compares.  Not stable across runs.
    /// \return The hash.
    std::size_t Hash() const;

    /// \brief The number as text that says exactly what is held: `int <n>`, `rat <real> <imaginary>`,
    /// `lit <digits> <real> <imaginary>`, `pi` or `e`.  Part of a system's canonical encoding, so
    /// it is a digest preimage and not presentation.
    /// \return The text.
    std::string CanonicalText() const;

    /// \brief Read back a number CanonicalText() wrote.
    /// \param text The text: `int <n>`, `rat <real> <imaginary>`, `lit <digits> <real> <imaginary>`, `pi` or `e`.
    /// \return The number, IsIdenticalTo the one that wrote the text.
    /// \throws ParseError if the text is not one CanonicalText() writes.
    static ExactNumber FromCanonicalText(std::string const& text);

    /**
    \brief The value, exactly, as text that a person and another program read: the real part and
    the imaginary part, each an exact decimal (`-0.375`, `12`) when it has one and otherwise a
    fraction (`1/3`), which is how Python's `fractions.Fraction` reads a string.  A multiprecision
    literal is a binary number, so it always has an exact decimal.  Pi and e are `pi` and `e`,
    with the imaginary part `0`.
    \return The real part and the imaginary part.
    \throws InvalidArgument if a literal is not a finite number.
    */
    std::pair<std::string, std::string> ExactParts() const;

    /**
    \brief The number whose value ExactParts() wrote, in the one form HaveTheSameValues calls equal to
    every number of that value: an integer for an integer value, pi and e as themselves, and a
    rational for any other value.
    \param real The real part, as ExactParts() writes one.
    \param imaginary The imaginary part.
    \return The number.
    \throws ParseError if a part is not an exact decimal or a fraction, or pi or e has an imaginary part.
    */
    static ExactNumber FromExactParts(std::string const& real, std::string const& imaginary);

    /// \brief The number as a person would read it: an integer or rational as written, a literal
    /// in decimal at the digits it holds, `pi` or `e`.  The real and imaginary parts, as two strings.
    /// \return The real part and the imaginary part.
    std::pair<std::string, std::string> DisplayParts() const;

    friend class boost::serialization::access;
    /// \cond SLP_SERIALIZATION
    template <typename Archive>
    void serialize(Archive& ar, const unsigned /*version*/) {
        int k = static_cast<int>(kind);
        ar & k;
        kind = static_cast<Kind>(k);
        ar & int_value;
        ar & rat_real;
        ar & rat_imag;
        ar & float_value;
    }
    /// \endcond
};

/// \brief The exact rational value of a finite multiprecision number.
/// \param x The number.
/// \return Its value, exactly.
/// \throws InvalidArgument if it is not a finite number.
mpq_rational ExactRational(real_mp const& x);

/// \brief A rational as exact text: an exact decimal when it has one (its denominator has no prime
/// factor but 2 and 5), else `p/q`.  Python's `fractions.Fraction` reads both.
/// \param q The rational.
/// \return The text: no exponent, no trailing zeros after the point, and no point for an integer.
std::string ExactDecimalOrFractionText(mpq_rational const& q);

/// \brief Read the text ExactDecimalOrFractionText wrote.
/// \param text An optional minus sign and digits with at most one point, or `p/q`.
/// \return The rational, exactly.
/// \throws ParseError for any other text.
mpq_rational RationalFromExactText(std::string const& text);

} // namespace bertini
