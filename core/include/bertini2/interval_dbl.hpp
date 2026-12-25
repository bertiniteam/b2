//This file is part of Bertini 2.
//
//interval_dbl.hpp is free software: you can redistribute it and/or modify
//it under the terms of the GNU General Public License as published by
//the Free Software Foundation, either version 3 of the License, or
//(at your option) any later version.
//
//interval_dbl.hpp is distributed in the hope that it will be useful,
//but WITHOUT ANY WARRANTY; without even the implied warranty of
//MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
//GNU General Public License for more details.
//
//You should have received a copy of the GNU General Public License
//along with interval_dbl.hpp.  If not, see <http://www.gnu.org/licenses/>.
//
// Copyright(C) Bertini2 Development Team
//
// See <http://www.gnu.org/licenses/> for a copy of the license,
// as well as COPYING.  Bertini2 is provided with permitted
// additional terms in the b2/licenses/ directory.

/**
\file interval_dbl.hpp

\brief The double precision interval types, `real_iv_dbl` and `complex_iv_dbl`: thin wrappers over
FLINT's double intervals (`di_t`, `flint/double_interval.h`).  ADR-0075.

A `real_iv_dbl` is a closed interval with double endpoints.  A `complex_iv_dbl` is a rectangle:
one such interval for the real part and one for the imaginary part.

**Whose arithmetic this is.**  The sum, difference, product, quotient and square of real intervals
are FLINT's (`di_fast_add`, `di_fast_sub`, `di_fast_mul`, `di_fast_div`, `di_fast_sqr`), and so is
every conversion to and from a multiprecision interval (`arb_get_di`, `arb_set_di`).  FLINT
computes each endpoint in the processor's ordinary round-to-nearest mode and then moves it outward
by a few units in the last place (`_di_below`, `_di_above`), which is valid whether or not the
operation was exact.  The rounding mode of the processor is never changed, and no compiler flag is
needed.  The price is width: a result is a few units in the last place wider at each end than the
tightest interval, even when the operands are exact.

What is ours: the complex rectangle, by the textbook formulas, every step of which is one of the
real operations above; the comparisons and set queries, which read endpoints and round nothing;
the square root, which is the processor's correctly rounded square root of each endpoint moved
outward by FLINT's `_di_below` and `_di_above`; and the identities with the point zero.

**The point zero is exact.**  A sum with the point zero is the other operand; a product of the
point zero with a finite interval, a quotient of it by an interval clear of zero, its square and
its square root are the point zero.  Those are identities, not computations, so nothing is
rounded and nothing is moved outward (FLINT, which moves every result outward, would return an
interval a subnormal wide around zero).  This is what keeps a real box real: the imaginary part
of a product of rectangles on the real axis is `x * 0 + 0 * y`, exactly zero, so a system with
real coefficients evaluated over real intervals has enclosures on the real axis, and a root can
be certified real.

**Enclosure.**  Every result contains the exact result of the operation applied to every point of
its operands.  An interval with an infinite endpoint is how a result that could not be bounded is
reported (a quotient by an interval holding zero, an overflow): it proves nothing, and the queries
treat it that way.  An endpoint is never NaN: FLINT turns one into the infinity on its side.

**Polynomial and rational arithmetic only.**  There is no exponential, logarithm, sine or other
transcendental function here, and no power with an exponent that is not an integer: the C
library's are not guaranteed to round in any direction, and FLINT offers none for `di_t`.  A
system that uses one is evaluated over the multiprecision intervals (`interval_mp.hpp`).

**Precision** is that of a double, 16 digits, and cannot be changed.

**Construction from other types is explicit.**  A double is held exactly.  An integer is held
exactly when a double can hold it and enclosed otherwise.  A rational, a multiprecision number and
a multiprecision interval are enclosed, rounding outward.  Nothing converts an interval back to a
point: take `mid`, and know that it is a choice (and, unlike the multiprecision midpoint, a
rounded one: a point of the interval near its middle).

**No ordering.**  As for the multiprecision intervals: no `<`, `>`, `<=` or `>=`; `==` means
certainly equal (both the same single point), and `!=` its negation.
*/

#ifndef BERTINI_INTERVAL_DBL_HPP
#define BERTINI_INTERVAL_DBL_HPP

#pragma once

// interval_mp.hpp includes GMP and MPFR before FLINT's headers, as FLINT's conversions need, and
// brings the multiprecision interval types this header converts to and from.
#include "bertini2/interval_mp.hpp"

#include <flint/double_interval.h>

// See interval_mp.hpp: flint.h defines `__attribute__` away on a compiler without `__GNUC__`, and
// Boost needs it afterwards.
#ifdef __attribute__
# undef __attribute__
#endif

#include <cmath>
#include <limits>
#include <ostream>
#include <stdexcept>
#include <string>
#include <type_traits>

#include "bertini2/mpfr_complex.hpp"
#include "bertini2/num_traits.hpp"
#include "bertini2/common/error.hpp"
#include "bertini2/eigen_extensions.hpp"

namespace bertini {

class real_iv_dbl;
class complex_iv_dbl;

namespace interval_detail {

    /// \brief The working bits FLINT is given when a double interval passes through a ball: more than a double's 53, so the pass rounds nothing of a double.
    constexpr slong double_interval_pass_bits = 64;

    /// \brief Whether an integer is one a double holds exactly: no larger in size than 2^53.
    template <typename I>
    bool FitsADouble(I n)
    {
        constexpr unsigned long long two_to_53 = 9007199254740992ULL;
        if (std::numeric_limits<I>::digits <= 53)
            return true;
        if constexpr (std::is_signed<I>::value)
        {
            const long long v = static_cast<long long>(n);
            return v >= -static_cast<long long>(two_to_53) && v <= static_cast<long long>(two_to_53);
        }
        else
            return static_cast<unsigned long long>(n) <= two_to_53;
    }

    /// \brief Whether the interval is the single point zero (of either sign).
    inline bool IsPointZero(di_t const& x) { return x.a == 0.0 && x.b == 0.0; }

    /// \brief Whether both ends are finite.
    inline bool BothEndsFinite(di_t const& x) { return std::isfinite(x.a) && std::isfinite(x.b); }

    /// \brief The single point zero.
    inline di_t PointZero()
    {
        di_t zero;
        zero.a = 0.0;
        zero.b = 0.0;
        return zero;
    }

    /// \brief A sum: FLINT's, except that a sum with the point zero is the other operand, exactly.
    inline di_t Sum(di_t const& x, di_t const& y)
    {
        if (IsPointZero(x)) return y;
        if (IsPointZero(y)) return x;
        return di_fast_add(x, y);
    }

    /// \brief A difference: FLINT's, except that `x - 0` is `x` and `0 - y` is `-y`, exactly.
    inline di_t Difference(di_t const& x, di_t const& y)
    {
        if (IsPointZero(y)) return x;
        if (IsPointZero(x)) return di_neg(y);
        return di_fast_sub(x, y);
    }

    /// \brief A product: FLINT's, except that the point zero times a finite interval is the point zero, exactly.
    inline di_t Product(di_t const& x, di_t const& y)
    {
        if ((IsPointZero(x) && BothEndsFinite(y)) || (IsPointZero(y) && BothEndsFinite(x)))
            return PointZero();
        return di_fast_mul(x, y);
    }

    /// \brief A quotient: FLINT's, except that the point zero over an interval clear of zero is the point zero, exactly.
    inline di_t Quotient(di_t const& x, di_t const& y)
    {
        if (IsPointZero(x) && (y.a > 0.0 || y.b < 0.0))
            return PointZero();
        return di_fast_div(x, y);
    }

    /// \brief A square: FLINT's, except that the square of the point zero is the point zero, exactly.
    inline di_t SquareOf(di_t const& x)
    {
        if (IsPointZero(x)) return PointZero();
        return di_fast_sqr(x);
    }

    /// \brief The whole real line: the interval that proves nothing.
    inline di_t EverythingDi()
    {
        di_t everything;
        everything.a = -std::numeric_limits<double>::infinity();
        everything.b = std::numeric_limits<double>::infinity();
        return everything;
    }

} // namespace interval_detail


/**
\brief A closed real interval with double endpoints, over FLINT's `di_t`.

See the file documentation for whose arithmetic it is and what it encloses.
*/
class real_iv_dbl
{
public:
    /// \brief The single point zero.
    real_iv_dbl() { value_.a = 0.0; value_.b = 0.0; }

    /// \brief A double, exactly.  A NaN becomes the whole real line.
    /// \param x the number.
    explicit real_iv_dbl(double x)
    {
        if (x != x)
            value_ = interval_detail::EverythingDi();
        else
        {
            value_.a = x;
            value_.b = x;
        }
    }

    /// \brief An integer: exactly when a double holds it, and enclosed otherwise.
    /// \param n the integer.
    template <typename I, typename std::enable_if<std::is_integral<I>::value && !std::is_same<I, bool>::value, int>::type = 0>
    explicit real_iv_dbl(I n)
    {
        const double nearest = static_cast<double>(n);
        if (interval_detail::FitsADouble(n))
        {
            value_.a = nearest;
            value_.b = nearest;
        }
        else
        {
            // the conversion gave one of the two doubles beside n; FLINT's outward step covers either
            value_.a = _di_below(nearest);
            value_.b = _di_above(nearest);
        }
    }

    /// \brief The interval from `lower` to `upper`, both held exactly.
    /// \param lower the lower endpoint.
    /// \param upper the upper endpoint.
    /// \throws InvalidArgument if `lower` is greater than `upper` or either is NaN.
    real_iv_dbl(double lower, double upper)
    {
        if (!(lower <= upper))
            throw InvalidArgument("real_iv_dbl: the lower endpoint " + std::to_string(lower)
                                     + " is not at most the upper endpoint " + std::to_string(upper) + ".");
        value_.a = lower;
        value_.b = upper;
    }

    /// \brief An interval containing a multiprecision interval, the endpoints rounded outward to doubles (FLINT's `arb_get_di`).
    /// \param x the multiprecision interval.
    explicit real_iv_dbl(real_iv_mp const& x) : value_(arb_get_di(x.arb())) {}

    /// \brief An interval containing a multiprecision number, rounded outward.
    /// \param x the number.
    explicit real_iv_dbl(real_mp const& x) : real_iv_dbl(real_iv_mp(x)) {}

    /// \brief An interval containing a rational, rounded outward.
    /// \param q the rational.
    explicit real_iv_dbl(mpq_rational const& q) : real_iv_dbl(real_iv_mp(q, 20)) {}

    /// \brief FLINT's interval, for the operations in this file.
    /// \return the endpoints.
    di_t const& di() const { return value_; }

    /// \brief Make an interval of FLINT's, taken as it is.
    /// \param value an interval FLINT returned.
    /// \return the interval.
    static real_iv_dbl FromDi(di_t value)
    {
        real_iv_dbl result;
        result.value_ = value;
        return result;
    }

    /// \brief The precision in digits: a double's, always.
    /// \return 16.
    unsigned precision() const { return DoublePrecision(); }

    /// \brief Add an interval to this one.
    /// \param other the interval to add.
    /// \return this interval.
    real_iv_dbl& operator+=(real_iv_dbl const& other) { value_ = interval_detail::Sum(value_, other.value_); return *this; }
    /// \brief Subtract an interval from this one.
    /// \param other the interval to subtract.
    /// \return this interval.
    real_iv_dbl& operator-=(real_iv_dbl const& other) { value_ = interval_detail::Difference(value_, other.value_); return *this; }
    /// \brief Multiply this interval by another.
    /// \param other the interval to multiply by.
    /// \return this interval.
    real_iv_dbl& operator*=(real_iv_dbl const& other) { value_ = interval_detail::Product(value_, other.value_); return *this; }
    /// \brief Divide this interval by another.  A divisor that holds zero gives the whole real line.
    /// \param other the interval to divide by.
    /// \return this interval.
    real_iv_dbl& operator/=(real_iv_dbl const& other) { value_ = interval_detail::Quotient(value_, other.value_); return *this; }

private:
    di_t value_;  ///< The endpoints: a at most b, neither NaN.
};


/**
\brief A complex rectangle: a `real_iv_dbl` for the real part and one for the imaginary part.

See the file documentation.  The product and the quotient are the textbook formulas on the parts,
which enclose, and are wider than the tightest rectangle when a part appears twice.
*/
class complex_iv_dbl
{
public:
    /// \brief The single point zero.
    complex_iv_dbl() = default;

    /// \brief A real double, exactly.
    /// \param x the number.
    explicit complex_iv_dbl(double x) : re_(x) {}

    /// \brief A complex double, exactly.
    /// \param z the number.
    explicit complex_iv_dbl(complex_dbl const& z) : re_(z.real()), im_(z.imag()) {}

    /// \brief An integer: exactly when a double holds it, and enclosed otherwise.
    /// \param n the integer.
    template <typename I, typename std::enable_if<std::is_integral<I>::value && !std::is_same<I, bool>::value, int>::type = 0>
    explicit complex_iv_dbl(I n) : re_(n) {}

    /// \brief A real interval, with imaginary part exactly zero.
    /// \param re the real part.
    explicit complex_iv_dbl(real_iv_dbl const& re) : re_(re) {}

    /// \brief The rectangle with the given parts.
    /// \param re the real part.
    /// \param im the imaginary part.
    complex_iv_dbl(real_iv_dbl const& re, real_iv_dbl const& im) : re_(re), im_(im) {}

    /// \brief A rectangle containing a multiprecision box, each part rounded outward to doubles.
    /// \param z the multiprecision box.
    explicit complex_iv_dbl(complex_iv_mp const& z)
        : re_(real_iv_dbl::FromDi(arb_get_di(acb_realref(z.acb())))), im_(real_iv_dbl::FromDi(arb_get_di(acb_imagref(z.acb())))) {}

    /// \brief A rectangle containing a multiprecision number, rounded outward.
    /// \param z the number.
    explicit complex_iv_dbl(complex_mp const& z) : complex_iv_dbl(complex_iv_mp(z)) {}

    /// \brief A rectangle containing a rational, rounded outward.
    /// \param q the rational.
    explicit complex_iv_dbl(mpq_rational const& q) : re_(q) {}

    /// \brief The real part.
    /// \return the interval of the real part.
    real_iv_dbl const& real() const { return re_; }
    /// \brief The imaginary part.
    /// \return the interval of the imaginary part.
    real_iv_dbl const& imag() const { return im_; }

    /// \brief The precision in digits: a double's, always.
    /// \return 16.
    unsigned precision() const { return DoublePrecision(); }

    /// \brief Add a rectangle to this one.
    /// \param other the rectangle to add.
    /// \return this rectangle.
    complex_iv_dbl& operator+=(complex_iv_dbl const& other);
    /// \brief Subtract a rectangle from this one.
    /// \param other the rectangle to subtract.
    /// \return this rectangle.
    complex_iv_dbl& operator-=(complex_iv_dbl const& other);
    /// \brief Multiply this rectangle by another.
    /// \param other the rectangle to multiply by.
    /// \return this rectangle.
    complex_iv_dbl& operator*=(complex_iv_dbl const& other);
    /// \brief Divide this rectangle by another.  A divisor that holds zero gives the whole plane.
    /// \param other the rectangle to divide by.
    /// \return this rectangle.
    complex_iv_dbl& operator/=(complex_iv_dbl const& other);

private:
    real_iv_dbl re_;  ///< The real part.
    real_iv_dbl im_;  ///< The imaginary part.
};


// ---- precision: a double's, and fixed ----

/// \brief The precision of a double interval, in digits.
/// \return 16.
inline unsigned Precision(real_iv_dbl const&) { return DoublePrecision(); }
/// \brief The precision of a double rectangle, in digits.
/// \return 16.
inline unsigned Precision(complex_iv_dbl const&) { return DoublePrecision(); }

/// \brief Asked to set the precision of a double interval: accepted only for the precision it has.
/// \param digits the precision asked for.
/// \throws InvalidArgument if `digits` is not a double's 16.
inline void Precision(real_iv_dbl const&, unsigned digits)
{
    if (digits != DoublePrecision())
        throw InvalidArgument("a real_iv_dbl has the precision of a double, " + std::to_string(DoublePrecision())
                              + " digits, and cannot be given " + std::to_string(digits) + ".");
}
/// \brief Asked to set the precision of a double rectangle: accepted only for the precision it has.
/// \param digits the precision asked for.
/// \throws InvalidArgument if `digits` is not a double's 16.
inline void Precision(complex_iv_dbl const&, unsigned digits)
{
    if (digits != DoublePrecision())
        throw InvalidArgument("a complex_iv_dbl has the precision of a double, " + std::to_string(DoublePrecision())
                              + " digits, and cannot be given " + std::to_string(digits) + ".");
}

/// \brief Asked to set the working precision of a double interval: accepted only for the precision it has.
/// \param x the interval.
/// \param digits the precision asked for.
/// \throws InvalidArgument if `digits` is not a double's 16.
inline void WorkingPrecision(real_iv_dbl const& x, unsigned digits) { Precision(x, digits); }
/// \brief Asked to set the working precision of a double rectangle: accepted only for the precision it has.
/// \param x the rectangle.
/// \param digits the precision asked for.
/// \throws InvalidArgument if `digits` is not a double's 16.
inline void WorkingPrecision(complex_iv_dbl const& x, unsigned digits) { Precision(x, digits); }
/// \brief A copy of a double interval at a precision: the interval itself.
/// \throws InvalidArgument if `digits` is not a double's 16.
inline real_iv_dbl AtPrecision(real_iv_dbl const& x, unsigned digits) { Precision(x, digits); return x; }
/// \brief A copy of a double rectangle at a precision: the rectangle itself.
/// \throws InvalidArgument if `digits` is not a double's 16.
inline complex_iv_dbl AtPrecision(complex_iv_dbl const& x, unsigned digits) { Precision(x, digits); return x; }


// ---- in-place arithmetic: `out` may be an operand ----

/// \brief `out = a + b`.
inline void AddInPlace(real_iv_dbl& out, real_iv_dbl const& a, real_iv_dbl const& b) { out = real_iv_dbl::FromDi(interval_detail::Sum(a.di(), b.di())); }
/// \brief `out = a - b`.
inline void SubtractInPlace(real_iv_dbl& out, real_iv_dbl const& a, real_iv_dbl const& b) { out = real_iv_dbl::FromDi(interval_detail::Difference(a.di(), b.di())); }
/// \brief `out = a * b`.
inline void MultiplyInPlace(real_iv_dbl& out, real_iv_dbl const& a, real_iv_dbl const& b) { out = real_iv_dbl::FromDi(interval_detail::Product(a.di(), b.di())); }
/// \brief `out = a / b`.  A divisor that holds zero gives the whole real line.
inline void DivideInPlace(real_iv_dbl& out, real_iv_dbl const& a, real_iv_dbl const& b) { out = real_iv_dbl::FromDi(interval_detail::Quotient(a.di(), b.di())); }
/// \brief `out = -a`, exactly.
inline void NegateInPlace(real_iv_dbl& out, real_iv_dbl const& a) { out = real_iv_dbl::FromDi(di_neg(a.di())); }

/// \brief Sum of two intervals.
inline real_iv_dbl operator+(real_iv_dbl const& a, real_iv_dbl const& b) { return real_iv_dbl::FromDi(interval_detail::Sum(a.di(), b.di())); }
/// \brief Difference of two intervals.
inline real_iv_dbl operator-(real_iv_dbl const& a, real_iv_dbl const& b) { return real_iv_dbl::FromDi(interval_detail::Difference(a.di(), b.di())); }
/// \brief Product of two intervals.
inline real_iv_dbl operator*(real_iv_dbl const& a, real_iv_dbl const& b) { return real_iv_dbl::FromDi(interval_detail::Product(a.di(), b.di())); }
/// \brief Quotient of two intervals.  A divisor that holds zero gives the whole real line.
inline real_iv_dbl operator/(real_iv_dbl const& a, real_iv_dbl const& b) { return real_iv_dbl::FromDi(interval_detail::Quotient(a.di(), b.di())); }
/// \brief The negative of an interval, exactly.
inline real_iv_dbl operator-(real_iv_dbl const& a) { return real_iv_dbl::FromDi(di_neg(a.di())); }

/// \brief The squares of the points of an interval (FLINT's `di_fast_sqr`): never below zero, and tighter than `x * x`.
/// \param x the interval.
/// \return an interval containing every square.
inline real_iv_dbl sqr(real_iv_dbl const& x) { return real_iv_dbl::FromDi(interval_detail::SquareOf(x.di())); }


/// \brief Sum of two rectangles.
inline complex_iv_dbl operator+(complex_iv_dbl const& a, complex_iv_dbl const& b) { return complex_iv_dbl(a.real() + b.real(), a.imag() + b.imag()); }
/// \brief Difference of two rectangles.
inline complex_iv_dbl operator-(complex_iv_dbl const& a, complex_iv_dbl const& b) { return complex_iv_dbl(a.real() - b.real(), a.imag() - b.imag()); }
/// \brief Product of two rectangles: `(a + bi)(c + di) = (ac - bd) + (ad + bc)i`, each step an interval operation.
inline complex_iv_dbl operator*(complex_iv_dbl const& a, complex_iv_dbl const& b)
{
    return complex_iv_dbl(a.real() * b.real() - a.imag() * b.imag(),
                          a.real() * b.imag() + a.imag() * b.real());
}
/// \brief The negative of a rectangle, exactly.
inline complex_iv_dbl operator-(complex_iv_dbl const& a) { return complex_iv_dbl(-a.real(), -a.imag()); }

/// \brief Sum of a rectangle and a real interval.
inline complex_iv_dbl operator+(complex_iv_dbl const& a, real_iv_dbl const& b) { return complex_iv_dbl(a.real() + b, a.imag()); }
/// \brief Sum of a real interval and a rectangle.
inline complex_iv_dbl operator+(real_iv_dbl const& a, complex_iv_dbl const& b) { return complex_iv_dbl(a + b.real(), b.imag()); }
/// \brief Difference of a rectangle and a real interval.
inline complex_iv_dbl operator-(complex_iv_dbl const& a, real_iv_dbl const& b) { return complex_iv_dbl(a.real() - b, a.imag()); }
/// \brief Difference of a real interval and a rectangle.
inline complex_iv_dbl operator-(real_iv_dbl const& a, complex_iv_dbl const& b) { return complex_iv_dbl(a - b.real(), -b.imag()); }
/// \brief Product of a rectangle and a real interval.
inline complex_iv_dbl operator*(complex_iv_dbl const& a, real_iv_dbl const& b) { return complex_iv_dbl(a.real() * b, a.imag() * b); }
/// \brief Product of a real interval and a rectangle.
inline complex_iv_dbl operator*(real_iv_dbl const& a, complex_iv_dbl const& b) { return complex_iv_dbl(a * b.real(), a * b.imag()); }
/// \brief Quotient of a rectangle by a real interval.  A divisor that holds zero gives the whole plane.
inline complex_iv_dbl operator/(complex_iv_dbl const& a, real_iv_dbl const& b) { return complex_iv_dbl(a.real() / b, a.imag() / b); }

/**
\brief Quotient of two rectangles: `(a + bi)/(c + di) = ((ac + bd) + (bc - ad)i) / (c^2 + d^2)`.

Each step is an interval operation, so the result contains the quotient of every pair of points.
A divisor that holds zero has `c^2 + d^2` reaching zero, and the result is the whole plane.

\param a the dividend.
\param b the divisor.
\return a rectangle containing every quotient.
*/
inline complex_iv_dbl operator/(complex_iv_dbl const& a, complex_iv_dbl const& b)
{
    const real_iv_dbl denominator = sqr(b.real()) + sqr(b.imag());
    return complex_iv_dbl((a.real() * b.real() + a.imag() * b.imag()) / denominator,
                          (a.imag() * b.real() - a.real() * b.imag()) / denominator);
}
/// \brief Quotient of a real interval by a rectangle.
inline complex_iv_dbl operator/(real_iv_dbl const& a, complex_iv_dbl const& b) { return complex_iv_dbl(a) / b; }

inline complex_iv_dbl& complex_iv_dbl::operator+=(complex_iv_dbl const& other) { *this = *this + other; return *this; }
inline complex_iv_dbl& complex_iv_dbl::operator-=(complex_iv_dbl const& other) { *this = *this - other; return *this; }
inline complex_iv_dbl& complex_iv_dbl::operator*=(complex_iv_dbl const& other) { *this = *this * other; return *this; }
inline complex_iv_dbl& complex_iv_dbl::operator/=(complex_iv_dbl const& other) { *this = *this / other; return *this; }

/// \brief `out = a + b`.
inline void AddInPlace(complex_iv_dbl& out, complex_iv_dbl const& a, complex_iv_dbl const& b) { out = a + b; }
/// \brief `out = a - b`.
inline void SubtractInPlace(complex_iv_dbl& out, complex_iv_dbl const& a, complex_iv_dbl const& b) { out = a - b; }
/// \brief `out = a * b`.
inline void MultiplyInPlace(complex_iv_dbl& out, complex_iv_dbl const& a, complex_iv_dbl const& b) { out = a * b; }
/// \brief `out = a / b`.
inline void DivideInPlace(complex_iv_dbl& out, complex_iv_dbl const& a, complex_iv_dbl const& b) { out = a / b; }
/// \brief `out = -a`, exactly.
inline void NegateInPlace(complex_iv_dbl& out, complex_iv_dbl const& a) { out = -a; }

/// \brief `out = a + b`, a rectangle and a real interval.
inline void AddInPlace(complex_iv_dbl& out, complex_iv_dbl const& a, real_iv_dbl const& b) { out = a + b; }
/// \brief `out = a + b`, a real interval and a rectangle.
inline void AddInPlace(complex_iv_dbl& out, real_iv_dbl const& a, complex_iv_dbl const& b) { out = a + b; }
/// \brief `out = a - b`, a rectangle and a real interval.
inline void SubtractInPlace(complex_iv_dbl& out, complex_iv_dbl const& a, real_iv_dbl const& b) { out = a - b; }
/// \brief `out = a - b`, a real interval and a rectangle.
inline void SubtractInPlace(complex_iv_dbl& out, real_iv_dbl const& a, complex_iv_dbl const& b) { out = a - b; }
/// \brief `out = a * b`, a rectangle and a real interval.
inline void MultiplyInPlace(complex_iv_dbl& out, complex_iv_dbl const& a, real_iv_dbl const& b) { out = a * b; }
/// \brief `out = a * b`, a real interval and a rectangle.
inline void MultiplyInPlace(complex_iv_dbl& out, real_iv_dbl const& a, complex_iv_dbl const& b) { out = a * b; }
/// \brief `out = a / b`, a rectangle by a real interval.
inline void DivideInPlace(complex_iv_dbl& out, complex_iv_dbl const& a, real_iv_dbl const& b) { out = a / b; }
/// \brief `out = a / b`, a real interval by a rectangle.
inline void DivideInPlace(complex_iv_dbl& out, real_iv_dbl const& a, complex_iv_dbl const& b) { out = a / b; }


// ---- the functions there are: square root, modulus and integer powers ----

/**
\brief The square roots of the points of an interval.

Each endpoint's square root is computed by the processor, which rounds a square root correctly
(IEEE 754), and is then moved outward by FLINT's `_di_below` and `_di_above`, whose contract is a
bound for any real number that rounds to the double given.  The lower end is not below zero.

\param x the interval.
\return an interval containing every square root; the whole real line if `x` reaches below zero.
*/
inline real_iv_dbl sqrt(real_iv_dbl const& x)
{
    if (x.di().a < 0.0)
        return real_iv_dbl::FromDi(interval_detail::EverythingDi());
    if (interval_detail::IsPointZero(x.di()))
        return x;                       // the root of zero is zero, exactly
    di_t result;
    result.a = std::max(0.0, _di_below(std::sqrt(x.di().a)));
    result.b = _di_above(std::sqrt(x.di().b));
    return real_iv_dbl::FromDi(result);
}

/// \brief The absolute values of the points of an interval.  Reads endpoints; rounds nothing.
/// \param x the interval.
/// \return the interval of absolute values.
inline real_iv_dbl abs(real_iv_dbl const& x)
{
    const di_t v = x.di();
    if (v.a >= 0.0)
        return x;
    if (v.b <= 0.0)
        return real_iv_dbl::FromDi(di_neg(v));
    di_t result;
    result.a = 0.0;
    result.b = std::max(-v.a, v.b);
    return real_iv_dbl::FromDi(result);
}

/**
\brief The moduli of the points of a rectangle: the square root of the sum of the squares of the parts.

The sum of two squares is not below zero, so the lower end of the enclosure of that sum is raised
to zero where FLINT's outward step took it just below.

\param z the rectangle.
\return an interval containing every modulus.
*/
inline real_iv_dbl abs(complex_iv_dbl const& z)
{
    di_t sum_of_squares = interval_detail::Sum(interval_detail::SquareOf(z.real().di()), interval_detail::SquareOf(z.imag().di()));
    if (sum_of_squares.a < 0.0)
        sum_of_squares.a = 0.0;
    return sqrt(real_iv_dbl::FromDi(sum_of_squares));
}

/// \brief The real part of a rectangle.
inline real_iv_dbl real(complex_iv_dbl const& z) { return z.real(); }
/// \brief The imaginary part of a rectangle.
inline real_iv_dbl imag(complex_iv_dbl const& z) { return z.imag(); }
/// \brief The complex conjugates of the points of a rectangle, exactly.
inline complex_iv_dbl conj(complex_iv_dbl const& z) { return complex_iv_dbl(z.real(), -z.imag()); }

namespace interval_detail {

    /// \brief The square of a real interval: FLINT's, which is never below zero.
    inline real_iv_dbl Square(real_iv_dbl const& x) { return sqr(x); }
    /// \brief The square of a rectangle: the product with itself.
    inline complex_iv_dbl Square(complex_iv_dbl const& z) { return z * z; }

    /// \brief An integer power by repeated squaring, every step an interval product.
    template <typename IntervalT>
    IntervalT IntegerPower(IntervalT const& x, long long n)
    {
        const bool reciprocal = n < 0;
        unsigned long long exponent = reciprocal ? 0ULL - static_cast<unsigned long long>(n) : static_cast<unsigned long long>(n);
        IntervalT result(1);
        bool result_is_one = true;       // the first factor is taken as it is: a product with one would widen it
        IntervalT base = x;
        while (exponent != 0)
        {
            if (exponent & 1ULL)
            {
                result = result_is_one ? base : result * base;
                result_is_one = false;
            }
            exponent >>= 1;
            if (exponent != 0)
                base = Square(base);
        }
        return reciprocal ? IntervalT(1) / result : result;
    }

} // namespace interval_detail

/**
\brief An integer power of an interval, by repeated squaring.

An even power of a real number is not below zero, so the lower end of an even power is raised to
zero where the enclosure reached below it.

\param x the interval.
\param n the exponent.
\return an interval containing every power; for a negative power of an interval holding zero, one that is not finite.
*/
template <typename I, typename std::enable_if<std::is_integral<I>::value && !std::is_same<I, bool>::value, int>::type = 0>
real_iv_dbl pow(real_iv_dbl const& x, I n)
{
    const real_iv_dbl power = interval_detail::IntegerPower(x, static_cast<long long>(n));
    if (n % 2 == 0 && power.di().a < 0.0)
        return real_iv_dbl(0.0, std::max(0.0, power.di().b));
    return power;
}

/// \brief An integer power of a rectangle, by repeated squaring.  A negative power of a rectangle holding zero is the whole plane.
template <typename I, typename std::enable_if<std::is_integral<I>::value && !std::is_same<I, bool>::value, int>::type = 0>
complex_iv_dbl pow(complex_iv_dbl const& x, I n) { return interval_detail::IntegerPower(x, static_cast<long long>(n)); }


// ---- queries: they read endpoints and round nothing ----

/// \brief The lower endpoint.
inline double lower(real_iv_dbl const& x) { return x.di().a; }
/// \brief The upper endpoint.
inline double upper(real_iv_dbl const& x) { return x.di().b; }

/// \brief Whether both endpoints are finite.
inline bool is_finite(real_iv_dbl const& x) { return std::isfinite(x.di().a) && std::isfinite(x.di().b); }
/// \brief Whether all four endpoints are finite.
inline bool is_finite(complex_iv_dbl const& z) { return is_finite(z.real()) && is_finite(z.imag()); }

/// \brief Whether the interval is a single point.
inline bool is_exact(real_iv_dbl const& x) { return x.di().a == x.di().b; }
/// \brief Whether the rectangle is a single point.
inline bool is_exact(complex_iv_dbl const& z) { return is_exact(z.real()) && is_exact(z.imag()); }

/// \brief Whether `outer` contains every point of `inner`.
inline bool contains(real_iv_dbl const& outer, real_iv_dbl const& inner) { return outer.di().a <= inner.di().a && inner.di().b <= outer.di().b; }
/// \brief Whether `outer` contains every point of `inner`.
inline bool contains(complex_iv_dbl const& outer, complex_iv_dbl const& inner) { return contains(outer.real(), inner.real()) && contains(outer.imag(), inner.imag()); }
/// \brief Whether the interval contains a double.  It contains no NaN.
inline bool contains(real_iv_dbl const& outer, double x) { return outer.di().a <= x && x <= outer.di().b; }
/// \brief Whether the rectangle contains a complex double.
inline bool contains(complex_iv_dbl const& outer, complex_dbl const& z) { return contains(outer.real(), z.real()) && contains(outer.imag(), z.imag()); }

/// \brief Whether the interval contains a rational: an exact comparison with the endpoints.
inline bool contains(real_iv_dbl const& outer, mpq_rational const& q)
{
    const double a = outer.di().a, b = outer.di().b;
    const bool above_lower = std::isinf(a) ? (a < 0) : (mpq_rational(a) <= q);
    const bool below_upper = std::isinf(b) ? (b > 0) : (q <= mpq_rational(b));
    return above_lower && below_upper;
}

/// \brief Whether the two intervals share a point.
inline bool overlaps(real_iv_dbl const& a, real_iv_dbl const& b) { return a.di().a <= b.di().b && b.di().a <= a.di().b; }
/// \brief Whether the two rectangles share a point.
inline bool overlaps(complex_iv_dbl const& a, complex_iv_dbl const& b) { return overlaps(a.real(), b.real()) && overlaps(a.imag(), b.imag()); }

/// \brief Whether the two intervals have the same endpoints.
inline bool identical(real_iv_dbl const& a, real_iv_dbl const& b) { return a.di().a == b.di().a && a.di().b == b.di().b; }
/// \brief Whether the two rectangles have the same endpoints.
inline bool identical(complex_iv_dbl const& a, complex_iv_dbl const& b) { return identical(a.real(), b.real()) && identical(a.imag(), b.imag()); }

/// \brief Certainly equal: both are the same single point.
inline bool operator==(real_iv_dbl const& a, real_iv_dbl const& b) { return is_exact(a) && is_exact(b) && a.di().a == b.di().a; }
/// \brief Not certainly equal.
inline bool operator!=(real_iv_dbl const& a, real_iv_dbl const& b) { return !(a == b); }
/// \brief Certainly equal: both are the same single point.
inline bool operator==(complex_iv_dbl const& a, complex_iv_dbl const& b) { return a.real() == b.real() && a.imag() == b.imag(); }
/// \brief Not certainly equal.
inline bool operator!=(complex_iv_dbl const& a, complex_iv_dbl const& b) { return !(a == b); }

/**
\brief A point of the interval near its middle.

The double nearest the middle, which lies in the interval because rounding to nearest never
passes an endpoint.  Unlike the midpoint of a multiprecision interval it is not the exact middle.

\param x the interval.
\return the point; a NaN if an endpoint is infinite.
*/
inline double mid(real_iv_dbl const& x)
{
    const double a = x.di().a, b = x.di().b;
    if (!std::isfinite(a) || !std::isfinite(b))
        return std::numeric_limits<double>::quiet_NaN();
    const double middle = 0.5 * (a + b);
    return std::isfinite(middle) ? middle : 0.5 * a + 0.5 * b;     // the sum of two huge endpoints overflowed
}

/// \brief A point of the rectangle near its middle (see `mid` of a real interval).
inline complex_dbl mid(complex_iv_dbl const& z) { return complex_dbl(mid(z.real()), mid(z.imag())); }

/// \brief An upper bound for half the width of the interval (FLINT's `di_fast_ubound_radius`).
inline double rad(real_iv_dbl const& x) { return di_fast_ubound_radius(x.di()); }


// ---- to the multiprecision intervals ----

/**
\brief A multiprecision interval containing a double interval (FLINT's `arb_set_di`).

A ball has a radius of 30 bits, so the ball is in general a little larger than the interval; an
interval that is a single point converts exactly.  An interval that is not finite gives a ball
that is not finite.

\param x the interval.
\param digits the precision the result carries, at least a double's (0: the thread's).
\return a ball containing `x`.
*/
inline real_iv_mp EncloseInMultiprecision(real_iv_dbl const& x, unsigned digits = 0)
{
    digits = std::max(interval_detail::ResolveDigits(digits), 20u);
    real_iv_mp result;
    if (is_finite(x))
        arb_set_di(result.arb(), x.di(), interval_detail::Bits(digits));
    else
        arb_zero_pm_inf(result.arb());
    result.working_precision(digits);
    return result;
}

/// \brief A multiprecision box containing a double rectangle, part by part (see the real form).
/// \param z the rectangle.
/// \param digits the precision the result carries, at least a double's (0: the thread's).
/// \return a box containing `z`.
inline complex_iv_mp EncloseInMultiprecision(complex_iv_dbl const& z, unsigned digits = 0)
{
    return complex_iv_mp(EncloseInMultiprecision(z.real(), digits), EncloseInMultiprecision(z.imag(), digits));
}


// ---- output ----

/// \brief Write an interval as `[lower, upper]`, 17 significant digits each.  The decimals are not rounded outward: for reading, not for parsing back.
inline std::ostream& operator<<(std::ostream& out, real_iv_dbl const& x)
{
    const auto old_precision = out.precision(17);
    out << "[" << x.di().a << ", " << x.di().b << "]";
    out.precision(old_precision);
    return out;
}

/// \brief Write a rectangle as `[lower, upper] + [lower, upper]*I`.
inline std::ostream& operator<<(std::ostream& out, complex_iv_dbl const& z)
{
    return out << z.real() << " + " << z.imag() << "*I";
}


// ---- traits ----

/// \brief `real_iv_dbl` is an interval type.
template <> struct IsInterval<real_iv_dbl> : std::true_type {};

/// \brief `complex_iv_dbl` is an interval type.
template <> struct IsInterval<complex_iv_dbl> : std::true_type {};

/// \brief A double interval has a double's precision, fixed.
template <> struct IsVariablePrecision<real_iv_dbl> : std::false_type {};

/// \brief A double rectangle has a double's precision, fixed.
template <> struct IsVariablePrecision<complex_iv_dbl> : std::false_type {};

/// \brief Numeric traits for the real double interval type.
template <> struct NumTraits<real_iv_dbl>
{
    /// \brief The number of significant digits: a double's.
    inline static unsigned NumDigits() { return DoublePrecision(); }

    /// \brief An interval enclosing a rational (the precision is a double's whatever is asked).
    inline static real_iv_dbl FromRational(mpq_rational const& n, unsigned /* precision */) { return real_iv_dbl(n); }

    using Real = real_iv_dbl;        ///< The real companion type.
    using Complex = complex_iv_dbl;  ///< The complex companion type.
};

/// \brief Numeric traits for the complex double interval type.
template <> struct NumTraits<complex_iv_dbl>
{
    /// \brief The number of significant digits: a double's.
    inline static unsigned NumDigits() { return DoublePrecision(); }

    /// \brief A rectangle enclosing a rational (the precision is a double's whatever is asked).
    inline static complex_iv_dbl FromRational(mpq_rational const& n, unsigned /* precision */) { return complex_iv_dbl(n); }

    using Real = real_iv_dbl;        ///< The real companion type.
    using Complex = complex_iv_dbl;  ///< The complex companion type.
};

} // namespace bertini




namespace Eigen {

/**
\brief Eigen's traits for the real double interval type.

As for the multiprecision intervals, deliberately not derived from GenericNumTraits: there is no
epsilon, dummy_precision, highest or lowest for an interval, so anything in Eigen that needs one
fails to compile rather than compare intervals as numbers.
*/
template <> struct NumTraits<bertini::real_iv_dbl>
{
    using Real = bertini::real_iv_dbl;        ///< The real type.
    using NonInteger = bertini::real_iv_dbl;  ///< The non-integer type.
    using Literal = bertini::real_iv_dbl;     ///< The literal type.
    using Nested = bertini::real_iv_dbl;      ///< The nested type.
    enum {
        IsComplex = 0,             ///< Real.
        IsInteger = 0,             ///< Not an integer.
        IsSigned = 1,              ///< Signed.
        RequireInitialization = 1, ///< Construct every element: a zero, not whatever was in memory.
        ReadCost = 2,              ///< Rough relative read cost.
        AddCost = 6,               ///< Rough relative add cost.
        MulCost = 12               ///< Rough relative multiply cost.
    };

    /// \brief The decimal digits Eigen prints with.
    static inline int digits10() { return 17; }
    /// \brief The decimal digits Eigen prints with.
    static inline int max_digits10() { return 17; }
};

/**
\brief Eigen's traits for the complex double interval type.

As for the real type, deliberately without epsilon and its kin.
*/
template <> struct NumTraits<bertini::complex_iv_dbl>
{
    using Real = bertini::real_iv_dbl;           ///< The real type.
    using NonInteger = bertini::complex_iv_dbl;  ///< The non-integer type.
    using Literal = bertini::complex_iv_dbl;     ///< The literal type.
    using Nested = bertini::complex_iv_dbl;      ///< The nested type.
    enum {
        IsComplex = 1,             ///< Complex.
        IsInteger = 0,             ///< Not an integer.
        IsSigned = 1,              ///< Signed.
        RequireInitialization = 1, ///< Construct every element: a zero, not whatever was in memory.
        ReadCost = 2 * NumTraits<bertini::real_iv_dbl>::ReadCost,  ///< Two real reads.
        AddCost = 2 * NumTraits<bertini::real_iv_dbl>::AddCost,    ///< Two real adds.
        MulCost = 4 * NumTraits<bertini::real_iv_dbl>::MulCost + 2 * NumTraits<bertini::real_iv_dbl>::AddCost  ///< A complex multiply.
    };

    /// \brief The decimal digits Eigen prints with.
    static inline int digits10() { return 17; }
    /// \brief The decimal digits Eigen prints with.
    static inline int max_digits10() { return 17; }
};

} // namespace Eigen




namespace bertini {

/**
\brief The product of two matrices of double rectangles.

Each entry of the result encloses that entry of the product \f$PQ\f$ for every matrix of points
\f$P\f$ whose entries lie in those of `A` and every matrix of points \f$Q\f$ whose entries lie in
those of `B`.  It is the sum of interval products entry by entry, each step an interval operation.

\param A the left factor.
\param B the right factor, with as many rows as `A` has columns.
\return the enclosure of the product, `A.rows()` by `B.cols()`.
\throws InvalidArgument if `A` has a different number of columns than `B` has rows.
*/
inline Mat<complex_iv_dbl> MatrixProduct(Mat<complex_iv_dbl> const& A, Mat<complex_iv_dbl> const& B)
{
    if (A.cols() != B.rows())
        throw InvalidArgument("MatrixProduct: the left factor has " + std::to_string(A.cols())
                                    + " columns and the right factor has " + std::to_string(B.rows()) + " rows.");
    Mat<complex_iv_dbl> result(A.rows(), B.cols());
    for (Eigen::Index jj = 0; jj < B.cols(); ++jj)
        for (Eigen::Index ii = 0; ii < A.rows(); ++ii)
        {
            complex_iv_dbl entry;
            for (Eigen::Index kk = 0; kk < A.cols(); ++kk)
                entry += A(ii, kk) * B(kk, jj);
            result(ii, jj) = entry;
        }
    return result;
}

/**
\brief An approximate inverse of a square matrix of complex doubles.

Floating point arithmetic, not interval arithmetic: the result is not an enclosure and comes with
no bound on its error.  It is for a use that asks for an approximate inverse and nothing more,
such as the matrix \f$Y\f$ of the Krawczyk test, which any matrix may be.  An LU factorization
with partial pivoting (Eigen's).

\param A the matrix, square.
\param inverse receives the approximate inverse.  Left as it was when no inverse is computed.
\param digits the working precision, for agreement with the multiprecision form; a double's is the only one there is.
\return whether an inverse was computed.  It is not when an entry of `A` is not finite, or when
    an entry of the computed inverse is not finite, as for a matrix that is exactly singular.
\throws InvalidArgument if `A` is not square.
*/
bool ApproximateInverse(Mat<complex_dbl> const& A, Mat<complex_dbl>& inverse, unsigned digits = 0);

} // namespace bertini

#endif
