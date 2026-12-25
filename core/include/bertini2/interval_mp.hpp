//This file is part of Bertini 2.
//
//interval_mp.hpp is free software: you can redistribute it and/or modify
//it under the terms of the GNU General Public License as published by
//the Free Software Foundation, either version 3 of the License, or
//(at your option) any later version.
//
//interval_mp.hpp is distributed in the hope that it will be useful,
//but WITHOUT ANY WARRANTY; without even the implied warranty of
//MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
//GNU General Public License for more details.
//
//You should have received a copy of the GNU General Public License
//along with interval_mp.hpp.  If not, see <http://www.gnu.org/licenses/>.
//
// Copyright(C) Bertini2 Development Team
//
// See <http://www.gnu.org/licenses/> for a copy of the license,
// as well as COPYING.  Bertini2 is provided with permitted
// additional terms in the b2/licenses/ directory.

/**
\file interval_mp.hpp

\brief The multiprecision interval types, `real_iv_mp` and `complex_iv_mp`: thin wrappers over
FLINT's Arb balls (`arb_t`, `acb_t`).  ADR-0075.

Every operation is one FLINT call.  None of the arithmetic, rounding or enclosure of a
transcendental function is ours: the wrapper manages lifetime and precision, and forwards.

**Enclosure.**  Every result contains the exact result of the operation applied to every point of
its operands.  A ball that is not finite is Arb's way of saying it could not bound a result (a
quotient by a ball around zero, a logarithm across its branch cut, an overflow); it contains every
value and so proves nothing.  The queries treat it that way.

**Precision** mirrors Boost.Multiprecision's mpfr types, so b2's precision code applies unchanged.
Each value carries a working precision in decimal digits, converted to bits exactly as `real_mp`
converts them.  An operation runs at the larger of its operands' precisions and its result carries
that precision; the in-place forms (`AddInPlace(out, a, b)`, ...) follow the same rule, so `AddInPlace(c, a, b)`
and `c = a + b` give the same value at the same precision.  An integer, `mpz_int` or `mpq_rational`
operand carries no precision of its own.

A ball has no precision of its own: its midpoint carries as many bits as it needs.  The working
precision is the precision of the arithmetic done with it, and two operations set it (#119):
- `Precision(x, n)` (and `x.precision(n)`) rounds the ball outward to n digits, so that the new
  ball contains the old, and sets the working precision: what setting a number's precision does.
- `WorkingPrecision(x, n)` (and `x.working_precision(n)`) sets the working precision only; the
  ball stays exactly as it was.  A holder of exact coefficients uses it to keep its interval copy
  exact at every working precision (#567).
Both refuse 0 digits.  A stored precision of 0 is still read as the thread's precision at the time
of use (`ThreadPrecision()`): that is what makes zero-filled memory (a numpy array's new slots) a
valid value, an exact zero at the current precision.

**Construction from other types is explicit.**  Points (integers, `double`, `real_mp`,
`complex_mp`) are held exactly; rationals and decimal strings are enclosed.  Nothing converts an
interval back to a point: take `mid`, and know that it is a choice.

**No ordering.**  Intervals have no `<`, `>`, `<=` or `>=`, so Eigen's pivoting decompositions
(which compare magnitudes) do not compile on interval matrices; matrix products do.  `==` means
certainly equal (both the same single point), and `!=` its negation, not certainly equal; for
"could these be the same number" use `overlaps`.
*/

#ifndef BERTINI_INTERVAL_MP_HPP
#define BERTINI_INTERVAL_MP_HPP

#pragma once

// gmp.h and mpfr.h must come before FLINT's headers: FLINT declares its mpz, mpq and mpfr
// conversions only when they are already in.
#include <gmp.h>
#include <mpfr.h>

#include <flint/flint.h>
#include <flint/fmpz.h>
#include <flint/fmpq.h>
#include <flint/mag.h>
#include <flint/arf.h>
#include <flint/arb.h>
#include <flint/acb.h>
#include <flint/acb_mat.h>

// flint.h, on a compiler that does not define __GNUC__, does `#define __attribute__(x)` with an
// empty body, and leaves it defined.  clang-cl is such a compiler, and it does understand
// __attribute__: Boost spells dllimport and dllexport with it there (BOOST_SYMBOL_IMPORT,
// BOOST_SYMBOL_EXPORT).  Left in place, the macro strips those from every Boost header included
// afterwards: Boost.Test's data is no longer imported (unresolved externals at link), and a
// Boost.Python module no longer exports its init function (the import fails).  Take it back.
#ifdef __attribute__
# undef __attribute__
#endif

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <ostream>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <utility>

#include <boost/multiprecision/detail/digits.hpp>
#include <boost/serialization/access.hpp>
#include <boost/serialization/split_member.hpp>
#include <boost/serialization/string.hpp>

#include "bertini2/mpfr_complex.hpp"
#include "bertini2/num_traits.hpp"
#include "bertini2/common/error.hpp"

// Eigen comes through eigen_extensions.hpp and never directly: that header defines the plugin
// that makes every Eigen matrix archivable before it includes Eigen.  A translation unit whose
// first sight of Eigen is a bare <Eigen/Core> gets matrices without it.
#include "bertini2/eigen_extensions.hpp"


namespace bertini {

class real_iv_mp;
class complex_iv_mp;

/// \brief Machinery shared by the interval types: precision conversion and owned FLINT temporaries.
namespace interval_detail {

    /// \brief A stored precision of 0 means the thread's precision.
    inline unsigned ResolveDigits(unsigned digits)
    {
        return digits ? digits : ThreadPrecision();
    }

    /// \brief The bits FLINT works at for a precision in digits, exactly as `real_mp` converts them.
    inline slong Bits(unsigned digits)
    {
        return static_cast<slong>(boost::multiprecision::detail::digits10_2_2(ResolveDigits(digits)));
    }

    /// \brief The fewest digits whose bits (as `Bits` converts them) hold `bits` bits.
    inline unsigned DigitsHolding(slong bits)
    {
        unsigned digits = static_cast<unsigned>(boost::multiprecision::detail::digits2_2_10(static_cast<unsigned long>(std::max<slong>(bits, 1))));
        if (digits == 0)
            digits = 1;
        while (static_cast<slong>(boost::multiprecision::detail::digits10_2_2(digits)) < bits)
            ++digits;
        return digits;
    }

    /// \brief The scalar types an interval combines with directly: integers (not bool), `mpz_int`, `mpq_rational`.
    template <typename S>
    struct IsExactScalar : std::integral_constant<bool,
        (std::is_integral<S>::value && !std::is_same<S, bool>::value)
        || std::is_same<S, mpz_int>::value
        || std::is_same<S, mpq_rational>::value>
    {};

    /// \brief An owned `fmpz_t`, set exactly from an integer or an `mpz_int`.
    struct ScopedFmpz
    {
        fmpz_t value;  ///< The integer.

        /// \brief Hold an integer of a built-in type.
        template <typename I, typename std::enable_if<std::is_integral<I>::value, int>::type = 0>
        explicit ScopedFmpz(I n)
        {
            static_assert(sizeof(I) <= sizeof(slong), "integer wider than FLINT's word");
            fmpz_init(value);
            if (std::is_signed<I>::value)
                fmpz_set_si(value, static_cast<slong>(n));
            else
                fmpz_set_ui(value, static_cast<ulong>(n));
        }

        /// \brief Hold a GMP integer.
        explicit ScopedFmpz(mpz_int const& n)
        {
            fmpz_init(value);
            fmpz_set_mpz(value, n.backend().data());
        }

        ~ScopedFmpz() { fmpz_clear(value); }
        ScopedFmpz(ScopedFmpz const&) = delete;
        ScopedFmpz& operator=(ScopedFmpz const&) = delete;
    };

    /// \brief An owned `fmpq_t`, set exactly from an `mpq_rational`.
    struct ScopedFmpq
    {
        fmpq_t value;  ///< The rational.

        /// \brief Hold a GMP rational.
        explicit ScopedFmpq(mpq_rational const& q)
        {
            fmpq_init(value);
            fmpq_set_mpq(value, q.backend().data());
        }

        ~ScopedFmpq() { fmpq_clear(value); }
        ScopedFmpq(ScopedFmpq const&) = delete;
        ScopedFmpq& operator=(ScopedFmpq const&) = delete;
    };

    /// \brief An owned `arf_t`: a FLINT binary floating-point number.
    struct ScopedArf
    {
        arf_t value;  ///< The number.

        ScopedArf() { arf_init(value); }

        /// \brief Hold an MPFR number exactly.
        explicit ScopedArf(mpfr_srcptr x)
        {
            arf_init(value);
            arf_set_mpfr(value, x);
        }

        ~ScopedArf() { arf_clear(value); }
        ScopedArf(ScopedArf const&) = delete;
        ScopedArf& operator=(ScopedArf const&) = delete;
    };

    /// \brief Write an `arf` into an MPFR number, whose precision must hold it exactly; throws if it does not.
    inline void ArfToMpfr(mpfr_ptr out, arf_srcptr x)
    {
        if (arf_get_mpfr(out, x, MPFR_RNDN) != 0)
            throw NumericalError("an interval bound or midpoint does not fit MPFR's exponent range");
    }

    /// \brief An `arf` as a `real_mp` with at least `min_digits` digits and enough to hold it exactly.
    inline real_mp ArfToRealMp(arf_srcptr x, unsigned min_digits)
    {
        real_mp result;
        result.precision(std::max(ResolveDigits(min_digits), DigitsHolding(arf_bits(x))));
        ArfToMpfr(result.backend().data(), x);
        return result;
    }

    /// \brief Arb's exact, portable text for a real ball (`arb_dump_str`).
    inline std::string DumpArb(arb_srcptr x)
    {
        char* text = arb_dump_str(x);
        std::string result(text);
        flint_free(text);
        return result;
    }

    /// \brief Read Arb's exact text for a real ball into `x`; throws if it does not parse.
    inline void LoadArb(arb_ptr x, std::string const& text)
    {
        if (arb_load_str(x, text.c_str()) != 0)
            throw ParseError("not an Arb ball dump: " + text);
    }

    /// \brief Arb's decimal rendering of a real ball, `[mid +/- rad]`, to `digits` digits.
    inline std::string ArbToDecimal(arb_srcptr x, unsigned digits)
    {
        char* text = arb_get_str(x, static_cast<slong>(ResolveDigits(digits)), 0);
        std::string result(text);
        flint_free(text);
        return result;
    }

} // namespace interval_detail




/**
\brief A real interval at any precision: a ball (midpoint and radius) from FLINT's Arb.

See the file documentation for the enclosure and precision rules.  Zero-filled memory is a valid
value: an exact zero at the thread's precision.
*/
class real_iv_mp
{
public:
    /// \brief An exact zero at the thread's precision.
    real_iv_mp() : digits_(ThreadPrecision()) { arb_init(value_); }

    /// \brief An exact copy, precision included.
    real_iv_mp(real_iv_mp const& other) : digits_(other.digits_)
    {
        arb_init(value_);
        arb_set(value_, other.value_);
    }

    /// \brief Take another's value; it is left an exact zero.
    real_iv_mp(real_iv_mp&& other) noexcept : digits_(other.digits_)
    {
        arb_init(value_);
        arb_swap(value_, other.value_);
    }

    /// \brief Copy another's value and precision exactly.
    real_iv_mp& operator=(real_iv_mp const& other)
    {
        arb_set(value_, other.value_);
        digits_ = other.digits_;
        return *this;
    }

    /// \brief Take another's value and precision.
    real_iv_mp& operator=(real_iv_mp&& other) noexcept
    {
        arb_swap(value_, other.value_);
        digits_ = other.digits_;
        return *this;
    }

    ~real_iv_mp() { arb_clear(value_); }

    /// \brief An integer, exactly, at the thread's precision.
    template <typename I, typename std::enable_if<std::is_integral<I>::value && !std::is_same<I, bool>::value, int>::type = 0>
    explicit real_iv_mp(I n) : real_iv_mp()
    {
        interval_detail::ScopedFmpz f(n);
        arb_set_fmpz(value_, f.value);
    }

    /// \brief A GMP integer, exactly, at the thread's precision.
    explicit real_iv_mp(mpz_int const& n) : real_iv_mp()
    {
        interval_detail::ScopedFmpz f(n);
        arb_set_fmpz(value_, f.value);
    }

    /// \brief A ball enclosing a rational, at `digits` of precision (0: the thread's).
    explicit real_iv_mp(mpq_rational const& q, unsigned digits = 0) : digits_(interval_detail::ResolveDigits(digits))
    {
        arb_init(value_);
        interval_detail::ScopedFmpq f(q);
        arb_set_fmpq(value_, f.value, bits());
    }

    /// \brief A double, exactly, at the thread's precision.
    explicit real_iv_mp(double x) : real_iv_mp()
    {
        arb_set_d(value_, x);
    }

    /// \brief An MPFR number, exactly, at its own precision.
    explicit real_iv_mp(real_mp const& x) : digits_(x.precision())
    {
        arb_init(value_);
        arf_set_mpfr(arb_midref(value_), x.backend().data());
    }

    /**
    \brief A ball enclosing the interval [lower, upper], at the larger of the two precisions.

    \throws InvalidArgument if lower > upper, or either is NaN.
    */
    real_iv_mp(real_mp const& lower, real_mp const& upper) : digits_(std::max(lower.precision(), upper.precision()))
    {
        arb_init(value_);
        if (!(lower <= upper))
            throw InvalidArgument("an interval's lower bound must not exceed its upper bound");
        interval_detail::ScopedArf a(lower.backend().data()), b(upper.backend().data());
        arb_set_interval_arf(value_, a.value, b.value, bits());
    }

    /**
    \brief A ball enclosing the number a decimal string names, at `digits` of precision (0: the thread's).

    Accepts what `arb_set_str` accepts: a decimal such as "0.1" or "-2.5e-30", or a ball "[1.5 +/- 0.25]".

    \throws ParseError if the string does not parse.
    */
    explicit real_iv_mp(std::string const& decimal, unsigned digits = 0) : digits_(interval_detail::ResolveDigits(digits))
    {
        arb_init(value_);
        if (arb_set_str(value_, decimal.c_str(), bits()) != 0)
            throw ParseError("not a decimal number or ball: " + decimal);
    }

    /// \brief The working precision in digits.
    unsigned precision() const { return interval_detail::ResolveDigits(digits_); }

    /// \brief Set the working precision in digits, rounding the ball outward to it: the new ball contains the old.
    /// \throws InvalidArgument for 0 digits.
    void precision(unsigned digits)
    {
        working_precision(digits);
        const slong b = interval_detail::Bits(digits);
        if (arb_bits(value_) > b)
            arb_set_round(value_, value_, b);
    }

    /// \brief Set the working precision in digits, leaving the ball exactly as it is.
    /// \throws InvalidArgument for 0 digits.
    void working_precision(unsigned digits)
    {
        if (digits == 0)
            throw InvalidArgument("the precision of an interval is a positive number of digits");
        digits_ = digits;
    }

    /// \brief The working precision in bits, as FLINT is given it.
    slong bits() const { return interval_detail::Bits(digits_); }

    /// \brief The Arb ball, for a direct FLINT call.
    arb_ptr arb() { return value_; }

    /// \brief The Arb ball, for a direct FLINT call.
    arb_srcptr arb() const { return value_; }

    /// \brief Exchange values and precisions.
    void swap(real_iv_mp& other) noexcept
    {
        arb_swap(value_, other.value_);
        std::swap(digits_, other.digits_);
    }

    /// \brief Add another interval in place.
    real_iv_mp& operator+=(real_iv_mp const& other);
    /// \brief Subtract another interval in place.
    real_iv_mp& operator-=(real_iv_mp const& other);
    /// \brief Multiply by another interval in place.
    real_iv_mp& operator*=(real_iv_mp const& other);
    /// \brief Divide by another interval in place.
    real_iv_mp& operator/=(real_iv_mp const& other);

private:
    friend class boost::serialization::access;

    /// \brief Save the precision and Arb's exact dump of the ball.
    template <typename Archive>
    void save(Archive& ar, unsigned /*version*/) const
    {
        unsigned digits = precision();
        std::string ball = interval_detail::DumpArb(value_);
        ar & digits;
        ar & ball;
    }

    /// \brief Load the precision and the ball exactly.
    template <typename Archive>
    void load(Archive& ar, unsigned /*version*/)
    {
        unsigned digits;
        std::string ball;
        ar & digits;
        ar & ball;
        interval_detail::LoadArb(value_, ball);
        digits_ = digits;
    }

    BOOST_SERIALIZATION_SPLIT_MEMBER()

    arb_t value_;     ///< The ball.
    unsigned digits_; ///< The working precision in digits; 0 means the thread's.
};




/**
\brief A complex interval at any precision: a rectangle of two real balls, from FLINT's Arb.

See the file documentation for the enclosure and precision rules.  Zero-filled memory is a valid
value: an exact zero at the thread's precision.
*/
class complex_iv_mp
{
public:
    /// \brief An exact zero at the thread's precision.
    complex_iv_mp() : digits_(ThreadPrecision()) { acb_init(value_); }

    /// \brief An exact copy, precision included.
    complex_iv_mp(complex_iv_mp const& other) : digits_(other.digits_)
    {
        acb_init(value_);
        acb_set(value_, other.value_);
    }

    /// \brief Take another's value; it is left an exact zero.
    complex_iv_mp(complex_iv_mp&& other) noexcept : digits_(other.digits_)
    {
        acb_init(value_);
        acb_swap(value_, other.value_);
    }

    /// \brief Copy another's value and precision exactly.
    complex_iv_mp& operator=(complex_iv_mp const& other)
    {
        acb_set(value_, other.value_);
        digits_ = other.digits_;
        return *this;
    }

    /// \brief Take another's value and precision.
    complex_iv_mp& operator=(complex_iv_mp&& other) noexcept
    {
        acb_swap(value_, other.value_);
        digits_ = other.digits_;
        return *this;
    }

    ~complex_iv_mp() { acb_clear(value_); }

    /// \brief An integer, exactly, at the thread's precision.
    template <typename I, typename std::enable_if<std::is_integral<I>::value && !std::is_same<I, bool>::value, int>::type = 0>
    explicit complex_iv_mp(I n) : complex_iv_mp()
    {
        interval_detail::ScopedFmpz f(n);
        acb_set_fmpz(value_, f.value);
    }

    /// \brief A GMP integer, exactly, at the thread's precision.
    explicit complex_iv_mp(mpz_int const& n) : complex_iv_mp()
    {
        interval_detail::ScopedFmpz f(n);
        acb_set_fmpz(value_, f.value);
    }

    /// \brief A box enclosing a rational, at `digits` of precision (0: the thread's).
    explicit complex_iv_mp(mpq_rational const& q, unsigned digits = 0) : digits_(interval_detail::ResolveDigits(digits))
    {
        acb_init(value_);
        interval_detail::ScopedFmpq f(q);
        acb_set_fmpq(value_, f.value, bits());
    }

    /// \brief A double, exactly, at the thread's precision.
    explicit complex_iv_mp(double x) : complex_iv_mp()
    {
        acb_set_d(value_, x);
    }

    /// \brief A complex double, exactly, at the thread's precision.
    explicit complex_iv_mp(complex_dbl const& z) : complex_iv_mp()
    {
        acb_set_d_d(value_, z.real(), z.imag());
    }

    /// \brief An MPFR number, exactly, at its own precision.
    explicit complex_iv_mp(real_mp const& x) : digits_(x.precision())
    {
        acb_init(value_);
        arf_set_mpfr(arb_midref(acb_realref(value_)), x.backend().data());
    }

    /// \brief An MPC number, exactly, at its own precision.
    explicit complex_iv_mp(complex_mp const& z) : digits_(z.precision())
    {
        acb_init(value_);
        arf_set_mpfr(arb_midref(acb_realref(value_)), mpc_realref(z.backend().data()));
        arf_set_mpfr(arb_midref(acb_imagref(value_)), mpc_imagref(z.backend().data()));
    }

    /// \brief A real interval as a complex one with an exact zero imaginary part, at its precision.
    explicit complex_iv_mp(real_iv_mp const& re) : digits_(re.precision())
    {
        acb_init(value_);
        acb_set_arb(value_, re.arb());
    }

    /// \brief The rectangle with these real and imaginary parts, at the larger of their precisions.
    complex_iv_mp(real_iv_mp const& re, real_iv_mp const& im) : digits_(std::max(re.precision(), im.precision()))
    {
        acb_init(value_);
        acb_set_arb_arb(value_, re.arb(), im.arb());
    }

    /**
    \brief The rectangle enclosing the numbers two decimal strings name, at `digits` of precision (0: the thread's).

    \throws ParseError if either string does not parse.
    */
    complex_iv_mp(std::string const& re, std::string const& im, unsigned digits = 0)
        : complex_iv_mp(real_iv_mp(re, digits), real_iv_mp(im, digits))
    {}

    /// \brief The working precision in digits.
    unsigned precision() const { return interval_detail::ResolveDigits(digits_); }

    /// \brief Set the working precision in digits, rounding the box outward to it: the new box contains the old.
    /// \throws InvalidArgument for 0 digits.
    void precision(unsigned digits)
    {
        working_precision(digits);
        const slong b = interval_detail::Bits(digits);
        if (acb_bits(value_) > b)
            acb_set_round(value_, value_, b);
    }

    /// \brief Set the working precision in digits, leaving the box exactly as it is.
    /// \throws InvalidArgument for 0 digits.
    void working_precision(unsigned digits)
    {
        if (digits == 0)
            throw InvalidArgument("the precision of an interval is a positive number of digits");
        digits_ = digits;
    }

    /// \brief The working precision in bits, as FLINT is given it.
    slong bits() const { return interval_detail::Bits(digits_); }

    /// \brief The Arb box, for a direct FLINT call.
    acb_ptr acb() { return value_; }

    /// \brief The Arb box, for a direct FLINT call.
    acb_srcptr acb() const { return value_; }

    /// \brief The real part, exactly, at this precision.
    real_iv_mp real() const
    {
        real_iv_mp result;
        arb_set(result.arb(), acb_realref(value_));
        result.working_precision(precision());
        return result;
    }

    /// \brief The imaginary part, exactly, at this precision.
    real_iv_mp imag() const
    {
        real_iv_mp result;
        arb_set(result.arb(), acb_imagref(value_));
        result.working_precision(precision());
        return result;
    }

    /// \brief Exchange values and precisions.
    void swap(complex_iv_mp& other) noexcept
    {
        acb_swap(value_, other.value_);
        std::swap(digits_, other.digits_);
    }

    /// \brief Add another interval in place.
    complex_iv_mp& operator+=(complex_iv_mp const& other);
    /// \brief Subtract another interval in place.
    complex_iv_mp& operator-=(complex_iv_mp const& other);
    /// \brief Multiply by another interval in place.
    complex_iv_mp& operator*=(complex_iv_mp const& other);
    /// \brief Divide by another interval in place.
    complex_iv_mp& operator/=(complex_iv_mp const& other);

private:
    friend class boost::serialization::access;

    /// \brief Save the precision and Arb's exact dumps of the two parts.
    template <typename Archive>
    void save(Archive& ar, unsigned /*version*/) const
    {
        unsigned digits = precision();
        std::string re = interval_detail::DumpArb(acb_realref(value_));
        std::string im = interval_detail::DumpArb(acb_imagref(value_));
        ar & digits;
        ar & re;
        ar & im;
    }

    /// \brief Load the precision and the two parts exactly.
    template <typename Archive>
    void load(Archive& ar, unsigned /*version*/)
    {
        unsigned digits;
        std::string re, im;
        ar & digits;
        ar & re;
        ar & im;
        interval_detail::LoadArb(acb_realref(value_), re);
        interval_detail::LoadArb(acb_imagref(value_), im);
        digits_ = digits;
    }

    BOOST_SERIALIZATION_SPLIT_MEMBER()

    acb_t value_;     ///< The box.
    unsigned digits_; ///< The working precision in digits; 0 means the thread's.
};




// ---- precision, as for the point types ----

/// \brief The working precision of a real interval, in digits.
inline unsigned Precision(real_iv_mp const& x) { return x.precision(); }
/// \brief Set the working precision of a real interval, in digits, rounding it outward.
inline void Precision(real_iv_mp& x, unsigned digits) { x.precision(digits); }
/// \brief Set the working precision of a real interval, in digits, leaving the ball as it is.
inline void WorkingPrecision(real_iv_mp& x, unsigned digits) { x.working_precision(digits); }
/// \brief A copy of a real interval at a precision, rounded outward; the original is unchanged.
inline real_iv_mp AtPrecision(real_iv_mp x, unsigned digits) { x.precision(digits); return x; }
/// \brief The working precision of a complex interval, in digits.
inline unsigned Precision(complex_iv_mp const& x) { return x.precision(); }
/// \brief Set the working precision of a complex interval, in digits, rounding it outward.
inline void Precision(complex_iv_mp& x, unsigned digits) { x.precision(digits); }
/// \brief Set the working precision of a complex interval, in digits, leaving the box as it is.
inline void WorkingPrecision(complex_iv_mp& x, unsigned digits) { x.working_precision(digits); }
/// \brief A copy of a complex interval at a precision, rounded outward; the original is unchanged.
inline complex_iv_mp AtPrecision(complex_iv_mp x, unsigned digits) { x.precision(digits); return x; }

/// \brief Exchange two real intervals.
inline void swap(real_iv_mp& a, real_iv_mp& b) noexcept { a.swap(b); }
/// \brief Exchange two complex intervals.
inline void swap(complex_iv_mp& a, complex_iv_mp& b) noexcept { a.swap(b); }


// ---- in-place arithmetic: out may alias an operand; out takes the larger operand precision ----

/// \brief out = a + b.
inline void AddInPlace(real_iv_mp& out, real_iv_mp const& a, real_iv_mp const& b)
{
    const unsigned digits = std::max(a.precision(), b.precision());
    arb_add(out.arb(), a.arb(), b.arb(), interval_detail::Bits(digits));
    out.working_precision(digits);
}

/// \brief out = a - b.
inline void SubtractInPlace(real_iv_mp& out, real_iv_mp const& a, real_iv_mp const& b)
{
    const unsigned digits = std::max(a.precision(), b.precision());
    arb_sub(out.arb(), a.arb(), b.arb(), interval_detail::Bits(digits));
    out.working_precision(digits);
}

/// \brief out = a * b.
inline void MultiplyInPlace(real_iv_mp& out, real_iv_mp const& a, real_iv_mp const& b)
{
    const unsigned digits = std::max(a.precision(), b.precision());
    arb_mul(out.arb(), a.arb(), b.arb(), interval_detail::Bits(digits));
    out.working_precision(digits);
}

/// \brief out = a / b; not finite when b contains zero.
inline void DivideInPlace(real_iv_mp& out, real_iv_mp const& a, real_iv_mp const& b)
{
    const unsigned digits = std::max(a.precision(), b.precision());
    arb_div(out.arb(), a.arb(), b.arb(), interval_detail::Bits(digits));
    out.working_precision(digits);
}

/// \brief out = -a, exactly.
inline void NegateInPlace(real_iv_mp& out, real_iv_mp const& a)
{
    arb_neg(out.arb(), a.arb());
    out.working_precision(a.precision());
}

/// \brief out = a + b.
inline void AddInPlace(complex_iv_mp& out, complex_iv_mp const& a, complex_iv_mp const& b)
{
    const unsigned digits = std::max(a.precision(), b.precision());
    acb_add(out.acb(), a.acb(), b.acb(), interval_detail::Bits(digits));
    out.working_precision(digits);
}

/// \brief out = a - b.
inline void SubtractInPlace(complex_iv_mp& out, complex_iv_mp const& a, complex_iv_mp const& b)
{
    const unsigned digits = std::max(a.precision(), b.precision());
    acb_sub(out.acb(), a.acb(), b.acb(), interval_detail::Bits(digits));
    out.working_precision(digits);
}

/// \brief out = a * b.
inline void MultiplyInPlace(complex_iv_mp& out, complex_iv_mp const& a, complex_iv_mp const& b)
{
    const unsigned digits = std::max(a.precision(), b.precision());
    acb_mul(out.acb(), a.acb(), b.acb(), interval_detail::Bits(digits));
    out.working_precision(digits);
}

/// \brief out = a / b; not finite when b contains zero.
inline void DivideInPlace(complex_iv_mp& out, complex_iv_mp const& a, complex_iv_mp const& b)
{
    const unsigned digits = std::max(a.precision(), b.precision());
    acb_div(out.acb(), a.acb(), b.acb(), interval_detail::Bits(digits));
    out.working_precision(digits);
}

/// \brief out = -a, exactly.
inline void NegateInPlace(complex_iv_mp& out, complex_iv_mp const& a)
{
    acb_neg(out.acb(), a.acb());
    out.working_precision(a.precision());
}

/// \brief out = a + b, with a real interval.
inline void AddInPlace(complex_iv_mp& out, complex_iv_mp const& a, real_iv_mp const& b)
{
    const unsigned digits = std::max(a.precision(), b.precision());
    acb_add_arb(out.acb(), a.acb(), b.arb(), interval_detail::Bits(digits));
    out.working_precision(digits);
}

/// \brief out = a + b, with a real interval.
inline void AddInPlace(complex_iv_mp& out, real_iv_mp const& a, complex_iv_mp const& b) { AddInPlace(out, b, a); }

/// \brief out = a - b, with a real interval.
inline void SubtractInPlace(complex_iv_mp& out, complex_iv_mp const& a, real_iv_mp const& b)
{
    const unsigned digits = std::max(a.precision(), b.precision());
    acb_sub_arb(out.acb(), a.acb(), b.arb(), interval_detail::Bits(digits));
    out.working_precision(digits);
}

/// \brief out = a - b, with a real interval: -(b - a), the negation exact.
inline void SubtractInPlace(complex_iv_mp& out, real_iv_mp const& a, complex_iv_mp const& b)
{
    SubtractInPlace(out, b, a);
    acb_neg(out.acb(), out.acb());
}

/// \brief out = a * b, with a real interval.
inline void MultiplyInPlace(complex_iv_mp& out, complex_iv_mp const& a, real_iv_mp const& b)
{
    const unsigned digits = std::max(a.precision(), b.precision());
    acb_mul_arb(out.acb(), a.acb(), b.arb(), interval_detail::Bits(digits));
    out.working_precision(digits);
}

/// \brief out = a * b, with a real interval.
inline void MultiplyInPlace(complex_iv_mp& out, real_iv_mp const& a, complex_iv_mp const& b) { MultiplyInPlace(out, b, a); }

/// \brief out = a / b, with a real interval; not finite when b contains zero.
inline void DivideInPlace(complex_iv_mp& out, complex_iv_mp const& a, real_iv_mp const& b)
{
    const unsigned digits = std::max(a.precision(), b.precision());
    acb_div_arb(out.acb(), a.acb(), b.arb(), interval_detail::Bits(digits));
    out.working_precision(digits);
}

/// \brief out = a / b, with a real interval numerator; not finite when b contains zero.
inline void DivideInPlace(complex_iv_mp& out, real_iv_mp const& a, complex_iv_mp const& b)
{
    DivideInPlace(out, complex_iv_mp(a), b);
}


// ---- operators, through the in-place forms ----

/// \brief Sum of two real intervals.
inline real_iv_mp operator+(real_iv_mp const& a, real_iv_mp const& b) { real_iv_mp r; AddInPlace(r, a, b); return r; }
/// \brief Difference of two real intervals.
inline real_iv_mp operator-(real_iv_mp const& a, real_iv_mp const& b) { real_iv_mp r; SubtractInPlace(r, a, b); return r; }
/// \brief Product of two real intervals.
inline real_iv_mp operator*(real_iv_mp const& a, real_iv_mp const& b) { real_iv_mp r; MultiplyInPlace(r, a, b); return r; }
/// \brief Quotient of two real intervals.
inline real_iv_mp operator/(real_iv_mp const& a, real_iv_mp const& b) { real_iv_mp r; DivideInPlace(r, a, b); return r; }
/// \brief Negation of a real interval, exact.
inline real_iv_mp operator-(real_iv_mp const& a) { real_iv_mp r; NegateInPlace(r, a); return r; }

/// \brief Sum of two complex intervals.
inline complex_iv_mp operator+(complex_iv_mp const& a, complex_iv_mp const& b) { complex_iv_mp r; AddInPlace(r, a, b); return r; }
/// \brief Difference of two complex intervals.
inline complex_iv_mp operator-(complex_iv_mp const& a, complex_iv_mp const& b) { complex_iv_mp r; SubtractInPlace(r, a, b); return r; }
/// \brief Product of two complex intervals.
inline complex_iv_mp operator*(complex_iv_mp const& a, complex_iv_mp const& b) { complex_iv_mp r; MultiplyInPlace(r, a, b); return r; }
/// \brief Quotient of two complex intervals.
inline complex_iv_mp operator/(complex_iv_mp const& a, complex_iv_mp const& b) { complex_iv_mp r; DivideInPlace(r, a, b); return r; }
/// \brief Negation of a complex interval, exact.
inline complex_iv_mp operator-(complex_iv_mp const& a) { complex_iv_mp r; NegateInPlace(r, a); return r; }

/// \brief Sum of a complex and a real interval.
inline complex_iv_mp operator+(complex_iv_mp const& a, real_iv_mp const& b) { complex_iv_mp r; AddInPlace(r, a, b); return r; }
/// \brief Sum of a real and a complex interval.
inline complex_iv_mp operator+(real_iv_mp const& a, complex_iv_mp const& b) { complex_iv_mp r; AddInPlace(r, a, b); return r; }
/// \brief Difference of a complex and a real interval.
inline complex_iv_mp operator-(complex_iv_mp const& a, real_iv_mp const& b) { complex_iv_mp r; SubtractInPlace(r, a, b); return r; }
/// \brief Difference of a real and a complex interval.
inline complex_iv_mp operator-(real_iv_mp const& a, complex_iv_mp const& b) { complex_iv_mp r; SubtractInPlace(r, a, b); return r; }
/// \brief Product of a complex and a real interval.
inline complex_iv_mp operator*(complex_iv_mp const& a, real_iv_mp const& b) { complex_iv_mp r; MultiplyInPlace(r, a, b); return r; }
/// \brief Product of a real and a complex interval.
inline complex_iv_mp operator*(real_iv_mp const& a, complex_iv_mp const& b) { complex_iv_mp r; MultiplyInPlace(r, a, b); return r; }
/// \brief Quotient of a complex by a real interval.
inline complex_iv_mp operator/(complex_iv_mp const& a, real_iv_mp const& b) { complex_iv_mp r; DivideInPlace(r, a, b); return r; }
/// \brief Quotient of a real by a complex interval.
inline complex_iv_mp operator/(real_iv_mp const& a, complex_iv_mp const& b) { complex_iv_mp r; DivideInPlace(r, a, b); return r; }

inline real_iv_mp& real_iv_mp::operator+=(real_iv_mp const& other) { AddInPlace(*this, *this, other); return *this; }
inline real_iv_mp& real_iv_mp::operator-=(real_iv_mp const& other) { SubtractInPlace(*this, *this, other); return *this; }
inline real_iv_mp& real_iv_mp::operator*=(real_iv_mp const& other) { MultiplyInPlace(*this, *this, other); return *this; }
inline real_iv_mp& real_iv_mp::operator/=(real_iv_mp const& other) { DivideInPlace(*this, *this, other); return *this; }

inline complex_iv_mp& complex_iv_mp::operator+=(complex_iv_mp const& other) { AddInPlace(*this, *this, other); return *this; }
inline complex_iv_mp& complex_iv_mp::operator-=(complex_iv_mp const& other) { SubtractInPlace(*this, *this, other); return *this; }
inline complex_iv_mp& complex_iv_mp::operator*=(complex_iv_mp const& other) { MultiplyInPlace(*this, *this, other); return *this; }
inline complex_iv_mp& complex_iv_mp::operator/=(complex_iv_mp const& other) { DivideInPlace(*this, *this, other); return *this; }


// ---- arithmetic with integers, mpz_int and mpq_rational: the scalar is held exactly (a rational
// ---- enclosed at the interval's precision), and the interval's precision is the result's ----

namespace interval_detail {

    /// \brief An exact scalar as an interval of type IntervalT at `digits` of precision.
    template <typename IntervalT, typename S>
    IntervalT Lift(S const& s, unsigned digits)
    {
        IntervalT result(s);
        result.working_precision(digits);
        return result;
    }

    /// \brief A rational, enclosed, as an interval of type IntervalT at `digits` of precision.
    template <typename IntervalT>
    IntervalT Lift(mpq_rational const& q, unsigned digits)
    {
        return IntervalT(q, digits);
    }

    /// \brief Enabled for an interval type and an exact scalar type.
    template <typename IntervalT, typename S>
    using EnableForScalar = typename std::enable_if<
        (std::is_same<IntervalT, real_iv_mp>::value || std::is_same<IntervalT, complex_iv_mp>::value)
        && IsExactScalar<S>::value, IntervalT>::type;

} // namespace interval_detail

/// \brief Sum of an interval and an exact scalar.
template <typename IntervalT, typename S>
interval_detail::EnableForScalar<IntervalT, S> operator+(IntervalT const& a, S const& s) { return a + interval_detail::Lift<IntervalT>(s, a.precision()); }
/// \brief Sum of an exact scalar and an interval.
template <typename IntervalT, typename S>
interval_detail::EnableForScalar<IntervalT, S> operator+(S const& s, IntervalT const& a) { return interval_detail::Lift<IntervalT>(s, a.precision()) + a; }
/// \brief Difference of an interval and an exact scalar.
template <typename IntervalT, typename S>
interval_detail::EnableForScalar<IntervalT, S> operator-(IntervalT const& a, S const& s) { return a - interval_detail::Lift<IntervalT>(s, a.precision()); }
/// \brief Difference of an exact scalar and an interval.
template <typename IntervalT, typename S>
interval_detail::EnableForScalar<IntervalT, S> operator-(S const& s, IntervalT const& a) { return interval_detail::Lift<IntervalT>(s, a.precision()) - a; }
/// \brief Product of an interval and an exact scalar.
template <typename IntervalT, typename S>
interval_detail::EnableForScalar<IntervalT, S> operator*(IntervalT const& a, S const& s) { return a * interval_detail::Lift<IntervalT>(s, a.precision()); }
/// \brief Product of an exact scalar and an interval.
template <typename IntervalT, typename S>
interval_detail::EnableForScalar<IntervalT, S> operator*(S const& s, IntervalT const& a) { return interval_detail::Lift<IntervalT>(s, a.precision()) * a; }
/// \brief Quotient of an interval by an exact scalar.
template <typename IntervalT, typename S>
interval_detail::EnableForScalar<IntervalT, S> operator/(IntervalT const& a, S const& s) { return a / interval_detail::Lift<IntervalT>(s, a.precision()); }
/// \brief Quotient of an exact scalar by an interval.
template <typename IntervalT, typename S>
interval_detail::EnableForScalar<IntervalT, S> operator/(S const& s, IntervalT const& a) { return interval_detail::Lift<IntervalT>(s, a.precision()) / a; }


// ---- elementary functions: one FLINT call each, at the operand's precision ----

// The functions below share their names with the C library's (::sqrt(double), ::cos(double), ...).
// Declaring a function of one of those names in namespace bertini hides the C library's from an
// unqualified call made inside the namespace, so `cos(x)` on a double would stop compiling
// wherever this header is included.  These using-declarations keep such a call resolving to the
// standard library.
using std::sqrt;
using std::exp;
using std::log;
using std::sin;
using std::cos;
using std::tan;
using std::asin;
using std::acos;
using std::atan;
using std::abs;

/// \brief Square root; for a real ball reaching below zero, not finite.
inline real_iv_mp sqrt(real_iv_mp const& x) { real_iv_mp r; arb_sqrt(r.arb(), x.arb(), x.bits()); r.working_precision(x.precision()); return r; }
/// \brief Exponential.
inline real_iv_mp exp(real_iv_mp const& x) { real_iv_mp r; arb_exp(r.arb(), x.arb(), x.bits()); r.working_precision(x.precision()); return r; }
/// \brief Natural logarithm; for a real ball reaching zero or below, not finite.
inline real_iv_mp log(real_iv_mp const& x) { real_iv_mp r; arb_log(r.arb(), x.arb(), x.bits()); r.working_precision(x.precision()); return r; }
/// \brief Sine.
inline real_iv_mp sin(real_iv_mp const& x) { real_iv_mp r; arb_sin(r.arb(), x.arb(), x.bits()); r.working_precision(x.precision()); return r; }
/// \brief Cosine.
inline real_iv_mp cos(real_iv_mp const& x) { real_iv_mp r; arb_cos(r.arb(), x.arb(), x.bits()); r.working_precision(x.precision()); return r; }
/// \brief Tangent; not finite across a pole.
inline real_iv_mp tan(real_iv_mp const& x) { real_iv_mp r; arb_tan(r.arb(), x.arb(), x.bits()); r.working_precision(x.precision()); return r; }
/// \brief Arcsine; not finite for a ball reaching outside [-1, 1].
inline real_iv_mp asin(real_iv_mp const& x) { real_iv_mp r; arb_asin(r.arb(), x.arb(), x.bits()); r.working_precision(x.precision()); return r; }
/// \brief Arccosine; not finite for a ball reaching outside [-1, 1].
inline real_iv_mp acos(real_iv_mp const& x) { real_iv_mp r; arb_acos(r.arb(), x.arb(), x.bits()); r.working_precision(x.precision()); return r; }
/// \brief Arctangent.
inline real_iv_mp atan(real_iv_mp const& x) { real_iv_mp r; arb_atan(r.arb(), x.arb(), x.bits()); r.working_precision(x.precision()); return r; }
/// \brief Absolute value, exact.
inline real_iv_mp abs(real_iv_mp const& x) { real_iv_mp r; arb_abs(r.arb(), x.arb()); r.working_precision(x.precision()); return r; }

/// \brief x to a real interval power, at the larger precision.
inline real_iv_mp pow(real_iv_mp const& x, real_iv_mp const& y)
{
    const unsigned digits = std::max(x.precision(), y.precision());
    real_iv_mp r;
    arb_pow(r.arb(), x.arb(), y.arb(), interval_detail::Bits(digits));
    r.working_precision(digits);
    return r;
}

/// \brief x to an integer power.
template <typename I, typename std::enable_if<std::is_integral<I>::value && !std::is_same<I, bool>::value, int>::type = 0>
real_iv_mp pow(real_iv_mp const& x, I n)
{
    interval_detail::ScopedFmpz e(n);
    real_iv_mp r;
    arb_pow_fmpz(r.arb(), x.arb(), e.value, x.bits());
    r.working_precision(x.precision());
    return r;
}

/// \brief Square root, principal branch; a box across the negative real axis comes back wide or not finite.
inline complex_iv_mp sqrt(complex_iv_mp const& x) { complex_iv_mp r; acb_sqrt(r.acb(), x.acb(), x.bits()); r.working_precision(x.precision()); return r; }
/// \brief Exponential.
inline complex_iv_mp exp(complex_iv_mp const& x) { complex_iv_mp r; acb_exp(r.acb(), x.acb(), x.bits()); r.working_precision(x.precision()); return r; }
/// \brief Natural logarithm, principal branch; a box across the negative real axis comes back wide or not finite.
inline complex_iv_mp log(complex_iv_mp const& x) { complex_iv_mp r; acb_log(r.acb(), x.acb(), x.bits()); r.working_precision(x.precision()); return r; }
/// \brief Sine.
inline complex_iv_mp sin(complex_iv_mp const& x) { complex_iv_mp r; acb_sin(r.acb(), x.acb(), x.bits()); r.working_precision(x.precision()); return r; }
/// \brief Cosine.
inline complex_iv_mp cos(complex_iv_mp const& x) { complex_iv_mp r; acb_cos(r.acb(), x.acb(), x.bits()); r.working_precision(x.precision()); return r; }
/// \brief Tangent.
inline complex_iv_mp tan(complex_iv_mp const& x) { complex_iv_mp r; acb_tan(r.acb(), x.acb(), x.bits()); r.working_precision(x.precision()); return r; }
/// \brief Arcsine, principal branch.
inline complex_iv_mp asin(complex_iv_mp const& x) { complex_iv_mp r; acb_asin(r.acb(), x.acb(), x.bits()); r.working_precision(x.precision()); return r; }
/// \brief Arccosine, principal branch.
inline complex_iv_mp acos(complex_iv_mp const& x) { complex_iv_mp r; acb_acos(r.acb(), x.acb(), x.bits()); r.working_precision(x.precision()); return r; }
/// \brief Arctangent, principal branch.
inline complex_iv_mp atan(complex_iv_mp const& x) { complex_iv_mp r; acb_atan(r.acb(), x.acb(), x.bits()); r.working_precision(x.precision()); return r; }

/// \brief x to a complex interval power, principal branch, at the larger precision.
inline complex_iv_mp pow(complex_iv_mp const& x, complex_iv_mp const& y)
{
    const unsigned digits = std::max(x.precision(), y.precision());
    complex_iv_mp r;
    acb_pow(r.acb(), x.acb(), y.acb(), interval_detail::Bits(digits));
    r.working_precision(digits);
    return r;
}

/// \brief x to a real interval power, principal branch, at the larger precision.
inline complex_iv_mp pow(complex_iv_mp const& x, real_iv_mp const& y)
{
    const unsigned digits = std::max(x.precision(), y.precision());
    complex_iv_mp r;
    acb_pow_arb(r.acb(), x.acb(), y.arb(), interval_detail::Bits(digits));
    r.working_precision(digits);
    return r;
}

/// \brief x to an integer power.
template <typename I, typename std::enable_if<std::is_integral<I>::value && !std::is_same<I, bool>::value, int>::type = 0>
complex_iv_mp pow(complex_iv_mp const& x, I n)
{
    interval_detail::ScopedFmpz e(n);
    complex_iv_mp r;
    acb_pow_fmpz(r.acb(), x.acb(), e.value, x.bits());
    r.working_precision(x.precision());
    return r;
}

/// \brief The real part, exactly.
inline real_iv_mp real(complex_iv_mp const& z) { return z.real(); }
/// \brief The imaginary part, exactly.
inline real_iv_mp imag(complex_iv_mp const& z) { return z.imag(); }
/// \brief The complex conjugate, exactly.
inline complex_iv_mp conj(complex_iv_mp const& z) { complex_iv_mp r; acb_conj(r.acb(), z.acb()); r.working_precision(z.precision()); return r; }
/// \brief The modulus, a real interval.
inline real_iv_mp abs(complex_iv_mp const& z) { real_iv_mp r; acb_abs(r.arb(), z.acb(), z.bits()); r.working_precision(z.precision()); return r; }

/**
\brief The squared modulus, re^2 + im^2, by Arb's squaring (tighter than a product of a ball with itself).

Arb's balls are symmetric about their midpoints, so for a box straddling an axis the result can
reach below zero although every squared modulus it encloses is nonnegative.
*/
inline real_iv_mp norm(complex_iv_mp const& z)
{
    real_iv_mp re_sq, im_sq;
    arb_sqr(re_sq.arb(), acb_realref(z.acb()), z.bits());
    arb_sqr(im_sq.arb(), acb_imagref(z.acb()), z.bits());
    real_iv_mp r;
    arb_add(r.arb(), re_sq.arb(), im_sq.arb(), z.bits());
    r.working_precision(z.precision());
    return r;
}

/// \brief A ball enclosing pi, at `digits` of precision (0: the thread's).
inline real_iv_mp PiInterval(unsigned digits = 0)
{
    real_iv_mp r;
    r.working_precision(interval_detail::ResolveDigits(digits));
    arb_const_pi(r.arb(), r.bits());
    return r;
}

/// \brief A ball enclosing e, at `digits` of precision (0: the thread's).
inline real_iv_mp EInterval(unsigned digits = 0)
{
    real_iv_mp r;
    r.working_precision(interval_detail::ResolveDigits(digits));
    arb_const_e(r.arb(), r.bits());
    return r;
}


// ---- queries.  A ball that is not finite contains everything and proves nothing. ----

/// \brief Whether `outer` contains every point of `inner`.
inline bool contains(real_iv_mp const& outer, real_iv_mp const& inner) { return arb_contains(outer.arb(), inner.arb()); }
/// \brief Whether `outer` contains every point of `inner`.
inline bool contains(complex_iv_mp const& outer, complex_iv_mp const& inner) { return acb_contains(outer.acb(), inner.acb()); }

/// \brief Whether the interval contains the point x, exactly as x is.
inline bool contains(real_iv_mp const& outer, real_mp const& x)
{
    interval_detail::ScopedArf a(x.backend().data());
    return arb_contains_arf(outer.arb(), a.value);
}

/// \brief Whether the interval contains the point z, exactly as z is.
inline bool contains(complex_iv_mp const& outer, complex_mp const& z)
{
    interval_detail::ScopedArf re(mpc_realref(z.backend().data())), im(mpc_imagref(z.backend().data()));
    return arb_contains_arf(acb_realref(outer.acb()), re.value) && arb_contains_arf(acb_imagref(outer.acb()), im.value);
}

/// \brief Whether the interval contains the rational q, exactly.
inline bool contains(real_iv_mp const& outer, mpq_rational const& q)
{
    interval_detail::ScopedFmpq f(q);
    return arb_contains_fmpq(outer.arb(), f.value);
}

/// \brief Whether the interval contains the rational q (with zero imaginary part), exactly.
inline bool contains(complex_iv_mp const& outer, mpq_rational const& q)
{
    interval_detail::ScopedFmpq f(q);
    return acb_contains_fmpq(outer.acb(), f.value);
}

/// \brief Whether `inner` lies in the interior of `outer`: contained, and touching no end.
inline bool contains_interior(real_iv_mp const& outer, real_iv_mp const& inner) { return arb_contains_interior(outer.arb(), inner.arb()); }
/// \brief Whether `inner` lies in the interior of `outer`, part by part: contained, and touching no edge.
inline bool contains_interior(complex_iv_mp const& outer, complex_iv_mp const& inner) { return acb_contains_interior(outer.acb(), inner.acb()); }

/// \brief Whether the two intervals have a point in common.
inline bool overlaps(real_iv_mp const& a, real_iv_mp const& b) { return arb_overlaps(a.arb(), b.arb()); }
/// \brief Whether the two intervals have a point in common.
inline bool overlaps(complex_iv_mp const& a, complex_iv_mp const& b) { return acb_overlaps(a.acb(), b.acb()); }

/// \brief Whether the ball is finite: a bound was found.
inline bool is_finite(real_iv_mp const& x) { return arb_is_finite(x.arb()); }
/// \brief Whether both parts are finite: a bound was found.
inline bool is_finite(complex_iv_mp const& x) { return acb_is_finite(x.acb()); }

/// \brief Whether the ball has radius zero: a single point.
inline bool is_exact(real_iv_mp const& x) { return arb_is_exact(x.arb()); }
/// \brief Whether both parts have radius zero: a single point.
inline bool is_exact(complex_iv_mp const& x) { return acb_is_exact(x.acb()); }

/**
\brief Whether two real intervals are certainly equal as numbers: both are the same single point (Arb's `arb_eq`).

Two overlapping balls with width are not `==`, though they may enclose the same number.  Eigen's
products need this to ask whether a scaling factor is exactly zero or one.
*/
inline bool operator==(real_iv_mp const& a, real_iv_mp const& b) { return arb_eq(a.arb(), b.arb()); }
/// \brief Not certainly equal: they may still enclose a common number (see `overlaps`).
inline bool operator!=(real_iv_mp const& a, real_iv_mp const& b) { return !(a == b); }
/// \brief Whether two complex intervals are certainly equal as numbers: both are the same single point (Arb's `acb_eq`).
inline bool operator==(complex_iv_mp const& a, complex_iv_mp const& b) { return acb_eq(a.acb(), b.acb()); }
/// \brief Not certainly equal: they may still enclose a common number (see `overlaps`).
inline bool operator!=(complex_iv_mp const& a, complex_iv_mp const& b) { return !(a == b); }

/// \brief Whether two intervals are the same ball, midpoint and radius alike (not a statement about the numbers they enclose).
inline bool identical(real_iv_mp const& a, real_iv_mp const& b) { return arb_equal(a.arb(), b.arb()); }
/// \brief Whether two intervals are the same box, midpoints and radii alike (not a statement about the numbers they enclose).
inline bool identical(complex_iv_mp const& a, complex_iv_mp const& b) { return acb_equal(a.acb(), b.acb()); }

/// \brief The midpoint, exactly, at the interval's precision or more if it needs more bits.
inline real_mp mid(real_iv_mp const& x) { return interval_detail::ArfToRealMp(arb_midref(x.arb()), x.precision()); }

/// \brief The midpoint of each part, exactly, at the interval's precision or more if a part needs more bits.
inline complex_mp mid(complex_iv_mp const& z)
{
    const unsigned digits = std::max({z.precision(),
                                      interval_detail::DigitsHolding(arf_bits(arb_midref(acb_realref(z.acb())))),
                                      interval_detail::DigitsHolding(arf_bits(arb_midref(acb_imagref(z.acb()))))});
    complex_mp result;
    result.precision(digits);
    interval_detail::ArfToMpfr(mpc_realref(result.backend().data()), arb_midref(acb_realref(z.acb())));
    interval_detail::ArfToMpfr(mpc_imagref(result.backend().data()), arb_midref(acb_imagref(z.acb())));
    return result;
}

/// \brief The radius, exactly (Arb stores it with a 30-bit mantissa, rounded up).
inline real_mp rad(real_iv_mp const& x)
{
    interval_detail::ScopedArf r;
    arf_set_mag(r.value, arb_radref(x.arb()));
    return interval_detail::ArfToRealMp(r.value, x.precision());
}

/// \brief A lower bound for every point of the interval: mid - rad, rounded down at the interval's precision.
inline real_mp lower(real_iv_mp const& x)
{
    interval_detail::ScopedArf b;
    arb_get_lbound_arf(b.value, x.arb(), x.bits());
    return interval_detail::ArfToRealMp(b.value, x.precision());
}

/// \brief An upper bound for every point of the interval: mid + rad, rounded up at the interval's precision.
inline real_mp upper(real_iv_mp const& x)
{
    interval_detail::ScopedArf b;
    arb_get_ubound_arf(b.value, x.arb(), x.bits());
    return interval_detail::ArfToRealMp(b.value, x.precision());
}


// ---- branch cuts.  An enclosure of a function over a box that meets the function's cut is a
// ---- finite box holding both sides, and says nothing of the jump: these say when that happened.
// ---- Each answers "possibly", so a box that is not finite meets every cut.

/// \brief Whether the box has a point on the non-positive real axis: the cut of the principal
/// logarithm, square root and power, with their branch point 0.
inline bool MeetsNonPositiveRealAxis(complex_iv_mp const& z)
{
    return arb_contains_zero(acb_imagref(z.acb())) && !arb_is_positive(acb_realref(z.acb()));
}

/// \brief Whether the real interval reaches zero or below: the part of the reals where the
/// principal logarithm, square root and power are not analytic.
inline bool MeetsNonPositiveRealAxis(real_iv_mp const& x)
{
    return !arb_is_positive(x.arb());
}

namespace interval_detail {
    /// \brief Whether every point of the ball has absolute value below 1.
    inline bool CertainlyInsideUnitInterval(arb_srcptr x)
    {
        if (!arb_is_finite(x))
            return false;
        arf_t bound;
        arf_init(bound);
        arb_get_abs_ubound_arf(bound, x, arb_bits(x) + MAG_BITS + 2);    // the exact upper end, or just above it
        const bool inside = arf_cmpabs_2exp_si(bound, 0) < 0;
        arf_clear(bound);
        return inside;
    }
}

/// \brief Whether the box has a point on the real axis at or beyond -1 or 1: the cuts of the
/// principal arcsine and arccosine, with their branch points.
inline bool MeetsRealAxisOutsideUnitInterval(complex_iv_mp const& z)
{
    return arb_contains_zero(acb_imagref(z.acb())) && !interval_detail::CertainlyInsideUnitInterval(acb_realref(z.acb()));
}

/// \brief Whether the real interval reaches -1 or below, or 1 or above: where the principal
/// arcsine and arccosine are not analytic.
inline bool MeetsRealAxisOutsideUnitInterval(real_iv_mp const& x)
{
    return !interval_detail::CertainlyInsideUnitInterval(x.arb());
}

/// \brief Whether the box has a point on the imaginary axis at or beyond -i or i: the cuts of the
/// principal arctangent, with its branch points.
inline bool MeetsImaginaryAxisOutsideUnitInterval(complex_iv_mp const& z)
{
    return arb_contains_zero(acb_realref(z.acb())) && !interval_detail::CertainlyInsideUnitInterval(acb_imagref(z.acb()));
}


// ---- printing ----

/// \brief Print Arb's decimal rendering, `[mid +/- rad]`, to the interval's precision.
inline std::ostream& operator<<(std::ostream& out, real_iv_mp const& x)
{
    return out << interval_detail::ArbToDecimal(x.arb(), x.precision());
}

/// \brief Print the two parts as `([re] , [im])`, each in Arb's decimal rendering.
inline std::ostream& operator<<(std::ostream& out, complex_iv_mp const& z)
{
    return out << '(' << interval_detail::ArbToDecimal(acb_realref(z.acb()), z.precision()) << ", "
               << interval_detail::ArbToDecimal(acb_imagref(z.acb()), z.precision()) << ')';
}


// ---- threads ----

/**
\brief Free the calling thread's FLINT caches.  Call it last in any thread that has used the
interval types and is about to end.

FLINT keeps computed constants (pi, e, ...) and scratch memory per thread and frees them only
when asked; a thread that ends without asking leaks them.
*/
inline void ReleaseThreadIntervalCaches() { flint_cleanup(); }


// ---- traits ----

/// \brief `real_iv_mp` is an interval type.
template <> struct IsInterval<real_iv_mp> : std::true_type {};

/// \brief `complex_iv_mp` is an interval type.
template <> struct IsInterval<complex_iv_mp> : std::true_type {};

/// \brief Numeric traits for the real multiprecision interval type.
template <> struct NumTraits<real_iv_mp>
{
    /// \brief The number of significant digits (the current thread precision).
    inline static unsigned NumDigits() { return ThreadPrecision(); }

    /// \brief A ball enclosing the number a decimal string names, at the thread's precision.
    inline static real_iv_mp FromString(std::string const& s) { return real_iv_mp(s); }

    /// \brief A ball enclosing a rational, at the given precision.
    inline static real_iv_mp FromRational(mpq_rational const& n, unsigned precision) { return real_iv_mp(n, precision); }

    using Real = real_iv_mp;        ///< The real companion type.
    using Complex = complex_iv_mp;  ///< The complex companion type.
};

/// \brief Numeric traits for the complex multiprecision interval type.
template <> struct NumTraits<complex_iv_mp>
{
    /// \brief The number of significant digits (the current thread precision).
    inline static unsigned NumDigits() { return ThreadPrecision(); }

    /// \brief A box enclosing the real number a decimal string names, at the thread's precision.
    inline static complex_iv_mp FromString(std::string const& s) { return complex_iv_mp(real_iv_mp(s)); }

    /// \brief A box enclosing the number two decimal strings name, at the thread's precision.
    inline static complex_iv_mp FromString(std::string const& s, std::string const& t) { return complex_iv_mp(s, t); }

    /// \brief A box enclosing a rational, at the given precision.
    inline static complex_iv_mp FromRational(mpq_rational const& n, unsigned precision) { return complex_iv_mp(n, precision); }

    using Real = real_iv_mp;        ///< The real companion type.
    using Complex = complex_iv_mp;  ///< The complex companion type.
};

} // namespace bertini




namespace Eigen {

/**
\brief Eigen's traits for the real multiprecision interval type.

Deliberately not derived from GenericNumTraits: there is no epsilon, dummy_precision, highest or
lowest for an interval, so anything in Eigen that needs one (approximate comparison, the pivoting
decompositions) fails to compile rather than compare intervals as numbers.
*/
template <> struct NumTraits<bertini::real_iv_mp>
{
    using Real = bertini::real_iv_mp;        ///< The real type.
    using NonInteger = bertini::real_iv_mp;  ///< The non-integer type.
    using Literal = bertini::real_iv_mp;     ///< The literal type.
    using Nested = bertini::real_iv_mp;      ///< The nested type.
    enum {
        IsComplex = 0,             ///< Real.
        IsInteger = 0,             ///< Not an integer.
        IsSigned = 1,              ///< Signed.
        RequireInitialization = 1, ///< Construct and destroy every element.
        ReadCost = 20,             ///< Rough relative read cost.
        AddCost = 30,              ///< Rough relative add cost.
        MulCost = 40               ///< Rough relative multiply cost.
    };

    /// \brief The decimal digits Eigen prints with: the thread precision.
    static inline int digits10() { return static_cast<int>(bertini::ThreadPrecision()); }
    /// \brief The decimal digits Eigen prints with: the thread precision.
    static inline int max_digits10() { return static_cast<int>(bertini::ThreadPrecision()); }
};

/**
\brief Eigen's traits for the complex multiprecision interval type.

As for the real type, deliberately without epsilon and its kin.
*/
template <> struct NumTraits<bertini::complex_iv_mp>
{
    using Real = bertini::real_iv_mp;           ///< The real type.
    using NonInteger = bertini::complex_iv_mp;  ///< The non-integer type.
    using Literal = bertini::complex_iv_mp;     ///< The literal type.
    using Nested = bertini::complex_iv_mp;      ///< The nested type.
    enum {
        IsComplex = 1,             ///< Complex.
        IsInteger = 0,             ///< Not an integer.
        IsSigned = 1,              ///< Signed.
        RequireInitialization = 1, ///< Construct and destroy every element.
        ReadCost = 2 * NumTraits<bertini::real_iv_mp>::ReadCost,  ///< Two real reads.
        AddCost = 2 * NumTraits<bertini::real_iv_mp>::AddCost,    ///< Two real adds.
        MulCost = 4 * NumTraits<bertini::real_iv_mp>::MulCost + 2 * NumTraits<bertini::real_iv_mp>::AddCost  ///< A complex multiply.
    };

    /// \brief The decimal digits Eigen prints with: the thread precision.
    static inline int digits10() { return static_cast<int>(bertini::ThreadPrecision()); }
    /// \brief The decimal digits Eigen prints with: the thread precision.
    static inline int max_digits10() { return static_cast<int>(bertini::ThreadPrecision()); }
};

} // namespace Eigen


// ---- matrices.  These come after Eigen's traits for the interval types, which a matrix of them needs. ----

namespace bertini {

namespace interval_detail {
    /// \brief A FLINT matrix of complex boxes, initialized to zeros and cleared on scope exit.
    struct ScopedAcbMat
    {
        acb_mat_t value;  ///< The FLINT matrix.
        /// \brief A matrix of zeros.
        /// \param rows the number of rows.
        /// \param cols the number of columns.
        ScopedAcbMat(slong rows, slong cols) { acb_mat_init(value, rows, cols); }
        ~ScopedAcbMat() { acb_mat_clear(value); }
        ScopedAcbMat(ScopedAcbMat const&) = delete;
        ScopedAcbMat& operator=(ScopedAcbMat const&) = delete;
    };
} // namespace interval_detail

/**
\brief The product of two matrices of complex intervals.

Each entry of the result encloses that entry of the product \f$PQ\f$ for every matrix of points
\f$P\f$ whose entries lie in those of `A` and every matrix of points \f$Q\f$ whose entries lie in
those of `B`.

This is one FLINT call, `acb_mat_mul`, which carries that guarantee and chooses how to multiply by
the size and the precision: a dot product per entry for small matrices, and for large ones a
product of the midpoints with the radii bounded beside it.  It is several times faster than
summing interval products entry by entry, and the enclosure it returns is a different one: neither
contains the other in general.

The result is at the largest precision among the entries of `A` and `B`.

\param A the left factor.
\param B the right factor, with as many rows as `A` has columns.
\return the enclosure of the product, `A.rows()` by `B.cols()`.
\throws InvalidArgument if `A` has a different number of columns than `B` has rows.
*/
inline Mat<complex_iv_mp> MatrixProduct(Mat<complex_iv_mp> const& A, Mat<complex_iv_mp> const& B)
{
    if (A.cols() != B.rows())
        throw InvalidArgument("MatrixProduct: the left factor has " + std::to_string(A.cols())
                                    + " columns and the right factor has " + std::to_string(B.rows()) + " rows.");

    unsigned digits = 0;
    interval_detail::ScopedAcbMat left(A.rows(), A.cols()), right(B.rows(), B.cols()), product(A.rows(), B.cols());
    for (Eigen::Index ii = 0; ii < A.rows(); ++ii)
        for (Eigen::Index jj = 0; jj < A.cols(); ++jj)
        {
            acb_set(acb_mat_entry(left.value, ii, jj), A(ii, jj).acb());
            digits = std::max(digits, A(ii, jj).precision());
        }
    for (Eigen::Index ii = 0; ii < B.rows(); ++ii)
        for (Eigen::Index jj = 0; jj < B.cols(); ++jj)
        {
            acb_set(acb_mat_entry(right.value, ii, jj), B(ii, jj).acb());
            digits = std::max(digits, B(ii, jj).precision());
        }
    digits = interval_detail::ResolveDigits(digits);

    acb_mat_mul(product.value, left.value, right.value, interval_detail::Bits(digits));

    Mat<complex_iv_mp> result(A.rows(), B.cols());
    for (Eigen::Index ii = 0; ii < result.rows(); ++ii)
        for (Eigen::Index jj = 0; jj < result.cols(); ++jj)
        {
            acb_swap(result(ii, jj).acb(), acb_mat_entry(product.value, ii, jj));
            result(ii, jj).working_precision(digits);
        }
    return result;
}

/**
\brief An approximate inverse of a square matrix of multiprecision points.

Floating point arithmetic, not interval arithmetic: the result is not an enclosure and comes with
no bound on its error.  It is for a use that asks for an approximate inverse and nothing more,
such as the matrix \f$Y\f$ of the Krawczyk test, which any matrix may be.

This is one FLINT call, `acb_mat_approx_inv`: an LU factorization with partial pivoting and a
solve, in Arb's floating point numbers at the bits of `digits`.

\param A the matrix, square.
\param inverse receives the approximate inverse, every entry at `digits`.  Left as it was when no
    inverse is computed.
\param digits the working precision, in digits.
\return whether an inverse was computed.  It is not when an entry of `A` is not finite, or when
    the elimination meets a column with no nonzero pivot: a matrix that is exactly singular.  A
    matrix that is singular only up to rounding is inverted, into very large numbers.
\throws InvalidArgument if `A` is not square.
*/
inline bool ApproximateInverse(Mat<complex_mp> const& A, Mat<complex_mp>& inverse, unsigned digits)
{
    if (A.rows() != A.cols())
        throw InvalidArgument("ApproximateInverse: the matrix is " + std::to_string(A.rows())
                                    + " by " + std::to_string(A.cols()) + ", not square.");
    digits = interval_detail::ResolveDigits(digits);
    const Eigen::Index n = A.rows();

    interval_detail::ScopedAcbMat matrix(n, n), result(n, n);
    for (Eigen::Index ii = 0; ii < n; ++ii)
        for (Eigen::Index jj = 0; jj < n; ++jj)
        {
            mpc_srcptr entry = A(ii, jj).backend().data();
            if (!mpfr_number_p(mpc_realref(entry)) || !mpfr_number_p(mpc_imagref(entry)))
                return false;
            arf_set_mpfr(arb_midref(acb_realref(acb_mat_entry(matrix.value, ii, jj))), mpc_realref(entry));
            arf_set_mpfr(arb_midref(acb_imagref(acb_mat_entry(matrix.value, ii, jj))), mpc_imagref(entry));
        }

    if (!acb_mat_approx_inv(result.value, matrix.value, interval_detail::Bits(digits)))
        return false;

    Mat<complex_mp> computed(n, n);
    for (Eigen::Index ii = 0; ii < n; ++ii)
        for (Eigen::Index jj = 0; jj < n; ++jj)
        {
            // FLINT rounded each part to the bits of `digits`, so it is held exactly at `digits`.
            computed(ii, jj).precision(digits);
            mpc_ptr entry = computed(ii, jj).backend().data();
            interval_detail::ArfToMpfr(mpc_realref(entry), arb_midref(acb_realref(acb_mat_entry(result.value, ii, jj))));
            interval_detail::ArfToMpfr(mpc_imagref(entry), arb_midref(acb_imagref(acb_mat_entry(result.value, ii, jj))));
        }
    inverse.swap(computed);
    return true;
}

} // namespace bertini

#endif
