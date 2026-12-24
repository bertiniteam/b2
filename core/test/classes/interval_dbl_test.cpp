//This file is part of Bertini 2.
//
//interval_dbl_test.cpp is free software: you can redistribute it and/or modify
//it under the terms of the GNU General Public License as published by
//the Free Software Foundation, either version 3 of the License, or
//(at your option) any later version.
//
//interval_dbl_test.cpp is distributed in the hope that it will be useful,
//but WITHOUT ANY WARRANTY; without even the implied warranty of
//MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
//GNU General Public License for more details.
//
//You should have received a copy of the GNU General Public License
//along with interval_dbl_test.cpp.  If not, see <http://www.gnu.org/licenses/>.
//
// Copyright(C) Bertini2 Development Team
//
// See <http://www.gnu.org/licenses/> for a copy of the license,
// as well as COPYING.  Bertini2 is provided with permitted
// additional terms in the b2/licenses/ directory.

/**
\file interval_dbl_test.cpp

\brief Tests of the double interval types, real_iv_dbl and complex_iv_dbl (interval_dbl.hpp).

An enclosure is checked against exact rational arithmetic: a double is a rational, so the exact
result of an operation on endpoints is a rational, and "the interval contains it" is an exact
comparison.  For a sum, a difference and a product the extremes over a box of operands are at its
corners, and for a quotient by an interval that stays clear of zero too, so containing every
corner's result is containing every result.  Beside each enclosure is a check that the interval is
narrow: an interval that is the whole real line encloses everything and proves nothing.
*/

#include <boost/test/unit_test.hpp>

#include <cmath>
#include <cstdint>
#include <limits>
#include <sstream>
#include <type_traits>
#include <vector>

#include "bertini2/interval_dbl.hpp"

// This file's helpers and tests, in a namespace of their own so that test files can share a
// translation unit (unity batches, ADR-0106).
namespace interval_dbl_test_tests {

// FLINT blanks __attribute__ under clang-cl; the header must not let that out (see interval_mp.hpp).
#ifdef __attribute__
# error "interval_dbl.hpp leaves FLINT's empty __attribute__ macro defined"
#endif


namespace {

using bertini::real_iv_dbl;
using bertini::complex_iv_dbl;
using bertini::real_iv_mp;
using bertini::complex_iv_mp;
using bertini::real_mp;
using bertini::complex_mp;
using bertini::complex_dbl;
using bertini::mpq_rational;
template <typename T> using Mat = bertini::Mat<T>;

const double infinity = std::numeric_limits<double>::infinity();

mpq_rational Q(long numerator, long denominator = 1) { return mpq_rational(numerator, denominator); }
mpq_rational Exact(double x) { return mpq_rational(x); }
mpq_rational TenToThe(unsigned n) { return mpq_rational(boost::multiprecision::pow(bertini::mpz_int(10), n)); }

// Whether `a < b` is a well-formed expression.
template <typename T, typename = void>
struct HasLessThan : std::false_type {};
template <typename T>
struct HasLessThan<T, decltype(void(std::declval<T const&>() < std::declval<T const&>()))> : std::true_type {};

// A fixed sequence of doubles of many sizes and both signs, the same on every machine: a 64-bit
// linear congruential generator, its high bits made into a significand and a binary exponent.
struct Doubles
{
    std::uint64_t state;
    int exponent_span;

    explicit Doubles(std::uint64_t seed, int span = 40) : state(seed), exponent_span(span) {}

    std::uint64_t Bits()
    {
        state = state * 6364136223846793005ULL + 1442695040888963407ULL;
        return state >> 11;
    }

    double Next()
    {
        const double significand = 1.0 + static_cast<double>(Bits()) / 9007199254740992.0;   // [1, 2)
        const int exponent = static_cast<int>(Bits() % static_cast<std::uint64_t>(2 * exponent_span + 1)) - exponent_span;
        const double size = std::ldexp(significand, exponent);
        return (Bits() & 1ULL) ? -size : size;
    }

    // An interval between two draws; one time in four its endpoints are close together.
    real_iv_dbl Interval()
    {
        double a = Next(), b = Next();
        if (Bits() % 4 == 0)
            b = a * (1.0 + std::ldexp(static_cast<double>(Bits() % 1024), -40));
        return a <= b ? real_iv_dbl(a, b) : real_iv_dbl(b, a);
    }

    complex_iv_dbl Rectangle() { const real_iv_dbl re = Interval(); return complex_iv_dbl(re, Interval()); }
};

std::vector<double> Ends(real_iv_dbl const& x) { return {lower(x), upper(x)}; }

// Whether the interval is narrow next to its own size: a few units in the last place.
bool IsNarrow(real_iv_dbl const& x)
{
    const double size = std::max(std::abs(lower(x)), std::abs(upper(x)));
    return is_finite(x) && upper(x) - lower(x) <= 64 * std::numeric_limits<double>::epsilon() * size;
}

// The point of [a, b] nearest zero, exactly.
mpq_rational NearestZero(real_iv_dbl const& x)
{
    if (lower(x) > 0) return Exact(lower(x));
    if (upper(x) < 0) return Exact(upper(x));
    return mpq_rational(0);
}

const int trials = 2000;

} // namespace


BOOST_AUTO_TEST_SUITE(interval_dbl)


// ---- construction ----

BOOST_AUTO_TEST_CASE(a_double_is_held_exactly)
{
    const real_iv_dbl x(0.1);          // the double nearest 1/10, which is not 1/10
    BOOST_CHECK(is_exact(x));
    BOOST_CHECK_EQUAL(lower(x), 0.1);
    BOOST_CHECK_EQUAL(upper(x), 0.1);
    BOOST_CHECK(contains(x, Exact(0.1)));
    BOOST_CHECK(!contains(x, Q(1, 10)));

    const complex_iv_dbl z(complex_dbl(-2.75, 0.3));
    BOOST_CHECK(is_exact(z));
    BOOST_CHECK(contains(z, complex_dbl(-2.75, 0.3)));
    BOOST_CHECK_EQUAL(lower(z.imag()), 0.3);
}

BOOST_AUTO_TEST_CASE(the_default_is_the_point_zero)
{
    const real_iv_dbl x;
    BOOST_CHECK(is_exact(x));
    BOOST_CHECK_EQUAL(lower(x), 0.0);
    const complex_iv_dbl z;
    BOOST_CHECK(is_exact(z));
    BOOST_CHECK(contains(z, complex_dbl(0, 0)));

    const Mat<complex_iv_dbl> zeros(3, 2);      // Eigen constructs every entry
    for (Eigen::Index i = 0; i < 3; ++i)
        for (Eigen::Index j = 0; j < 2; ++j)
            BOOST_CHECK(is_exact(zeros(i, j)) && contains(zeros(i, j), complex_dbl(0, 0)));
}

BOOST_AUTO_TEST_CASE(a_nan_becomes_the_whole_real_line)
{
    const real_iv_dbl x(std::numeric_limits<double>::quiet_NaN());
    BOOST_CHECK(!is_finite(x));
    BOOST_CHECK_EQUAL(lower(x), -infinity);
    BOOST_CHECK_EQUAL(upper(x), infinity);
    BOOST_CHECK(contains(x, 3.5));
    BOOST_CHECK(contains(x, Q(-22, 7)));
}

BOOST_AUTO_TEST_CASE(an_infinite_double_is_held_and_is_not_finite)
{
    const real_iv_dbl x(infinity);
    BOOST_CHECK(!is_finite(x));
    BOOST_CHECK_EQUAL(lower(x), infinity);
    BOOST_CHECK(!contains(x, Q(5)));
}

BOOST_AUTO_TEST_CASE(an_integer_a_double_holds_is_exact_and_a_larger_one_is_enclosed)
{
    BOOST_CHECK(is_exact(real_iv_dbl(-37)));
    BOOST_CHECK_EQUAL(lower(real_iv_dbl(-37)), -37.0);
    BOOST_CHECK(is_exact(real_iv_dbl(9007199254740992LL)));          // 2^53
    BOOST_CHECK(is_exact(real_iv_dbl(-9007199254740992LL)));
    BOOST_CHECK(is_exact(real_iv_dbl(static_cast<unsigned char>(200))));

    const long long beyond = 9007199254740993LL;                    // 2^53 + 1: no double
    const real_iv_dbl enclosed(beyond);
    BOOST_CHECK(!is_exact(enclosed));
    BOOST_CHECK(contains(enclosed, mpq_rational(beyond)));
    BOOST_CHECK(IsNarrow(enclosed));

    const long long largest = std::numeric_limits<long long>::max(), smallest = std::numeric_limits<long long>::min();
    const unsigned long long largest_unsigned = std::numeric_limits<unsigned long long>::max();
    BOOST_CHECK(contains(real_iv_dbl(largest), mpq_rational(largest)));
    BOOST_CHECK(contains(real_iv_dbl(smallest), mpq_rational(smallest)));
    BOOST_CHECK(contains(real_iv_dbl(largest_unsigned), mpq_rational(largest_unsigned)));
    BOOST_CHECK(IsNarrow(real_iv_dbl(largest)) && IsNarrow(real_iv_dbl(smallest)) && IsNarrow(real_iv_dbl(largest_unsigned)));

    BOOST_CHECK(contains(complex_iv_dbl(beyond).real(), mpq_rational(beyond)));
    BOOST_CHECK(is_exact(complex_iv_dbl(beyond).imag()));
}

BOOST_AUTO_TEST_CASE(endpoints_are_held_exactly_and_must_be_ordered)
{
    const real_iv_dbl x(-1.375, 2.0625);
    BOOST_CHECK_EQUAL(lower(x), -1.375);
    BOOST_CHECK_EQUAL(upper(x), 2.0625);
    BOOST_CHECK(!is_exact(x));
    BOOST_CHECK(is_exact(real_iv_dbl(2.0625, 2.0625)));

    BOOST_CHECK_THROW(real_iv_dbl(2.0625, -1.375), bertini::InvalidArgument);
    BOOST_CHECK_THROW(real_iv_dbl(std::numeric_limits<double>::quiet_NaN(), 1.5), bertini::InvalidArgument);
    BOOST_CHECK_THROW(real_iv_dbl(1.5, std::numeric_limits<double>::quiet_NaN()), bertini::InvalidArgument);
    BOOST_CHECK_NO_THROW(real_iv_dbl(-infinity, 4.5));
}

BOOST_AUTO_TEST_CASE(a_rational_is_enclosed_narrowly)
{
    for (auto const& q : {Q(1, 3), Q(-22, 7), Q(1, 10), mpq_rational("123456789012345678901234567890/7"), Q(1, 1) / mpq_rational("1000000000000000000000000000007")})
    {
        const real_iv_dbl x(q);
        BOOST_CHECK(contains(x, q));
        BOOST_CHECK(!is_exact(x));
        BOOST_CHECK(IsNarrow(x));
        const complex_iv_dbl z(q);
        BOOST_CHECK(contains(z.real(), q));
        BOOST_CHECK(is_exact(z.imag()));
    }
    BOOST_CHECK(contains(real_iv_dbl(Q(3, 8)), Q(3, 8)));            // a rational a double holds
}

BOOST_AUTO_TEST_CASE(a_multiprecision_number_is_enclosed_narrowly)
{
    const bertini::scoped_thread_precision fifty_digits(bertini::ThreadPrecision());
    bertini::SetThreadPrecision(50);
    const real_mp third = real_mp(1) / real_mp(3);                   // 50 digits: no double
    const real_iv_dbl x(third);
    BOOST_CHECK(Exact(lower(x)) <= mpq_rational(third) && mpq_rational(third) <= Exact(upper(x)));
    BOOST_CHECK(lower(x) < upper(x));
    BOOST_CHECK(IsNarrow(x));

    const complex_mp w(real_mp(2) / real_mp(7), real_mp(-5) / real_mp(9));
    const complex_iv_dbl z(w);
    BOOST_CHECK(Exact(lower(z.real())) <= mpq_rational(w.real()) && mpq_rational(w.real()) <= Exact(upper(z.real())));
    BOOST_CHECK(Exact(lower(z.imag())) <= mpq_rational(w.imag()) && mpq_rational(w.imag()) <= Exact(upper(z.imag())));
    BOOST_CHECK(IsNarrow(z.real()) && IsNarrow(z.imag()));
}

BOOST_AUTO_TEST_CASE(a_multiprecision_interval_is_enclosed_outward)
{
    const bertini::scoped_thread_precision forty_digits(bertini::ThreadPrecision());
    bertini::SetThreadPrecision(40);
    const real_iv_mp ball(real_mp(1) / real_mp(3), real_mp(2) / real_mp(3));     // neither end a double
    const real_iv_dbl x(ball);
    BOOST_CHECK(Exact(lower(x)) <= mpq_rational(lower(ball)));
    BOOST_CHECK(mpq_rational(upper(ball)) <= Exact(upper(x)));
    BOOST_CHECK(upper(x) - lower(x) < 0.34);

    const complex_iv_mp box(ball, real_iv_mp(Q(-7, 3), 40));
    const complex_iv_dbl z(box);
    BOOST_CHECK(Exact(lower(z.real())) <= mpq_rational(lower(ball)) && mpq_rational(upper(ball)) <= Exact(upper(z.real())));
    BOOST_CHECK(contains(z.imag(), Q(-7, 3)));
    BOOST_CHECK(IsNarrow(z.imag()));

    real_iv_mp nothing_known = real_iv_mp(1) / real_iv_mp(0);
    BOOST_CHECK(!is_finite(real_iv_dbl(nothing_known)));
    BOOST_CHECK(contains(real_iv_dbl(nothing_known), 12.5));
}


// ---- the four operations on real intervals ----

BOOST_AUTO_TEST_CASE(a_sum_contains_the_sum_of_every_pair_of_endpoints)
{
    Doubles draw(20261223);
    for (int trial = 0; trial < trials; ++trial)
    {
        const real_iv_dbl x = draw.Interval(), y = draw.Interval();
        const real_iv_dbl sum = x + y;
        BOOST_REQUIRE(is_finite(sum));
        for (double a : Ends(x))
            for (double b : Ends(y))
                BOOST_REQUIRE(contains(sum, Exact(a) + Exact(b)));
        BOOST_REQUIRE(upper(sum) - lower(sum) <= (upper(x) - lower(x)) + (upper(y) - lower(y))
                      + 64 * std::numeric_limits<double>::epsilon() * (std::abs(lower(sum)) + std::abs(upper(sum))));
    }
}

BOOST_AUTO_TEST_CASE(a_difference_contains_the_difference_of_every_pair_of_endpoints)
{
    Doubles draw(977);
    for (int trial = 0; trial < trials; ++trial)
    {
        const real_iv_dbl x = draw.Interval(), y = draw.Interval();
        const real_iv_dbl difference = x - y;
        BOOST_REQUIRE(is_finite(difference));
        for (double a : Ends(x))
            for (double b : Ends(y))
                BOOST_REQUIRE(contains(difference, Exact(a) - Exact(b)));
    }
}

BOOST_AUTO_TEST_CASE(a_product_contains_the_product_of_every_pair_of_endpoints)
{
    Doubles draw(31337);
    for (int trial = 0; trial < trials; ++trial)
    {
        const real_iv_dbl x = draw.Interval(), y = draw.Interval();
        const real_iv_dbl product = x * y;
        BOOST_REQUIRE(is_finite(product));
        for (double a : Ends(x))
            for (double b : Ends(y))
                BOOST_REQUIRE(contains(product, Exact(a) * Exact(b)));
    }
}

BOOST_AUTO_TEST_CASE(a_quotient_contains_the_quotient_of_every_pair_of_endpoints)
{
    Doubles draw(4242);
    int divisors_clear_of_zero = 0;
    for (int trial = 0; trial < trials; ++trial)
    {
        const real_iv_dbl x = draw.Interval(), y = draw.Interval();
        const real_iv_dbl quotient = x / y;
        if (contains(y, 0.0))
        {
            BOOST_REQUIRE(!is_finite(quotient));
            BOOST_REQUIRE_EQUAL(lower(quotient), -infinity);
            BOOST_REQUIRE_EQUAL(upper(quotient), infinity);
            continue;
        }
        ++divisors_clear_of_zero;
        BOOST_REQUIRE(is_finite(quotient));
        for (double a : Ends(x))
            for (double b : Ends(y))
                BOOST_REQUIRE(contains(quotient, Exact(a) / Exact(b)));
    }
    BOOST_CHECK(divisors_clear_of_zero > trials / 2);
}

BOOST_AUTO_TEST_CASE(operations_on_points_give_narrow_intervals)
{
    Doubles draw(555);
    for (int trial = 0; trial < trials; ++trial)
    {
        const real_iv_dbl x(draw.Next()), y(draw.Next());
        BOOST_REQUIRE(IsNarrow(x * y));
        BOOST_REQUIRE(IsNarrow(x / y));
        BOOST_REQUIRE(IsNarrow(sqr(x)));
        // a sum of points of opposite sign can cancel, and is narrow next to its operands
        const real_iv_dbl sum = x + y;
        BOOST_REQUIRE(upper(sum) - lower(sum) <= 64 * std::numeric_limits<double>::epsilon() * (std::abs(lower(x)) + std::abs(lower(y))));
    }
}

BOOST_AUTO_TEST_CASE(a_result_is_wider_than_exact_even_when_the_operation_is_exact)
{
    // FLINT moves each end outward whether or not the operation rounded: the documented price
    const real_iv_dbl sum = real_iv_dbl(1.5) + real_iv_dbl(2.25);
    BOOST_CHECK(contains(sum, 3.75));
    BOOST_CHECK(lower(sum) < 3.75 && 3.75 < upper(sum));
    BOOST_CHECK(IsNarrow(sum));
}

BOOST_AUTO_TEST_CASE(a_negative_is_exact)
{
    const real_iv_dbl x(-1.375, 2.0625);
    BOOST_CHECK(identical(-x, real_iv_dbl(-2.0625, 1.375)));
    const complex_iv_dbl z(x, real_iv_dbl(0.3, 0.7));
    BOOST_CHECK(identical(-z, complex_iv_dbl(real_iv_dbl(-2.0625, 1.375), real_iv_dbl(-0.7, -0.3))));
    BOOST_CHECK(identical(conj(z), complex_iv_dbl(x, real_iv_dbl(-0.7, -0.3))));
}

BOOST_AUTO_TEST_CASE(a_square_is_never_below_zero_and_contains_every_square)
{
    Doubles draw(8080);
    for (int trial = 0; trial < trials; ++trial)
    {
        const real_iv_dbl x = draw.Interval();
        const real_iv_dbl square = sqr(x);
        BOOST_REQUIRE(lower(square) >= 0.0);
        for (double a : Ends(x))
            BOOST_REQUIRE(contains(square, Exact(a) * Exact(a)));
        const mpq_rational nearest = NearestZero(x);
        BOOST_REQUIRE(contains(square, nearest * nearest));
        if (contains(x, 0.0))
            BOOST_REQUIRE_EQUAL(lower(square), 0.0);
        BOOST_REQUIRE(contains(x * x, square));                      // the square is the tighter of the two
    }
}

BOOST_AUTO_TEST_CASE(division_by_an_interval_that_holds_zero_is_the_whole_real_line)
{
    const real_iv_dbl x(1.25, 2.5);
    for (auto const& divisor : {real_iv_dbl(-0.5, 0.75), real_iv_dbl(0.0, 0.75), real_iv_dbl(-0.5, 0.0), real_iv_dbl(0.0)})
    {
        const real_iv_dbl quotient = x / divisor;
        BOOST_CHECK(!is_finite(quotient));
        BOOST_CHECK(contains(quotient, -1e300) && contains(quotient, 1e300));
    }
    const complex_iv_dbl z(x, x);
    const complex_iv_dbl around_zero(real_iv_dbl(-0.5, 0.75), real_iv_dbl(-0.25, 0.125));
    BOOST_CHECK(!is_finite(z / around_zero));
    BOOST_CHECK(!is_finite(z / complex_iv_dbl()));
    // zero on the edge of the divisor, and at its corner
    BOOST_CHECK(!is_finite(z / complex_iv_dbl(real_iv_dbl(0.0, 0.75), real_iv_dbl(-0.25, 0.125))));
    BOOST_CHECK(!is_finite(z / complex_iv_dbl(real_iv_dbl(0.0, 0.75), real_iv_dbl(0.0, 0.125))));
}

BOOST_AUTO_TEST_CASE(overflow_gives_an_infinite_end_and_underflow_still_encloses)
{
    const real_iv_dbl huge(1.5e200), tiny(1.5e-200);
    const real_iv_dbl overflowed = huge * huge;
    BOOST_CHECK(!is_finite(overflowed));
    BOOST_CHECK_EQUAL(upper(overflowed), infinity);
    BOOST_CHECK(lower(overflowed) >= 1e300);                         // and the lower end is still a bound

    const real_iv_dbl underflowed = tiny * tiny;                     // the exact product is far below the smallest double
    BOOST_CHECK(is_finite(underflowed));
    BOOST_CHECK(contains(underflowed, Exact(1.5e-200) * Exact(1.5e-200)));
    BOOST_CHECK(upper(underflowed) > 0.0);
    BOOST_CHECK(upper(underflowed) < 1e-300);

    const double smallest = std::numeric_limits<double>::denorm_min();
    const real_iv_dbl subnormal = real_iv_dbl(smallest) * real_iv_dbl(0.5);
    BOOST_CHECK(contains(subnormal, Exact(smallest) / 2));

    const double largest = std::numeric_limits<double>::max();
    const real_iv_dbl sum = real_iv_dbl(largest) + real_iv_dbl(largest);
    BOOST_CHECK(!is_finite(sum));
    BOOST_CHECK(contains(sum, 2 * Exact(largest)));
}

BOOST_AUTO_TEST_CASE(an_interval_with_an_infinite_end_keeps_enclosing)
{
    const real_iv_dbl half_line(2.5, infinity), x(-3.0, 4.0), positive(0.5, 4.0);
    BOOST_CHECK(contains(half_line + x, Q(1, 2)) && !is_finite(half_line + x));
    BOOST_CHECK(contains(half_line * positive, Q(5, 4)) && contains(half_line * positive, TenToThe(400)));
    const real_iv_dbl product = half_line * x;                       // every real number is such a product
    BOOST_CHECK(contains(product, Q(-1000)) && contains(product, Q(1000)));
    const real_iv_dbl zero_times_infinity = real_iv_dbl(0.0) * half_line;
    BOOST_CHECK(contains(zero_times_infinity, Q(0)));
    const real_iv_dbl quotient = positive / half_line;               // (0, 1.6]
    BOOST_CHECK(contains(quotient, Q(8, 5)) && contains(quotient, Q(1, 1000000)));
    const real_iv_dbl everything(-infinity, infinity);
    BOOST_CHECK(!is_finite(everything - everything));
    BOOST_CHECK(contains(everything - everything, Q(7)));
    BOOST_CHECK(contains(everything / everything, Q(7)));
}


// ---- the point zero is exact ----

BOOST_AUTO_TEST_CASE(sums_and_differences_with_the_point_zero_are_the_other_operand)
{
    Doubles draw(1009);
    const real_iv_dbl zero, negative_zero(-0.0);
    for (int trial = 0; trial < 200; ++trial)
    {
        const real_iv_dbl x = draw.Interval();
        BOOST_REQUIRE(identical(x + zero, x));
        BOOST_REQUIRE(identical(zero + x, x));
        BOOST_REQUIRE(identical(x - zero, x));
        BOOST_REQUIRE(identical(zero - x, -x));
        BOOST_REQUIRE(identical(x + negative_zero, x));
        real_iv_dbl compound = x;
        compound += zero;
        BOOST_REQUIRE(identical(compound, x));
        compound -= zero;
        BOOST_REQUIRE(identical(compound, x));
        real_iv_dbl out;
        AddInPlace(out, zero, x);
        BOOST_REQUIRE(identical(out, x));
        SubtractInPlace(out, zero, x);
        BOOST_REQUIRE(identical(out, -x));
    }
    BOOST_CHECK(identical(zero + zero, zero));
    BOOST_CHECK(identical(zero - zero, zero));
    const real_iv_dbl half_line(2.5, infinity);
    BOOST_CHECK(identical(half_line + zero, half_line));
    // an interval that holds zero and is not the point zero is no identity
    const real_iv_dbl around_zero(-0.5, 0.75), x(1.25, 2.5);
    BOOST_CHECK(!identical(x + around_zero, x));
    BOOST_CHECK(!identical(x + real_iv_dbl(0.0, 0.0625), x));
}

BOOST_AUTO_TEST_CASE(products_quotients_squares_and_roots_of_the_point_zero_are_the_point_zero)
{
    Doubles draw(2003);
    const real_iv_dbl zero, negative_zero(-0.0);
    for (int trial = 0; trial < 200; ++trial)
    {
        const real_iv_dbl x = draw.Interval();
        BOOST_REQUIRE((x * zero) == zero);
        BOOST_REQUIRE((zero * x) == zero);
        BOOST_REQUIRE((negative_zero * x) == zero);
        real_iv_dbl compound = x;
        compound *= zero;
        BOOST_REQUIRE(compound == zero);
        real_iv_dbl out;
        MultiplyInPlace(out, x, zero);
        BOOST_REQUIRE(out == zero);
        if (!contains(x, 0.0))
        {
            BOOST_REQUIRE((zero / x) == zero);
            DivideInPlace(out, zero, x);
            BOOST_REQUIRE(out == zero);
        }
        else
            BOOST_REQUIRE(!is_finite(zero / x));                     // zero over an interval holding zero proves nothing
    }
    BOOST_CHECK(sqr(zero) == zero);
    BOOST_CHECK(sqrt(zero) == zero);
    BOOST_CHECK(abs(zero) == zero);
    BOOST_CHECK(abs(complex_iv_dbl()) == zero);
    BOOST_CHECK((zero * zero) == zero);
    BOOST_CHECK(pow(zero, 3) == zero);
    BOOST_CHECK(!is_finite(zero / zero));

    // the point zero times an interval that is not finite is left to FLINT: it holds zero and is not claimed exact
    const real_iv_dbl half_line(2.5, infinity), everything(-infinity, infinity);
    BOOST_CHECK(contains(zero * half_line, 0.0));
    BOOST_CHECK(contains(zero * everything, 0.0));
    BOOST_CHECK((zero / half_line) == zero);                         // every point of the divisor is finite and not zero

    // an interval that holds zero and is not the point zero is no identity: the product has width
    const real_iv_dbl x(1.25, 2.5);
    BOOST_CHECK(!((x * real_iv_dbl(0.0, 0.0625)) == zero));
    BOOST_CHECK(!is_exact(x * real_iv_dbl(-0.0625, 0.0625)));
}

BOOST_AUTO_TEST_CASE(rectangles_on_the_real_axis_stay_on_it)
{
    Doubles draw(3001, 6);
    const real_iv_dbl zero;
    for (int trial = 0; trial < 300; ++trial)
    {
        const complex_iv_dbl a(draw.Interval()), b(draw.Interval()), c(draw.Interval());
        BOOST_REQUIRE((a * b).imag() == zero);
        BOOST_REQUIRE((a + b).imag() == zero);
        BOOST_REQUIRE((a - b).imag() == zero);
        BOOST_REQUIRE((a * b + c).imag() == zero);
        BOOST_REQUIRE(pow(a, 5).imag() == zero);
        if (!contains(b.real(), 0.0))
            BOOST_REQUIRE((a / b).imag() == zero);
        // the real part is the real product: nothing was widened by the zeros beside it
        BOOST_REQUIRE(identical((a * b).real(), a.real() * b.real()));
    }
    // a purely imaginary rectangle squared is on the real axis
    const complex_iv_dbl on_the_imaginary_axis(zero, real_iv_dbl(1.25, 2.5));
    BOOST_CHECK((on_the_imaginary_axis * on_the_imaginary_axis).imag() == zero);
    BOOST_CHECK(upper((on_the_imaginary_axis * on_the_imaginary_axis).real()) < 0.0);

    Mat<complex_iv_dbl> A(2, 2), B(2, 2);
    A << complex_iv_dbl(real_iv_dbl(1.25, 1.5)), complex_iv_dbl(2), complex_iv_dbl(real_iv_dbl(-3.5, -3.25)), complex_iv_dbl(4);
    B << complex_iv_dbl(0), complex_iv_dbl(1), complex_iv_dbl(real_iv_dbl(5.0, 5.25)), complex_iv_dbl(-2);
    const Mat<complex_iv_dbl> AB = MatrixProduct(A, B);
    for (Eigen::Index i = 0; i < 2; ++i)
        for (Eigen::Index j = 0; j < 2; ++j)
            BOOST_CHECK(AB(i, j).imag() == zero);
}


// ---- the square root and the moduli ----

BOOST_AUTO_TEST_CASE(a_square_root_contains_the_roots_of_both_ends)
{
    Doubles draw(1618);
    for (int trial = 0; trial < trials; ++trial)
    {
        const real_iv_dbl x = abs(draw.Interval());
        const real_iv_dbl root = sqrt(x);
        BOOST_REQUIRE(is_finite(root));
        BOOST_REQUIRE(lower(root) >= 0.0);
        // lower^2 <= a and b <= upper^2, exactly
        BOOST_REQUIRE(Exact(lower(root)) * Exact(lower(root)) <= Exact(lower(x)));
        BOOST_REQUIRE(Exact(upper(x)) <= Exact(upper(root)) * Exact(upper(root)));
        // and narrow: each end within a few units in the last place of the processor's root
        BOOST_REQUIRE(std::sqrt(lower(x)) - lower(root) <= 16 * std::numeric_limits<double>::epsilon() * std::sqrt(lower(x)));
        BOOST_REQUIRE(upper(root) - std::sqrt(upper(x)) <= 16 * std::numeric_limits<double>::epsilon() * std::sqrt(upper(x)));
    }
}

BOOST_AUTO_TEST_CASE(a_square_root_at_zero_below_zero_and_of_squares)
{
    const real_iv_dbl root_of_zero = sqrt(real_iv_dbl(0.0));
    BOOST_CHECK_EQUAL(lower(root_of_zero), 0.0);
    BOOST_CHECK(upper(root_of_zero) < 1e-150);

    BOOST_CHECK(!is_finite(sqrt(real_iv_dbl(-0.25, 4.0))));
    BOOST_CHECK(!is_finite(sqrt(real_iv_dbl(-4.0, -0.25))));
    BOOST_CHECK(!is_finite(sqrt(real_iv_dbl(-std::numeric_limits<double>::denorm_min(), 4.0))));

    const real_iv_dbl root_of_two = sqrt(real_iv_dbl(2));
    BOOST_CHECK(Exact(lower(root_of_two)) * Exact(lower(root_of_two)) < 2);
    BOOST_CHECK(Exact(upper(root_of_two)) * Exact(upper(root_of_two)) > 2);
    BOOST_CHECK(IsNarrow(root_of_two));
    BOOST_CHECK(contains(sqrt(real_iv_dbl(6.25)), 2.5));              // an exact root is inside, not on an end
    BOOST_CHECK(lower(sqrt(real_iv_dbl(6.25))) < 2.5 && 2.5 < upper(sqrt(real_iv_dbl(6.25))));

    const real_iv_dbl to_infinity = sqrt(real_iv_dbl(4.0, infinity));
    BOOST_CHECK(!is_finite(to_infinity));
    BOOST_CHECK(lower(to_infinity) <= 2.0 && lower(to_infinity) > 1.99);
}

BOOST_AUTO_TEST_CASE(the_absolute_value_of_a_real_interval_reads_its_ends)
{
    BOOST_CHECK(identical(abs(real_iv_dbl(1.25, 2.5)), real_iv_dbl(1.25, 2.5)));
    BOOST_CHECK(identical(abs(real_iv_dbl(-2.5, -1.25)), real_iv_dbl(1.25, 2.5)));
    BOOST_CHECK(identical(abs(real_iv_dbl(-2.5, 1.25)), real_iv_dbl(0.0, 2.5)));
    BOOST_CHECK(identical(abs(real_iv_dbl(-1.25, 2.5)), real_iv_dbl(0.0, 2.5)));
    BOOST_CHECK(identical(abs(real_iv_dbl(-2.5, 0.0)), real_iv_dbl(0.0, 2.5)));
    BOOST_CHECK(identical(abs(real_iv_dbl(-infinity, 1.25)), real_iv_dbl(0.0, infinity)));
}

BOOST_AUTO_TEST_CASE(a_modulus_contains_the_modulus_of_every_point_of_the_rectangle)
{
    Doubles draw(2718);
    for (int trial = 0; trial < trials; ++trial)
    {
        const complex_iv_dbl z = draw.Rectangle();
        const real_iv_dbl modulus = abs(z);
        BOOST_REQUIRE(is_finite(modulus));
        BOOST_REQUIRE(lower(modulus) >= 0.0);
        // the largest modulus is at a corner; the smallest at the point nearest zero
        const mpq_rational upper_squared = Exact(upper(modulus)) * Exact(upper(modulus));
        for (double a : Ends(z.real()))
            for (double b : Ends(z.imag()))
                BOOST_REQUIRE(Exact(a) * Exact(a) + Exact(b) * Exact(b) <= upper_squared);
        const mpq_rational re = NearestZero(z.real()), im = NearestZero(z.imag());
        BOOST_REQUIRE(Exact(lower(modulus)) * Exact(lower(modulus)) <= re * re + im * im);
    }
}

BOOST_AUTO_TEST_CASE(the_modulus_of_a_rectangle_holding_zero_starts_at_zero)
{
    const complex_iv_dbl around_zero(real_iv_dbl(-0.5, 0.75), real_iv_dbl(-0.25, 0.125));
    const real_iv_dbl modulus = abs(around_zero);
    BOOST_CHECK(is_finite(modulus));
    BOOST_CHECK_EQUAL(lower(modulus), 0.0);
    BOOST_CHECK(upper(modulus) >= std::sqrt(0.75 * 0.75 + 0.25 * 0.25));
    BOOST_CHECK(upper(modulus) < 0.8);

    const real_iv_dbl of_zero = abs(complex_iv_dbl());
    BOOST_CHECK(is_finite(of_zero));
    BOOST_CHECK_EQUAL(lower(of_zero), 0.0);
    BOOST_CHECK(upper(of_zero) < 1e-150);

    // 3 + 4i, whose modulus is exactly 5
    const real_iv_dbl five = abs(complex_iv_dbl(complex_dbl(3, 4)));
    BOOST_CHECK(contains(five, 5.0));
    BOOST_CHECK(IsNarrow(five));

    BOOST_CHECK(!is_finite(abs(complex_iv_dbl(real_iv_dbl(1.0, infinity), real_iv_dbl(2.0)))));
}


// ---- the complex rectangle ----

BOOST_AUTO_TEST_CASE(a_complex_sum_and_difference_contain_every_corner)
{
    Doubles draw(60221);
    for (int trial = 0; trial < trials / 4; ++trial)
    {
        const complex_iv_dbl z = draw.Rectangle(), w = draw.Rectangle();
        const complex_iv_dbl sum = z + w, difference = z - w;
        for (double a : Ends(z.real())) for (double c : Ends(w.real()))
        {
            BOOST_REQUIRE(contains(sum.real(), Exact(a) + Exact(c)));
            BOOST_REQUIRE(contains(difference.real(), Exact(a) - Exact(c)));
        }
        for (double b : Ends(z.imag())) for (double d : Ends(w.imag()))
        {
            BOOST_REQUIRE(contains(sum.imag(), Exact(b) + Exact(d)));
            BOOST_REQUIRE(contains(difference.imag(), Exact(b) - Exact(d)));
        }
    }
}

BOOST_AUTO_TEST_CASE(a_complex_product_contains_the_product_at_every_corner)
{
    // ac - bd and ad + bc are linear in each of a, b, c, d, so their extremes are at corners
    Doubles draw(137);
    for (int trial = 0; trial < trials / 2; ++trial)
    {
        const complex_iv_dbl z = draw.Rectangle(), w = draw.Rectangle();
        const complex_iv_dbl product = z * w;
        BOOST_REQUIRE(is_finite(product));
        for (double a : Ends(z.real())) for (double b : Ends(z.imag()))
            for (double c : Ends(w.real())) for (double d : Ends(w.imag()))
            {
                BOOST_REQUIRE(contains(product.real(), Exact(a) * Exact(c) - Exact(b) * Exact(d)));
                BOOST_REQUIRE(contains(product.imag(), Exact(a) * Exact(d) + Exact(b) * Exact(c)));
            }
    }
}

BOOST_AUTO_TEST_CASE(a_complex_product_of_points_is_narrow)
{
    // (2 + 3i)(5 - 7i) = 31 + i
    const complex_iv_dbl product = complex_iv_dbl(complex_dbl(2, 3)) * complex_iv_dbl(complex_dbl(5, -7));
    BOOST_CHECK(contains(product, complex_dbl(31, 1)));
    BOOST_CHECK(upper(product.real()) - lower(product.real()) < 1e-12);
    BOOST_CHECK(upper(product.imag()) - lower(product.imag()) < 1e-12);
}

BOOST_AUTO_TEST_CASE(a_complex_quotient_contains_the_quotient_at_sample_points)
{
    Doubles draw(299792458, 6);
    int tested = 0;
    for (int trial = 0; trial < trials; ++trial)
    {
        const complex_iv_dbl z = draw.Rectangle(), w = draw.Rectangle();
        const complex_iv_dbl quotient = z / w;
        if (contains(w, complex_dbl(0, 0)))
        {
            BOOST_REQUIRE(!is_finite(quotient));
            continue;
        }
        if (!is_finite(quotient))
            continue;                                               // the divisor's parts both hold zero's coordinate: c^2 + d^2 reaches 0 in the enclosure
        ++tested;
        // corners, and the points a third and two thirds of the way across each part
        auto samples = [](real_iv_dbl const& x){
            const mpq_rational a = Exact(lower(x)), b = Exact(upper(x));
            return std::vector<mpq_rational>{a, a + (b - a) / 3, a + 2 * (b - a) / 3, b};
        };
        for (auto const& a : samples(z.real())) for (auto const& b : samples(z.imag()))
            for (auto const& c : samples(w.real())) for (auto const& d : samples(w.imag()))
            {
                const mpq_rational size = c * c + d * d;
                BOOST_REQUIRE(contains(quotient.real(), (a * c + b * d) / size));
                BOOST_REQUIRE(contains(quotient.imag(), (b * c - a * d) / size));
            }
    }
    BOOST_CHECK(tested > trials / 8);
}

BOOST_AUTO_TEST_CASE(a_complex_quotient_of_points_is_narrow)
{
    // (2 + 3i) / (5 - 7i) = (-11 + 29i) / 74
    const complex_iv_dbl quotient = complex_iv_dbl(complex_dbl(2, 3)) / complex_iv_dbl(complex_dbl(5, -7));
    BOOST_CHECK(contains(quotient.real(), Q(-11, 74)));
    BOOST_CHECK(contains(quotient.imag(), Q(29, 74)));
    BOOST_CHECK(IsNarrow(quotient.real()) && IsNarrow(quotient.imag()));
}

BOOST_AUTO_TEST_CASE(operations_mixing_a_rectangle_and_a_real_interval_contain_every_corner)
{
    Doubles draw(8128);
    for (int trial = 0; trial < trials / 4; ++trial)
    {
        const complex_iv_dbl z = draw.Rectangle();
        const real_iv_dbl r = draw.Interval();
        const bool r_clear_of_zero = !contains(r, 0.0);
        for (double a : Ends(z.real())) for (double b : Ends(z.imag())) for (double c : Ends(r))
        {
            const mpq_rational A = Exact(a), B = Exact(b), C = Exact(c);
            BOOST_REQUIRE(contains((z + r).real(), A + C) && contains((z + r).imag(), B));
            BOOST_REQUIRE(contains((r + z).real(), A + C) && contains((r + z).imag(), B));
            BOOST_REQUIRE(contains((z - r).real(), A - C) && contains((z - r).imag(), B));
            BOOST_REQUIRE(contains((r - z).real(), C - A) && contains((r - z).imag(), -B));
            BOOST_REQUIRE(contains((z * r).real(), A * C) && contains((z * r).imag(), B * C));
            BOOST_REQUIRE(contains((r * z).real(), A * C) && contains((r * z).imag(), B * C));
            if (r_clear_of_zero)
                BOOST_REQUIRE(contains((z / r).real(), A / C) && contains((z / r).imag(), B / C));
            const complex_iv_dbl r_over_z = r / z;
            if (is_finite(r_over_z))
            {
                const mpq_rational size = A * A + B * B;
                BOOST_REQUIRE(contains(r_over_z.real(), C * A / size) && contains(r_over_z.imag(), -C * B / size));
            }
        }
        // the imaginary part of a sum with a real interval is untouched, not widened
        BOOST_REQUIRE(identical((z + r).imag(), z.imag()));
        BOOST_REQUIRE(identical((z - r).imag(), z.imag()));
    }
}


// ---- integer powers ----

BOOST_AUTO_TEST_CASE(an_integer_power_of_a_real_interval_contains_every_power)
{
    Doubles draw(65537, 8);
    for (int trial = 0; trial < trials / 2; ++trial)
    {
        const real_iv_dbl x = draw.Interval();
        auto power = [](mpq_rational const& base, int n){ mpq_rational r(1); for (int k = 0; k < n; ++k) r *= base; return r; };
        const mpq_rational nearest = NearestZero(x);
        for (int n : {1, 2, 3, 6, 7})
        {
            const real_iv_dbl p = pow(x, n);
            BOOST_REQUIRE(is_finite(p));
            for (double a : Ends(x))
                BOOST_REQUIRE(contains(p, power(Exact(a), n)));
            BOOST_REQUIRE(contains(p, power(nearest, n)));           // the smallest even power is here
        }
        if (!contains(x, 0.0))
        {
            const real_iv_dbl reciprocal_cube = pow(x, -3);
            BOOST_REQUIRE(is_finite(reciprocal_cube));
            for (double a : Ends(x))
                BOOST_REQUIRE(contains(reciprocal_cube, 1 / power(Exact(a), 3)));
        }
        else
            BOOST_REQUIRE(!is_finite(pow(x, -3)));
    }
}

BOOST_AUTO_TEST_CASE(integer_powers_at_the_edges)
{
    const real_iv_dbl x(-1.375, 2.0625);
    BOOST_CHECK(pow(x, 0) == real_iv_dbl(1));
    BOOST_CHECK(pow(complex_iv_dbl(x, x), 0) == complex_iv_dbl(1));
    BOOST_CHECK(contains(pow(x, 1), x));
    BOOST_CHECK(lower(pow(x, 2)) >= 0.0);                            // an even power of a real interval is not below zero
    BOOST_CHECK(lower(pow(x, 6)) >= 0.0);
    BOOST_CHECK(contains(pow(x, 2), Q(0)));
    BOOST_CHECK(contains(pow(real_iv_dbl(3), 40), mpq_rational("12157665459056928801")));
    BOOST_CHECK(contains(pow(real_iv_dbl(2), static_cast<long long>(-10)), Q(1, 1024)));
    BOOST_CHECK(contains(pow(real_iv_dbl(-2), static_cast<unsigned>(5)), Q(-32)));
}

BOOST_AUTO_TEST_CASE(an_integer_power_of_a_rectangle_contains_the_power_at_its_corners)
{
    Doubles draw(271828, 4);
    for (int trial = 0; trial < trials / 4; ++trial)
    {
        const complex_iv_dbl z = draw.Rectangle();
        const complex_iv_dbl cube = pow(z, 3), fifth = pow(z, 5);
        for (double a : Ends(z.real())) for (double b : Ends(z.imag()))
        {
            const mpq_rational A = Exact(a), B = Exact(b);
            // (a + bi)^3 = (a^3 - 3ab^2) + (3a^2 b - b^3) i
            BOOST_REQUIRE(contains(cube.real(), A * A * A - 3 * A * B * B));
            BOOST_REQUIRE(contains(cube.imag(), 3 * A * A * B - B * B * B));
            // (a + bi)^5 = (a^5 - 10 a^3 b^2 + 5 a b^4) + (5 a^4 b - 10 a^2 b^3 + b^5) i
            BOOST_REQUIRE(contains(fifth.real(), A*A*A*A*A - 10 * A*A*A * B*B + 5 * A * B*B*B*B));
            BOOST_REQUIRE(contains(fifth.imag(), 5 * A*A*A*A * B - 10 * A*A * B*B*B + B*B*B*B*B));
        }
    }
    // (1 + 2i)^-2 = 1 / (-3 + 4i) = (-3 - 4i) / 25
    const complex_iv_dbl reciprocal_square = pow(complex_iv_dbl(complex_dbl(1, 2)), -2);
    BOOST_CHECK(contains(reciprocal_square.real(), Q(-3, 25)) && contains(reciprocal_square.imag(), Q(-4, 25)));
    BOOST_CHECK(!is_finite(pow(complex_iv_dbl(real_iv_dbl(-1.0, 1.0), real_iv_dbl(-1.0, 1.0)), -1)));
}


// ---- in-place forms ----

BOOST_AUTO_TEST_CASE(in_place_forms_agree_with_the_operators_and_allow_the_result_to_be_an_operand)
{
    Doubles draw(9973);
    for (int trial = 0; trial < 200; ++trial)
    {
        const real_iv_dbl x = draw.Interval(), y = draw.Interval();
        real_iv_dbl out;
        AddInPlace(out, x, y);       BOOST_REQUIRE(identical(out, x + y));
        SubtractInPlace(out, x, y);  BOOST_REQUIRE(identical(out, x - y));
        MultiplyInPlace(out, x, y);  BOOST_REQUIRE(identical(out, x * y));
        DivideInPlace(out, x, y);    BOOST_REQUIRE(identical(out, x / y));
        NegateInPlace(out, x);       BOOST_REQUIRE(identical(out, -x));
        out = x; MultiplyInPlace(out, out, out); BOOST_REQUIRE(identical(out, x * x));
        out = x; SubtractInPlace(out, y, out);   BOOST_REQUIRE(identical(out, y - x));
        real_iv_dbl compound = x;
        compound += y; BOOST_REQUIRE(identical(compound, x + y));
        compound = x; compound -= y; BOOST_REQUIRE(identical(compound, x - y));
        compound = x; compound *= y; BOOST_REQUIRE(identical(compound, x * y));
        compound = x; compound /= y; BOOST_REQUIRE(identical(compound, x / y));

        const complex_iv_dbl z = draw.Rectangle(), w = draw.Rectangle();
        complex_iv_dbl result;
        AddInPlace(result, z, w);       BOOST_REQUIRE(identical(result, z + w));
        SubtractInPlace(result, z, w);  BOOST_REQUIRE(identical(result, z - w));
        MultiplyInPlace(result, z, w);  BOOST_REQUIRE(identical(result, z * w));
        DivideInPlace(result, z, w);    BOOST_REQUIRE(identical(result, z / w));
        NegateInPlace(result, z);       BOOST_REQUIRE(identical(result, -z));
        result = z; MultiplyInPlace(result, result, result); BOOST_REQUIRE(identical(result, z * z));
        result = z; DivideInPlace(result, w, result);        BOOST_REQUIRE(identical(result, w / z));
        AddInPlace(result, z, x);       BOOST_REQUIRE(identical(result, z + x));
        AddInPlace(result, x, z);       BOOST_REQUIRE(identical(result, x + z));
        SubtractInPlace(result, z, x);  BOOST_REQUIRE(identical(result, z - x));
        SubtractInPlace(result, x, z);  BOOST_REQUIRE(identical(result, x - z));
        MultiplyInPlace(result, z, x);  BOOST_REQUIRE(identical(result, z * x));
        MultiplyInPlace(result, x, z);  BOOST_REQUIRE(identical(result, x * z));
        DivideInPlace(result, z, x);    BOOST_REQUIRE(identical(result, z / x));
        DivideInPlace(result, x, z);    BOOST_REQUIRE(identical(result, x / z));
        complex_iv_dbl compound_z = z;
        compound_z += w; BOOST_REQUIRE(identical(compound_z, z + w));
        compound_z = z; compound_z -= w; BOOST_REQUIRE(identical(compound_z, z - w));
        compound_z = z; compound_z *= w; BOOST_REQUIRE(identical(compound_z, z * w));
        compound_z = z; compound_z /= w; BOOST_REQUIRE(identical(compound_z, z / w));
    }
}


// ---- queries ----

BOOST_AUTO_TEST_CASE(containment_and_overlap_read_the_ends)
{
    const real_iv_dbl x(-1.375, 2.0625);
    BOOST_CHECK(contains(x, -1.375) && contains(x, 2.0625) && contains(x, 0.3));
    BOOST_CHECK(!contains(x, std::nextafter(2.0625, 3.0)) && !contains(x, std::nextafter(-1.375, -2.0)));
    BOOST_CHECK(!contains(x, std::numeric_limits<double>::quiet_NaN()));
    BOOST_CHECK(contains(x, x));
    BOOST_CHECK(contains(x, real_iv_dbl(-1.375, 0.0)) && !contains(real_iv_dbl(-1.375, 0.0), x));
    BOOST_CHECK(contains(x, Q(33, 16)) && !contains(x, Q(33, 16) + Q(1, 1000000007)));
    BOOST_CHECK(contains(real_iv_dbl(-infinity, 2.0), -TenToThe(500)) && !contains(real_iv_dbl(-infinity, 2.0), Q(3)));

    BOOST_CHECK(overlaps(x, real_iv_dbl(2.0625, 5.0)));                // one shared point
    BOOST_CHECK(!overlaps(x, real_iv_dbl(std::nextafter(2.0625, 3.0), 5.0)));
    BOOST_CHECK(overlaps(real_iv_dbl(2.0625, 5.0), x));

    const complex_iv_dbl z(x, real_iv_dbl(0.25, 0.75));
    BOOST_CHECK(contains(z, complex_dbl(2.0625, 0.25)));               // a corner
    BOOST_CHECK(!contains(z, complex_dbl(2.0625, 0.8)));
    BOOST_CHECK(contains(z, complex_iv_dbl(real_iv_dbl(0.0, 1.0), real_iv_dbl(0.5))));
    BOOST_CHECK(!contains(z, complex_iv_dbl(real_iv_dbl(0.0, 1.0), real_iv_dbl(0.5, 0.875))));
    BOOST_CHECK(overlaps(z, complex_iv_dbl(real_iv_dbl(2.0625, 3.0), real_iv_dbl(0.75, 1.0))));     // corners touch
    BOOST_CHECK(!overlaps(z, complex_iv_dbl(real_iv_dbl(0.0, 1.0), real_iv_dbl(0.875, 1.0))));      // real parts overlap, imaginary do not
}

BOOST_AUTO_TEST_CASE(equality_means_certainly_equal_and_there_is_no_order)
{
    const real_iv_dbl point(2.5), same_point(2.5), wide(2.0, 3.0);
    BOOST_CHECK(point == same_point);
    BOOST_CHECK(!(point != same_point));
    BOOST_CHECK(!(wide == wide));                                     // the same interval, not certainly the same number
    BOOST_CHECK(wide != wide);
    BOOST_CHECK(identical(wide, wide));
    BOOST_CHECK(!identical(wide, real_iv_dbl(2.0, std::nextafter(3.0, 4.0))));
    BOOST_CHECK(complex_iv_dbl(complex_dbl(1.5, -2.5)) == complex_iv_dbl(complex_dbl(1.5, -2.5)));
    BOOST_CHECK(complex_iv_dbl(complex_dbl(1.5, -2.5)) != complex_iv_dbl(complex_dbl(1.5, 2.5)));
    BOOST_CHECK(complex_iv_dbl(wide, point) != complex_iv_dbl(wide, point));

    BOOST_CHECK(!HasLessThan<real_iv_dbl>::value);
    BOOST_CHECK(!HasLessThan<complex_iv_dbl>::value);
    BOOST_CHECK((!std::is_convertible<double, real_iv_dbl>::value));
    BOOST_CHECK((!std::is_convertible<real_iv_dbl, double>::value));
    BOOST_CHECK((!std::is_convertible<real_iv_dbl, complex_iv_dbl>::value));
    BOOST_CHECK((!std::is_convertible<int, complex_iv_dbl>::value));
}

BOOST_AUTO_TEST_CASE(the_middle_is_a_point_of_the_interval)
{
    Doubles draw(4099);
    for (int trial = 0; trial < trials; ++trial)
    {
        const real_iv_dbl x = draw.Interval();
        BOOST_REQUIRE(contains(x, mid(x)));
        BOOST_REQUIRE(Exact(rad(x)) >= (Exact(upper(x)) - Exact(lower(x))) / 2);
    }
    BOOST_CHECK_EQUAL(mid(real_iv_dbl(2.5)), 2.5);
    BOOST_CHECK_EQUAL(mid(real_iv_dbl(-1.0, 3.0)), 1.0);

    // neighbouring doubles: the middle is one of them
    const double a = 1.0, b = std::nextafter(1.0, 2.0);
    BOOST_CHECK(mid(real_iv_dbl(a, b)) == a || mid(real_iv_dbl(a, b)) == b);

    // the sum of the ends overflows; the middle is still finite and inside
    const real_iv_dbl huge(1.7e308, 1.75e308);
    BOOST_CHECK(std::isfinite(mid(huge)));
    BOOST_CHECK(contains(huge, mid(huge)));

    BOOST_CHECK(std::isnan(mid(real_iv_dbl(2.0, infinity))));
    const complex_iv_dbl z(real_iv_dbl(-1.0, 3.0), real_iv_dbl(0.25, 0.75));
    BOOST_CHECK(mid(z) == complex_dbl(1.0, 0.5));
    BOOST_CHECK(contains(z, mid(z)));
}

BOOST_AUTO_TEST_CASE(the_precision_is_a_doubles_and_stays_so)
{
    real_iv_dbl x(2.5);
    complex_iv_dbl z(2.5);
    BOOST_CHECK_EQUAL(bertini::Precision(x), 16u);
    BOOST_CHECK_EQUAL(bertini::Precision(z), 16u);
    BOOST_CHECK_EQUAL(x.precision(), 16u);
    BOOST_CHECK_EQUAL(z.precision(), 16u);
    BOOST_CHECK_NO_THROW(bertini::Precision(x, 16));
    BOOST_CHECK_NO_THROW(bertini::Precision(z, 16));
    BOOST_CHECK_THROW(bertini::Precision(x, 30), std::runtime_error);
    BOOST_CHECK_THROW(bertini::Precision(z, 30), std::runtime_error);
    BOOST_CHECK(bertini::IsInterval<real_iv_dbl>::value && bertini::IsInterval<complex_iv_dbl>::value);
    BOOST_CHECK((std::is_same<bertini::NumTraits<complex_iv_dbl>::Real, real_iv_dbl>::value));
    BOOST_CHECK(contains(bertini::NumTraits<complex_iv_dbl>::FromRational(Q(2, 7), 40).real(), Q(2, 7)));
}

BOOST_AUTO_TEST_CASE(output_shows_both_ends)
{
    std::stringstream real_text, complex_text;
    real_text << real_iv_dbl(-1.375, 2.0625);
    BOOST_CHECK_EQUAL(real_text.str(), "[-1.375, 2.0625]");
    complex_text << complex_iv_dbl(real_iv_dbl(-1.375, 2.0625), real_iv_dbl(0.5));
    BOOST_CHECK_EQUAL(complex_text.str(), "[-1.375, 2.0625] + [0.5, 0.5]*I");
    std::stringstream precise;
    precise << real_iv_dbl(0.1);
    BOOST_CHECK_EQUAL(precise.str(), "[0.10000000000000001, 0.10000000000000001]");
    BOOST_CHECK_EQUAL(precise.precision(), 6);                        // the stream's own precision is put back
}


// ---- to the multiprecision intervals and back ----

BOOST_AUTO_TEST_CASE(a_multiprecision_enclosure_contains_the_interval)
{
    Doubles draw(86028121);
    for (int trial = 0; trial < trials / 4; ++trial)
    {
        const real_iv_dbl x = draw.Interval();
        const real_iv_mp ball = EncloseInMultiprecision(x, 30);
        BOOST_REQUIRE_EQUAL(ball.precision(), 30u);
        BOOST_REQUIRE(is_finite(ball));
        BOOST_REQUIRE(contains(ball, Exact(lower(x))) && contains(ball, Exact(upper(x))));
        // and back: outward again
        BOOST_REQUIRE(contains(real_iv_dbl(ball), x));
        // a ball is not much larger than the interval it was made from
        BOOST_REQUIRE(mpq_rational(upper(ball)) - mpq_rational(lower(ball))
                      <= (Exact(upper(x)) - Exact(lower(x))) * Q(1001, 1000) + Exact(std::ldexp(std::abs(upper(x)) + std::abs(lower(x)), -60)));
    }
}

BOOST_AUTO_TEST_CASE(a_point_converts_to_multiprecision_exactly)
{
    const real_iv_mp ball = EncloseInMultiprecision(real_iv_dbl(0.1), 30);
    BOOST_CHECK(is_exact(ball));
    BOOST_CHECK(contains(ball, Exact(0.1)));
    const complex_iv_mp box = EncloseInMultiprecision(complex_iv_dbl(complex_dbl(-2.75, 0.3)), 40);
    BOOST_CHECK(is_exact(box));
    BOOST_CHECK_EQUAL(box.precision(), 40u);
    BOOST_CHECK(contains(box.real(), Exact(-2.75)) && contains(box.imag(), Exact(0.3)));
    // and a point comes back as the point
    BOOST_CHECK(identical(complex_iv_dbl(box), complex_iv_dbl(complex_dbl(-2.75, 0.3))));
}

BOOST_AUTO_TEST_CASE(what_is_not_finite_stays_not_finite_in_multiprecision)
{
    BOOST_CHECK(!is_finite(EncloseInMultiprecision(real_iv_dbl(2.0, infinity), 30)));
    BOOST_CHECK(!is_finite(EncloseInMultiprecision(real_iv_dbl(-infinity, infinity), 30)));
    BOOST_CHECK(!is_finite(EncloseInMultiprecision(complex_iv_dbl(real_iv_dbl(1.0), real_iv_dbl(-infinity, 0.0)), 30)));
    BOOST_CHECK(contains(EncloseInMultiprecision(real_iv_dbl(2.0, infinity), 30), Q(7)));
}

BOOST_AUTO_TEST_CASE(a_multiprecision_enclosure_has_at_least_twenty_digits)
{
    const bertini::scoped_thread_precision restore(bertini::ThreadPrecision());
    bertini::SetThreadPrecision(45);
    BOOST_CHECK_EQUAL(EncloseInMultiprecision(real_iv_dbl(1.5, 2.5)).precision(), 45u);     // 0: the thread's
    BOOST_CHECK_EQUAL(EncloseInMultiprecision(real_iv_dbl(1.5, 2.5), 16).precision(), 20u);
}


// ---- matrices ----

BOOST_AUTO_TEST_CASE(a_matrix_product_contains_the_exact_product)
{
    // a 3 by 2 and a 2 by 4 of rationals no double holds, enclosed entry by entry
    auto entry = [](int i, int j, int salt){ return std::pair<mpq_rational, mpq_rational>{Q(2 * i - 3 * j + salt, 7 + i + j), Q(i * j - salt, 11 + 2 * i)}; };
    Mat<complex_iv_dbl> A(3, 2), B(2, 4);
    for (int i = 0; i < 3; ++i) for (int k = 0; k < 2; ++k)
        A(i, k) = complex_iv_dbl(real_iv_dbl(entry(i, k, 5).first), real_iv_dbl(entry(i, k, 5).second));
    for (int k = 0; k < 2; ++k) for (int j = 0; j < 4; ++j)
        B(k, j) = complex_iv_dbl(real_iv_dbl(entry(k, j, -4).first), real_iv_dbl(entry(k, j, -4).second));

    const Mat<complex_iv_dbl> product = MatrixProduct(A, B);
    BOOST_REQUIRE_EQUAL(product.rows(), 3);
    BOOST_REQUIRE_EQUAL(product.cols(), 4);
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 4; ++j)
        {
            mpq_rational re(0), im(0);
            for (int k = 0; k < 2; ++k)
            {
                const auto a = entry(i, k, 5), b = entry(k, j, -4);
                re += a.first * b.first - a.second * b.second;
                im += a.first * b.second + a.second * b.first;
            }
            BOOST_CHECK(contains(product(i, j).real(), re));
            BOOST_CHECK(contains(product(i, j).imag(), im));
            BOOST_CHECK(upper(product(i, j).real()) - lower(product(i, j).real()) < 1e-13);
            BOOST_CHECK(upper(product(i, j).imag()) - lower(product(i, j).imag()) < 1e-13);
        }

    BOOST_CHECK_THROW(MatrixProduct(B, A), bertini::InvalidArgument);
    BOOST_CHECK_EQUAL(MatrixProduct(Mat<complex_iv_dbl>(0, 3), Mat<complex_iv_dbl>(3, 2)).rows(), 0);
}

BOOST_AUTO_TEST_CASE(a_matrix_product_is_not_commuted)
{
    Mat<complex_iv_dbl> A(2, 2), B(2, 2);
    A << complex_iv_dbl(1), complex_iv_dbl(2), complex_iv_dbl(3), complex_iv_dbl(4);
    B << complex_iv_dbl(0), complex_iv_dbl(1), complex_iv_dbl(5), complex_iv_dbl(-2);
    const Mat<complex_iv_dbl> AB = MatrixProduct(A, B), BA = MatrixProduct(B, A);
    // AB = [10 -3; 20 -5],  BA = [3 4; -1 2]
    BOOST_CHECK(contains(AB(0, 0), complex_dbl(10, 0)) && contains(AB(0, 1), complex_dbl(-3, 0)));
    BOOST_CHECK(contains(AB(1, 0), complex_dbl(20, 0)) && contains(AB(1, 1), complex_dbl(-5, 0)));
    BOOST_CHECK(contains(BA(0, 0), complex_dbl(3, 0)) && contains(BA(1, 0), complex_dbl(-1, 0)));
    BOOST_CHECK(!contains(AB(0, 0), complex_dbl(3, 0)));
}

BOOST_AUTO_TEST_CASE(an_approximate_inverse_in_double_inverts)
{
    Mat<complex_dbl> A(3, 3);
    A << complex_dbl(2.5, -1.0), complex_dbl(0.3, 0.7), complex_dbl(-1.1, 0.2),
         complex_dbl(0.4, 0.9), complex_dbl(-3.2, 0.5), complex_dbl(0.8, -0.6),
         complex_dbl(1.3, 0.1), complex_dbl(0.2, -0.4), complex_dbl(4.1, 1.5);
    Mat<complex_dbl> inverse;
    BOOST_REQUIRE(bertini::ApproximateInverse(A, inverse, 16));
    const Mat<complex_dbl> residual = A * inverse - Mat<complex_dbl>::Identity(3, 3);
    BOOST_CHECK(residual.cwiseAbs().maxCoeff() < 1e-13);
    const Mat<complex_dbl> other_side = inverse * A - Mat<complex_dbl>::Identity(3, 3);
    BOOST_CHECK(other_side.cwiseAbs().maxCoeff() < 1e-13);
}

BOOST_AUTO_TEST_CASE(an_approximate_inverse_in_double_refuses_what_it_cannot_invert)
{
    Mat<complex_dbl> kept(1, 1);
    kept << complex_dbl(7.5, 0);
    Mat<complex_dbl> inverse = kept;

    BOOST_CHECK_THROW(bertini::ApproximateInverse(Mat<complex_dbl>(2, 3), inverse), bertini::InvalidArgument);

    Mat<complex_dbl> with_nan(2, 2);
    with_nan << complex_dbl(1, 0), complex_dbl(2, 0), complex_dbl(std::numeric_limits<double>::quiet_NaN(), 0), complex_dbl(4, 0);
    BOOST_CHECK(!bertini::ApproximateInverse(with_nan, inverse));
    Mat<complex_dbl> with_infinity(2, 2);
    with_infinity << complex_dbl(1, 0), complex_dbl(2, infinity), complex_dbl(3, 0), complex_dbl(4, 0);
    BOOST_CHECK(!bertini::ApproximateInverse(with_infinity, inverse));

    Mat<complex_dbl> singular(2, 2);
    singular << complex_dbl(1, 0), complex_dbl(2, 0), complex_dbl(2, 0), complex_dbl(4, 0);
    BOOST_CHECK(!bertini::ApproximateInverse(singular, inverse));
    BOOST_CHECK(!bertini::ApproximateInverse(Mat<complex_dbl>::Zero(3, 3), inverse));

    BOOST_CHECK_EQUAL(inverse.rows(), 1);                             // untouched by every refusal
    BOOST_CHECK(inverse(0, 0) == complex_dbl(7.5, 0));

    BOOST_CHECK(bertini::ApproximateInverse(Mat<complex_dbl>(0, 0), inverse));
    BOOST_CHECK_EQUAL(inverse.size(), 0);
}


BOOST_AUTO_TEST_SUITE_END()

} // namespace interval_dbl_test_tests
