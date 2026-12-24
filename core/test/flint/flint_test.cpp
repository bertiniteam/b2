//This file is part of Bertini 2.
//
//test/flint/flint_test.cpp is free software: you can redistribute it and/or modify
//it under the terms of the GNU General Public License as published by
//the Free Software Foundation, either version 3 of the License, or
//(at your option) any later version.
//
//test/flint/flint_test.cpp is distributed in the hope that it will be useful,
//but WITHOUT ANY WARRANTY; without even the implied warranty of
//MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
//GNU General Public License for more details.
//
//You should have received a copy of the GNU General Public License
//along with test/flint/flint_test.cpp.  If not, see <http://www.gnu.org/licenses/>.
//
// Copyright(C) Bertini2 Development Team
//
// See <http://www.gnu.org/licenses/> for a copy of the license,
// as well as COPYING.  Bertini2 is provided with permitted
// additional terms in the b2/licenses/ directory.

// What b2 relies on from FLINT (bertiniteam/b2#412), checked on every platform CI builds:
//   - ball arithmetic is rigorous where b2 will use it (products, quotients, division by a
//     ball around zero), and mpfr <-> arf conversion is exact;
//   - FLINT and b2 share one GMP and one MPFR;
//   - zero-filled memory is an exact zero (what numpy hands a dtype that needs initialization,
//     so the ADR-0006 crash cannot happen for a FLINT-backed type);
//   - FLINT's double intervals (double_interval.h) enclose without the processor's rounding
//     mode being touched: a result is moved outward even when exact, a quotient by an interval
//     holding zero and an operation that makes a NaN have infinite ends, the conversions to and
//     from a ball round outward, and a complex rectangle of them encloses Arb's evaluation of
//     the same polynomial, the double interval type's design.


#include <boost/test/unit_test.hpp>

// gmp.h and mpfr.h must come first: FLINT declares its mpz and mpfr conversions only when
// those headers are already in.
#include <gmp.h>
#include <mpfr.h>

#include <flint/flint.h>
#include <flint/fmpz.h>
#include <flint/arf.h>
#include <flint/arb.h>
#include <flint/acb.h>

#include <flint/double_interval.h>

// flint.h defines __attribute__ away on a compiler without __GNUC__ (clang-cl), and Boost needs
// it for dllimport and dllexport in everything included afterwards.
#ifdef __attribute__
# undef __attribute__
#endif

#include <cfenv>
#include <cmath>
#include <limits>

#include "bertini2/flint_version.hpp"

#include <cstring>
#include <iomanip>
#include <iostream>
#include <string>
#include <vector>

// This file's helpers and tests, in a namespace of their own so that test files can share a
// translation unit (unity batches, ADR-0106).
namespace flint_test_tests {


namespace {

// A ball holding a square root, at `bits` of precision.
struct AcbSqrt
{
    acb_t value;
    AcbSqrt(long radicand, slong bits)
    {
        acb_init(value);
        acb_set_si(value, radicand);
        acb_sqrt(value, value, bits);
    }
    ~AcbSqrt() { acb_clear(value); }
};

} // namespace


BOOST_AUTO_TEST_SUITE(flint)


// A product of balls encloses the exact product, and dividing it back out encloses the factor.
BOOST_AUTO_TEST_CASE(acb_product_and_quotient_enclose_the_exact_values)
{
    const slong working_bits = 64;
    const slong reference_bits = 300;

    AcbSqrt three(3, working_bits), five(5, working_bits);
    AcbSqrt fifteen(15, reference_bits), three_sharp(3, reference_bits);

    acb_t product, quotient;
    acb_init(product); acb_init(quotient);

    acb_mul(product, three.value, five.value, working_bits);
    BOOST_CHECK(acb_contains(product, fifteen.value));
    BOOST_CHECK(!acb_is_exact(product)); // sqrt(3)*sqrt(5) is irrational, so the ball has width

    acb_div(quotient, product, five.value, working_bits);
    BOOST_CHECK(acb_contains(quotient, three_sharp.value));

    acb_clear(product); acb_clear(quotient);
}


// Division by a ball containing zero gives a non-finite ball, not a wrong one.
BOOST_AUTO_TEST_CASE(acb_division_by_a_ball_around_zero_is_not_finite)
{
    const slong bits = 64;
    acb_t numerator, straddling, result;
    acb_init(numerator); acb_init(straddling); acb_init(result);

    acb_set_si(numerator, 7);
    acb_zero(straddling);
    mag_set_ui(arb_radref(acb_realref(straddling)), 2); // [0 +/- 2]

    acb_div(result, numerator, straddling, bits);
    BOOST_CHECK(!acb_is_finite(result));

    acb_clear(numerator); acb_clear(straddling); acb_clear(result);
}


// mpfr -> arf is exact, and so is the way back at the same precision.
BOOST_AUTO_TEST_CASE(arf_round_trips_an_mpfr_value_exactly)
{
    const mpfr_prec_t bits = 150;
    mpfr_t seven_thirds, back;
    mpfr_init2(seven_thirds, bits);
    mpfr_init2(back, bits);
    mpfr_set_ui(seven_thirds, 7, MPFR_RNDN);
    mpfr_div_ui(seven_thirds, seven_thirds, 3, MPFR_RNDN);

    arf_t a;
    arf_init(a);
    arf_set_mpfr(a, seven_thirds);
    const int inexact = arf_get_mpfr(back, a, MPFR_RNDN);

    BOOST_CHECK_EQUAL(inexact, 0);
    BOOST_CHECK(mpfr_equal_p(seven_thirds, back));

    arf_clear(a);
    mpfr_clear(seven_thirds); mpfr_clear(back);
}


// A 337-bit integer crosses from b2's GMP into FLINT and back unchanged: FLINT and b2 agree on
// the mpz layout, which they would not if two GMPs were loaded.  The versions are printed so a
// CI log says which libraries each platform linked.
BOOST_AUTO_TEST_CASE(flint_and_bertini_share_one_gmp_and_one_mpfr)
{
    std::cout << "gmp " << gmp_version << ", mpfr " << mpfr_get_version()
              << " (header " << MPFR_VERSION_STRING << "), flint " << FLINT_VERSION
              << " (runtime " << flint_version << ")\n";
    BOOST_CHECK_EQUAL(std::string(mpfr_get_version()), std::string(MPFR_VERSION_STRING));
    BOOST_CHECK_EQUAL(std::string(flint_version), std::string(FLINT_VERSION));
    BOOST_CHECK_EQUAL(bertini::FlintVersion(), std::string(FLINT_VERSION)); // the library links FLINT too

    mpz_t big, back;
    mpz_init(big); mpz_init(back);
    mpz_ui_pow_ui(big, 7, 120);

    fmpz_t f;
    fmpz_init(f);
    fmpz_set_mpz(f, big);
    fmpz_get_mpz(back, f);
    BOOST_CHECK_EQUAL(mpz_cmp(big, back), 0);

    fmpz_clear(f);
    mpz_clear(big); mpz_clear(back);
}


// numpy zero-fills new buffers of a dtype that needs initialization (ADR-0006).  For MPFR that
// zero is an uninitialized value and reading it crashes; for Arb it is an exact zero, usable and
// clearable as it stands.
BOOST_AUTO_TEST_CASE(a_zero_filled_acb_is_an_exact_zero)
{
    acb_t z;
    std::memset(z, 0, sizeof(acb_struct));
    BOOST_CHECK(acb_is_zero(z));
    BOOST_CHECK(acb_is_exact(z));

    acb_set_si(z, 11);
    acb_mul(z, z, z, 64);
    BOOST_CHECK(acb_equal_si(z, 121));
    acb_clear(z);
}


namespace {

// A complex rectangle of FLINT's double intervals, by the textbook formulas: every operation is
// FLINT's, none of the rounding is ours.
struct Rectangle
{
    di_t re, im;
};

Rectangle operator*(Rectangle const& a, Rectangle const& b)
{
    return {di_fast_sub(di_fast_mul(a.re, b.re), di_fast_mul(a.im, b.im)),
            di_fast_add(di_fast_mul(a.re, b.im), di_fast_mul(a.im, b.re))};
}

Rectangle operator+(Rectangle const& a, Rectangle const& b)
{
    return {di_fast_add(a.re, b.re), di_fast_add(a.im, b.im)};
}

constexpr int polynomial_degree = 10;

// p(z) = sum_k c_k z^k with c_k = (k+2) + (k+3) i, by Horner's rule.
Rectangle horner(Rectangle const& z, std::vector<Rectangle> const& coefficients)
{
    Rectangle acc = coefficients[polynomial_degree];
    for (int k = polynomial_degree - 1; k >= 0; --k)
        acc = acc * z + coefficients[static_cast<std::size_t>(k)];
    return acc;
}

di_t point(double x)
{
    di_t p;
    p.a = x;
    p.b = x;
    return p;
}

const double z_real = 0.7, z_imag = 0.3;

// The same Horner in acb, through the in-place calls a wrapper would use.
void acb_horner(acb_t acc, acb_t const z, acb_ptr coefficients, slong bits)
{
    acb_set(acc, coefficients + polynomial_degree);
    for (int k = polynomial_degree - 1; k >= 0; --k)
    {
        acb_mul(acc, acc, z, bits);
        acb_add(acc, acc, coefficients + k, bits);
    }
}

} // namespace


// The rectangle of double intervals encloses Arb's far tighter enclosure of the same polynomial
// value, has width, and is narrow: FLINT moved each end outward, by a few units in the last place.
BOOST_AUTO_TEST_CASE(a_rectangle_of_double_intervals_encloses_the_arb_evaluation)
{
    const slong bits = 256;
    acb_t z, value;
    acb_init(z); acb_init(value);
    acb_set_d_d(z, z_real, z_imag);
    acb_ptr coefficients = _acb_vec_init(polynomial_degree + 1);
    for (int k = 0; k <= polynomial_degree; ++k)
        acb_set_si_si(coefficients + k, k + 2, k + 3);
    acb_horner(value, z, coefficients, bits);

    arf_t lo, hi;
    arf_init(lo); arf_init(hi);
    auto bounds = [&](arb_t const part, double& lower, double& upper) {
        arb_get_lbound_arf(lo, part, bits);
        arb_get_ubound_arf(hi, part, bits);
        lower = arf_get_d(lo, ARF_RND_FLOOR);
        upper = arf_get_d(hi, ARF_RND_CEIL);
    };
    double re_lower, re_upper, im_lower, im_upper;
    bounds(acb_realref(value), re_lower, re_upper);
    bounds(acb_imagref(value), im_lower, im_upper);

    std::vector<Rectangle> coefficients_rect;
    for (int k = 0; k <= polynomial_degree; ++k)
        coefficients_rect.push_back({point(double(k + 2)), point(double(k + 3))});
    const Rectangle rect = horner(Rectangle{point(z_real), point(z_imag)}, coefficients_rect);

    std::cout << "p(z) real part: arb [" << std::setprecision(17) << re_lower << ", " << re_upper
              << "], double intervals [" << rect.re.a << ", " << rect.re.b << "]\n";
    BOOST_CHECK(rect.re.a <= re_lower);
    BOOST_CHECK(re_upper <= rect.re.b);
    BOOST_CHECK(rect.im.a <= im_lower);
    BOOST_CHECK(im_upper <= rect.im.b);
    BOOST_CHECK(rect.re.a < rect.re.b);
    BOOST_CHECK(rect.re.b - rect.re.a < 1e-11 * std::abs(re_upper));
    BOOST_CHECK(rect.im.b - rect.im.a < 1e-11 * std::abs(im_upper));

    arf_clear(lo); arf_clear(hi);
    _acb_vec_clear(coefficients, polynomial_degree + 1);
    acb_clear(z); acb_clear(value);
}


// The outward step is taken whether or not the operation rounded, and the rounding mode of the
// processor is the same after as before: nothing here depends on switching it.
BOOST_AUTO_TEST_CASE(double_intervals_move_each_end_outward_and_leave_the_rounding_mode_alone)
{
    const int mode_before = std::fegetround();
    const di_t sum = di_fast_add(point(1.5), point(2.25));           // exactly 3.75
    BOOST_CHECK(sum.a < 3.75);
    BOOST_CHECK(3.75 < sum.b);
    BOOST_CHECK(sum.b - sum.a < 1e-14);
    const di_t product = di_fast_mul(point(1.5), point(2.5));        // exactly 3.75
    BOOST_CHECK(product.a < 3.75 && 3.75 < product.b);
    BOOST_CHECK(_di_below(3.75) < 3.75 && 3.75 < _di_above(3.75));
    BOOST_CHECK(_di_below(0.0) < 0.0 && 0.0 < _di_above(0.0));       // and at zero, by a subnormal
    BOOST_CHECK(_di_above(0.0) < 1e-300);
    BOOST_CHECK_EQUAL(std::fegetround(), mode_before);
    BOOST_CHECK_EQUAL(mode_before, FE_TONEAREST);
}


BOOST_AUTO_TEST_CASE(double_intervals_report_what_they_cannot_bound_with_infinite_ends)
{
    const double infinity = std::numeric_limits<double>::infinity();
    di_t around_zero;
    around_zero.a = -0.5;
    around_zero.b = 0.75;
    const di_t quotient = di_fast_div(point(1.25), around_zero);
    BOOST_CHECK_EQUAL(quotient.a, -infinity);
    BOOST_CHECK_EQUAL(quotient.b, infinity);

    di_t zero_on_the_edge;
    zero_on_the_edge.a = 0.0;
    zero_on_the_edge.b = 0.75;
    BOOST_CHECK_EQUAL(di_fast_div(point(1.25), zero_on_the_edge).b, infinity);
    BOOST_CHECK_EQUAL(di_fast_div(point(1.25), zero_on_the_edge).a, -infinity);

    // an operation whose endpoint arithmetic makes a NaN: the end becomes the infinity on its side
    BOOST_CHECK_EQUAL(_di_below(std::numeric_limits<double>::quiet_NaN()), -infinity);
    BOOST_CHECK_EQUAL(_di_above(std::numeric_limits<double>::quiet_NaN()), infinity);
    di_t everything;
    everything.a = -infinity;
    everything.b = infinity;
    const di_t difference = di_fast_sub(everything, everything);
    BOOST_CHECK_EQUAL(difference.a, -infinity);
    BOOST_CHECK_EQUAL(difference.b, infinity);
    const di_t zero_times_everything = di_fast_mul(point(0.0), everything);
    BOOST_CHECK(zero_times_everything.a <= 0.0 && 0.0 <= zero_times_everything.b);
    BOOST_CHECK(!(zero_times_everything.a != zero_times_everything.a));      // no NaN end
    BOOST_CHECK(!(zero_times_everything.b != zero_times_everything.b));

    // overflow: the upper end is infinite, the lower end still a bound
    const di_t overflowed = di_fast_mul(point(1.5e200), point(1.5e200));
    BOOST_CHECK_EQUAL(overflowed.b, infinity);
    BOOST_CHECK(overflowed.a >= 1e300 && overflowed.a < infinity);

    // underflow: the exact product is positive and below every double; the interval holds it
    const di_t underflowed = di_fast_mul(point(1.5e-200), point(1.5e-200));
    BOOST_CHECK(underflowed.a <= 0.0);
    BOOST_CHECK(underflowed.b > 0.0);
}


BOOST_AUTO_TEST_CASE(a_square_of_a_double_interval_is_not_below_zero)
{
    di_t around_zero;
    around_zero.a = -0.5;
    around_zero.b = 0.75;
    const di_t square = di_fast_sqr(around_zero);
    BOOST_CHECK_EQUAL(square.a, 0.0);
    BOOST_CHECK(square.b >= 0.5625);
    const di_t square_of_negative = di_fast_sqr(point(-1.5));
    BOOST_CHECK(square_of_negative.a > 0.0 && square_of_negative.a < 2.25 && 2.25 < square_of_negative.b);
}


BOOST_AUTO_TEST_CASE(a_ball_and_a_double_interval_convert_outward_and_a_point_exactly)
{
    const slong bits = 200;
    arb_t third, back;
    arb_init(third); arb_init(back);
    arb_set_ui(third, 1);
    arb_div_ui(third, third, 3, bits);                               // a ball around 1/3, no double

    const di_t enclosed = arb_get_di(third);
    BOOST_CHECK(enclosed.a < enclosed.b);
    BOOST_CHECK(enclosed.b - enclosed.a < 1e-15);
    // 3a <= 1 <= 3b, exactly: tripling a double near 1/3 by an exact sum of three
    arb_t tripled;
    arb_init(tripled);
    arb_set_d(tripled, enclosed.a);
    arb_mul_ui(tripled, tripled, 3, bits);
    BOOST_CHECK(arb_is_exact(tripled));
    arb_sub_ui(tripled, tripled, 1, bits);
    BOOST_CHECK(arb_is_negative(tripled));
    arb_set_d(tripled, enclosed.b);
    arb_mul_ui(tripled, tripled, 3, bits);
    arb_sub_ui(tripled, tripled, 1, bits);
    BOOST_CHECK(arb_is_positive(tripled));

    // back to a ball: it contains the interval, so the ball we started from too
    arb_set_di(back, enclosed, bits);
    BOOST_CHECK(arb_contains(back, third));

    // a double goes to a ball and comes back as the same point
    arb_set_d(third, 0.1);
    const di_t point_back = arb_get_di(third);
    BOOST_CHECK_EQUAL(point_back.a, 0.1);
    BOOST_CHECK_EQUAL(point_back.b, 0.1);
    arb_set_di(back, point(0.1), bits);
    BOOST_CHECK(arb_is_exact(back));
    BOOST_CHECK(arb_equal(back, third));

    // a ball that is not finite becomes the whole line
    arb_zero_pm_inf(third);
    const di_t whole_line = arb_get_di(third);
    BOOST_CHECK_EQUAL(whole_line.a, -std::numeric_limits<double>::infinity());
    BOOST_CHECK_EQUAL(whole_line.b, std::numeric_limits<double>::infinity());

    arb_clear(third); arb_clear(back); arb_clear(tripled);
}


BOOST_AUTO_TEST_SUITE_END()

} // namespace flint_test_tests
