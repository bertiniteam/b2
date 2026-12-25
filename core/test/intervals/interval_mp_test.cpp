//This file is part of Bertini 2.
//
//test/intervals/interval_mp_test.cpp is free software: you can redistribute it and/or modify
//it under the terms of the GNU General Public License as published by
//the Free Software Foundation, either version 3 of the License, or
//(at your option) any later version.
//
//test/intervals/interval_mp_test.cpp is distributed in the hope that it will be useful,
//but WITHOUT ANY WARRANTY; without even the implied warranty of
//MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
//GNU General Public License for more details.
//
//You should have received a copy of the GNU General Public License
//along with test/intervals/interval_mp_test.cpp.  If not, see <http://www.gnu.org/licenses/>.
//
// Copyright(C) Bertini2 Development Team
//
// See <http://www.gnu.org/licenses/> for a copy of the license,
// as well as COPYING.  Bertini2 is provided with permitted
// additional terms in the b2/licenses/ directory.

// The multiprecision interval types (bertiniteam/b2#412, ADR-0075): every result encloses the exact
// one, points are held exactly, a box across a branch cut gives a wide or non-finite enclosure and
// never a wrong one, precision follows the mpfr types' rule, zero-filled memory is a valid zero,
// aliasing is safe, and serialization is exact.  Exact answers come from mpq_rational arithmetic,
// so every enclosure is checked against the true value, not against another rounded computation.

#include <boost/test/unit_test.hpp>

#include <boost/archive/text_iarchive.hpp>
#include <boost/archive/text_oarchive.hpp>

#include <cstring>
#include <limits>
#include <new>
#include <sstream>
#include <type_traits>

#include "bertini2/interval_mp.hpp"

// This file's helpers and tests, in a namespace of their own so that test files can share a
// translation unit (unity batches, ADR-0106).
namespace interval_mp_test_tests {

// FLINT blanks __attribute__ under clang-cl; the header must not let that out (see its comment).
// With it blanked, Boost's dllimport and dllexport vanish from everything included afterwards.
#ifdef __attribute__
# error "interval_mp.hpp leaves FLINT's empty __attribute__ macro defined"
#endif



using bertini::real_iv_mp;
using bertini::complex_iv_mp;
using bertini::real_mp;
using bertini::complex_mp;
using bertini::mpq_rational;
using bertini::mpz_int;

constexpr unsigned working_digits = 30;

// Each test starts at a known thread precision and leaves it as it found it.
struct KnownPrecision
{
    unsigned saved;
    KnownPrecision() : saved(bertini::DefaultPrecision()) { bertini::DefaultPrecision(working_digits); }
    ~KnownPrecision() { bertini::DefaultPrecision(saved); }
};

mpq_rational Q(long numerator, long denominator = 1) { return mpq_rational(numerator, denominator); }

// Whether `a < b` is a well-formed expression.
template <typename T, typename = void>
struct HasLessThan : std::false_type {};
template <typename T>
struct HasLessThan<T, decltype(void(std::declval<T const&>() < std::declval<T const&>()))> : std::true_type {};



BOOST_FIXTURE_TEST_SUITE(interval_mp, KnownPrecision)


// ---- enclosure of exact results ----

BOOST_AUTO_TEST_CASE(product_of_rational_balls_encloses_the_exact_product)
{
    const real_iv_mp a(Q(7, 3)), b(Q(11, 5));
    const real_iv_mp product = a * b;
    BOOST_CHECK(contains(product, Q(77, 15)));
    BOOST_CHECK(!is_exact(product));
}

BOOST_AUTO_TEST_CASE(complex_quotient_encloses_the_exact_quotient)
{
    // (2 + 3i) / (5 - 7i) = (-11 + 29i) / 74
    const complex_iv_mp num(real_iv_mp(2), real_iv_mp(3)), den(real_iv_mp(5), real_iv_mp(-7));
    const complex_iv_mp quotient = num / den;
    BOOST_CHECK(contains(quotient.real(), Q(-11, 74)));
    BOOST_CHECK(contains(quotient.imag(), Q(29, 74)));
}

BOOST_AUTO_TEST_CASE(sum_and_difference_of_rational_balls_enclose_the_exact_values)
{
    const complex_iv_mp a(real_iv_mp(Q(2, 7)), real_iv_mp(Q(-5, 9))), b(real_iv_mp(Q(3, 11)), real_iv_mp(Q(4, 13)));
    const mpq_rational sum_re = Q(2, 7) + Q(3, 11), sum_im = Q(-5, 9) + Q(4, 13);
    const mpq_rational diff_re = Q(2, 7) - Q(3, 11), diff_im = Q(-5, 9) - Q(4, 13);
    BOOST_CHECK(contains((a + b).real(), sum_re));
    BOOST_CHECK(contains((a + b).imag(), sum_im));
    BOOST_CHECK(contains((a - b).real(), diff_re));
    BOOST_CHECK(contains((a - b).imag(), diff_im));
}

BOOST_AUTO_TEST_CASE(arithmetic_with_integers_mpz_and_rationals_encloses_the_exact_value)
{
    // (x * 3 + 7^40) / (5/11) for x = 2/7, exactly (2/7*3 + 7^40) * 11/5
    const real_iv_mp x(Q(2, 7));
    const mpz_int big = boost::multiprecision::pow(mpz_int(7), 40);
    const real_iv_mp value = (x * 3 + big) / Q(5, 11);
    const mpq_rational exact = (Q(6, 7) + mpq_rational(big)) * Q(11, 5);
    BOOST_CHECK(contains(value, exact));

    const real_iv_mp reversed = 9 - x;
    BOOST_CHECK(contains(reversed, Q(61, 7)));
}

BOOST_AUTO_TEST_CASE(arithmetic_mixing_real_and_complex_intervals_encloses_the_exact_value)
{
    const real_iv_mp r(Q(3, 4));
    const complex_iv_mp z(real_iv_mp(Q(1, 6)), real_iv_mp(Q(5, 6)));
    const complex_iv_mp difference = r - z;
    BOOST_CHECK(contains(difference.real(), Q(7, 12)));
    BOOST_CHECK(contains(difference.imag(), Q(-5, 6)));

    // (3/4) / (1/6 + 5/6 i) = (3/4)(1/6 - 5/6 i) / (26/36) = (9/52) - (45/52) i
    const complex_iv_mp quotient = r / z;
    BOOST_CHECK(contains(quotient.real(), Q(9, 52)));
    BOOST_CHECK(contains(quotient.imag(), Q(-45, 52)));

    const complex_iv_mp product = z * r;
    BOOST_CHECK(contains(product.real(), Q(1, 8)));
    BOOST_CHECK(contains(product.imag(), Q(5, 8)));
}

BOOST_AUTO_TEST_CASE(integer_powers_enclose_the_exact_powers)
{
    BOOST_CHECK(contains(pow(real_iv_mp(Q(2, 3)), -3), Q(27, 8)));

    // (3/2 + 1/2 i)^3 = (27/8 - 9/8) + (27/8 - 1/8) i = 9/4 + 13/4 i
    const complex_iv_mp z(real_iv_mp(Q(3, 2)), real_iv_mp(Q(1, 2)));
    const complex_iv_mp cube = pow(z, 3);
    BOOST_CHECK(contains(cube.real(), Q(9, 4)));
    BOOST_CHECK(contains(cube.imag(), Q(13, 4)));
}

// Arb's balls are symmetric, so this norm reaches below zero: each square is [0.01 +/- 0.08] and
// the sum [0.02 +/- 0.16] (worked by hand; Arb prints it as [+/- 0.181], a bound on its magnitude).
// What is promised, and checked, is that it encloses the squared modulus of every point of the box.
BOOST_AUTO_TEST_CASE(norm_of_a_box_straddling_the_axes_encloses_the_norm_of_every_point)
{
    // A box around 1/10 + 1/10 i with radius 1/5 in both parts: [-1/10, 3/10] in each.
    complex_iv_mp z(real_iv_mp(Q(1, 10)), real_iv_mp(Q(1, 10)));
    mag_set_d(arb_radref(acb_realref(z.acb())), 0.2);
    mag_set_d(arb_radref(acb_imagref(z.acb())), 0.2);
    const real_iv_mp n = norm(z);
    BOOST_CHECK(contains(n, Q(2, 100)));    // the centre
    BOOST_CHECK(contains(n, Q(18, 100)));   // the corner 3/10 + 3/10 i
    BOOST_CHECK(contains(n, Q(5, 100)));    // the point -1/10 + 2/10 i
    BOOST_CHECK(contains(n, Q(1, 10000)));  // the point 1/100 + 0 i, near the smallest norm
}


// ---- points are held exactly ----

BOOST_AUTO_TEST_CASE(integers_and_big_integers_are_held_exactly)
{
    const real_iv_mp small(123456789012345LL);
    BOOST_CHECK(is_exact(small));
    BOOST_CHECK(contains(small, mpq_rational(mpz_int(123456789012345LL))));

    const mpz_int big = boost::multiprecision::pow(mpz_int(7), 60);  // about 169 bits, more than 30 digits hold
    const real_iv_mp held(big);
    BOOST_CHECK(is_exact(held));
    BOOST_CHECK(contains(held, mpq_rational(big)));
}

BOOST_AUTO_TEST_CASE(a_double_is_held_exactly)
{
    const real_iv_mp x(0.1);
    BOOST_CHECK(is_exact(x));
    real_mp expected;
    expected.precision(working_digits);
    mpfr_set_d(expected.backend().data(), 0.1, MPFR_RNDN);  // exact: 53 bits fit in 30 digits' 101
    BOOST_CHECK(mid(x) == expected);
}

BOOST_AUTO_TEST_CASE(an_mpfr_number_is_held_exactly_at_its_own_precision)
{
    real_mp root_two;
    root_two.precision(60);
    root_two = sqrt(real_mp(2, 60));
    const real_iv_mp x(root_two);
    BOOST_CHECK(is_exact(x));
    BOOST_CHECK_EQUAL(x.precision(), 60u);
    BOOST_CHECK(contains(x, root_two));
    BOOST_CHECK(mid(x) == root_two);
}

BOOST_AUTO_TEST_CASE(an_mpc_number_is_held_exactly_at_its_own_precision)
{
    complex_mp z;
    z.precision(45);
    z = complex_mp(real_mp(Q(1, 3), 45), real_mp(Q(-2, 7), 45));
    const complex_iv_mp box(z);
    BOOST_CHECK(is_exact(box));
    BOOST_CHECK_EQUAL(box.precision(), 45u);
    BOOST_CHECK(contains(box, z));
    BOOST_CHECK(mid(box) == z);
}

BOOST_AUTO_TEST_CASE(a_rational_is_enclosed_at_the_requested_precision)
{
    const real_iv_mp third(Q(1, 3), 50);
    BOOST_CHECK_EQUAL(third.precision(), 50u);
    BOOST_CHECK(!is_exact(third));
    BOOST_CHECK(contains(third, Q(1, 3)));
    BOOST_CHECK(rad(third) < real_mp("1e-45"));
}

BOOST_AUTO_TEST_CASE(a_decimal_string_is_enclosed)
{
    const real_iv_mp tenth("0.1", 40);
    BOOST_CHECK(!is_exact(tenth));
    BOOST_CHECK(contains(tenth, Q(1, 10)));

    const complex_iv_mp z("0.3", "-0.7", 40);
    BOOST_CHECK(contains(z.real(), Q(3, 10)));
    BOOST_CHECK(contains(z.imag(), Q(-7, 10)));
}

BOOST_AUTO_TEST_CASE(a_string_that_is_not_a_number_throws)
{
    BOOST_CHECK_THROW(real_iv_mp("seven"), bertini::ParseError);
}

BOOST_AUTO_TEST_CASE(an_interval_from_bounds_encloses_both_bounds)
{
    const real_mp lo("-2.25"), hi("3.5");
    const real_iv_mp x(lo, hi);
    BOOST_CHECK(contains(x, lo));
    BOOST_CHECK(contains(x, hi));
    BOOST_CHECK(lower(x) <= lo);
    BOOST_CHECK(upper(x) >= hi);
    BOOST_CHECK_THROW(real_iv_mp(hi, lo), bertini::InvalidArgument);
}


// ---- branch cuts and the failure signal ----

BOOST_AUTO_TEST_CASE(division_by_a_box_around_zero_is_not_finite)
{
    complex_iv_mp straddling(real_iv_mp(Q(1, 100)), real_iv_mp(Q(-1, 100)));
    mag_set_d(arb_radref(acb_realref(straddling.acb())), 0.5);
    mag_set_d(arb_radref(acb_imagref(straddling.acb())), 0.5);
    const complex_iv_mp q = complex_iv_mp(real_iv_mp(7)) / straddling;
    BOOST_CHECK(!is_finite(q));
}

// A box around -4 that reaches above and below the negative real axis: the logarithm and the square
// root jump there, so their values just above and just below the cut must both be enclosed, or the
// result must be non-finite.  A box holding only one side would be a wrong answer.
BOOST_AUTO_TEST_CASE(log_and_sqrt_across_the_branch_cut_enclose_both_sides)
{
    complex_iv_mp box(real_iv_mp(-4), real_iv_mp(0));
    mag_set_d(arb_radref(acb_imagref(box.acb())), 0.01);

    // Points of the box just above and just below the cut.  Their logarithms' imaginary parts are
    // near pi and near -pi; each point value is far inside an honest enclosure, so its own rounding
    // does not matter here.
    const complex_mp above(real_mp(-4), real_mp("0.005")), below(real_mp(-4), real_mp("-0.005"));

    const complex_iv_mp logs = log(box);
    const complex_iv_mp roots = sqrt(box);
    BOOST_TEST_MESSAGE("log across the cut: " << logs << "; sqrt across the cut: " << roots);
    if (is_finite(logs))
    {
        BOOST_CHECK(contains(logs, complex_mp(log(above))));
        BOOST_CHECK(contains(logs, complex_mp(log(below))));
        BOOST_CHECK(rad(logs.imag()) > real_mp(3));  // spans the jump from near pi to near -pi
    }

    if (is_finite(roots))
    {
        BOOST_CHECK(contains(roots, complex_mp(sqrt(above))));
        BOOST_CHECK(contains(roots, complex_mp(sqrt(below))));
    }
}

BOOST_AUTO_TEST_CASE(real_arcsine_outside_its_domain_is_not_finite)
{
    BOOST_CHECK(!is_finite(asin(real_iv_mp(3))));
}

BOOST_AUTO_TEST_CASE(elementary_functions_enclose_their_exact_values)
{
    const real_iv_mp x(Q(7, 3), 50);
    BOOST_CHECK(contains(exp(log(x)), Q(7, 3)));
    BOOST_CHECK(contains(sqrt(x) * sqrt(x), Q(7, 3)));
    BOOST_CHECK(contains(sin(bertini::PiInterval(50)), mpq_rational(0)));
    BOOST_CHECK(contains(cos(bertini::PiInterval(50)), mpq_rational(-1)));

    const complex_iv_mp z(real_iv_mp(Q(1, 5), 50), real_iv_mp(Q(2, 5), 50));
    const complex_iv_mp round_trip = exp(log(z));
    BOOST_CHECK(contains(round_trip.real(), Q(1, 5)));
    BOOST_CHECK(contains(round_trip.imag(), Q(2, 5)));
}


// ---- precision ----

BOOST_AUTO_TEST_CASE(default_construction_takes_the_thread_precision)
{
    BOOST_CHECK_EQUAL(real_iv_mp().precision(), working_digits);
    bertini::DefaultPrecision(70);
    BOOST_CHECK_EQUAL(complex_iv_mp().precision(), 70u);
}

BOOST_AUTO_TEST_CASE(a_result_takes_the_larger_operand_precision)
{
    const real_iv_mp a(Q(1, 7), 30), b(Q(2, 9), 60);
    BOOST_CHECK_EQUAL((a * b).precision(), 60u);
    BOOST_CHECK_EQUAL((b - a).precision(), 60u);

    real_iv_mp out(Q(5, 13), 90);
    AddInPlace(out, a, b);
    BOOST_CHECK_EQUAL(out.precision(), 60u);

    BOOST_CHECK_EQUAL(exp(a).precision(), 30u);
    BOOST_CHECK_EQUAL((a * 3).precision(), 30u);
}

BOOST_AUTO_TEST_CASE(a_higher_precision_gives_a_tighter_enclosure)
{
    const real_iv_mp coarse(Q(1, 3), 20), fine(Q(1, 3), 80);
    BOOST_CHECK(rad(exp(fine)) < rad(exp(coarse)));
    BOOST_CHECK(contains(exp(coarse), exp(fine)));
}

// Two ways to change an interval's precision (#119): Precision rounds the ball outward, as setting a
// number's precision rounds the number; WorkingPrecision changes only the precision of the
// arithmetic, and leaves the ball exactly as it was.
BOOST_AUTO_TEST_CASE(changing_the_working_precision_leaves_the_value_unchanged)
{
    real_iv_mp x(Q(1, 3), 50);
    const real_iv_mp before = x;
    WorkingPrecision(x, 20);
    BOOST_CHECK_EQUAL(Precision(x), 20u);
    BOOST_CHECK(identical(x, before));
}

BOOST_AUTO_TEST_CASE(changing_the_precision_rounds_the_value_outward)
{
    real_iv_mp x(Q(1, 3), 50);
    const real_iv_mp before = x;
    const real_iv_mp copy = AtPrecision(x, 20);
    Precision(x, 20);
    BOOST_CHECK_EQUAL(Precision(x), 20u);
    BOOST_CHECK(identical(x, copy));                 // the copy is rounded as the setter rounds
    BOOST_CHECK(identical(AtPrecision(before, 50), before));
    BOOST_CHECK(contains(x, before));                // the new ball contains the old
    BOOST_CHECK(!identical(x, before));
    BOOST_CHECK(rad(x) < real_mp("1e-19"));          // and is no wider than 20 digits make it

    real_iv_mp up(Q(1, 3), 20);
    const real_iv_mp narrow = up;
    Precision(up, 50);                                // nothing to round going up
    BOOST_CHECK(identical(up, narrow));
    BOOST_CHECK_EQUAL(Precision(up), 50u);

    complex_iv_mp z(real_iv_mp(Q(1, 3), 50), real_iv_mp(Q(-2, 7), 50));
    const complex_iv_mp z_before = z;
    Precision(z, 20);
    BOOST_CHECK(contains(z, z_before));
    complex_iv_mp w = z_before;
    WorkingPrecision(w, 20);
    BOOST_CHECK(identical(w, z_before));
}

BOOST_AUTO_TEST_CASE(arb_works_at_the_same_bits_as_real_mp)
{
    const real_iv_mp x(Q(1, 3), 50);
    real_mp y;
    y.precision(50);
    BOOST_CHECK_EQUAL(x.bits(), static_cast<slong>(mpfr_get_prec(y.backend().data())));
}


// ---- memory: zero-fill, aliasing, moves ----

// numpy zero-fills a new buffer of a dtype that needs initialization (ADR-0006).  For this type
// that memory is an exact zero at the thread's precision, usable as it stands.
BOOST_AUTO_TEST_CASE(zero_filled_memory_is_an_exact_zero_at_the_thread_precision)
{
    alignas(real_iv_mp) unsigned char real_storage[sizeof(real_iv_mp)];
    alignas(complex_iv_mp) unsigned char complex_storage[sizeof(complex_iv_mp)];
    std::memset(real_storage, 0, sizeof real_storage);
    std::memset(complex_storage, 0, sizeof complex_storage);
    real_iv_mp& x = *std::launder(reinterpret_cast<real_iv_mp*>(real_storage));
    complex_iv_mp& z = *std::launder(reinterpret_cast<complex_iv_mp*>(complex_storage));

    BOOST_CHECK(is_exact(x));
    BOOST_CHECK_EQUAL(x.precision(), working_digits);
    BOOST_CHECK(contains(x + 7, mpq_rational(7)));
    BOOST_CHECK(is_exact(z));
    BOOST_CHECK(contains(z - Q(2, 9), Q(-2, 9)));

    x.~real_iv_mp();
    z.~complex_iv_mp();
}

BOOST_AUTO_TEST_CASE(in_place_forms_allow_the_output_to_alias_an_operand)
{
    const complex_iv_mp a(real_iv_mp(Q(3, 7)), real_iv_mp(Q(-2, 5)));
    const complex_iv_mp square = a * complex_iv_mp(a);

    complex_iv_mp aliased = a;
    MultiplyInPlace(aliased, aliased, aliased);
    BOOST_CHECK(overlaps(aliased, square));
    // (3/7 - 2/5 i)^2 = (9/49 - 4/25) - (12/35) i
    const mpq_rational square_re = Q(9, 49) - Q(4, 25);
    BOOST_CHECK(contains(aliased.real(), square_re));
    BOOST_CHECK(contains(aliased.imag(), Q(-12, 35)));

    complex_iv_mp b(real_iv_mp(Q(1, 11)), real_iv_mp(Q(4, 11)));
    SubtractInPlace(b, a, b);
    const mpq_rational diff_re = Q(3, 7) - Q(1, 11), diff_im = Q(-2, 5) - Q(4, 11);
    BOOST_CHECK(contains(b.real(), diff_re));
    BOOST_CHECK(contains(b.imag(), diff_im));
}

BOOST_AUTO_TEST_CASE(a_moved_from_interval_is_an_exact_zero)
{
    real_iv_mp source(Q(1, 3), 40);
    const real_iv_mp target(std::move(source));
    BOOST_CHECK(contains(target, Q(1, 3)));
    BOOST_CHECK(is_exact(source));
}


// ---- queries ----

BOOST_AUTO_TEST_CASE(lower_and_upper_bound_every_point_of_the_ball)
{
    const real_iv_mp third(Q(1, 3), 25);
    BOOST_CHECK(lower(third) < mid(third));
    BOOST_CHECK(mid(third) < upper(third));
    BOOST_CHECK(mpq_rational(lower(third)) <= Q(1, 3));
    BOOST_CHECK(Q(1, 3) <= mpq_rational(upper(third)));
}

BOOST_AUTO_TEST_CASE(the_midpoint_of_a_big_exact_ball_is_returned_exactly)
{
    const mpz_int big = boost::multiprecision::pow(mpz_int(7), 60);
    const real_iv_mp held(big);
    const real_mp m = mid(held);
    BOOST_CHECK(m.precision() > working_digits);
    BOOST_CHECK(mpq_rational(m) == mpq_rational(big));
}

BOOST_AUTO_TEST_CASE(interior_containment_is_stricter_than_containment)
{
    const real_iv_mp third(Q(1, 3), 50);
    const real_iv_mp wide(real_mp("0.3"), real_mp("0.4"));
    BOOST_CHECK(contains_interior(wide, third));
    BOOST_CHECK(contains(third, third));
    BOOST_CHECK(!contains_interior(third, third));
}

BOOST_AUTO_TEST_CASE(the_two_square_roots_of_three_do_not_overlap)
{
    const real_iv_mp root = sqrt(real_iv_mp(3));
    BOOST_CHECK(!overlaps(root, -root));
    BOOST_CHECK(contains(root * root, mpq_rational(3)));
}

BOOST_AUTO_TEST_CASE(equality_means_the_same_single_point)
{
    BOOST_CHECK(real_iv_mp(Q(5, 8)) == real_iv_mp(Q(5, 8)));  // 5/8 is exact in binary
    const real_iv_mp third(Q(1, 3), 40);
    BOOST_CHECK(!(third == third));  // a ball with width is not certainly equal even to itself
    BOOST_CHECK(third != third);
    BOOST_CHECK(overlaps(third, third));
}

BOOST_AUTO_TEST_CASE(printing_shows_midpoint_and_radius)
{
    std::stringstream s;
    s << real_iv_mp(Q(1, 3), 20);
    BOOST_CHECK(s.str().find("+/-") != std::string::npos);
}


// ---- serialization ----

BOOST_AUTO_TEST_CASE(serialization_round_trips_a_ball_exactly)
{
    const real_iv_mp original = exp(real_iv_mp(Q(-5, 3), 55));
    const complex_iv_mp original_box(original, sqrt(real_iv_mp(Q(11, 2), 35)));

    std::stringstream stream;
    {
        boost::archive::text_oarchive out(stream);
        out << original << original_box;
    }
    real_iv_mp restored;
    complex_iv_mp restored_box;
    {
        boost::archive::text_iarchive in(stream);
        in >> restored >> restored_box;
    }
    BOOST_CHECK(identical(restored, original));
    BOOST_CHECK_EQUAL(restored.precision(), 55u);
    BOOST_CHECK(identical(restored_box, original_box));
    BOOST_CHECK_EQUAL(restored_box.precision(), 55u);
}


// ---- traits and Eigen ----

BOOST_AUTO_TEST_CASE(traits_name_the_companion_types_and_enclose_rationals)
{
    static_assert(std::is_same<bertini::NumTraits<complex_iv_mp>::Real, real_iv_mp>::value, "real companion");
    static_assert(std::is_same<bertini::NumTraits<real_iv_mp>::Complex, complex_iv_mp>::value, "complex companion");
    static_assert(Eigen::NumTraits<complex_iv_mp>::IsComplex == 1, "complex for Eigen");
    BOOST_CHECK(contains(bertini::NumTraits<complex_iv_mp>::FromRational(Q(5, 17), 40).real(), Q(5, 17)));
}

// Intervals have no ordering, which is what keeps Eigen's pivoting decompositions from compiling on them.
BOOST_AUTO_TEST_CASE(intervals_have_no_ordering)
{
    static_assert(!HasLessThan<real_iv_mp>::value, "real intervals must not be ordered");
    static_assert(!HasLessThan<complex_iv_mp>::value, "complex intervals must not be ordered");
    static_assert(HasLessThan<real_mp>::value, "the detector detects an ordering");
    BOOST_CHECK(true);
}

BOOST_AUTO_TEST_CASE(an_eigen_matrix_vector_product_encloses_the_exact_product)
{
    using Mat = Eigen::Matrix<complex_iv_mp, Eigen::Dynamic, Eigen::Dynamic>;
    using Vec = Eigen::Matrix<complex_iv_mp, Eigen::Dynamic, 1>;

    const mpq_rational a[2][2] = {{Q(1, 3), Q(-2, 5)}, {Q(3, 7), Q(5, 11)}};
    const mpq_rational v[2] = {Q(2, 9), Q(-7, 13)};

    Mat A(2, 2);
    Vec x(2);
    for (int i = 0; i < 2; ++i)
    {
        x(i) = complex_iv_mp(v[i]);
        for (int j = 0; j < 2; ++j)
            A(i, j) = complex_iv_mp(real_iv_mp(a[i][j]), real_iv_mp(a[j][i]));
    }
    const Vec y = A * x;

    for (int i = 0; i < 2; ++i)
    {
        mpq_rational re = 0, im = 0;
        for (int j = 0; j < 2; ++j)
        {
            re += a[i][j] * v[j];
            im += a[j][i] * v[j];
        }
        BOOST_CHECK(contains(y(i).real(), re));
        BOOST_CHECK(contains(y(i).imag(), im));
    }
}


// ---- edge conditions ----

BOOST_AUTO_TEST_CASE(bounds_that_are_not_numbers_are_refused)
{
    const real_mp nan = real_mp(0) / real_mp(0);
    BOOST_REQUIRE(nan != nan);
    BOOST_CHECK_THROW(real_iv_mp(nan, real_mp(1)), bertini::InvalidArgument);
    BOOST_CHECK_THROW(real_iv_mp(real_mp(1), nan), bertini::InvalidArgument);
    BOOST_CHECK_THROW(real_iv_mp(nan, nan), bertini::InvalidArgument);

    // equal bounds are a point
    const real_iv_mp point(real_mp("1.5"), real_mp("1.5"));
    BOOST_CHECK(is_exact(point));
    BOOST_CHECK(contains(point, Q(3, 2)));
}

BOOST_AUTO_TEST_CASE(infinite_bounds_give_an_interval_that_is_not_finite)
{
    const real_mp infinity = real_mp(1) / real_mp(0);
    const real_iv_mp half_line(real_mp(2), infinity);
    BOOST_CHECK(!is_finite(half_line));
    BOOST_CHECK(contains(half_line, Q(1000000)));
}

BOOST_AUTO_TEST_CASE(doubles_that_are_not_numbers_are_held_as_not_finite)
{
    const double not_a_number = std::numeric_limits<double>::quiet_NaN();
    const double infinity = std::numeric_limits<double>::infinity();
    BOOST_CHECK(!is_finite(real_iv_mp(not_a_number)));
    BOOST_CHECK(!is_finite(real_iv_mp(infinity)));
    BOOST_CHECK(!is_finite(real_iv_mp(-infinity)));
    BOOST_CHECK(!is_finite(complex_iv_mp(bertini::complex_dbl(1.0, not_a_number))));

    // the extremes of double are ordinary points
    for (double extreme : {std::numeric_limits<double>::denorm_min(), std::numeric_limits<double>::max(), -std::numeric_limits<double>::min()})
    {
        const real_iv_mp x(extreme);
        BOOST_CHECK(is_exact(x));
        BOOST_CHECK(mid(x) == real_mp(extreme));
    }
}

BOOST_AUTO_TEST_CASE(zero_over_zero_and_other_quotients_that_cannot_be_bounded)
{
    BOOST_CHECK(!is_finite(real_iv_mp(0) / real_iv_mp(0)));
    BOOST_CHECK(!is_finite(real_iv_mp(3) / real_iv_mp(0)));
    BOOST_CHECK(!is_finite(complex_iv_mp(0) / complex_iv_mp(0)));
    BOOST_CHECK(!is_finite(real_iv_mp(3) / 0));
    BOOST_CHECK(!is_finite(Q(1, 3) / real_iv_mp(0)));

    // and what is not finite stays so through everything
    const real_iv_mp everything = real_iv_mp(1) / real_iv_mp(real_mp(-1), real_mp(1));
    BOOST_CHECK(!is_finite(everything + real_iv_mp(5)));
    BOOST_CHECK(!is_finite(everything * real_iv_mp(Q(1, 3))));
    BOOST_CHECK(!is_finite(everything - everything));
    BOOST_CHECK(!is_finite(complex_iv_mp(everything) * complex_iv_mp(2)));
    BOOST_CHECK(!is_finite(sqrt(everything)));
}

BOOST_AUTO_TEST_CASE(an_interval_that_is_not_finite_answers_the_queries_as_everything)
{
    const real_iv_mp everything = real_iv_mp(1) / real_iv_mp(real_mp(-1), real_mp(1));
    BOOST_CHECK(contains(everything, Q(123456789)));
    BOOST_CHECK(contains(everything, real_iv_mp(5)));
    BOOST_CHECK(overlaps(everything, real_iv_mp(Q(-7, 3))));
    BOOST_CHECK(!contains(real_iv_mp(5), everything));
    BOOST_CHECK(!contains_interior(real_iv_mp(real_mp(-1), real_mp(1)), everything));
    BOOST_CHECK(!(everything == everything));      // not certainly equal, even to itself
    BOOST_CHECK(everything != everything);
    BOOST_CHECK(identical(everything, everything)); // but the same set
    BOOST_CHECK(!is_exact(everything));
}

BOOST_AUTO_TEST_CASE(zeroth_and_negative_powers_around_zero)
{
    const real_iv_mp around_zero(real_mp(-1), real_mp(2));
    BOOST_CHECK(pow(around_zero, 0) == real_iv_mp(1));
    BOOST_CHECK(!is_finite(pow(around_zero, -1)));
    BOOST_CHECK(!is_finite(pow(around_zero, -2)));
    BOOST_CHECK(contains(pow(around_zero, 2), Q(4)));
    BOOST_CHECK(contains(pow(around_zero, 2), Q(0)));
    BOOST_CHECK(contains(pow(around_zero, 3), Q(-1)));
    BOOST_CHECK(pow(real_iv_mp(0), 0) == real_iv_mp(1));
    BOOST_CHECK(pow(complex_iv_mp(0), 5) == complex_iv_mp(0));
    BOOST_CHECK(contains(pow(real_iv_mp(Q(2, 3)), -3), Q(27, 8)));
}

BOOST_AUTO_TEST_CASE(an_interval_assigned_or_swapped_with_itself_is_unchanged)
{
    real_iv_mp x(Q(1, 3), 80);
    const real_iv_mp before = x;
    real_iv_mp& same = x;

    x = same;
    BOOST_CHECK(identical(x, before));
    BOOST_CHECK_EQUAL(Precision(x), 80u);

    x = std::move(same);
    BOOST_CHECK(identical(x, before));
    BOOST_CHECK_EQUAL(Precision(x), 80u);

    swap(x, same);
    BOOST_CHECK(identical(x, before));

    complex_iv_mp z(Q(2, 7), 80);
    const complex_iv_mp z_before = z;
    complex_iv_mp& z_same = z;
    z = z_same;
    z = std::move(z_same);
    swap(z, z_same);
    BOOST_CHECK(identical(z, z_before));
    BOOST_CHECK_EQUAL(Precision(z), 80u);
}

BOOST_AUTO_TEST_CASE(every_in_place_form_with_all_three_arguments_the_same)
{
    const mpq_rational q = Q(3, 7);
    real_iv_mp a(q), s(q), m(q), d(q), n(q);
    AddInPlace(a, a, a);
    SubtractInPlace(s, s, s);
    MultiplyInPlace(m, m, m);
    DivideInPlace(d, d, d);
    NegateInPlace(n, n);
    BOOST_CHECK(contains(a, Q(6, 7)));
    BOOST_CHECK(contains(s, Q(0)));
    BOOST_CHECK(contains(m, Q(9, 49)));
    BOOST_CHECK(contains(d, Q(1)));
    BOOST_CHECK(contains(n, Q(-3, 7)));

    complex_iv_mp ca(q), cm(q), cd(q);
    AddInPlace(ca, ca, ca);
    MultiplyInPlace(cm, cm, cm);
    DivideInPlace(cd, cd, cd);
    BOOST_CHECK(contains(ca, Q(6, 7)));
    BOOST_CHECK(contains(cm, Q(9, 49)));
    BOOST_CHECK(contains(cd, Q(1)));
}

BOOST_AUTO_TEST_CASE(precisions_at_the_extremes)
{
    // one digit: coarse, and still an enclosure
    const real_iv_mp coarse(Q(1, 3), 1);
    BOOST_CHECK_EQUAL(Precision(coarse), 1u);
    BOOST_CHECK(contains(coarse, Q(1, 3)));
    BOOST_CHECK(contains(coarse * coarse, Q(1, 9)));
    BOOST_CHECK(rad(coarse) > real_mp("1e-5"));

    // thousands of digits
    const real_iv_mp fine(Q(1, 3), 5000);
    BOOST_CHECK(contains(fine, Q(1, 3)));
    BOOST_CHECK(rad(fine) < real_mp("1e-4990"));
    BOOST_CHECK(contains(fine * coarse, Q(1, 9)));
    BOOST_CHECK_EQUAL(Precision(fine * coarse), 5000u);
}

// A precision is a positive number of digits: neither setter takes 0, which used to mean "the
// thread's precision at the time of use" (zero-filled memory still reads that way; see above).
BOOST_AUTO_TEST_CASE(neither_precision_setter_takes_zero_digits)
{
    real_iv_mp x(Q(1, 3));
    BOOST_CHECK_THROW(x.precision(0), bertini::InvalidArgument);
    BOOST_CHECK_THROW(WorkingPrecision(x, 0), bertini::InvalidArgument);
    complex_iv_mp z(x);
    BOOST_CHECK_THROW(Precision(z, 0), bertini::InvalidArgument);
    BOOST_CHECK_THROW(z.working_precision(0), bertini::InvalidArgument);
    BOOST_CHECK_EQUAL(Precision(x), working_digits);
}

BOOST_AUTO_TEST_CASE(strings_at_the_edges)
{
    for (std::string const& bad : {std::string(""), std::string("1.2.3"), std::string("0x10"), std::string("one"), std::string("[1 +/- "), std::string(" ")})
        BOOST_CHECK_THROW((real_iv_mp(bad)), bertini::ParseError);

    const real_iv_mp huge("1e999999999999");
    BOOST_CHECK(is_finite(huge));
    const real_iv_mp tiny("1e-999999999999");
    BOOST_CHECK(is_finite(tiny));
    BOOST_CHECK(is_finite(huge * tiny));

    const real_iv_mp ball("[1.5 +/- 0.25]");
    BOOST_CHECK(contains(ball, Q(5, 4)));
    BOOST_CHECK(contains(ball, Q(7, 4)));
    BOOST_CHECK(!contains(ball, Q(2)));

    BOOST_CHECK(!is_finite(real_iv_mp("nan")));
    BOOST_CHECK(!is_finite(real_iv_mp("inf")));
    BOOST_CHECK_THROW((complex_iv_mp(std::string("1"), std::string("i"))), bertini::ParseError);
}

BOOST_AUTO_TEST_CASE(serialization_round_trips_what_is_not_finite_and_what_is_huge)
{
    const real_iv_mp everything = real_iv_mp(1) / real_iv_mp(real_mp(-1), real_mp(1));
    const real_iv_mp huge("1e999999999999");
    const complex_iv_mp mixed(everything, real_iv_mp(Q(1, 3), 200));

    std::stringstream archive;
    {
        boost::archive::text_oarchive out(archive);
        out << everything << huge << mixed;
    }
    real_iv_mp everything_back, huge_back;
    complex_iv_mp mixed_back;
    {
        boost::archive::text_iarchive in(archive);
        in >> everything_back >> huge_back >> mixed_back;
    }
    BOOST_CHECK(identical(everything, everything_back));
    BOOST_CHECK(!is_finite(everything_back));
    BOOST_CHECK(identical(huge, huge_back));
    BOOST_CHECK(identical(mixed, mixed_back));
    BOOST_CHECK_EQUAL(Precision(mixed_back), Precision(mixed));
}

BOOST_AUTO_TEST_CASE(an_eigen_matrix_is_archivable_when_this_header_is_included_alone)
{
    // this file includes interval_mp.hpp and nothing else of b2's: the header must bring Eigen
    // in with b2's serialization plugin, or this does not compile
    Eigen::Matrix<real_iv_mp, Eigen::Dynamic, 1> v(2), w;
    v << real_iv_mp(Q(1, 3)), real_iv_mp(Q(2, 7));
    std::stringstream archive;
    {
        boost::archive::text_oarchive out(archive);
        out << v;
    }
    {
        boost::archive::text_iarchive in(archive);
        in >> w;
    }
    BOOST_REQUIRE_EQUAL(w.size(), 2);
    BOOST_CHECK(identical(v(0), w(0)));
    BOOST_CHECK(identical(v(1), w(1)));
}


// ---- Eigen over interval scalars ----
//
// Matrices of intervals go through Eigen: a caller's own linear algebra, and numpy's from Python.
// Every entry Eigen computes must enclose the exact entry, which is computed here in rationals.


using IvMat = Eigen::Matrix<complex_iv_mp, Eigen::Dynamic, Eigen::Dynamic>;
using IvVec = Eigen::Matrix<complex_iv_mp, Eigen::Dynamic, 1>;
using RealIvMat = Eigen::Matrix<real_iv_mp, Eigen::Dynamic, Eigen::Dynamic>;
using RealIvVec = Eigen::Matrix<real_iv_mp, Eigen::Dynamic, 1>;

// The exact entries a test matrix encloses: real part (i + 2) / (j + 3), imaginary (i - 2 j) / 7.
mpq_rational ExactRe(int i, int j) { return Q(i + 2, j + 3); }
mpq_rational ExactIm(int i, int j) { return Q(i - 2 * j, 7); }

IvMat EnclosingMatrix(int rows, int cols)
{
    IvMat m(rows, cols);
    for (int i = 0; i < rows; ++i)
        for (int j = 0; j < cols; ++j)
            m(i, j) = complex_iv_mp(real_iv_mp(ExactRe(i, j)), real_iv_mp(ExactIm(i, j)));
    return m;
}

bool EnclosesComplex(complex_iv_mp const& z, mpq_rational const& re, mpq_rational const& im)
{
    return contains(z.real(), re) && contains(z.imag(), im);
}



BOOST_AUTO_TEST_CASE(eigen_matrix_products_enclose_entry_for_entry)
{
    const IvMat A = EnclosingMatrix(2, 3), B = EnclosingMatrix(3, 4);
    const IvMat AB = A * B;
    BOOST_REQUIRE_EQUAL(AB.rows(), 2);
    BOOST_REQUIRE_EQUAL(AB.cols(), 4);
    for (int i = 0; i < 2; ++i)
        for (int j = 0; j < 4; ++j)
        {
            mpq_rational re = 0, im = 0;
            for (int k = 0; k < 3; ++k)
            {
                re += ExactRe(i, k) * ExactRe(k, j) - ExactIm(i, k) * ExactIm(k, j);
                im += ExactRe(i, k) * ExactIm(k, j) + ExactIm(i, k) * ExactRe(k, j);
            }
            BOOST_CHECK(EnclosesComplex(AB(i, j), re, im));
        }

    // (A B)^T and B^T A^T enclose the same numbers
    const IvMat left = (A * B).transpose(), right = B.transpose() * A.transpose();
    for (int i = 0; i < 4; ++i)
        for (int j = 0; j < 2; ++j)
            BOOST_CHECK(overlaps(left(i, j), right(i, j)));
}

BOOST_AUTO_TEST_CASE(eigen_transpose_adjoint_and_conjugate_move_and_conjugate_exactly)
{
    const IvMat A = EnclosingMatrix(3, 2);
    const IvMat T = A.transpose(), H = A.adjoint(), K = A.conjugate();
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 2; ++j)
        {
            BOOST_CHECK(identical(T(j, i), A(i, j)));
            BOOST_CHECK(identical(H(j, i), conj(A(i, j))));
            BOOST_CHECK(identical(K(i, j), conj(A(i, j))));
            BOOST_CHECK(EnclosesComplex(H(j, i), ExactRe(i, j), mpq_rational(-ExactIm(i, j))));
        }
}

BOOST_AUTO_TEST_CASE(eigen_dot_conjugates_its_first_argument)
{
    const IvMat A = EnclosingMatrix(3, 2);
    const IvVec v = A.col(0), w = A.col(1);
    const complex_iv_mp d = v.dot(w);           // sum conj(v_i) w_i
    mpq_rational re = 0, im = 0;
    for (int i = 0; i < 3; ++i)
    {
        re += ExactRe(i, 0) * ExactRe(i, 1) + ExactIm(i, 0) * ExactIm(i, 1);
        im += ExactRe(i, 0) * ExactIm(i, 1) - ExactIm(i, 0) * ExactRe(i, 1);
    }
    BOOST_CHECK(EnclosesComplex(d, re, im));

    // the squared norm of a vector is real, and the sum of the squared moduli
    const complex_iv_mp vv = v.dot(v);
    mpq_rational sum_of_squares = 0;
    for (int i = 0; i < 3; ++i)
        sum_of_squares += ExactRe(i, 0) * ExactRe(i, 0) + ExactIm(i, 0) * ExactIm(i, 0);
    BOOST_CHECK(EnclosesComplex(vv, sum_of_squares, 0));
    BOOST_CHECK(contains(v.squaredNorm(), sum_of_squares));
}

BOOST_AUTO_TEST_CASE(eigen_sums_and_coefficientwise_operations_enclose)
{
    const IvMat A = EnclosingMatrix(2, 3);
    mpq_rational re = 0, im = 0;
    for (int i = 0; i < 2; ++i)
        for (int j = 0; j < 3; ++j) { re += ExactRe(i, j); im += ExactIm(i, j); }
    BOOST_CHECK(EnclosesComplex(A.sum(), re, im));

    const IvMat twice = A + A, none = A - A, squares = A.cwiseProduct(A), scaled = complex_iv_mp(3) * A, negated = -A;
    for (int i = 0; i < 2; ++i)
        for (int j = 0; j < 3; ++j)
        {
            BOOST_CHECK(EnclosesComplex(twice(i, j), 2 * ExactRe(i, j), 2 * ExactIm(i, j)));
            BOOST_CHECK(EnclosesComplex(none(i, j), 0, 0));
            BOOST_CHECK(!is_exact(none(i, j)));        // x - x is not zero for an interval
            BOOST_CHECK(EnclosesComplex(squares(i, j), ExactRe(i, j) * ExactRe(i, j) - ExactIm(i, j) * ExactIm(i, j), 2 * ExactRe(i, j) * ExactIm(i, j)));
            BOOST_CHECK(EnclosesComplex(scaled(i, j), 3 * ExactRe(i, j), 3 * ExactIm(i, j)));
            BOOST_CHECK(EnclosesComplex(negated(i, j), mpq_rational(-ExactRe(i, j)), mpq_rational(-ExactIm(i, j))));
        }

    IvMat accumulated = A;
    accumulated += A;
    accumulated *= complex_iv_mp(2);
    accumulated -= A;
    BOOST_CHECK(EnclosesComplex(accumulated(1, 2), 3 * ExactRe(1, 2), 3 * ExactIm(1, 2)));
}

BOOST_AUTO_TEST_CASE(eigen_blocks_rows_and_segments_read_and_write_the_right_entries)
{
    IvMat A = EnclosingMatrix(4, 5);
    const IvMat original = A;

    const IvMat inner = A.block(1, 2, 2, 3);
    for (int i = 0; i < 2; ++i)
        for (int j = 0; j < 3; ++j)
            BOOST_CHECK(identical(inner(i, j), original(i + 1, j + 2)));

    A.row(0) = original.row(3);
    A.col(4) += original.col(0);
    A.block(2, 0, 2, 2) = IvMat::Zero(2, 2);
    for (int j = 0; j < 4; ++j)
        BOOST_CHECK(identical(A(0, j), original(3, j)));
    BOOST_CHECK(EnclosesComplex(A(1, 4), ExactRe(1, 4) + ExactRe(1, 0), ExactIm(1, 4) + ExactIm(1, 0)));
    BOOST_CHECK(A(3, 1) == complex_iv_mp(0));
    BOOST_CHECK(identical(A(1, 1), original(1, 1)));        // untouched

    IvVec v = original.col(2);
    v.segment(1, 2) = original.col(0).segment(2, 2);
    BOOST_CHECK(identical(v(0), original(0, 2)));
    BOOST_CHECK(identical(v(1), original(2, 0)));
    BOOST_CHECK(identical(v(2), original(3, 0)));
    BOOST_CHECK(identical(v(3), original(3, 2)));
}

BOOST_AUTO_TEST_CASE(eigen_constants_and_resizing)
{
    const IvMat zeros = IvMat::Zero(2, 3);
    const IvMat identity = IvMat::Identity(3, 3);
    const IvMat sevens = IvMat::Constant(2, 2, complex_iv_mp(7));
    for (int i = 0; i < 2; ++i)
        for (int j = 0; j < 3; ++j)
            BOOST_CHECK(zeros(i, j) == complex_iv_mp(0));
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j)
            BOOST_CHECK(identity(i, j) == complex_iv_mp(i == j ? 1 : 0));
    BOOST_CHECK(sevens(1, 0) == complex_iv_mp(7));

    // multiplying by the identity changes no entry's content
    const IvMat A = EnclosingMatrix(3, 3);
    const IvMat AI = A * identity;
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j)
            BOOST_CHECK(EnclosesComplex(AI(i, j), ExactRe(i, j), ExactIm(i, j)));

    IvMat grown = EnclosingMatrix(2, 2);
    grown.conservativeResize(3, 4);
    for (int i = 0; i < 2; ++i)
        for (int j = 0; j < 2; ++j)
            BOOST_CHECK(EnclosesComplex(grown(i, j), ExactRe(i, j), ExactIm(i, j)));
    grown.setZero();
    BOOST_CHECK(grown(2, 3) == complex_iv_mp(0));
    grown.resize(0, 0);
    BOOST_CHECK_EQUAL(grown.size(), 0);
    BOOST_CHECK((IvMat(0, 3) * IvMat(3, 0)).size() == 0);
    const IvMat from_nothing = IvMat(2, 0) * IvMat(0, 2);    // an empty sum is zero
    BOOST_CHECK(from_nothing(1, 1) == complex_iv_mp(0));
}

BOOST_AUTO_TEST_CASE(eigen_maps_zero_filled_memory_as_exact_zeros)
{
    // what numpy hands over: bytes that are all zero and were never constructed
    alignas(complex_iv_mp) unsigned char raw[4 * sizeof(complex_iv_mp)];
    std::memset(raw, 0, sizeof(raw));
    Eigen::Map<const IvVec> zeros(reinterpret_cast<complex_iv_mp const*>(raw), 4);

    const IvVec v = EnclosingMatrix(4, 1).col(0);
    BOOST_CHECK(zeros(2) == complex_iv_mp(0));
    BOOST_CHECK(zeros.dot(v) == complex_iv_mp(0));
    const IvVec sum = zeros + v;
    for (int i = 0; i < 4; ++i)
        BOOST_CHECK(EnclosesComplex(sum(i), ExactRe(i, 0), ExactIm(i, 0)));
    BOOST_CHECK_EQUAL(Precision(IvVec(zeros)(0)), working_digits);
}

BOOST_AUTO_TEST_CASE(eigen_over_real_intervals)
{
    RealIvMat A(2, 2);
    A << real_iv_mp(Q(1, 3)), real_iv_mp(Q(2, 7)),
         real_iv_mp(Q(-5, 4)), real_iv_mp(Q(3, 11));
    RealIvVec v(2);
    v << real_iv_mp(Q(7, 2)), real_iv_mp(Q(-1, 9));

    const RealIvVec Av = A * v;
    BOOST_CHECK(contains(Av(0), Q(1, 3) * Q(7, 2) + Q(2, 7) * Q(-1, 9)));
    BOOST_CHECK(contains(Av(1), Q(-5, 4) * Q(7, 2) + Q(3, 11) * Q(-1, 9)));
    BOOST_CHECK(contains(v.dot(v), Q(49, 4) + Q(1, 81)));
    BOOST_CHECK(contains(v.squaredNorm(), Q(49, 4) + Q(1, 81)));
    BOOST_CHECK(contains((A.transpose() * A)(0, 1), Q(1, 3) * Q(2, 7) + Q(-5, 4) * Q(3, 11)));
    BOOST_CHECK(identical(A.adjoint()(0, 1), A(1, 0)));     // real: the adjoint is the transpose
    BOOST_CHECK(contains(A.sum(), Q(1, 3) + Q(2, 7) + Q(-5, 4) + Q(3, 11)));
}

BOOST_AUTO_TEST_CASE(eigen_carries_what_is_not_finite_without_hiding_it)
{
    IvMat A = EnclosingMatrix(2, 2);
    A(0, 1) = complex_iv_mp(1) / complex_iv_mp(real_iv_mp(real_mp(-1), real_mp(1)));
    const IvVec v = EnclosingMatrix(2, 1).col(0);
    const IvVec Av = A * v;
    BOOST_CHECK(!is_finite(Av(0)));      // the row with the unbounded entry
    BOOST_CHECK(is_finite(Av(1)));       // the other row is unaffected
    BOOST_CHECK(!is_finite(A.sum()));
}

BOOST_AUTO_TEST_CASE(eigen_at_mixed_precisions_takes_the_larger)
{
    IvVec low(2), high(2);
    low << complex_iv_mp(Q(1, 3), 30), complex_iv_mp(Q(2, 7), 30);
    high << complex_iv_mp(Q(5, 9), 90), complex_iv_mp(Q(-4, 11), 90);
    const complex_iv_mp d = low.transpose() * high;
    BOOST_CHECK_EQUAL(Precision(d), 90u);
    BOOST_CHECK(contains(d, mpq_rational(Q(1, 3) * Q(5, 9) + Q(2, 7) * Q(-4, 11))));
    const IvVec sum = low + high;
    BOOST_CHECK_EQUAL(Precision(sum(0)), 90u);
}

// ---- MatrixProduct: the interval matrix product, by one FLINT call ----


using bertini::MatrixProduct;

// Entry (i, j) of the exact product of the matrices that EnclosingMatrix(rows, inner) and
// EnclosingMatrix(inner, cols) enclose.
void ExactProductEntry(int i, int j, int inner, mpq_rational& re, mpq_rational& im)
{
    re = 0;
    im = 0;
    for (int k = 0; k < inner; ++k)
    {
        re += ExactRe(i, k) * ExactRe(k, j) - ExactIm(i, k) * ExactIm(k, j);
        im += ExactRe(i, k) * ExactIm(k, j) + ExactIm(i, k) * ExactRe(k, j);
    }
}

// The number of entries of MatrixProduct(EnclosingMatrix(rows, inner), EnclosingMatrix(inner, cols))
// that fail to enclose the exact entry, with both factors enclosed at `digits`.
int EntriesNotEnclosingTheExactProduct(int rows, int inner, int cols, unsigned digits)
{
    IvMat A(rows, inner), B(inner, cols);
    for (int i = 0; i < rows; ++i)
        for (int k = 0; k < inner; ++k)
            A(i, k) = complex_iv_mp(real_iv_mp(ExactRe(i, k), digits), real_iv_mp(ExactIm(i, k), digits));
    for (int k = 0; k < inner; ++k)
        for (int j = 0; j < cols; ++j)
            B(k, j) = complex_iv_mp(real_iv_mp(ExactRe(k, j), digits), real_iv_mp(ExactIm(k, j), digits));

    const IvMat AB = MatrixProduct(A, B);
    if (AB.rows() != rows || AB.cols() != cols)
        return rows * cols;
    int failures = 0;
    for (int i = 0; i < rows; ++i)
        for (int j = 0; j < cols; ++j)
        {
            mpq_rational re, im;
            ExactProductEntry(i, j, inner, re, im);
            if (!EnclosesComplex(AB(i, j), re, im) || !is_finite(AB(i, j)) || Precision(AB(i, j)) != digits)
                ++failures;
        }
    return failures;
}

// A box whose corners are eighths, so that each corner is held exactly in binary and is known
// here as a rational: real part [re_lo / 8, re_hi / 8], imaginary part [im_lo / 8, im_hi / 8].
// The pattern has boxes across zero and boxes that are a segment or a single point.
struct EighthsBox
{
    int re_lo, re_hi, im_lo, im_hi;
};

EighthsBox EighthsBoxAt(int i, int j, int pattern)
{
    EighthsBox box;
    box.re_lo = ((5 * i + 3 * j + pattern) % 9) - 4;
    box.re_hi = box.re_lo + ((i + 2 * j + pattern) % 3);
    box.im_lo = ((2 * i + 7 * j + 3 * pattern) % 11) - 5;
    box.im_hi = box.im_lo + ((i + j + pattern) % 4);
    return box;
}

complex_iv_mp AsInterval(EighthsBox const& box)
{
    return complex_iv_mp(real_iv_mp(real_mp(box.re_lo) / 8, real_mp(box.re_hi) / 8),
                         real_iv_mp(real_mp(box.im_lo) / 8, real_mp(box.im_hi) / 8));
}

IvMat EighthsMatrix(int rows, int cols, int pattern)
{
    IvMat m(rows, cols);
    for (int i = 0; i < rows; ++i)
        for (int j = 0; j < cols; ++j)
            m(i, j) = AsInterval(EighthsBoxAt(i, j, pattern));
    return m;
}

// One of the four corners of the box at (i, j), chosen by `choice` and the position, as eighths.
void CornerAt(int i, int j, int pattern, int choice, int& re_eighths, int& im_eighths)
{
    const EighthsBox box = EighthsBoxAt(i, j, pattern);
    const int pick = (choice * 7 + i * 3 + j * 5 + (choice * i * j) % 4) % 4;
    re_eighths = (pick & 1) ? box.re_hi : box.re_lo;
    im_eighths = (pick & 2) ? box.im_hi : box.im_lo;
}

// The larger of the two radii of a box.
real_mp LargerRadius(complex_iv_mp const& z)
{
    const real_mp re = rad(z.real()), im = rad(z.imag());
    return re > im ? re : im;
}



BOOST_AUTO_TEST_CASE(matrix_product_encloses_the_exact_product_at_every_shape)
{
    // rows, inner, cols: a single entry, a row times a column, a column times a row, tall, wide, square
    const int shapes[][3] = {{1, 1, 1}, {2, 3, 4}, {1, 5, 1}, {5, 1, 5}, {4, 4, 4}, {7, 2, 9}, {9, 6, 2}, {3, 11, 3}};
    for (auto const& shape : shapes)
        BOOST_CHECK_MESSAGE(EntriesNotEnclosingTheExactProduct(shape[0], shape[1], shape[2], working_digits) == 0,
                            shape[0] << " x " << shape[1] << " times " << shape[1] << " x " << shape[2]);
}

BOOST_AUTO_TEST_CASE(matrix_product_encloses_the_exact_product_at_every_size_and_precision)
{
    // FLINT multiplies small and large matrices differently, and where it changes over depends on
    // the precision.  Every size here, at a low, a middling and a high precision, is checked against
    // the exact rational product.
    const int sizes[] = {2, 3, 4, 5, 8, 13, 21, 34, 55};
    const unsigned precisions[] = {16, 30, 100, 400};
    for (int n : sizes)
        for (unsigned digits : precisions)
            BOOST_CHECK_MESSAGE(EntriesNotEnclosingTheExactProduct(n, n, n, digits) == 0, "n = " << n << " at " << digits << " digits");
}

BOOST_AUTO_TEST_CASE(matrix_product_of_large_rectangular_matrices_encloses_the_exact_product)
{
    BOOST_CHECK_EQUAL(EntriesNotEnclosingTheExactProduct(40, 70, 30, working_digits), 0);
    BOOST_CHECK_EQUAL(EntriesNotEnclosingTheExactProduct(70, 25, 60, working_digits), 0);
    BOOST_CHECK_EQUAL(EntriesNotEnclosingTheExactProduct(3, 90, 4, working_digits), 0);
    BOOST_CHECK_EQUAL(EntriesNotEnclosingTheExactProduct(80, 2, 80, working_digits), 0);
}

BOOST_AUTO_TEST_CASE(matrix_product_of_wide_boxes_encloses_the_product_of_their_corners)
{
    // The extreme values of a product of boxes are taken at corners.  For several choices of one
    // corner from every box of both factors, the exact product of the two corner matrices must
    // lie in the result.
    const int shapes[][3] = {{1, 1, 1}, {3, 3, 3}, {6, 4, 5}, {24, 24, 24}, {45, 45, 45}};
    for (auto const& shape : shapes)
    {
        const int rows = shape[0], inner = shape[1], cols = shape[2];
        const IvMat A = EighthsMatrix(rows, inner, 1), B = EighthsMatrix(inner, cols, 2);
        const IvMat AB = MatrixProduct(A, B);
        int failures = 0;
        for (int choice = 0; choice < 6; ++choice)
            for (int i = 0; i < rows; ++i)
                for (int j = 0; j < cols; ++j)
                {
                    long re = 0, im = 0;        // in sixty-fourths
                    for (int k = 0; k < inner; ++k)
                    {
                        int a_re, a_im, b_re, b_im;
                        CornerAt(i, k, 1, choice, a_re, a_im);
                        CornerAt(k, j, 2, choice + 11, b_re, b_im);
                        re += a_re * b_re - a_im * b_im;
                        im += a_re * b_im + a_im * b_re;
                    }
                    if (!EnclosesComplex(AB(i, j), Q(re, 64), Q(im, 64)))
                        ++failures;
                }
        BOOST_CHECK_MESSAGE(failures == 0, failures << " corner products outside the result for " << rows << " x " << inner << " times " << inner << " x " << cols);
    }
}

BOOST_AUTO_TEST_CASE(matrix_product_of_points_with_wide_boxes_encloses_the_product_with_every_corner)
{
    // The use the Krawczyk test makes of it: the left factor is a matrix of points, the right one of boxes.
    const int n = 12;
    IvMat points(n, n);
    for (int i = 0; i < n; ++i)
        for (int j = 0; j < n; ++j)
        {
            int re, im;
            CornerAt(i, j, 4, 0, re, im);
            points(i, j) = complex_iv_mp(real_iv_mp(real_mp(re) / 8), real_iv_mp(real_mp(im) / 8));
            BOOST_REQUIRE(is_exact(points(i, j)));
        }
    const IvMat boxes = EighthsMatrix(n, n, 5);
    const IvMat product = MatrixProduct(points, boxes);
    int failures = 0;
    for (int choice = 0; choice < 8; ++choice)
        for (int i = 0; i < n; ++i)
            for (int j = 0; j < n; ++j)
            {
                long re = 0, im = 0;
                for (int k = 0; k < n; ++k)
                {
                    int a_re, a_im, b_re, b_im;
                    CornerAt(i, k, 4, 0, a_re, a_im);
                    CornerAt(k, j, 5, choice, b_re, b_im);
                    re += a_re * b_re - a_im * b_im;
                    im += a_re * b_im + a_im * b_re;
                }
                if (!EnclosesComplex(product(i, j), Q(re, 64), Q(im, 64)))
                    ++failures;
            }
    BOOST_CHECK_EQUAL(failures, 0);
}

BOOST_AUTO_TEST_CASE(matrix_product_of_integer_matrices_is_exact)
{
    IvMat A(2, 3), B(3, 2);
    A << complex_iv_mp(1), complex_iv_mp(-2), complex_iv_mp(3),
         complex_iv_mp(4), complex_iv_mp(5), complex_iv_mp(-6);
    B << complex_iv_mp(7), complex_iv_mp(-8),
         complex_iv_mp(9), complex_iv_mp(10),
         complex_iv_mp(-11), complex_iv_mp(12);
    const IvMat AB = MatrixProduct(A, B);
    BOOST_REQUIRE_EQUAL(AB.rows(), 2);
    BOOST_REQUIRE_EQUAL(AB.cols(), 2);
    BOOST_CHECK(AB(0, 0) == complex_iv_mp(7 - 18 - 33));
    BOOST_CHECK(AB(0, 1) == complex_iv_mp(-8 - 20 + 36));
    BOOST_CHECK(AB(1, 0) == complex_iv_mp(28 + 45 + 66));
    BOOST_CHECK(AB(1, 1) == complex_iv_mp(-32 + 50 - 72));
    for (int i = 0; i < 2; ++i)
        for (int j = 0; j < 2; ++j)
            BOOST_CHECK(is_exact(AB(i, j)));
}

BOOST_AUTO_TEST_CASE(matrix_product_does_not_commute)
{
    IvMat A(2, 2), B(2, 2);
    A << complex_iv_mp(1), complex_iv_mp(2),
         complex_iv_mp(3), complex_iv_mp(4);
    B << complex_iv_mp(0), complex_iv_mp(1),
         complex_iv_mp(5), complex_iv_mp(0);
    const IvMat AB = MatrixProduct(A, B), BA = MatrixProduct(B, A);
    BOOST_CHECK(AB(0, 0) == complex_iv_mp(10));
    BOOST_CHECK(AB(0, 1) == complex_iv_mp(1));
    BOOST_CHECK(AB(1, 0) == complex_iv_mp(20));
    BOOST_CHECK(AB(1, 1) == complex_iv_mp(3));
    BOOST_CHECK(BA(0, 0) == complex_iv_mp(3));
    BOOST_CHECK(BA(0, 1) == complex_iv_mp(4));
    BOOST_CHECK(BA(1, 0) == complex_iv_mp(5));
    BOOST_CHECK(BA(1, 1) == complex_iv_mp(10));
}

BOOST_AUTO_TEST_CASE(matrix_product_multiplies_complex_entries_as_complex_numbers)
{
    // (1 + 2i)(3 - i) = 5 + 5i: neither part by part, nor with a conjugate
    IvMat A(1, 1), B(1, 1);
    A << complex_iv_mp(real_iv_mp(1), real_iv_mp(2));
    B << complex_iv_mp(real_iv_mp(3), real_iv_mp(-1));
    const IvMat AB = MatrixProduct(A, B);
    BOOST_CHECK(AB(0, 0) == complex_iv_mp(real_iv_mp(5), real_iv_mp(5)));
}

BOOST_AUTO_TEST_CASE(matrix_product_refuses_factors_whose_sizes_do_not_fit)
{
    BOOST_CHECK_THROW(MatrixProduct(EnclosingMatrix(2, 3), EnclosingMatrix(2, 3)), bertini::InvalidArgument);
    BOOST_CHECK_THROW(MatrixProduct(EnclosingMatrix(3, 1), EnclosingMatrix(3, 1)), bertini::InvalidArgument);
    BOOST_CHECK_THROW(MatrixProduct(EnclosingMatrix(2, 2), IvMat(0, 2)), bertini::InvalidArgument);
    BOOST_CHECK_NO_THROW(MatrixProduct(EnclosingMatrix(2, 3), EnclosingMatrix(3, 2)));
}

BOOST_AUTO_TEST_CASE(matrix_product_with_an_empty_dimension)
{
    const IvMat nothing = MatrixProduct(IvMat(0, 0), IvMat(0, 0));
    BOOST_CHECK_EQUAL(nothing.rows(), 0);
    BOOST_CHECK_EQUAL(nothing.cols(), 0);

    // 2 x 0 times 0 x 3: every entry is an empty sum, an exact zero
    const IvMat zeros = MatrixProduct(IvMat(2, 0), IvMat(0, 3));
    BOOST_REQUIRE_EQUAL(zeros.rows(), 2);
    BOOST_REQUIRE_EQUAL(zeros.cols(), 3);
    for (int i = 0; i < 2; ++i)
        for (int j = 0; j < 3; ++j)
        {
            BOOST_CHECK(zeros(i, j) == complex_iv_mp(0));
            BOOST_CHECK_EQUAL(Precision(zeros(i, j)), working_digits);
        }

    const IvMat no_rows = MatrixProduct(IvMat(0, 3), EnclosingMatrix(3, 2));
    BOOST_CHECK_EQUAL(no_rows.rows(), 0);
    BOOST_CHECK_EQUAL(no_rows.cols(), 2);
}

BOOST_AUTO_TEST_CASE(matrix_product_takes_the_largest_precision_among_all_entries)
{
    IvMat A = EnclosingMatrix(3, 3), B = EnclosingMatrix(3, 3);
    IvMat AB = MatrixProduct(A, B);
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j)
            BOOST_CHECK_EQUAL(Precision(AB(i, j)), working_digits);

    // one entry of the right factor at 90 digits: the whole product is computed at 90
    Precision(B(2, 1), 90);
    AB = MatrixProduct(A, B);
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j)
            BOOST_CHECK_EQUAL(Precision(AB(i, j)), 90u);

    // and one of the left factor at 150
    Precision(A(0, 0), 150);
    AB = MatrixProduct(A, B);
    BOOST_CHECK_EQUAL(Precision(AB(1, 2)), 150u);

    BOOST_CHECK_EQUAL(bertini::ThreadPrecision(), working_digits);
    BOOST_CHECK_EQUAL(bertini::DefaultPrecision(), working_digits);
}

BOOST_AUTO_TEST_CASE(matrix_product_at_a_higher_precision_is_tighter)
{
    for (int n : {3, 40})
    {
        IvMat low(n, n), high(n, n);
        for (int i = 0; i < n; ++i)
            for (int j = 0; j < n; ++j)
            {
                low(i, j) = complex_iv_mp(real_iv_mp(ExactRe(i, j), 30), real_iv_mp(ExactIm(i, j), 30));
                high(i, j) = complex_iv_mp(real_iv_mp(ExactRe(i, j), 120), real_iv_mp(ExactIm(i, j), 120));
            }
        const IvMat low_product = MatrixProduct(low, low), high_product = MatrixProduct(high, high);
        for (int i = 0; i < n; ++i)
            for (int j = 0; j < n; ++j)
            {
                BOOST_CHECK(LargerRadius(low_product(i, j)) < real_mp("1e-20"));
                BOOST_CHECK(LargerRadius(high_product(i, j)) < real_mp("1e-110"));
                BOOST_CHECK(overlaps(low_product(i, j), high_product(i, j)));     // both hold the exact entry
            }
    }
}

BOOST_AUTO_TEST_CASE(matrix_product_is_about_as_tight_as_summing_interval_products)
{
    // Not a requirement of an enclosure, and a guard all the same: a product that came back as
    // wide as the plane would enclose, and certify nothing.  FLINT's bound for a large matrix is
    // a little wider than the entry by entry sum, never by much.
    for (int n : {2, 6, 24, 45})
    {
        const IvMat A = EighthsMatrix(n, n, 1), B = EighthsMatrix(n, n, 2);
        const IvMat by_flint = MatrixProduct(A, B);
        const IvMat by_sums = A * B;
        for (int i = 0; i < n; ++i)
            for (int j = 0; j < n; ++j)
            {
                BOOST_CHECK(overlaps(by_flint(i, j), by_sums(i, j)));
                BOOST_CHECK(LargerRadius(by_flint(i, j)) <= 2 * LargerRadius(by_sums(i, j)) + real_mp("1e-20"));
            }
    }
}

BOOST_AUTO_TEST_CASE(matrix_product_carries_what_is_not_finite_to_the_entries_that_use_it)
{
    for (int n : {2, 30})
    {
        IvMat A = EnclosingMatrix(n, n);
        const IvMat B = EnclosingMatrix(n, n);
        A(0, 1) = complex_iv_mp(1) / complex_iv_mp(real_iv_mp(real_mp(-1), real_mp(1)));
        BOOST_REQUIRE(!is_finite(A(0, 1)));

        const IvMat AB = MatrixProduct(A, B);
        for (int j = 0; j < n; ++j)
            BOOST_CHECK(!is_finite(AB(0, j)));      // row 0 of the product uses the entry that has no bound

        const IvMat BA = MatrixProduct(B, A);
        for (int i = 0; i < n; ++i)
            BOOST_CHECK(!is_finite(BA(i, 1)));      // and so does column 1 of the product the other way around
    }
}

BOOST_AUTO_TEST_CASE(matrix_product_leaves_its_factors_as_they_were)
{
    const IvMat A = EighthsMatrix(4, 4, 1), B = EighthsMatrix(4, 4, 2);
    const IvMat A_before = A, B_before = B;
    MatrixProduct(A, B);
    MatrixProduct(A, A);       // the same matrix as both factors
    for (int i = 0; i < 4; ++i)
        for (int j = 0; j < 4; ++j)
        {
            BOOST_CHECK(identical(A(i, j), A_before(i, j)));
            BOOST_CHECK(identical(B(i, j), B_before(i, j)));
            BOOST_CHECK_EQUAL(Precision(A(i, j)), Precision(A_before(i, j)));
        }
}

// ---- ApproximateInverse: a floating point inverse of a matrix of points, by one FLINT call ----


using bertini::ApproximateInverse;
using PointMat = Eigen::Matrix<complex_mp, Eigen::Dynamic, Eigen::Dynamic>;

// The rational q as a multiprecision point at `digits`, correctly rounded.
complex_mp PointAt(mpq_rational const& re, mpq_rational const& im, unsigned digits)
{
    return mid(complex_iv_mp(real_iv_mp(re, digits), real_iv_mp(im, digits)));
}

// A well conditioned n by n complex matrix at `digits`: the entries of EnclosingMatrix, with 10 n
// added along the diagonal (the entries alone make a matrix of rank three).
PointMat WellConditioned(int n, unsigned digits)
{
    PointMat m(n, n);
    for (int i = 0; i < n; ++i)
        for (int j = 0; j < n; ++j)
            m(i, j) = PointAt(ExactRe(i, j) + (i == j ? 10 * n : 0), ExactIm(i, j), digits);
    return m;
}

// An upper bound for the largest modulus among the entries of A X - 1, by interval arithmetic.
real_mp ResidualOfInverse(PointMat const& A, PointMat const& X)
{
    const Eigen::Index n = A.rows();
    IvMat a(n, n), x(n, n);
    for (Eigen::Index i = 0; i < n; ++i)
        for (Eigen::Index j = 0; j < n; ++j)
        {
            a(i, j) = complex_iv_mp(A(i, j));
            x(i, j) = complex_iv_mp(X(i, j));
        }
    const IvMat ax = MatrixProduct(a, x);
    real_mp worst(0);
    for (Eigen::Index i = 0; i < n; ++i)
        for (Eigen::Index j = 0; j < n; ++j)
        {
            const real_mp bound = upper(abs(ax(i, j) - complex_iv_mp(i == j ? 1 : 0)));
            if (bound > worst)
                worst = bound;
        }
    return worst;
}



BOOST_AUTO_TEST_CASE(approximate_inverse_of_a_two_by_two_matrix)
{
    // [1 2; 3 4] has the inverse [-2 1; 3/2 -1/2], every entry of which is exact in binary
    PointMat A(2, 2), X;
    A << complex_mp(1), complex_mp(2), complex_mp(3), complex_mp(4);
    BOOST_REQUIRE(ApproximateInverse(A, X, working_digits));
    BOOST_REQUIRE_EQUAL(X.rows(), 2);
    BOOST_REQUIRE_EQUAL(X.cols(), 2);
    const real_mp tolerance("1e-27");
    BOOST_CHECK(abs(X(0, 0) - complex_mp(-2)) < tolerance);
    BOOST_CHECK(abs(X(0, 1) - complex_mp(1)) < tolerance);
    BOOST_CHECK(abs(X(1, 0) - complex_mp(real_mp(3) / 2)) < tolerance);
    BOOST_CHECK(abs(X(1, 1) - complex_mp(real_mp(-1) / 2)) < tolerance);
}

BOOST_AUTO_TEST_CASE(approximate_inverse_of_complex_entries)
{
    // 1 / i = -i, and [0 i; 1 0] has the inverse [0 1; -i 0]: a product by parts, or a conjugate, would differ
    PointMat A(1, 1), X;
    A << complex_mp(real_mp(0), real_mp(1));
    BOOST_REQUIRE(ApproximateInverse(A, X, working_digits));
    BOOST_CHECK(abs(X(0, 0) - complex_mp(real_mp(0), real_mp(-1))) < real_mp("1e-27"));

    PointMat B(2, 2);
    B << complex_mp(0), complex_mp(real_mp(0), real_mp(1)), complex_mp(1), complex_mp(0);
    BOOST_REQUIRE(ApproximateInverse(B, X, working_digits));
    BOOST_CHECK(abs(X(0, 0)) < real_mp("1e-27"));
    BOOST_CHECK(abs(X(0, 1) - complex_mp(1)) < real_mp("1e-27"));
    BOOST_CHECK(abs(X(1, 0) - complex_mp(real_mp(0), real_mp(-1))) < real_mp("1e-27"));
    BOOST_CHECK(abs(X(1, 1)) < real_mp("1e-27"));
}

BOOST_AUTO_TEST_CASE(approximate_inverse_times_the_matrix_is_the_identity_to_working_accuracy)
{
    for (int n : {1, 2, 3, 7, 20, 45, 90})
        for (unsigned digits : {16u, 30u, 100u, 300u})
        {
            const PointMat A = WellConditioned(n, digits);
            PointMat X;
            BOOST_REQUIRE_MESSAGE(ApproximateInverse(A, X, digits), "n = " << n << " at " << digits << " digits");
            BOOST_REQUIRE_EQUAL(X.rows(), n);
            BOOST_REQUIRE_EQUAL(X.cols(), n);
            // five digits of slack for the size of the entries and the conditioning
            const real_mp tolerance = pow(real_mp(10), -static_cast<int>(digits) + 5);
            const real_mp residual = ResidualOfInverse(A, X);
            BOOST_CHECK_MESSAGE(residual < tolerance, "n = " << n << " at " << digits << " digits: residual " << residual);
        }
}

BOOST_AUTO_TEST_CASE(approximate_inverse_exchanges_rows_when_a_pivot_is_zero)
{
    // The leading entry is zero, and so is the next one after the first exchange.
    PointMat A(3, 3), X;
    A << complex_mp(0), complex_mp(0), complex_mp(2),
         complex_mp(0), complex_mp(4), complex_mp(1),
         complex_mp(8), complex_mp(1), complex_mp(3);
    BOOST_REQUIRE(ApproximateInverse(A, X, working_digits));
    BOOST_CHECK(ResidualOfInverse(A, X) < real_mp("1e-26"));
    BOOST_CHECK(abs(X(2, 0) - complex_mp(real_mp(1) / 2)) < real_mp("1e-27"));     // the last row of the inverse is (1/2, 0, 0)
    BOOST_CHECK(abs(X(2, 1)) < real_mp("1e-27"));
}

BOOST_AUTO_TEST_CASE(approximate_inverse_of_a_matrix_that_is_exactly_singular_is_not_computed)
{
    PointMat X(1, 1);
    X << complex_mp(7);

    PointMat dependent_rows(2, 2);
    dependent_rows << complex_mp(1), complex_mp(2), complex_mp(2), complex_mp(4);
    BOOST_CHECK(!ApproximateInverse(dependent_rows, X, working_digits));

    BOOST_CHECK(!ApproximateInverse(PointMat::Zero(3, 3), X, working_digits));

    PointMat zero_column(3, 3);
    zero_column << complex_mp(1), complex_mp(0), complex_mp(2),
                   complex_mp(3), complex_mp(0), complex_mp(4),
                   complex_mp(5), complex_mp(0), complex_mp(7);
    BOOST_CHECK(!ApproximateInverse(zero_column, X, working_digits));

    PointMat one_zero(1, 1);
    one_zero << complex_mp(0);
    BOOST_CHECK(!ApproximateInverse(one_zero, X, working_digits));

    // and what was handed in to receive the inverse is as it was
    BOOST_REQUIRE_EQUAL(X.rows(), 1);
    BOOST_CHECK(X(0, 0) == complex_mp(7));
}

BOOST_AUTO_TEST_CASE(approximate_inverse_of_a_matrix_with_an_entry_that_is_not_finite_is_not_computed)
{
    PointMat X;
    for (double bad : {std::numeric_limits<double>::quiet_NaN(), std::numeric_limits<double>::infinity(), -std::numeric_limits<double>::infinity()})
    {
        PointMat A = WellConditioned(3, working_digits);
        A(1, 2) = complex_mp(real_mp(bad), real_mp(1));
        BOOST_CHECK(!ApproximateInverse(A, X, working_digits));
        A(1, 2) = complex_mp(real_mp(1), real_mp(bad));
        BOOST_CHECK(!ApproximateInverse(A, X, working_digits));
    }
    BOOST_CHECK_EQUAL(X.size(), 0);
}

BOOST_AUTO_TEST_CASE(approximate_inverse_refuses_a_matrix_that_is_not_square)
{
    PointMat X;
    BOOST_CHECK_THROW(ApproximateInverse(PointMat::Zero(2, 3), X, working_digits), bertini::InvalidArgument);
    BOOST_CHECK_THROW(ApproximateInverse(PointMat::Zero(3, 1), X, working_digits), bertini::InvalidArgument);
    BOOST_CHECK_THROW(ApproximateInverse(PointMat::Zero(0, 2), X, working_digits), bertini::InvalidArgument);
}

BOOST_AUTO_TEST_CASE(approximate_inverse_of_a_matrix_without_entries_is_one_without_entries)
{
    PointMat X(2, 2);
    BOOST_CHECK(ApproximateInverse(PointMat(0, 0), X, working_digits));
    BOOST_CHECK_EQUAL(X.rows(), 0);
    BOOST_CHECK_EQUAL(X.cols(), 0);
}

BOOST_AUTO_TEST_CASE(approximate_inverse_is_computed_at_the_digits_asked_for)
{
    // the matrix at 30 digits, the inverse asked for at 30, at 90, and at the thread's precision
    const PointMat A = WellConditioned(4, 30);
    PointMat at_30, at_90, at_thread;
    BOOST_REQUIRE(ApproximateInverse(A, at_30, 30));
    BOOST_REQUIRE(ApproximateInverse(A, at_90, 90));
    BOOST_REQUIRE(ApproximateInverse(A, at_thread, 0));
    for (int i = 0; i < 4; ++i)
        for (int j = 0; j < 4; ++j)
        {
            BOOST_CHECK_EQUAL(at_30(i, j).precision(), 30u);
            BOOST_CHECK_EQUAL(at_90(i, j).precision(), 90u);
            BOOST_CHECK_EQUAL(at_thread(i, j).precision(), working_digits);
        }
    // the matrix is what it is at any precision, and its inverse at 90 digits is good to 90
    BOOST_CHECK(ResidualOfInverse(A, at_30) < real_mp("1e-26"));
    BOOST_CHECK(ResidualOfInverse(A, at_90) < real_mp("1e-86"));
    BOOST_CHECK(ResidualOfInverse(A, at_30) > real_mp("1e-40"));        // and at 30 digits it is not

    // a matrix held at 90 digits, inverted at 30
    const PointMat fine = WellConditioned(4, 90);
    PointMat coarse_inverse;
    BOOST_REQUIRE(ApproximateInverse(fine, coarse_inverse, 30));
    BOOST_CHECK_EQUAL(coarse_inverse(2, 1).precision(), 30u);
    BOOST_CHECK(ResidualOfInverse(fine, coarse_inverse) < real_mp("1e-26"));

    BOOST_CHECK_EQUAL(bertini::ThreadPrecision(), working_digits);
    BOOST_CHECK_EQUAL(bertini::DefaultPrecision(), working_digits);
}

BOOST_AUTO_TEST_CASE(approximate_inverse_of_an_ill_conditioned_matrix_gains_from_precision)
{
    // The 8 by 8 Hilbert matrix, 1 / (i + j + 1), has condition number about 1.5e10, and its
    // inverse has integer entries: 64 in the corner and 176679360 as the largest but one... the
    // corner is enough.  At 16 digits a few digits survive; at 100, about ninety.
    for (unsigned digits : {16u, 100u})
    {
        PointMat H(8, 8), X;
        for (int i = 0; i < 8; ++i)
            for (int j = 0; j < 8; ++j)
                H(i, j) = PointAt(Q(1, i + j + 1), 0, digits);
        BOOST_REQUIRE(ApproximateInverse(H, X, digits));
        const real_mp error = abs(X(0, 0) - complex_mp(64));
        if (digits == 16)
        {
            BOOST_CHECK(error < real_mp("1e-2"));
            BOOST_CHECK(error > real_mp("1e-14"));
        }
        else
            BOOST_CHECK(error < real_mp("1e-80"));
    }
}

BOOST_AUTO_TEST_CASE(approximate_inverse_may_be_written_over_the_matrix_and_leaves_it_alone_otherwise)
{
    const PointMat original = WellConditioned(5, working_digits);
    PointMat A = original, X;
    BOOST_REQUIRE(ApproximateInverse(A, X, working_digits));
    for (int i = 0; i < 5; ++i)
        for (int j = 0; j < 5; ++j)
            BOOST_CHECK(A(i, j) == original(i, j));

    BOOST_REQUIRE(ApproximateInverse(A, A, working_digits));       // the inverse written over the matrix
    for (int i = 0; i < 5; ++i)
        for (int j = 0; j < 5; ++j)
            BOOST_CHECK(A(i, j) == X(i, j));
}

BOOST_AUTO_TEST_CASE(approximate_inverse_twice_is_the_matrix_again)
{
    const PointMat A = WellConditioned(6, working_digits);
    PointMat X, back;
    BOOST_REQUIRE(ApproximateInverse(A, X, working_digits));
    BOOST_REQUIRE(ApproximateInverse(X, back, working_digits));
    for (int i = 0; i < 6; ++i)
        for (int j = 0; j < 6; ++j)
            BOOST_CHECK(abs(back(i, j) - A(i, j)) < real_mp("1e-24"));
}

// ---- which boxes meet a branch cut ----


complex_iv_mp RectOf(double re_lower, double re_upper, double im_lower, double im_upper)
{
    return complex_iv_mp(real_iv_mp(real_mp(re_lower), real_mp(re_upper)), real_iv_mp(real_mp(im_lower), real_mp(im_upper)));
}



BOOST_AUTO_TEST_CASE(a_box_meets_the_non_positive_real_axis_when_it_has_a_point_on_it)
{
    using bertini::MeetsNonPositiveRealAxis;
    BOOST_CHECK(MeetsNonPositiveRealAxis(RectOf(-2, -1, -1, 1)));          // across
    BOOST_CHECK(MeetsNonPositiveRealAxis(RectOf(-2, -1, 0, 1)));           // an edge on it
    BOOST_CHECK(MeetsNonPositiveRealAxis(RectOf(-2, -1, -1, 0)));
    BOOST_CHECK(MeetsNonPositiveRealAxis(RectOf(-1, 1, -1, 1)));           // zero inside
    BOOST_CHECK(MeetsNonPositiveRealAxis(RectOf(0, 1, -1, 1)));            // zero on an edge
    BOOST_CHECK(MeetsNonPositiveRealAxis(RectOf(0, 1, 0, 1)));             // zero at a corner
    BOOST_CHECK(MeetsNonPositiveRealAxis(complex_iv_mp(0)));               // the point zero
    BOOST_CHECK(MeetsNonPositiveRealAxis(complex_iv_mp(-3)));              // a point on the cut
    BOOST_CHECK(!MeetsNonPositiveRealAxis(RectOf(-2, -1, 0.25, 1)));       // above
    BOOST_CHECK(!MeetsNonPositiveRealAxis(RectOf(-2, -1, -1, -0.25)));     // below
    BOOST_CHECK(!MeetsNonPositiveRealAxis(RectOf(0.25, 1, -1, 1)));        // to the right
    BOOST_CHECK(!MeetsNonPositiveRealAxis(complex_iv_mp(3)));              // a positive point
    BOOST_CHECK(!MeetsNonPositiveRealAxis(complex_iv_mp(real_iv_mp(-3), real_iv_mp(1))));

    // as close as a ball can say: [2^-90, 2^-89] is positive, and [0, 2^-90] is not.  (A ball
    // keeps its radius to 30 bits, rounded up, so a wide interval with a tiny bound, like
    // [2^-90, 1], is stored reaching a hair past zero, and meets.)
    const real_mp tiny = pow(real_mp(2), -90);
    BOOST_CHECK(!MeetsNonPositiveRealAxis(complex_iv_mp(real_iv_mp(tiny, 2 * tiny), real_iv_mp(real_mp(-1), real_mp(1)))));
    BOOST_CHECK(MeetsNonPositiveRealAxis(complex_iv_mp(real_iv_mp(real_mp(0), tiny), real_iv_mp(real_mp(-1), real_mp(1)))));
    BOOST_CHECK(!MeetsNonPositiveRealAxis(complex_iv_mp(real_iv_mp(real_mp(-1), real_mp(1)), real_iv_mp(tiny, 2 * tiny))));
    BOOST_CHECK(MeetsNonPositiveRealAxis(complex_iv_mp(real_iv_mp(tiny, real_mp(1)), real_iv_mp(real_mp(-1), real_mp(1)))));

    // a real interval is on the real axis: only its sign matters
    BOOST_CHECK(MeetsNonPositiveRealAxis(real_iv_mp(real_mp(-1), real_mp(1))));
    BOOST_CHECK(MeetsNonPositiveRealAxis(real_iv_mp(real_mp(0), real_mp(1))));
    BOOST_CHECK(MeetsNonPositiveRealAxis(real_iv_mp(-2)));
    BOOST_CHECK(MeetsNonPositiveRealAxis(real_iv_mp(0)));
    BOOST_CHECK(!MeetsNonPositiveRealAxis(real_iv_mp(real_mp(0.5), real_mp(1))));
    BOOST_CHECK(!MeetsNonPositiveRealAxis(real_iv_mp(Q(1, 3))));
}

BOOST_AUTO_TEST_CASE(a_box_meets_the_real_axis_outside_the_unit_interval_when_it_has_a_point_there)
{
    using bertini::MeetsRealAxisOutsideUnitInterval;
    BOOST_CHECK(MeetsRealAxisOutsideUnitInterval(RectOf(1.25, 2, -1, 1)));       // across the right cut
    BOOST_CHECK(MeetsRealAxisOutsideUnitInterval(RectOf(-2, -1.25, -1, 1)));     // across the left cut
    BOOST_CHECK(MeetsRealAxisOutsideUnitInterval(RectOf(0.5, 1, -1, 1)));        // the branch point 1 on an edge
    BOOST_CHECK(MeetsRealAxisOutsideUnitInterval(RectOf(-1, -0.5, -1, 1)));      // the branch point -1 on an edge
    BOOST_CHECK(MeetsRealAxisOutsideUnitInterval(RectOf(-3, 3, -1, 1)));         // both
    BOOST_CHECK(MeetsRealAxisOutsideUnitInterval(RectOf(1.25, 2, 0, 1)));        // an edge on the cut
    BOOST_CHECK(MeetsRealAxisOutsideUnitInterval(complex_iv_mp(1)));             // the branch point itself
    BOOST_CHECK(MeetsRealAxisOutsideUnitInterval(complex_iv_mp(-1)));
    BOOST_CHECK(!MeetsRealAxisOutsideUnitInterval(RectOf(-0.5, 0.5, -3, 3)));    // between the branch points
    BOOST_CHECK(!MeetsRealAxisOutsideUnitInterval(RectOf(1.25, 2, 0.25, 1)));    // above the cut
    BOOST_CHECK(!MeetsRealAxisOutsideUnitInterval(RectOf(-2, 2, -1, -0.25)));    // below the whole axis
    BOOST_CHECK(!MeetsRealAxisOutsideUnitInterval(complex_iv_mp(0)));

    // just inside 1, and just reaching it
    const real_mp tiny = pow(real_mp(2), -90);
    BOOST_CHECK(!MeetsRealAxisOutsideUnitInterval(complex_iv_mp(real_iv_mp(real_mp(1) - 2 * tiny, real_mp(1) - tiny))));
    BOOST_CHECK(MeetsRealAxisOutsideUnitInterval(complex_iv_mp(real_iv_mp(real_mp(1) - tiny, real_mp(1)))));
    BOOST_CHECK(!MeetsRealAxisOutsideUnitInterval(complex_iv_mp(real_iv_mp(tiny - real_mp(1), 2 * tiny - real_mp(1)))));
    BOOST_CHECK(MeetsRealAxisOutsideUnitInterval(complex_iv_mp(real_iv_mp(real_mp(-1), tiny - real_mp(1)))));

    BOOST_CHECK(MeetsRealAxisOutsideUnitInterval(real_iv_mp(real_mp(0.5), real_mp(1.5))));
    BOOST_CHECK(MeetsRealAxisOutsideUnitInterval(real_iv_mp(1)));
    BOOST_CHECK(MeetsRealAxisOutsideUnitInterval(real_iv_mp(-4)));
    BOOST_CHECK(!MeetsRealAxisOutsideUnitInterval(real_iv_mp(real_mp(-0.5), real_mp(0.75))));
    BOOST_CHECK(!MeetsRealAxisOutsideUnitInterval(real_iv_mp(Q(-2, 3))));
}

BOOST_AUTO_TEST_CASE(a_box_meets_the_imaginary_axis_outside_the_unit_interval_when_it_has_a_point_there)
{
    using bertini::MeetsImaginaryAxisOutsideUnitInterval;
    BOOST_CHECK(MeetsImaginaryAxisOutsideUnitInterval(RectOf(-1, 1, 1.25, 2)));      // across the upper cut
    BOOST_CHECK(MeetsImaginaryAxisOutsideUnitInterval(RectOf(-1, 1, -2, -1.25)));    // across the lower cut
    BOOST_CHECK(MeetsImaginaryAxisOutsideUnitInterval(RectOf(-1, 1, 0.5, 1)));       // the branch point i on an edge
    BOOST_CHECK(MeetsImaginaryAxisOutsideUnitInterval(RectOf(0, 1, 1.25, 2)));       // an edge on the cut
    BOOST_CHECK(MeetsImaginaryAxisOutsideUnitInterval(complex_iv_mp(real_iv_mp(0), real_iv_mp(1))));     // i itself
    BOOST_CHECK(MeetsImaginaryAxisOutsideUnitInterval(complex_iv_mp(real_iv_mp(0), real_iv_mp(-5))));
    BOOST_CHECK(!MeetsImaginaryAxisOutsideUnitInterval(RectOf(-3, 3, -0.5, 0.5)));   // between the branch points
    BOOST_CHECK(!MeetsImaginaryAxisOutsideUnitInterval(RectOf(0.25, 1, 1.25, 2)));   // beside the cut
    BOOST_CHECK(!MeetsImaginaryAxisOutsideUnitInterval(RectOf(-1, -0.25, -5, 5)));   // left of the whole axis
    BOOST_CHECK(!MeetsImaginaryAxisOutsideUnitInterval(complex_iv_mp(0)));
    BOOST_CHECK(!MeetsImaginaryAxisOutsideUnitInterval(complex_iv_mp(7)));
}

BOOST_AUTO_TEST_CASE(a_box_that_is_not_finite_meets_every_cut)
{
    const real_iv_mp everything = real_iv_mp(1) / real_iv_mp(real_mp(-1), real_mp(1));
    const real_iv_mp not_a_number(std::numeric_limits<double>::quiet_NaN());
    for (auto const& bad : {everything, not_a_number})
    {
        // not finite in the part that would have kept the box off the cut
        BOOST_CHECK(bertini::MeetsNonPositiveRealAxis(complex_iv_mp(real_iv_mp(-5), bad)));
        BOOST_CHECK(!bertini::MeetsNonPositiveRealAxis(complex_iv_mp(real_iv_mp(5), bad)));     // certainly to the right, whatever its height
        BOOST_CHECK(bertini::MeetsNonPositiveRealAxis(complex_iv_mp(bad, real_iv_mp(0))));
        BOOST_CHECK(bertini::MeetsNonPositiveRealAxis(bad));
        BOOST_CHECK(bertini::MeetsRealAxisOutsideUnitInterval(complex_iv_mp(bad, real_iv_mp(0))));
        BOOST_CHECK(bertini::MeetsRealAxisOutsideUnitInterval(complex_iv_mp(real_iv_mp(5), bad)));
        BOOST_CHECK(bertini::MeetsRealAxisOutsideUnitInterval(bad));
        BOOST_CHECK(bertini::MeetsImaginaryAxisOutsideUnitInterval(complex_iv_mp(real_iv_mp(0), bad)));
        BOOST_CHECK(bertini::MeetsImaginaryAxisOutsideUnitInterval(complex_iv_mp(bad, real_iv_mp(5))));
    }
}

BOOST_AUTO_TEST_CASE(away_from_its_cut_each_function_is_enclosed_tightly_and_across_it_holds_both_sides)
{
    // What the predicates are for: where they say "clear", the enclosure is of one analytic
    // function; where they say "meets", it spans the jump.
    const complex_iv_mp clear = RectOf(-2.0625, -1.9375, 0.9375, 1.0625);
    const complex_iv_mp across = RectOf(-2.0625, -1.9375, -0.0625, 0.0625);
    BOOST_REQUIRE(!bertini::MeetsNonPositiveRealAxis(clear));
    BOOST_REQUIRE(bertini::MeetsNonPositiveRealAxis(across));
    BOOST_CHECK(rad(log(clear).imag()) < real_mp("0.1"));
    BOOST_CHECK(rad(log(across).imag()) > real_mp("3"));        // from about -pi to about pi
    BOOST_CHECK(rad(sqrt(clear).imag()) < real_mp("0.1"));
    BOOST_CHECK(rad(sqrt(across).imag()) > real_mp("1"));       // from about -sqrt 2 to about sqrt 2
}


BOOST_AUTO_TEST_SUITE_END()

} // namespace interval_mp_test_tests
