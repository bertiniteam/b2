//This file is part of Bertini 2.
//
//test/classes/interval_mp_test.cpp is free software: you can redistribute it and/or modify
//it under the terms of the GNU General Public License as published by
//the Free Software Foundation, either version 3 of the License, or
//(at your option) any later version.
//
//test/classes/interval_mp_test.cpp is distributed in the hope that it will be useful,
//but WITHOUT ANY WARRANTY; without even the implied warranty of
//MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
//GNU General Public License for more details.
//
//You should have received a copy of the GNU General Public License
//along with test/classes/interval_mp_test.cpp.  If not, see <http://www.gnu.org/licenses/>.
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

// FLINT blanks __attribute__ under clang-cl; the header must not let that out (see its comment).
// With it blanked, Boost's dllimport and dllexport vanish from everything included afterwards.
#ifdef __attribute__
# error "interval_mp.hpp leaves FLINT's empty __attribute__ macro defined"
#endif


namespace {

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

} // namespace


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
    BOOST_CHECK_THROW(real_iv_mp("seven"), std::invalid_argument);
}

BOOST_AUTO_TEST_CASE(an_interval_from_bounds_encloses_both_bounds)
{
    const real_mp lo("-2.25"), hi("3.5");
    const real_iv_mp x(lo, hi);
    BOOST_CHECK(contains(x, lo));
    BOOST_CHECK(contains(x, hi));
    BOOST_CHECK(lower(x) <= lo);
    BOOST_CHECK(upper(x) >= hi);
    BOOST_CHECK_THROW(real_iv_mp(hi, lo), std::invalid_argument);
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

BOOST_AUTO_TEST_CASE(changing_precision_leaves_the_value_unchanged)
{
    real_iv_mp x(Q(1, 3), 50);
    const real_iv_mp before = x;
    Precision(x, 20);
    BOOST_CHECK_EQUAL(Precision(x), 20u);
    BOOST_CHECK(identical(x, before));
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
    BOOST_CHECK_THROW(real_iv_mp(nan, real_mp(1)), std::invalid_argument);
    BOOST_CHECK_THROW(real_iv_mp(real_mp(1), nan), std::invalid_argument);
    BOOST_CHECK_THROW(real_iv_mp(nan, nan), std::invalid_argument);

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

BOOST_AUTO_TEST_CASE(a_stored_precision_of_zero_follows_the_thread_precision_as_it_changes)
{
    real_iv_mp x(Q(1, 3));
    x.precision(0);
    BOOST_CHECK_EQUAL(Precision(x), working_digits);

    bertini::DefaultPrecision(2 * working_digits);
    BOOST_CHECK_EQUAL(Precision(x), 2 * working_digits);
    const real_iv_mp product = x * real_iv_mp(3);
    BOOST_CHECK_EQUAL(Precision(product), 2 * working_digits);
    BOOST_CHECK(contains(product, Q(1)));
}

BOOST_AUTO_TEST_CASE(strings_at_the_edges)
{
    for (std::string const& bad : {std::string(""), std::string("1.2.3"), std::string("0x10"), std::string("one"), std::string("[1 +/- "), std::string(" ")})
        BOOST_CHECK_THROW((real_iv_mp(bad)), std::invalid_argument);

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
    BOOST_CHECK_THROW((complex_iv_mp(std::string("1"), std::string("i"))), std::invalid_argument);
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

namespace {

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

} // namespace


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


BOOST_AUTO_TEST_SUITE_END()
