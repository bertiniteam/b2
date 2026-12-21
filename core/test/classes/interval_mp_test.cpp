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
#include <new>
#include <sstream>
#include <type_traits>

#include "bertini2/interval_mp.hpp"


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

mpq_rational Q(long numerator, long denominator) { return mpq_rational(numerator, denominator); }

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


BOOST_AUTO_TEST_SUITE_END()
