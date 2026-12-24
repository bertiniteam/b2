//This file is part of Bertini 2.
//
//krawczyk_in_double.cpp is free software: you can redistribute it and/or modify
//it under the terms of the GNU General Public License as published by
//the Free Software Foundation, either version 3 of the License, or
//(at your option) any later version.
//
//krawczyk_in_double.cpp is distributed in the hope that it will be useful,
//but WITHOUT ANY WARRANTY; without even the implied warranty of
//MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
//GNU General Public License for more details.
//
//You should have received a copy of the GNU General Public License
//along with krawczyk_in_double.cpp.  If not, see <http://www.gnu.org/licenses/>.
//
// Copyright(C) Bertini2 Development Team
//
// See <http://www.gnu.org/licenses/> for a copy of the license,
// as well as COPYING.  Bertini2 is provided with permitted
// additional terms in the b2/licenses/ directory.

/**
\file krawczyk_in_double.cpp

\brief Tests of the Krawczyk test over the double intervals: `Krawczyk` on a box of
`complex_iv_dbl`, and `KrawczykInDouble`, which tests a multiprecision box in double arithmetic
and answers about that box.

The systems have roots that are known exactly (rationals, or square roots decided by squaring),
so "the box holds exactly one root" and "the box holds none" are checked against the truth by
exact comparisons, over sweeps of boxes: a certificate that is wrong once is wrong.
*/

#include <boost/test/unit_test.hpp>

#include <cmath>
#include <cstdint>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

#include "bertini2/interval_dbl.hpp"
#include "bertini2/nag_algorithms/krawczyk.hpp"
#include "bertini2/system/system.hpp"
#include "bertini2/io/parsing/system_parsers.hpp"

// This file's helpers and tests, in a namespace of their own so that test files can share a
// translation unit (unity batches, ADR-0106).
namespace krawczyk_in_double_tests {

namespace {

using bertini::System;
using bertini::Vec;
using bertini::Mat;
using bertini::complex_dbl;
using bertini::complex_mp;
using bertini::real_mp;
using bertini::complex_iv_dbl;
using bertini::real_iv_dbl;
using bertini::complex_iv_mp;
using bertini::real_iv_mp;
using bertini::mpq_rational;
using bertini::SuccessCode;
using bertini::algorithm::Krawczyk;
using bertini::algorithm::KrawczykInDouble;
using bertini::algorithm::KrawczykVerdict;
using bertini::algorithm::KrawczykResult;

const unsigned working_digits = 40;

// Each test starts at a known precision and leaves the precision as it found it.
struct KnownPrecision
{
    unsigned saved;
    KnownPrecision() : saved(bertini::DefaultPrecision()) { bertini::DefaultPrecision(working_digits); }
    ~KnownPrecision() { bertini::DefaultPrecision(saved); }
};

System Parse(std::string const& text)
{
    System sys;
    const bool parsed = bertini::parsing::classic::parse(text.begin(), text.end(), sys);
    BOOST_REQUIRE(parsed);
    return sys;
}

mpq_rational Exact(double x) { return mpq_rational(x); }

complex_iv_dbl Rect(double re_lower, double re_upper, double im_lower, double im_upper)
{
    return complex_iv_dbl(real_iv_dbl(re_lower, re_upper), real_iv_dbl(im_lower, im_upper));
}

complex_iv_dbl Around(complex_dbl z, double r)
{
    return Rect(z.real() - r, z.real() + r, z.imag() - r, z.imag() + r);
}

Vec<complex_iv_dbl> Box(std::vector<complex_iv_dbl> const& coordinates)
{
    Vec<complex_iv_dbl> box(static_cast<Eigen::Index>(coordinates.size()));
    for (size_t k = 0; k < coordinates.size(); ++k)
        box(static_cast<Eigen::Index>(k)) = coordinates[k];
    return box;
}

complex_iv_mp AroundMp(complex_mp const& z, real_mp const& r)
{
    const real_mp re = z.real(), im = z.imag();
    return complex_iv_mp(real_iv_mp(re - r, re + r), real_iv_mp(im - r, im + r));
}

Vec<complex_iv_mp> BoxMp(std::vector<complex_iv_mp> const& coordinates)
{
    Vec<complex_iv_mp> box(static_cast<Eigen::Index>(coordinates.size()));
    for (size_t k = 0; k < coordinates.size(); ++k)
        box(static_cast<Eigen::Index>(k)) = coordinates[k];
    return box;
}

// Whether the real interval holds the positive square root of two: lower^2 <= 2 <= upper^2 for an
// interval that is not below zero, decided exactly.
bool HoldsRootOfTwo(double lower_end, double upper_end)
{
    if (upper_end <= 0) return false;
    const bool lower_ok = lower_end <= 0 || Exact(lower_end) * Exact(lower_end) <= 2;
    return lower_ok && Exact(upper_end) * Exact(upper_end) >= 2;
}

// How many of the two roots of x^2 - 2 the rectangle holds.
int RootsOfTwoIn(complex_iv_dbl const& z)
{
    if (!contains(z.imag(), 0.0)) return 0;
    const double a = lower(z.real()), b = upper(z.real());
    return (HoldsRootOfTwo(a, b) ? 1 : 0) + (HoldsRootOfTwo(-b, -a) ? 1 : 0);
}

// x^2 + y^2 = 5, x y = 2: the four roots (2, 1), (1, 2), (-2, -1), (-1, -2), all rational.
System Circle_and_hyperbola()
{
    return Parse("function f, g; variable_group x, y; f = x^2 + y^2 - 5; g = x*y - 2;");
}
const int circle_and_hyperbola_roots[4][2] = {{2, 1}, {1, 2}, {-2, -1}, {-1, -2}};

int RootsIn(Vec<complex_iv_dbl> const& box)
{
    int count = 0;
    for (auto const& root : circle_and_hyperbola_roots)
        if (contains(box(0), complex_dbl(root[0], 0)) && contains(box(1), complex_dbl(root[1], 0)))
            ++count;
    return count;
}

int RootsIn(Vec<complex_iv_mp> const& box)
{
    int count = 0;
    for (auto const& root : circle_and_hyperbola_roots)
        if (contains(box(0), mpq_rational(root[0])) && contains(box(1), mpq_rational(root[1])))
            ++count;
    return count;
}

// A fixed sequence of numbers in [0, 1), the same on every machine.
struct Draws
{
    std::uint64_t state;
    explicit Draws(std::uint64_t seed) : state(seed) {}
    double Next()
    {
        state = state * 6364136223846793005ULL + 1442695040888963407ULL;
        return static_cast<double>(state >> 11) / 9007199254740992.0;
    }
    double Between(double a, double b) { return a + (b - a) * Next(); }
};

} // namespace



BOOST_FIXTURE_TEST_SUITE(krawczyk_in_double, KnownPrecision)


// ---- the test on a box of double intervals ----

BOOST_AUTO_TEST_CASE(a_box_around_the_square_root_of_two_holds_exactly_one_root)
{
    const System sys = Parse("function f; variable_group x; f = x^2 - 2;");
    const Vec<complex_iv_dbl> box = Box({Rect(1.40625, 1.421875, -0.0078125, 0.0078125)});
    const KrawczykResult<complex_iv_dbl> result = Krawczyk(sys, box);

    BOOST_CHECK(result.verdict == KrawczykVerdict::UniqueRoot);
    BOOST_CHECK(result.code == SuccessCode::Success);
    BOOST_CHECK(!result.undecided_due_to_branch_cut);
    BOOST_CHECK(result.contraction_bound < 1.0);
    BOOST_CHECK(result.contraction_bound > 0.0);
    BOOST_REQUIRE_EQUAL(result.image.size(), 1);
    BOOST_CHECK(contains(box(0), result.image(0)));
    // the root is in the image, which is much smaller than the box
    BOOST_CHECK(HoldsRootOfTwo(lower(result.image(0).real()), upper(result.image(0).real())));
    BOOST_CHECK(contains(result.image(0).imag(), 0.0));
    BOOST_CHECK(upper(result.image(0).real()) - lower(result.image(0).real()) < 0.001);
}

BOOST_AUTO_TEST_CASE(a_real_segment_is_certified_and_its_image_is_real)
{
    // a box with no imaginary extent: the root it holds is real.  The image has no imaginary
    // extent either, exactly, or it could not lie in the box.
    const System sys = Parse("function f; variable_group x; f = x^2 - 2;");
    const Vec<complex_iv_dbl> segment = Box({Rect(1.40625, 1.421875, 0.0, 0.0)});
    const KrawczykResult<complex_iv_dbl> result = Krawczyk(sys, segment);
    BOOST_CHECK(result.verdict == KrawczykVerdict::UniqueRoot);
    BOOST_REQUIRE_EQUAL(result.image.size(), 1);
    BOOST_CHECK(result.image(0).imag() == real_iv_dbl());
    BOOST_CHECK(HoldsRootOfTwo(lower(result.image(0).real()), upper(result.image(0).real())));

    // x^2 + 1 has no real root: a real segment around 0 is not certified (and may be denied)
    const System no_real_root = Parse("function f; variable_group x; f = x^2 + 1;");
    BOOST_CHECK(Krawczyk(no_real_root, Box({Rect(0.5, 0.75, 0.0, 0.0)})).verdict == KrawczykVerdict::NoRoot);

    // two equations, at the real root (2, 1)
    const System two = Circle_and_hyperbola();
    const Vec<complex_iv_dbl> real_box = Box({Rect(1.9921875, 2.0078125, 0.0, 0.0), Rect(0.9921875, 1.0078125, 0.0, 0.0)});
    const KrawczykResult<complex_iv_dbl> at_root = Krawczyk(two, real_box);
    BOOST_CHECK(at_root.verdict == KrawczykVerdict::UniqueRoot);
    BOOST_CHECK(at_root.image(0).imag() == real_iv_dbl() && at_root.image(1).imag() == real_iv_dbl());
}

BOOST_AUTO_TEST_CASE(a_real_multiprecision_box_is_certified_in_double)
{
    const System sys = Circle_and_hyperbola();
    const Vec<complex_iv_mp> real_box = BoxMp({complex_iv_mp(real_iv_mp(real_mp("1.999"), real_mp("2.0015"))),
                                               complex_iv_mp(real_iv_mp(real_mp("0.9985"), real_mp("1.002")))});
    const KrawczykResult<complex_iv_mp> result = KrawczykInDouble(sys, real_box);
    BOOST_CHECK(result.verdict == KrawczykVerdict::UniqueRoot);
    BOOST_CHECK(contains(real_box(0), result.image(0)) && contains(real_box(1), result.image(1)));
    BOOST_CHECK(result.image(0).imag() == real_iv_mp(0) && result.image(1).imag() == real_iv_mp(0));
    BOOST_CHECK(contains(result.image(0), mpq_rational(2)) && contains(result.image(1), mpq_rational(1)));
}

BOOST_AUTO_TEST_CASE(a_box_away_from_the_roots_holds_none)
{
    const System sys = Parse("function f; variable_group x; f = x^2 - 2;");
    const KrawczykResult<complex_iv_dbl> result = Krawczyk(sys, Box({Rect(2.0, 2.125, -0.0625, 0.0625)}));
    BOOST_CHECK(result.verdict == KrawczykVerdict::NoRoot);
    BOOST_REQUIRE_EQUAL(result.image.size(), 1);
    BOOST_CHECK(!overlaps(result.image(0), Rect(2.0, 2.125, -0.0625, 0.0625)));
}

BOOST_AUTO_TEST_CASE(a_box_holding_two_roots_is_not_certified)
{
    const System sys = Parse("function f; variable_group x; f = x^2 - 2;");
    const KrawczykResult<complex_iv_dbl> result = Krawczyk(sys, Box({Rect(-2.0, 2.5, -1.0, 1.0)}));
    BOOST_CHECK(result.verdict == KrawczykVerdict::Undecided);
}

BOOST_AUTO_TEST_CASE(a_double_root_is_never_certified_and_never_denied)
{
    const System sys = Parse("function f; variable_group x; f = (x - 3/4)^2;");
    for (double r : {0.25, 0.015625, 1e-6, 1e-12})
    {
        const KrawczykResult<complex_iv_dbl> result = Krawczyk(sys, Box({Around(complex_dbl(0.75, 0), r)}));
        BOOST_CHECK(result.verdict == KrawczykVerdict::Undecided);
        // a box whose middle is not the root: still neither
        const KrawczykResult<complex_iv_dbl> off_center = Krawczyk(sys, Box({Rect(0.75 - r, 0.75 + 3 * r, -r, 2 * r)}));
        BOOST_CHECK(off_center.verdict == KrawczykVerdict::Undecided);
    }
}

BOOST_AUTO_TEST_CASE(a_complex_root_is_certified)
{
    // x^2 + 1 at i
    const System sys = Parse("function f; variable_group x; f = x^2 + 1;");
    const Vec<complex_iv_dbl> box = Box({Around(complex_dbl(0.001953125, 1.00390625), 0.0625)});
    const KrawczykResult<complex_iv_dbl> result = Krawczyk(sys, box);
    BOOST_CHECK(result.verdict == KrawczykVerdict::UniqueRoot);
    BOOST_CHECK(contains(result.image(0), complex_dbl(0, 1)));
    BOOST_CHECK(Krawczyk(sys, Box({Around(complex_dbl(0.5, 0.25), 0.125)})).verdict == KrawczykVerdict::NoRoot);
}

BOOST_AUTO_TEST_CASE(a_system_of_two_equations_is_certified_at_each_root_and_not_across_two)
{
    const System sys = Circle_and_hyperbola();
    for (auto const& root : circle_and_hyperbola_roots)
    {
        const Vec<complex_iv_dbl> box = Box({Around(complex_dbl(root[0] + 0.001, 0.002), 0.0078125),
                                             Around(complex_dbl(root[1] - 0.002, -0.001), 0.0078125)});
        BOOST_REQUIRE_EQUAL(RootsIn(box), 1);
        const KrawczykResult<complex_iv_dbl> result = Krawczyk(sys, box);
        BOOST_CHECK(result.verdict == KrawczykVerdict::UniqueRoot);
        BOOST_CHECK(contains(result.image(0), complex_dbl(root[0], 0)) && contains(result.image(1), complex_dbl(root[1], 0)));
        BOOST_CHECK(contains(box(0), result.image(0)) && contains(box(1), result.image(1)));
    }
    // a box that holds (2, 1) and (1, 2)
    const Vec<complex_iv_dbl> across = Box({Around(complex_dbl(1.5, 0), 0.625), Around(complex_dbl(1.5, 0), 0.625)});
    BOOST_REQUIRE_EQUAL(RootsIn(across), 2);
    BOOST_CHECK(Krawczyk(sys, across).verdict == KrawczykVerdict::Undecided);
    // and one that holds none
    const Vec<complex_iv_dbl> none = Box({Around(complex_dbl(0.25, 0.5), 0.125), Around(complex_dbl(-0.25, 0.25), 0.125)});
    BOOST_CHECK(Krawczyk(sys, none).verdict == KrawczykVerdict::NoRoot);
}

BOOST_AUTO_TEST_CASE(containment_alone_does_not_certify)
{
    // with the matrix Y = 0 the image is the box itself, which lies in the box; the norm
    // condition fails (the norm is 1, times the square root of two), and nothing is certified
    const System sys = Parse("function f; variable_group x; f = x^2 - 2;");
    const Vec<complex_iv_dbl> box = Box({Rect(1.40625, 1.421875, -0.0078125, 0.0078125)});
    Vec<complex_dbl> center(1);
    center << complex_dbl(1.4140625, 0);
    const Mat<complex_dbl> zero = Mat<complex_dbl>::Zero(1, 1);
    const KrawczykResult<complex_iv_dbl> result = Krawczyk(sys, box, center, zero);
    BOOST_CHECK(result.verdict == KrawczykVerdict::Undecided);
    BOOST_CHECK(result.contraction_bound >= 1.0);
    // even on a box with no root
    Vec<complex_dbl> other_center(1);
    other_center << complex_dbl(2.0625, 0);
    BOOST_CHECK(Krawczyk(sys, Box({Rect(2.0, 2.125, -0.0625, 0.0625)}), other_center, zero).verdict == KrawczykVerdict::Undecided);
}

BOOST_AUTO_TEST_CASE(a_supplied_center_and_matrix_certify)
{
    // Y = 1/(2c) at c = 181/128, an approximation of the root
    const System sys = Parse("function f; variable_group x; f = x^2 - 2;");
    const Vec<complex_iv_dbl> box = Box({Rect(1.40625, 1.421875, -0.0078125, 0.0078125)});
    Vec<complex_dbl> center(1);
    center << complex_dbl(1.4140625, 0);
    Mat<complex_dbl> Y(1, 1);
    Y << complex_dbl(1.0 / (2 * 1.4140625), 0);
    BOOST_CHECK(Krawczyk(sys, box, center, Y).verdict == KrawczykVerdict::UniqueRoot);

    // a center on the edge of the box is still a center in the box
    Vec<complex_dbl> edge(1);
    edge << complex_dbl(1.40625, 0.0078125);
    BOOST_CHECK(Krawczyk(sys, box, edge, Y).verdict != KrawczykVerdict::NoRoot);
}

BOOST_AUTO_TEST_CASE(what_the_test_refuses_and_what_it_leaves_undecided)
{
    const System sys = Parse("function f; variable_group x; f = x^2 - 2;");
    const Vec<complex_iv_dbl> box = Box({Rect(1.40625, 1.421875, -0.0078125, 0.0078125)});
    Mat<complex_dbl> Y(1, 1);
    Y << complex_dbl(0.35, 0);

    Vec<complex_dbl> outside(1);
    outside << complex_dbl(1.5, 0);
    BOOST_CHECK_THROW(Krawczyk(sys, box, outside, Y), std::runtime_error);

    Vec<complex_dbl> two_coordinates(2);
    two_coordinates << complex_dbl(1.41, 0), complex_dbl(1.41, 0);
    BOOST_CHECK_THROW(Krawczyk(sys, box, two_coordinates, Y), std::runtime_error);
    Vec<complex_dbl> center(1);
    center << complex_dbl(1.4140625, 0);
    BOOST_CHECK_THROW(Krawczyk(sys, box, center, Mat<complex_dbl>::Zero(2, 2)), std::runtime_error);
    BOOST_CHECK_THROW(Krawczyk(sys, Box({box(0), box(0)})), std::runtime_error);

    const System not_square = Parse("function f; variable_group x, y; f = x^2 - y;");
    BOOST_CHECK_THROW(Krawczyk(not_square, Box({box(0), box(0)})), std::runtime_error);

    // a box that is not finite: Undecided, and nothing was evaluated
    const double infinity = std::numeric_limits<double>::infinity();
    const KrawczykResult<complex_iv_dbl> unbounded = Krawczyk(sys, Box({Rect(1.0, infinity, -1.0, 1.0)}));
    BOOST_CHECK(unbounded.verdict == KrawczykVerdict::Undecided);
    BOOST_CHECK_EQUAL(unbounded.image.size(), 0);
    BOOST_CHECK(unbounded.contraction_bound == infinity);

    // a center that is not finite: Undecided before the center is looked for in the box
    Vec<complex_dbl> nan_center(1);
    nan_center << complex_dbl(std::numeric_limits<double>::quiet_NaN(), 0);
    BOOST_CHECK(Krawczyk(sys, box, nan_center, Y).verdict == KrawczykVerdict::Undecided);
}

BOOST_AUTO_TEST_CASE(a_jacobian_that_cannot_be_inverted_at_the_middle_leaves_the_box_undecided)
{
    const System sys = Parse("function f; variable_group x; f = x^2;");
    const KrawczykResult<complex_iv_dbl> result = Krawczyk(sys, Box({Rect(-0.5, 0.5, -0.5, 0.5)}));
    BOOST_CHECK(result.verdict == KrawczykVerdict::Undecided);
    BOOST_CHECK(result.code == SuccessCode::MatrixSolveFailure);
    BOOST_CHECK(!result.undecided_due_to_branch_cut);
}

BOOST_AUTO_TEST_CASE(a_system_the_double_intervals_cannot_evaluate_is_refused_with_the_way_out)
{
    for (std::string const& expression : {"exp(x) - 2", "sqrt(x) - 3", "log(x) - 1", "x^(1/2) - 3", "sin(x)", "x^2 - sqrt(2)"})
    {
        const System sys = Parse("function f; variable_group x; f = " + expression + ";");
        const Vec<complex_iv_dbl> box = Box({Rect(0.5, 0.75, -0.125, 0.125)});
        BOOST_CHECK_EXCEPTION(Krawczyk(sys, box), std::runtime_error, [](std::runtime_error const& e){
            return std::string(e.what()).find("double interval") != std::string::npos
                && std::string(e.what()).find("complex_iv_mp") != std::string::npos; });
        Vec<complex_dbl> center(1);
        center << complex_dbl(0.625, 0);
        BOOST_CHECK_THROW(Krawczyk(sys, box, center, Mat<complex_dbl>::Identity(1, 1)), std::runtime_error);
    }
}

BOOST_AUTO_TEST_CASE(the_test_in_double_leaves_the_precision_alone)
{
    const System sys = Circle_and_hyperbola();
    bertini::DefaultPrecision(53);
    Krawczyk(sys, Box({Around(complex_dbl(2.001, 0.002), 0.0078125), Around(complex_dbl(0.998, -0.001), 0.0078125)}));
    BOOST_CHECK_EQUAL(bertini::DefaultPrecision(), 53u);
    BOOST_CHECK_EQUAL(bertini::ThreadPrecision(), 53u);
}

BOOST_AUTO_TEST_CASE(roots_a_billionth_apart_are_told_apart_or_left_undecided_and_never_merged)
{
    // (x - 1)(x - 1 - 10^-9)
    const System sys = Parse("function f; variable_group x; f = (x - 1)*(x - 1 - 1/1000000000);");
    // a box holding both roots: never one root, never none
    BOOST_CHECK(Krawczyk(sys, Box({Around(complex_dbl(1, 0), 0.001)})).verdict == KrawczykVerdict::Undecided);
    // a box holding the root 1 alone: one root, or undecided
    const KrawczykResult<complex_iv_dbl> alone = Krawczyk(sys, Box({Around(complex_dbl(1, 0), std::ldexp(1.0, -34))}));
    BOOST_CHECK(alone.verdict != KrawczykVerdict::NoRoot);
    // a box between and beside the roots, holding neither: none, or undecided
    const KrawczykResult<complex_iv_dbl> beside = Krawczyk(sys, Box({Around(complex_dbl(1 - 1e-8, 0), std::ldexp(1.0, -34))}));
    BOOST_CHECK(beside.verdict != KrawczykVerdict::UniqueRoot);
}

BOOST_AUTO_TEST_CASE(over_a_sweep_of_boxes_every_verdict_about_x_squared_minus_two_is_true)
{
    const System sys = Parse("function f; variable_group x; f = x^2 - 2;");
    Draws draw(20261223);
    int certified = 0, denied = 0, undecided = 0;
    for (int trial = 0; trial < 3000; ++trial)
    {
        // centers near a root half the time, anywhere in a square otherwise; sizes over twelve orders
        const bool near_root = draw.Next() < 0.5;
        const double sign = draw.Next() < 0.5 ? -1.0 : 1.0;
        const double radius = std::pow(10.0, draw.Between(-12.0, 0.0));
        const double re = near_root ? sign * 1.4142135623730951 + radius * draw.Between(-1.5, 1.5) : draw.Between(-3.0, 3.0);
        const double im = near_root ? radius * draw.Between(-1.5, 1.5) : draw.Between(-1.0, 1.0);
        const Vec<complex_iv_dbl> box = Box({Around(complex_dbl(re, im), radius)});

        const KrawczykResult<complex_iv_dbl> result = Krawczyk(sys, box);
        const int roots = RootsOfTwoIn(box(0));
        if (result.verdict == KrawczykVerdict::UniqueRoot)
        {
            ++certified;
            BOOST_REQUIRE_EQUAL(roots, 1);
            BOOST_REQUIRE_EQUAL(RootsOfTwoIn(result.image(0)), 1);       // and the image holds it
        }
        else if (result.verdict == KrawczykVerdict::NoRoot)
        {
            ++denied;
            BOOST_REQUIRE_EQUAL(roots, 0);
        }
        else
            ++undecided;
    }
    // the sweep reached all three verdicts, many times each
    BOOST_CHECK(certified > 300);
    BOOST_CHECK(denied > 300);
    BOOST_CHECK(undecided > 30);
}

BOOST_AUTO_TEST_CASE(over_a_sweep_of_boxes_every_verdict_about_a_system_of_two_equations_is_true)
{
    const System sys = Circle_and_hyperbola();
    Draws draw(977);
    int certified = 0, denied = 0, undecided = 0;
    for (int trial = 0; trial < 2000; ++trial)
    {
        const bool near_root = draw.Next() < 0.6;
        const auto& root = circle_and_hyperbola_roots[static_cast<int>(draw.Next() * 4) % 4];
        const double radius = std::pow(10.0, draw.Between(-10.0, 0.3));
        Vec<complex_iv_dbl> box(2);
        for (int k = 0; k < 2; ++k)
        {
            const double re = near_root ? root[k] + radius * draw.Between(-1.5, 1.5) : draw.Between(-3.0, 3.0);
            const double im = near_root ? radius * draw.Between(-1.5, 1.5) : draw.Between(-1.0, 1.0);
            box(k) = Around(complex_dbl(re, im), radius);
        }
        const KrawczykResult<complex_iv_dbl> result = Krawczyk(sys, box);
        const int roots = RootsIn(box);
        if (result.verdict == KrawczykVerdict::UniqueRoot)
        {
            ++certified;
            BOOST_REQUIRE_EQUAL(roots, 1);
            BOOST_REQUIRE_EQUAL(RootsIn(result.image), 1);
        }
        else if (result.verdict == KrawczykVerdict::NoRoot)
        {
            ++denied;
            BOOST_REQUIRE_EQUAL(roots, 0);
        }
        else
            ++undecided;
    }
    BOOST_CHECK(certified > 100);
    BOOST_CHECK(denied > 200);
    BOOST_CHECK(undecided > 30);
}


// ---- a multiprecision box, tested in double ----

BOOST_AUTO_TEST_CASE(a_multiprecision_box_is_certified_in_double_and_the_answer_is_about_that_box)
{
    const System sys = Parse("function f; variable_group x; f = x^2 - 2;");
    const complex_mp near_root(real_mp("1.41421356"), real_mp("0.00000001"));
    const Vec<complex_iv_mp> box = BoxMp({AroundMp(near_root, real_mp("1e-6"))});
    const KrawczykResult<complex_iv_mp> result = KrawczykInDouble(sys, box);

    BOOST_CHECK(result.verdict == KrawczykVerdict::UniqueRoot);
    BOOST_CHECK(result.code == SuccessCode::Success);
    BOOST_CHECK(!result.undecided_due_to_branch_cut);
    BOOST_CHECK(result.contraction_bound < real_mp(1));
    BOOST_REQUIRE_EQUAL(result.image.size(), 1);
    BOOST_CHECK_EQUAL(result.image(0).precision(), working_digits);
    BOOST_CHECK(contains(box(0), result.image(0)));                   // the image lies in the box that was asked about
    // and holds the root: an enclosure of the square root of two at sixty digits overlaps it,
    // and the square of each end is on its side of two
    const real_mp lower_end = lower(result.image(0).real()), upper_end = upper(result.image(0).real());
    BOOST_CHECK(mpq_rational(lower_end) * mpq_rational(lower_end) <= 2);
    BOOST_CHECK(mpq_rational(upper_end) * mpq_rational(upper_end) >= 2);
    BOOST_CHECK(contains(result.image(0).imag(), mpq_rational(0)));
    BOOST_CHECK(upper_end - lower_end < real_mp("1e-9"));
}

BOOST_AUTO_TEST_CASE(a_box_too_small_for_double_is_left_undecided_and_multiprecision_certifies_it)
{
    // a box 10^-30 across around the root, at forty digits.  Rounded outward to doubles it is
    // about 10^-16 across, and the image of that box cannot lie in the box that was asked about.
    const System sys = Parse("function f; variable_group x; f = x^2 - 2;");
    const complex_mp root_to_forty_digits(sqrt(real_mp(2)), real_mp(0));
    const Vec<complex_iv_mp> box = BoxMp({AroundMp(root_to_forty_digits, real_mp("1e-30"))});

    const KrawczykResult<complex_iv_mp> in_double = KrawczykInDouble(sys, box);
    BOOST_CHECK(in_double.verdict == KrawczykVerdict::Undecided);
    BOOST_REQUIRE_EQUAL(in_double.image.size(), 1);
    BOOST_CHECK(!contains(box(0), in_double.image(0)));
    BOOST_CHECK(contains(in_double.image(0), box(0)) || overlaps(in_double.image(0), box(0)));    // the root is in both

    BOOST_CHECK(Krawczyk(sys, box).verdict == KrawczykVerdict::UniqueRoot);
}

BOOST_AUTO_TEST_CASE(an_image_in_the_rounded_box_but_not_in_the_box_asked_about_is_undecided)
{
    // The answer of KrawczykInDouble is about the box asked about, X, and the double test is of X'
    // rounded outward from it.  When the image lies in X' and not in X, the double test certifies X'
    // and nothing follows about X; the verdict is Undecided.  (Here X does hold the root, so a
    // UniqueRoot would happen to be true; the rule does not depend on that.)
    //
    // f = x - 1/3: Y = 1 and 1 - Y J = 0 exactly, so the image is the enclosure of 1/3, a few units
    // in the last place wide, nearly whatever the box.  Look for a double u above 1/3 such that the
    // image of X', the rounding of X = [u - 2^-46, u - 10^-20], has its upper end exactly at u: X'
    // reaches u, the image does too, and X stops 10^-20 short of it.
    const System sys = Parse("function f; variable_group x; f = x - 1/3;");
    const double third = 1.0 / 3.0;
    double u = std::nextafter(third, 1.0);
    bool found = false;
    Vec<complex_iv_mp> box(1);
    for (int step = 0; step < 64 && !found; ++step, u = std::nextafter(u, 1.0))
    {
        const real_mp upper_end = real_mp(u) - real_mp("1e-20");
        box(0) = complex_iv_mp(real_iv_mp(real_mp(u - std::ldexp(1.0, -46)), upper_end));
        const complex_iv_dbl rounded(box(0));
        if (upper(rounded.real()) != u)
            continue;                                   // the ball reached past u: not this u
        const KrawczykResult<complex_iv_dbl> of_rounded = Krawczyk(sys, Box({rounded}));
        if (of_rounded.verdict == KrawczykVerdict::UniqueRoot && upper(of_rounded.image(0).real()) == u)
            found = true;
    }
    BOOST_REQUIRE_MESSAGE(found, "no double above 1/3 within 64 units in the last place has an image ending exactly at it");

    const KrawczykResult<complex_iv_mp> result = KrawczykInDouble(sys, box);
    BOOST_CHECK(result.verdict == KrawczykVerdict::Undecided);
    BOOST_REQUIRE_EQUAL(result.image.size(), 1);
    BOOST_CHECK(!contains(box(0), result.image(0)));
    BOOST_CHECK(contains(result.image(0), mpq_rational(1, 3)));
    BOOST_CHECK(contains(box(0), mpq_rational(1, 3)));
    // multiprecision decides the same box
    BOOST_CHECK(Krawczyk(sys, box).verdict == KrawczykVerdict::UniqueRoot);
}

BOOST_AUTO_TEST_CASE(no_root_in_double_is_no_root_in_the_multiprecision_box)
{
    const System sys = Parse("function f; variable_group x; f = x^2 - 2;");
    const Vec<complex_iv_mp> box = BoxMp({AroundMp(complex_mp(real_mp("2.5"), real_mp("0.25")), real_mp("0.125"))});
    const KrawczykResult<complex_iv_mp> result = KrawczykInDouble(sys, box);
    BOOST_CHECK(result.verdict == KrawczykVerdict::NoRoot);
    BOOST_CHECK(Krawczyk(sys, box).verdict == KrawczykVerdict::NoRoot);
}

BOOST_AUTO_TEST_CASE(what_double_cannot_do_is_undecided_and_not_an_error)
{
    const complex_mp z(real_mp("0.69"), real_mp(0));
    const Vec<complex_iv_mp> box = BoxMp({AroundMp(z, real_mp("0.01"))});

    // a function the double intervals lack: nothing is evaluated
    const System exponential = Parse("function f; variable_group x; f = exp(x) - 2;");
    KrawczykResult<complex_iv_mp> result = KrawczykInDouble(exponential, box);
    BOOST_CHECK(result.verdict == KrawczykVerdict::Undecided);
    BOOST_CHECK_EQUAL(result.image.size(), 0);
    BOOST_CHECK(!result.undecided_due_to_branch_cut);
    BOOST_CHECK(Krawczyk(exponential, box).verdict == KrawczykVerdict::UniqueRoot);    // multiprecision does it

    const System sys = Parse("function f; variable_group x; f = x^2 - 2;");
    // a box that is not finite
    Vec<complex_iv_mp> unbounded(1);
    unbounded << complex_iv_mp(real_iv_mp(1) / real_iv_mp(0));
    result = KrawczykInDouble(sys, unbounded);
    BOOST_CHECK(result.verdict == KrawczykVerdict::Undecided);
    BOOST_CHECK_EQUAL(result.image.size(), 0);

    // a box no double reaches
    const Vec<complex_iv_mp> huge = BoxMp({AroundMp(complex_mp(real_mp("1e400"), real_mp(0)), real_mp("1e390"))});
    result = KrawczykInDouble(sys, huge);
    BOOST_CHECK(result.verdict == KrawczykVerdict::Undecided);
    BOOST_CHECK_EQUAL(result.image.size(), 0);
    BOOST_CHECK(Krawczyk(sys, huge).verdict == KrawczykVerdict::NoRoot);

    // a Jacobian that cannot be inverted at the middle
    const System square = Parse("function f; variable_group x; f = x^2;");
    result = KrawczykInDouble(square, BoxMp({AroundMp(complex_mp(real_mp(0), real_mp(0)), real_mp("0.5"))}));
    BOOST_CHECK(result.verdict == KrawczykVerdict::Undecided);
    BOOST_CHECK(result.code == SuccessCode::MatrixSolveFailure);
}

BOOST_AUTO_TEST_CASE(a_system_that_is_not_square_or_a_box_of_the_wrong_length_is_refused_in_double_too)
{
    const complex_iv_mp coordinate = AroundMp(complex_mp(real_mp("1.41"), real_mp(0)), real_mp("0.01"));
    const System not_square = Parse("function f; variable_group x, y; f = x^2 - y;");
    BOOST_CHECK_THROW(KrawczykInDouble(not_square, BoxMp({coordinate, coordinate})), std::runtime_error);
    const System sys = Parse("function f; variable_group x; f = x^2 - 2;");
    BOOST_CHECK_THROW(KrawczykInDouble(sys, BoxMp({coordinate, coordinate})), std::runtime_error);
    auto x = bertini::node::Variable::Make("x"), t = bertini::node::Variable::Make("t");
    System homotopy;
    homotopy.AddVariableGroup(bertini::VariableGroup{x});
    homotopy.AddPathVariable(t);
    homotopy.AddFunction(pow(x, 2) - 2 * t);
    BOOST_CHECK_THROW(KrawczykInDouble(homotopy, BoxMp({coordinate})), std::runtime_error);
}

BOOST_AUTO_TEST_CASE(a_test_in_double_of_a_multiprecision_box_leaves_the_precision_alone_and_answers_at_the_boxs)
{
    const System sys = Circle_and_hyperbola();
    bertini::DefaultPrecision(60);
    const Vec<complex_iv_mp> box = BoxMp({AroundMp(complex_mp(real_mp("2.0001"), real_mp("0.0002")), real_mp("0.001")),
                                          AroundMp(complex_mp(real_mp("0.9998"), real_mp("-0.0001")), real_mp("0.001"))});
    bertini::DefaultPrecision(33);
    const KrawczykResult<complex_iv_mp> result = KrawczykInDouble(sys, box);
    BOOST_CHECK_EQUAL(bertini::DefaultPrecision(), 33u);
    BOOST_CHECK_EQUAL(bertini::ThreadPrecision(), 33u);
    BOOST_CHECK(result.verdict == KrawczykVerdict::UniqueRoot);
    BOOST_CHECK_EQUAL(result.image(0).precision(), 60u);
    BOOST_CHECK_EQUAL(result.image(1).precision(), 60u);
    BOOST_CHECK(contains(result.image(0), mpq_rational(2)) && contains(result.image(1), mpq_rational(1)));
}

BOOST_AUTO_TEST_CASE(over_a_sweep_of_multiprecision_boxes_every_verdict_reached_in_double_is_true)
{
    const System sys = Circle_and_hyperbola();
    Draws draw(4242);
    int certified = 0, denied = 0, undecided = 0, certified_only_by_multiprecision = 0;
    for (int trial = 0; trial < 1200; ++trial)
    {
        const bool near_root = draw.Next() < 0.6;
        const auto& root = circle_and_hyperbola_roots[static_cast<int>(draw.Next() * 4) % 4];
        // sizes from far below what a double resolves to large
        const double radius = std::pow(10.0, draw.Between(-25.0, 0.3));
        Vec<complex_iv_mp> box(2);
        for (int k = 0; k < 2; ++k)
        {
            const real_mp r(radius);
            const real_mp re = near_root ? real_mp(root[k]) + r * real_mp(draw.Between(-1.5, 1.5)) : real_mp(draw.Between(-3.0, 3.0));
            const real_mp im = near_root ? r * real_mp(draw.Between(-1.5, 1.5)) : real_mp(draw.Between(-1.0, 1.0));
            box(k) = AroundMp(complex_mp(re, im), r);
        }
        const KrawczykResult<complex_iv_mp> result = KrawczykInDouble(sys, box);
        const int roots = RootsIn(box);
        if (result.verdict == KrawczykVerdict::UniqueRoot)
        {
            ++certified;
            BOOST_REQUIRE_EQUAL(roots, 1);
            BOOST_REQUIRE_EQUAL(RootsIn(result.image), 1);
            BOOST_REQUIRE(contains(box(0), result.image(0)) && contains(box(1), result.image(1)));
        }
        else if (result.verdict == KrawczykVerdict::NoRoot)
        {
            ++denied;
            BOOST_REQUIRE_EQUAL(roots, 0);
        }
        else
        {
            ++undecided;
            if (Krawczyk(sys, box).verdict == KrawczykVerdict::UniqueRoot)
                ++certified_only_by_multiprecision;
        }
    }
    BOOST_CHECK(certified > 50);
    BOOST_CHECK(denied > 100);
    BOOST_CHECK(undecided > 50);
    BOOST_CHECK(certified_only_by_multiprecision > 20);                 // the boxes too small for double
}


BOOST_AUTO_TEST_SUITE_END()

} // namespace krawczyk_in_double_tests
