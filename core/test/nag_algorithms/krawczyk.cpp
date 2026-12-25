//This file is part of Bertini 2.
//
//test/nag_algorithms/krawczyk.cpp is free software: you can redistribute it and/or modify
//it under the terms of the GNU General Public License as published by
//the Free Software Foundation, either version 3 of the License, or
//(at your option) any later version.
//
//test/nag_algorithms/krawczyk.cpp is distributed in the hope that it will be useful,
//but WITHOUT ANY WARRANTY; without even the implied warranty of
//MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
//GNU General Public License for more details.
//
//You should have received a copy of the GNU General Public License
//along with test/nag_algorithms/krawczyk.cpp.  If not, see <http://www.gnu.org/licenses/>.
//
// silviana amethyst, university of wisconsin eau claire

/**
\file test/nag_algorithms/krawczyk.cpp

Tests for the Krawczyk test (bertiniteam/b2#412), after Breiding, Rose and Timme, "Certifying
zeros of polynomial systems using interval arithmetic", arXiv:2011.05000.

A certificate is a theorem about a box, so the tests are of two kinds.  Some say what the test
should manage: a regular root in a small box around it is certified.  The others say what it must
never do, whatever center and matrix it is handed, because the theorem forbids it:

- certify a unique root in a box that holds two roots, a multiple root, or none;
- certify the absence of a root in a box that holds one;
- return a box K that misses a root of the box it was given (Lemma 6.1, part 2).

Where a root is known exactly (a rational, or a number Arb encloses to 200 digits) the tests
check that the returned box holds it.
*/

#include <boost/test/unit_test.hpp>

#include <functional>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

#include "bertini2/interval_mp.hpp"
#include "bertini2/nag_algorithms/krawczyk.hpp"
#include "bertini2/nag_algorithms/newton_refine.hpp"
#include "bertini2/system/system.hpp"
#include "bertini2/io/parsing/system_parsers.hpp"

// This file's helpers and tests, in a namespace of their own so that test files can share a
// translation unit (unity batches, ADR-0106).
namespace krawczyk_tests {


using bertini::System;
using bertini::Vec;
using bertini::Mat;
using bertini::complex_mp;
using bertini::real_mp;
using bertini::complex_iv_mp;
using bertini::real_iv_mp;
using bertini::mpq_rational;
using bertini::SuccessCode;
using bertini::node::Variable;
using bertini::algorithm::Krawczyk;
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

template <typename Call>
std::string RefusalOf(Call&& call)
{
    try { call(); }
    catch (std::runtime_error const& e) { return e.what(); }
    return "";
}

bool Mentions(std::string const& message, std::string const& words)
{
    return message.find(words) != std::string::npos;
}


// ---- boxes ----

// A complex rectangle with the given bounds (doubles, so the bounds are held exactly; the ball
// Arb stores may reach a hair past them).
complex_iv_mp Rect(double re_lower, double re_upper, double im_lower, double im_upper)
{
    return complex_iv_mp(real_iv_mp(real_mp(re_lower), real_mp(re_upper)),
                         real_iv_mp(real_mp(im_lower), real_mp(im_upper)));
}

// A real segment: the imaginary part is exactly zero.
complex_iv_mp Segment(double lower, double upper)
{
    return complex_iv_mp(real_iv_mp(real_mp(lower), real_mp(upper)));
}

// The square of half-width r around z.
complex_iv_mp Around(complex_mp const& z, real_mp const& r)
{
    const real_mp re = z.real(), im = z.imag();
    return complex_iv_mp(real_iv_mp(re - r, re + r), real_iv_mp(im - r, im + r));
}

Vec<complex_iv_mp> Box(std::vector<complex_iv_mp> const& coordinates)
{
    Vec<complex_iv_mp> box(static_cast<Eigen::Index>(coordinates.size()));
    for (size_t k = 0; k < coordinates.size(); ++k)
        box(static_cast<Eigen::Index>(k)) = coordinates[k];
    return box;
}

Vec<complex_mp> Point(std::vector<complex_mp> const& coordinates)
{
    Vec<complex_mp> point(static_cast<Eigen::Index>(coordinates.size()));
    for (size_t k = 0; k < coordinates.size(); ++k)
        point(static_cast<Eigen::Index>(k)) = coordinates[k];
    return point;
}

complex_mp C(double re, double im = 0) { return complex_mp(real_mp(re), real_mp(im)); }

Mat<complex_mp> Matrix1(complex_mp const& y)
{
    Mat<complex_mp> Y(1, 1);
    Y(0, 0) = y;
    return Y;
}

Mat<complex_mp> Matrix2(complex_mp const& a, complex_mp const& b, complex_mp const& c, complex_mp const& d)
{
    Mat<complex_mp> Y(2, 2);
    Y << a, b, c, d;
    return Y;
}

// Two boxes with no point in common: some coordinate does not overlap.
bool Disjoint(Vec<complex_iv_mp> const& a, Vec<complex_iv_mp> const& b)
{
    for (Eigen::Index k = 0; k < a.size(); ++k)
        if (!overlaps(a(k), b(k)))
            return true;
    return false;
}

bool BoxInBox(Vec<complex_iv_mp> const& outer, Vec<complex_iv_mp> const& inner)
{
    for (Eigen::Index k = 0; k < outer.size(); ++k)
        if (!contains(outer(k), inner(k)))
            return false;
    return true;
}


// ---- exact roots ----

// Whether the interval certainly holds the Gaussian rational re + i im.
bool Holds(complex_iv_mp const& z, mpq_rational const& re, mpq_rational const& im = mpq_rational(0))
{
    return contains(z.real(), re) && contains(z.imag(), im);
}

// The square root of three, enclosed to 200 digits: a box that holds that enclosure holds the root.
complex_iv_mp SqrtThree()
{
    real_iv_mp three(3);
    three.precision(200);
    return complex_iv_mp(sqrt(three));
}

complex_iv_mp Pi() { return complex_iv_mp(bertini::PiInterval(200)); }


// ---- systems ----

System SquareMinusThree() { return Parse("function f; variable_group x; f = x^2 - 3;"); }
System SquareMinusFour()  { return Parse("function f; variable_group x; f = x^2 - 4;"); }
System SquarePlusOne()    { return Parse("function f; variable_group x; f = x^2 + 1;"); }
System DoubleRoot()       { return Parse("function f; variable_group x; f = x^2;"); }

// Roots (1,2), (2,1), (-1,-2), (-2,-1), all regular: the Jacobian's determinant is 2x^2 - 2y^2.
System CircleAndHyperbola()
{
    return Parse("function f1, f2; variable_group x, y; f1 = x^2 + y^2 - 5; f2 = x*y - 2;");
}

// Centers a fraction 0, 1/4, ..., 1 of the way across the real bounds and 0, 1/2, 1 across the
// imaginary ones (edges and corners included), each with each of a set of matrices no one would
// choose: the theorem's statements hold for all of them.
template <typename Visit>
void ForEveryCenterAndMatrix(double re_lower, double re_upper, double im_lower, double im_upper, Visit&& visit)
{
    const std::vector<complex_mp> matrices = {
        C(0.25), C(-0.25), C(1), C(0.0078125), C(3), C(100), C(0.1875, 0.3125), C(0, -1), C(-2, 5), C(0)};
    for (int a = 0; a <= 4; ++a)
        for (int b = 0; b <= 2; ++b)
        {
            const complex_mp center = C(re_lower + (re_upper - re_lower) * a / 4,
                                        im_lower + (im_upper - im_lower) * b / 2);
            for (auto const& y : matrices)
                visit(center, y);
        }
}



BOOST_FIXTURE_TEST_SUITE(krawczyk_test, KnownPrecision)


// ======== what the test should manage ========

BOOST_AUTO_TEST_CASE(the_two_roots_of_x_squared_minus_three_get_disjoint_certified_boxes)
{
    const System sys = SquareMinusThree();
    const auto plus  = Box({Rect(1.7265625, 1.7421875, -0.0078125, 0.0078125)});
    const auto minus = Box({Rect(-1.7421875, -1.7265625, -0.0078125, 0.0078125)});

    const auto at_plus = Krawczyk(sys, plus);
    const auto at_minus = Krawczyk(sys, minus);

    BOOST_CHECK(at_plus.verdict == KrawczykVerdict::UniqueRoot);
    BOOST_CHECK(at_minus.verdict == KrawczykVerdict::UniqueRoot);
    BOOST_CHECK(at_plus.code == SuccessCode::Success);
    BOOST_CHECK(at_plus.contraction_bound < 1);
    BOOST_CHECK(at_minus.contraction_bound < 1);
    BOOST_CHECK(Disjoint(plus, minus));

    // the returned box is inside the one given, and holds the root
    BOOST_CHECK(BoxInBox(plus, at_plus.image));
    BOOST_CHECK(contains(at_plus.image(0), SqrtThree()));
    BOOST_CHECK(contains(at_minus.image(0), -SqrtThree()));
    // and it is much smaller: one Newton step's worth
    BOOST_CHECK(rad(at_plus.image(0).real()) < real_mp("1e-3"));
}


BOOST_AUTO_TEST_CASE(plus_and_minus_i)
{
    const System sys = SquarePlusOne();
    const auto up   = Krawczyk(sys, Box({Rect(-0.0078125, 0.015625, 0.984375, 1.0078125)}));
    const auto down = Krawczyk(sys, Box({Rect(-0.015625, 0.0078125, -1.0078125, -0.984375)}));
    BOOST_CHECK(up.verdict == KrawczykVerdict::UniqueRoot);
    BOOST_CHECK(down.verdict == KrawczykVerdict::UniqueRoot);
    BOOST_CHECK(Holds(up.image(0), 0, 1));
    BOOST_CHECK(Holds(down.image(0), 0, -1));
}


BOOST_AUTO_TEST_CASE(a_polynomial_with_complex_coefficients)
{
    // (x - (1 + 2i)) (x - (3 - i)) = x^2 - (4 + i) x + (5 + 5i)
    const System sys = Parse("function f; variable_group x; f = x^2 - (4 + I)*x + 5 + 5*I;");
    const auto first  = Krawczyk(sys, Box({Rect(0.96875, 1.0625, 1.953125, 2.03125)}));
    const auto second = Krawczyk(sys, Box({Rect(2.9375, 3.03125, -1.046875, -0.96875)}));
    BOOST_CHECK(first.verdict == KrawczykVerdict::UniqueRoot);
    BOOST_CHECK(second.verdict == KrawczykVerdict::UniqueRoot);
    BOOST_CHECK(Holds(first.image(0), 1, 2));
    BOOST_CHECK(Holds(second.image(0), 3, -1));
}


BOOST_AUTO_TEST_CASE(four_roots_of_two_equations_get_four_disjoint_certified_boxes)
{
    const System sys = CircleAndHyperbola();
    const int roots[4][2] = {{1, 2}, {2, 1}, {-1, -2}, {-2, -1}};

    std::vector<Vec<complex_iv_mp>> boxes;
    for (auto const& root : roots)
    {
        // off center, and not the same amount in the two coordinates
        const auto box = Box({Rect(root[0] - 0.0078125, root[0] + 0.01171875, -0.009765625, 0.005859375),
                              Rect(root[1] - 0.01171875, root[1] + 0.00390625, -0.00390625, 0.0078125)});
        const auto result = Krawczyk(sys, box);
        BOOST_CHECK(result.verdict == KrawczykVerdict::UniqueRoot);
        BOOST_CHECK(result.contraction_bound < 1);
        BOOST_REQUIRE_EQUAL(result.image.size(), 2);
        BOOST_CHECK(Holds(result.image(0), root[0]));
        BOOST_CHECK(Holds(result.image(1), root[1]));
        BOOST_CHECK(BoxInBox(box, result.image));
        boxes.push_back(box);
    }
    for (size_t a = 0; a < boxes.size(); ++a)
        for (size_t b = a + 1; b < boxes.size(); ++b)
            BOOST_CHECK(Disjoint(boxes[a], boxes[b]));
}


BOOST_AUTO_TEST_CASE(a_center_that_is_not_the_root_or_the_midpoint_certifies_the_same_root)
{
    const System sys = SquareMinusThree();
    const auto box = Box({Rect(1.71875, 1.75, -0.015625, 0.015625)});
    // a center toward a corner, and the reciprocal of the derivative there, to a few digits
    const auto center = Point({C(1.74609375, 0.01171875)});
    const auto result = Krawczyk(sys, box, center, Matrix1(C(0.2861328125, -0.001953125)));
    BOOST_CHECK(result.verdict == KrawczykVerdict::UniqueRoot);
    BOOST_CHECK(contains(result.image(0), SqrtThree()));
}


BOOST_AUTO_TEST_CASE(a_certified_box_whose_image_lies_in_another_certified_box_holds_the_same_root)
{
    // The root of a certified box is in its image.  If that image lies in a second certified box,
    // the root is in the second box, whose only root it then is.  (That the two boxes overlap
    // would not be enough.)
    const System sys = SquareMinusThree();
    const auto one   = Box({Rect(1.7265625, 1.734375, -0.00390625, 0.00390625)});
    const auto other = Box({Rect(1.73046875, 1.7421875, -0.0078125, 0.001953125)});
    const auto at_one = Krawczyk(sys, one);
    const auto at_other = Krawczyk(sys, other);
    BOOST_CHECK(at_one.verdict == KrawczykVerdict::UniqueRoot);
    BOOST_CHECK(at_other.verdict == KrawczykVerdict::UniqueRoot);
    BOOST_CHECK(BoxInBox(other, at_one.image));
    BOOST_CHECK(BoxInBox(one, at_other.image));

    // and the images of boxes around different roots share no point
    const auto at_minus = Krawczyk(sys, Box({Rect(-1.7421875, -1.7265625, -0.0078125, 0.0078125)}));
    BOOST_CHECK(Disjoint(at_one.image, at_minus.image));
}


BOOST_AUTO_TEST_CASE(a_real_segment_certifies_a_real_root_and_the_returned_box_is_real)
{
    // The imaginary part of the box is exactly zero.  Theorem 3.6 does not ask for a box with an
    // interior, and a real system keeps a real box real, so this certifies a root ON the real line.
    const System sys = SquareMinusThree();
    const auto result = Krawczyk(sys, Box({Segment(1.71875, 1.75)}));
    BOOST_CHECK(result.verdict == KrawczykVerdict::UniqueRoot);
    BOOST_CHECK(contains(result.image(0), SqrtThree()));
    BOOST_CHECK(result.image(0).imag() == real_iv_mp(0));    // certainly, exactly zero
}


BOOST_AUTO_TEST_CASE(a_transcendental_system_certifies_pi_as_a_root_of_the_sine)
{
    const System sys = Parse("function f; variable_group x; f = sin(x);");
    const auto result = Krawczyk(sys, Box({Rect(3.125, 3.15625, -0.015625, 0.015625)}));
    BOOST_CHECK(result.verdict == KrawczykVerdict::UniqueRoot);
    BOOST_CHECK(contains(result.image(0), Pi()));
}


BOOST_AUTO_TEST_CASE(boxes_from_a_tenth_down_to_1e_minus_30_around_a_root_all_certify)
{
    const System sys = SquareMinusThree();
    const complex_mp root(sqrt(real_mp(3)));     // to 40 digits
    for (int exponent = 1; exponent <= 30; ++exponent)
    {
        const real_mp radius = pow(real_mp(10), -exponent);
        const auto result = Krawczyk(sys, Box({Around(root, radius)}));
        BOOST_CHECK_MESSAGE(result.verdict == KrawczykVerdict::UniqueRoot, "radius 1e-" << exponent);
        BOOST_CHECK_MESSAGE(contains(result.image(0), SqrtThree()), "radius 1e-" << exponent);
    }
}


BOOST_AUTO_TEST_CASE(a_box_too_large_for_the_test_is_undecided_though_it_holds_one_root)
{
    // [-0.25, 3.75] holds the root sqrt(3) and not the other, but the derivative varies too much
    // across it for the test to succeed.  Undecided, and certainly not "no root".
    const System sys = SquareMinusThree();
    const auto result = Krawczyk(sys, Box({Rect(-0.25, 3.75, -1, 1)}));
    BOOST_CHECK(result.verdict == KrawczykVerdict::Undecided);
    BOOST_CHECK(result.code == SuccessCode::Success);
    BOOST_CHECK(contains(result.image(0), SqrtThree()));
    BOOST_CHECK(result.contraction_bound >= 1);
}


// ---- the deflated systems of the Newton refinement tests: singular points, made regular ----

BOOST_AUTO_TEST_CASE(the_double_cones_singular_point_certifies_on_its_deflated_system)
{
    auto x = Variable::Make("x"), y = Variable::Make("y"), z = Variable::Make("z");
    auto f  = pow(x,2) + pow(y,2) - pow(z,2);
    auto fx = 2*x, fy = 2*y, fz = -2*z;

    System S;
    S.AddVariableGroup(bertini::VariableGroup{x, y, z});
    S.AddFunction( 1*f +  2*fx +  3*fy +  5*fz);
    S.AddFunction( 7*f + 11*fx + 13*fy + 17*fz);
    S.AddFunction(19*f + 23*fx + 29*fy + 31*fz);

    const real_mp r("1e-6");
    const auto box = Box({Around(complex_mp(real_mp("1e-7"), real_mp("2e-7")), r),
                          Around(complex_mp(real_mp("-2e-7"), real_mp("1e-7")), r),
                          Around(complex_mp(real_mp("5e-8"), real_mp("-3e-7")), r)});
    const auto result = Krawczyk(S, box);
    BOOST_CHECK(result.verdict == KrawczykVerdict::UniqueRoot);
    for (Eigen::Index k = 0; k < 3; ++k)
        BOOST_CHECK(Holds(result.image(k), 0));
}


BOOST_AUTO_TEST_CASE(a_point_of_the_whitney_umbrellas_handle_certifies_on_its_deflated_system)
{
    auto x = Variable::Make("x"), y = Variable::Make("y"), z = Variable::Make("z");
    auto g1 = 2*x, g2 = -2*y*z, g3 = -pow(y,2), g4 = z - 1;

    System S;
    S.AddVariableGroup(bertini::VariableGroup{x, y, z});
    S.AddFunction( 1*g1 +  2*g2 +  3*g3 +  5*g4);
    S.AddFunction( 7*g1 + 11*g2 + 13*g3 + 17*g4);
    S.AddFunction(19*g1 + 23*g2 + 29*g3 + 31*g4);

    const real_mp r("1e-6");
    const auto box = Box({Around(complex_mp(real_mp("1e-7"), real_mp("-1e-7")), r),
                          Around(complex_mp(real_mp("-1e-7"), real_mp("2e-7")), r),
                          Around(complex_mp(real_mp(1) + real_mp("1e-7"), real_mp("1e-7")), r)});
    const auto result = Krawczyk(S, box);
    BOOST_CHECK(result.verdict == KrawczykVerdict::UniqueRoot);
    BOOST_CHECK(Holds(result.image(0), 0));
    BOOST_CHECK(Holds(result.image(1), 0));
    BOOST_CHECK(Holds(result.image(2), 1));
}


BOOST_AUTO_TEST_CASE(the_whitney_pinch_point_certifies_only_after_the_second_deflation)
{
    auto x = Variable::Make("x"), y = Variable::Make("y"), z = Variable::Make("z");
    auto g1 = 2*x, g2 = -2*y*z, g3 = -pow(y,2);
    auto m1 = -4*z, m2 = -4*y;

    const real_mp r("1e-6");
    const auto box = Box({Around(complex_mp(real_mp("1e-7"), real_mp("1e-7")), r),
                          Around(complex_mp(real_mp("1e-7"), real_mp("-1e-7")), r),
                          Around(complex_mp(real_mp("-1e-7"), real_mp("1e-7")), r)});

    // The first deflation is still singular at the origin.  The origin is a root in the box, so
    // "no root" would be false, and it is not a regular root, so "unique root" would be false.
    {
        System S1;
        S1.AddVariableGroup(bertini::VariableGroup{x, y, z});
        S1.AddFunction(g1);
        S1.AddFunction(g2);
        S1.AddFunction(g3);
        BOOST_CHECK(Krawczyk(S1, box).verdict == KrawczykVerdict::Undecided);
    }

    System S2;
    S2.AddVariableGroup(bertini::VariableGroup{x, y, z});
    S2.AddFunction( 1*g1 +  2*g2 +  3*g3 +  5*m1 +  7*m2);
    S2.AddFunction(11*g1 + 13*g2 + 17*g3 + 19*m1 + 23*m2);
    S2.AddFunction(29*g1 + 31*g2 + 37*g3 + 41*m1 + 43*m2);
    const auto result = Krawczyk(S2, box);
    BOOST_CHECK(result.verdict == KrawczykVerdict::UniqueRoot);
    for (Eigen::Index k = 0; k < 3; ++k)
        BOOST_CHECK(Holds(result.image(k), 0));
}


BOOST_AUTO_TEST_CASE(a_system_squared_by_a_randomization_block_certifies)
{
    // three equations in two unknowns with the common roots (1,2) and (2,1)
    const System over = Parse("function f0, f1, f2; variable_group x, y; "
                              "f0 = x^2 + y^2 - 5; f1 = x*y - 2; f2 = x + y - 3;");
    Mat<complex_mp> R(2, 3);
    R << complex_mp(real_mp("0.3"), real_mp("-1.7")), complex_mp(real_mp("2.1"), real_mp("0.9")),   complex_mp(real_mp("-0.6"), real_mp("1.3")),
         complex_mp(real_mp("1.9"), real_mp("0.2")),  complex_mp(real_mp("-0.4"), real_mp("-2.3")), complex_mp(real_mp("0.7"), real_mp("1.1"));
    const System randomized = over.Randomize(R);
    BOOST_REQUIRE_EQUAL(randomized.NumTotalFunctions(), 2u);

    const auto box = Box({Rect(0.998046875, 1.0029296875, -0.001953125, 0.0029296875),
                          Rect(1.9970703125, 2.001953125, -0.0029296875, 0.001953125)});
    const auto result = Krawczyk(randomized, box);
    BOOST_CHECK(result.verdict == KrawczykVerdict::UniqueRoot);
    BOOST_CHECK(Holds(result.image(0), 1));
    BOOST_CHECK(Holds(result.image(1), 2));

    // the overdetermined system itself is refused
    BOOST_CHECK(Mentions(RefusalOf([&]{ Krawczyk(over, box); }), "SQUARE"));
}


// ======== numbers worked by hand ========

BOOST_AUTO_TEST_CASE(a_test_worked_by_hand)
{
    // f = x^2 - 3 on the real segment X = [1.5, 2], center c = 1.75, Y = 1/4.
    //   JF(X) = 2 X = [3, 4];   1 - Y JF(X) = [0, 0.25];   sqrt(2) * 0.25 = 0.35355339...
    //   F(c) = 0.0625;   c - Y F(c) = 1.734375;   X - c = [-0.25, 0.25]
    //   K = 1.734375 + [0, 0.25] * [-0.25, 0.25] = [1.671875, 1.796875], inside X.
    const System sys = SquareMinusThree();
    const auto box = Box({Segment(1.5, 2)});
    const auto result = Krawczyk(sys, box, Point({C(1.75)}), Matrix1(C(0.25)));

    BOOST_CHECK(result.verdict == KrawczykVerdict::UniqueRoot);
    BOOST_CHECK(result.contraction_bound > real_mp("0.35355339"));
    BOOST_CHECK(result.contraction_bound < real_mp("0.35355340"));
    BOOST_CHECK(contains(result.image(0).real(), mpq_rational(1671875, 1000000)));
    BOOST_CHECK(contains(result.image(0).real(), mpq_rational(1796875, 1000000)));
    BOOST_CHECK(rad(result.image(0).real()) < real_mp("0.0625001"));
    BOOST_CHECK(result.image(0).imag() == real_iv_mp(0));
}


BOOST_AUTO_TEST_CASE(containment_alone_does_not_certify)
{
    // The same segment and center with Y = 1/16:
    //   1 - Y JF(X) = 1 - [0.1875, 0.25] = [0.75, 0.8125];   sqrt(2) * 0.8125 = 1.149... >= 1
    //   K = 1.75 - 0.0625/16 + [0.75, 0.8125] * [-0.25, 0.25] = [1.54296875, 1.94921875], inside X.
    // K is in X, and the second condition of Theorem 3.6 fails: not certified.
    const System sys = SquareMinusThree();
    const auto box = Box({Segment(1.5, 2)});
    const auto result = Krawczyk(sys, box, Point({C(1.75)}), Matrix1(C(0.0625)));

    BOOST_CHECK(BoxInBox(box, result.image));
    BOOST_CHECK(result.contraction_bound > real_mp("1.149"));
    BOOST_CHECK(result.contraction_bound < real_mp("1.15"));
    BOOST_CHECK(result.verdict == KrawczykVerdict::Undecided);
}


BOOST_AUTO_TEST_CASE(the_norm_is_the_largest_row_sum)
{
    // Two copies of the hand-worked equation, x^2 - 3 and y^2 - 3, on the segment [1.5, 2] in each
    // variable, with center (1.75, 1.75).  With Y = diag(1/4, 1/16) the first row of 1 - Y JF(X)
    // is the certifying one (0.25) and the second is not (0.8125); the image is in the box.  The
    // norm is the larger row, whichever row it is.
    const System sys = Parse("function f1, f2; variable_group x, y; f1 = x^2 - 3; f2 = y^2 - 3;");
    const auto box = Box({Segment(1.5, 2), Segment(1.5, 2)});
    const auto center = Point({C(1.75), C(1.75)});

    for (auto const& Y : {Matrix2(C(0.25), C(0), C(0), C(0.0625)), Matrix2(C(0.0625), C(0), C(0), C(0.25))})
    {
        const auto result = Krawczyk(sys, box, center, Y);
        BOOST_CHECK(BoxInBox(box, result.image));
        BOOST_CHECK(result.contraction_bound > real_mp("1.149"));
        BOOST_CHECK(result.contraction_bound < real_mp("1.15"));
        BOOST_CHECK(result.verdict == KrawczykVerdict::Undecided);
    }
    BOOST_CHECK(Krawczyk(sys, box, center, Matrix2(C(0.25), C(0), C(0), C(0.25))).verdict == KrawczykVerdict::UniqueRoot);
}


BOOST_AUTO_TEST_CASE(a_row_sum_adds_the_moduli_of_all_its_entries)
{
    // Y = [1/4 -1/8; 0 1/4] on the same box:
    //   1 - Y JF(X) = [ [0, 0.25]  [0.375, 0.5] ;  0  [0, 0.25] ]
    // The first row sums to 0.75, and sqrt(2) * 0.75 = 1.06 >= 1, though its largest entry alone
    // would give 0.707.  The image is in the box:
    //   K_1 = 1.75 - (0.25 - 0.125) * 0.0625 + [0, 0.25] * [-0.25, 0.25] + [0.375, 0.5] * [-0.25, 0.25]
    //       = 1.7421875 +- 0.1875.
    const System sys = Parse("function f1, f2; variable_group x, y; f1 = x^2 - 3; f2 = y^2 - 3;");
    const auto box = Box({Segment(1.5, 2), Segment(1.5, 2)});
    const auto result = Krawczyk(sys, box, Point({C(1.75), C(1.75)}), Matrix2(C(0.25), C(-0.125), C(0), C(0.25)));
    BOOST_CHECK(BoxInBox(box, result.image));
    BOOST_CHECK(contains(result.image(0).real(), mpq_rational(15546875, 10000000)));
    BOOST_CHECK(contains(result.image(0).real(), mpq_rational(19296875, 10000000)));
    BOOST_CHECK(result.contraction_bound > real_mp("1.0606"));
    BOOST_CHECK(result.contraction_bound < real_mp("1.0607"));
    BOOST_CHECK(result.verdict == KrawczykVerdict::Undecided);
}


BOOST_AUTO_TEST_CASE(the_norm_counts_imaginary_parts)
{
    // A matrix Y turned in the complex plane: Y * 2c = 1 - 0.75i, so 1 - Y JF(X) is close to
    // 0.75i.  Its real part is nearly zero and its modulus is 0.75: sqrt(2) * 0.75 = 1.06 >= 1.
    // The image is in the box all the same, so the norm is what refuses.
    const System sys = SquareMinusThree();
    const auto box = Box({Rect(1.71875, 1.75, -0.015625, 0.015625)});
    const complex_mp c = C(1.734375);
    const complex_mp y = complex_mp(real_mp(1), real_mp(-0.75)) / (real_mp(2) * c);
    const auto result = Krawczyk(sys, box, Point({c}), Matrix1(y));

    BOOST_CHECK(BoxInBox(box, result.image));
    BOOST_CHECK(result.contraction_bound >= 1);
    BOOST_CHECK(result.contraction_bound < real_mp("1.2"));
    BOOST_CHECK(result.verdict == KrawczykVerdict::Undecided);
    BOOST_CHECK(contains(result.image(0), SqrtThree()));
}


BOOST_AUTO_TEST_CASE(a_linear_system_with_its_exact_inverse_returns_the_root_as_a_point)
{
    // A = [1 2; 3 4], inverse [-2 1; 3/2 -1/2], and A x = (5, 6) at x = (-4, 9/2).
    // 1 - Y A is exactly zero, so K is the single point c - Y F(c), the root, whatever the box.
    const System sys = Parse("function f1, f2; variable_group x, y; f1 = x + 2*y - 5; f2 = 3*x + 4*y - 6;");
    const auto box = Box({Rect(-4.5, -3.25, -0.5, 0.75), Rect(4.25, 5, -0.25, 0.5)});
    const auto center = Point({C(-3.75, 0.125), C(4.75, -0.125)});
    const auto result = Krawczyk(sys, box, center, Matrix2(C(-2), C(1), C(1.5), C(-0.5)));

    BOOST_CHECK(result.verdict == KrawczykVerdict::UniqueRoot);
    BOOST_CHECK(result.contraction_bound == 0);
    BOOST_CHECK(result.image(0) == complex_iv_mp(C(-4)));
    BOOST_CHECK(result.image(1) == complex_iv_mp(C(4.5)));
}

BOOST_AUTO_TEST_CASE(the_matrix_multiplies_the_jacobian_from_the_left)
{
    // A = [2 1; 0 3] and Y = [1 0; 1 1] do not commute, and Y is not symmetric:
    //   Y A = [2 1; 2 4],   1 - Y A = [-1 -1; -2 -3],   largest row sum 5.
    // On the box [-1/8, 1/8]^2 (both parts) with center 0, where F(c) = 0:
    //   K_1 = -X_1 - X_2 has half-width 1/4,   K_2 = -2 X_1 - 3 X_2 has half-width 5/8.
    // With A Y in place of Y A the first half-width would be 3/8; with Y transposed the two
    // half-widths would be 5/8 and 1/4.
    const System sys = Parse("function f1, f2; variable_group x, y; f1 = 2*x + y; f2 = 3*y;");
    const auto box = Box({Rect(-0.125, 0.125, -0.125, 0.125), Rect(-0.125, 0.125, -0.125, 0.125)});
    const auto result = Krawczyk(sys, box, Point({C(0), C(0)}), Matrix2(C(1), C(0), C(1), C(1)));

    BOOST_CHECK(result.verdict == KrawczykVerdict::Undecided);
    BOOST_CHECK(result.contraction_bound > real_mp("7.0710678"));      // 5 sqrt(2)
    BOOST_CHECK(result.contraction_bound < real_mp("7.0710679"));
    BOOST_REQUIRE_EQUAL(result.image.size(), 2);
    for (auto const& part : {result.image(0).real(), result.image(0).imag()})
    {
        BOOST_CHECK(contains(part, mpq_rational(1, 4)));
        BOOST_CHECK(contains(part, mpq_rational(-1, 4)));
        BOOST_CHECK(rad(part) < real_mp("0.2500001"));
    }
    for (auto const& part : {result.image(1).real(), result.image(1).imag()})
    {
        BOOST_CHECK(contains(part, mpq_rational(5, 8)));
        BOOST_CHECK(contains(part, mpq_rational(-5, 8)));
        BOOST_CHECK(rad(part) < real_mp("0.6250001"));
    }
}

BOOST_AUTO_TEST_CASE(a_system_of_thirty_five_equations_certifies_its_root_and_an_empty_box)
{
    // f_i = x_i^2 + x_{i+1} - c_i, indices cyclic, with the root p_i = (2 i + 3) / (i + 2) and
    // c_i = p_i^2 + p_{i+1} written as exact fractions.  The Jacobian at the root has 2 p_i >= 3 on
    // its diagonal and a single 1 elsewhere in each row.  A product of matrices this size is one
    // FLINT multiplies differently from a small one.
    const int n = 35;
    auto p = [n](int i) { i %= n; return mpq_rational(2 * i + 3, i + 2); };
    // Two-digit names throughout: the classic parser does not accept x10 after x1.
    auto name = [](char letter, int i) { return std::string(1, letter) + (i < 10 ? "0" : "") + std::to_string(i); };
    std::stringstream text;
    text << "function ";
    for (int i = 0; i < n; ++i)
        text << name('f', i) << (i + 1 < n ? ", " : "; ");
    text << "variable_group ";
    for (int i = 0; i < n; ++i)
        text << name('x', i) << (i + 1 < n ? ", " : "; ");
    for (int i = 0; i < n; ++i)
    {
        const mpq_rational c = p(i) * p(i) + p(i + 1);
        text << name('f', i) << " = " << name('x', i) << "^2 + " << name('x', (i + 1) % n) << " - " << numerator(c) << "/" << denominator(c) << "; ";
    }
    const System sys = Parse(text.str());

    std::vector<complex_iv_mp> around_the_root, beside_the_root;
    for (int i = 0; i < n; ++i)
    {
        const real_mp root = real_mp(numerator(p(i))) / real_mp(denominator(p(i)));
        around_the_root.push_back(Around(complex_mp(root + real_mp("3e-13")), real_mp("1e-12")));
        beside_the_root.push_back(Around(complex_mp(root + real_mp("1e-3")), real_mp("1e-6")));
    }

    const auto certified = Krawczyk(sys, Box(around_the_root));
    BOOST_CHECK(certified.code == SuccessCode::Success);
    BOOST_CHECK(certified.verdict == KrawczykVerdict::UniqueRoot);
    BOOST_CHECK(certified.contraction_bound < real_mp("1e-10"));
    BOOST_REQUIRE_EQUAL(certified.image.size(), n);
    for (int i = 0; i < n; ++i)
    {
        BOOST_CHECK(Holds(certified.image(i), p(i)));
        BOOST_CHECK(rad(certified.image(i).real()) < real_mp("1e-20"));
    }

    const auto empty = Krawczyk(sys, Box(beside_the_root));
    BOOST_CHECK(empty.verdict == KrawczykVerdict::NoRoot);
}


// ======== what the test must never do ========

BOOST_AUTO_TEST_CASE(a_box_holding_a_root_is_never_declared_empty_and_the_returned_box_holds_the_root)
{
    // x^2 - 4 on a box holding the root 2 and not -2, for every center and matrix of the sweep.
    const System sys = SquareMinusFour();
    const auto box = Box({Rect(1, 3.5, -0.75, 0.5)});
    int certified = 0;
    ForEveryCenterAndMatrix(1, 3.5, -0.75, 0.5, [&](complex_mp const& center, complex_mp const& y)
    {
        const auto result = Krawczyk(sys, box, Point({center}), Matrix1(y));
        BOOST_CHECK(result.verdict != KrawczykVerdict::NoRoot);
        BOOST_REQUIRE_EQUAL(result.image.size(), 1);
        BOOST_CHECK(Holds(result.image(0), 2));
        if (result.verdict == KrawczykVerdict::UniqueRoot)
            ++certified;
    });
    BOOST_TEST_MESSAGE("certified " << certified << " of the sweep's cases on the large box");
}


BOOST_AUTO_TEST_CASE(on_a_small_box_some_of_the_sweep_certifies_and_none_of_it_is_wrong)
{
    // The same sweep on a box small enough for a good matrix to certify: the certifying branch
    // under every center, edges and corners included, and the others still sound.
    const System sys = SquareMinusFour();
    const auto box = Box({Rect(1.984375, 2.0234375, -0.01171875, 0.015625)});
    int certified = 0;
    ForEveryCenterAndMatrix(1.984375, 2.0234375, -0.01171875, 0.015625, [&](complex_mp const& center, complex_mp const& y)
    {
        const auto result = Krawczyk(sys, box, Point({center}), Matrix1(y));
        BOOST_CHECK(result.verdict != KrawczykVerdict::NoRoot);
        BOOST_CHECK(Holds(result.image(0), 2));
        if (result.verdict == KrawczykVerdict::UniqueRoot)
        {
            ++certified;
            BOOST_CHECK(BoxInBox(box, result.image));
            BOOST_CHECK(result.contraction_bound < 1);
        }
    });
    // Y = 1/4 is the reciprocal of the derivative at the root: it certifies from all 15 centers
    BOOST_CHECK_GE(certified, 15);
    BOOST_CHECK_LT(certified, 150);      // and the matrices that are no inverse do not
}


BOOST_AUTO_TEST_CASE(a_box_holding_two_roots_is_never_certified_and_never_declared_empty)
{
    const System sys = SquareMinusFour();
    const auto box = Box({Rect(-3, 3.5, -0.5, 0.75)});
    ForEveryCenterAndMatrix(-3, 3.5, -0.5, 0.75, [&](complex_mp const& center, complex_mp const& y)
    {
        const auto result = Krawczyk(sys, box, Point({center}), Matrix1(y));
        BOOST_CHECK(result.verdict == KrawczykVerdict::Undecided);
        BOOST_CHECK(Holds(result.image(0), 2));
        BOOST_CHECK(Holds(result.image(0), -2));
    });
    // and with the customary choices
    BOOST_CHECK(Krawczyk(sys, box).verdict == KrawczykVerdict::Undecided);
}


BOOST_AUTO_TEST_CASE(a_double_root_is_never_certified_and_never_declared_absent)
{
    const System sys = DoubleRoot();
    const double boxes[3][4] = {{-0.5, 0.75, -0.25, 0.5}, {-0.0078125, 0.015625, -0.015625, 0.0078125}, {-1e-9, 3e-9, -2e-9, 1e-9}};
    for (auto const& b : boxes)
    {
        const auto box = Box({Rect(b[0], b[1], b[2], b[3])});
        ForEveryCenterAndMatrix(b[0], b[1], b[2], b[3], [&](complex_mp const& center, complex_mp const& y)
        {
            const auto result = Krawczyk(sys, box, Point({center}), Matrix1(y));
            BOOST_CHECK(result.verdict == KrawczykVerdict::Undecided);
            BOOST_CHECK(Holds(result.image(0), 0));
        });
        BOOST_CHECK(Krawczyk(sys, box).verdict == KrawczykVerdict::Undecided);
    }
}


BOOST_AUTO_TEST_CASE(a_box_holding_no_root_is_never_certified)
{
    // the root 2 is just outside: the box starts at 2 + 2^-10
    const System sys = SquareMinusFour();
    const auto box = Box({Rect(2.0009765625, 3, -0.5, 0.5)});
    ForEveryCenterAndMatrix(2.0009765625, 3, -0.5, 0.5, [&](complex_mp const& center, complex_mp const& y)
    {
        BOOST_CHECK(Krawczyk(sys, box, Point({center}), Matrix1(y)).verdict != KrawczykVerdict::UniqueRoot);
    });
    BOOST_CHECK(Krawczyk(sys, box).verdict != KrawczykVerdict::UniqueRoot);
}


BOOST_AUTO_TEST_CASE(a_root_on_the_edge_of_the_box_is_not_declared_absent)
{
    const System sys = SquareMinusFour();
    const auto box = Box({Rect(2, 3, -0.5, 0.5)});      // the root 2 is on the left edge
    ForEveryCenterAndMatrix(2, 3, -0.5, 0.5, [&](complex_mp const& center, complex_mp const& y)
    {
        const auto result = Krawczyk(sys, box, Point({center}), Matrix1(y));
        BOOST_CHECK(result.verdict != KrawczykVerdict::NoRoot);
        BOOST_CHECK(Holds(result.image(0), 2));
    });
}


BOOST_AUTO_TEST_CASE(two_roots_of_two_equations_in_one_box_are_never_certified)
{
    // (1,2) and (2,1) both in the box
    const System sys = CircleAndHyperbola();
    const auto box = Box({Rect(0.5, 2.5, -0.25, 0.5), Rect(0.75, 2.5, -0.5, 0.25)});
    const std::vector<Mat<complex_mp>> matrices = {
        Matrix2(C(1), C(0), C(0), C(1)),
        Matrix2(C(-0.25), C(0.5), C(0.5), C(-0.25)),
        Matrix2(C(0.125, 0.25), C(-1), C(2), C(0, 0.5)),
        Matrix2(C(0), C(0), C(0), C(0)),
        Matrix2(C(0.0078125), C(0), C(0), C(0.0078125))};
    const std::vector<Vec<complex_mp>> centers = {
        Point({C(1.5, 0.125), C(1.625, -0.125)}), Point({C(1, 0), C(2, 0)}), Point({C(2.5, 0.5), C(0.75, -0.5)})};
    for (auto const& Y : matrices)
        for (auto const& center : centers)
        {
            const auto result = Krawczyk(sys, box, center, Y);
            BOOST_CHECK(result.verdict == KrawczykVerdict::Undecided);
            BOOST_CHECK(Holds(result.image(0), 1) && Holds(result.image(1), 2));
            BOOST_CHECK(Holds(result.image(0), 2) && Holds(result.image(1), 1));
        }
    BOOST_CHECK(Krawczyk(sys, box).verdict == KrawczykVerdict::Undecided);
}


BOOST_AUTO_TEST_CASE(the_zero_matrix_never_certifies)
{
    // With Y = 0 the bound is sqrt(2) and K is X again: nothing is proved, about any box.
    const System sys = SquareMinusThree();
    for (auto const& box : {Box({Rect(1.7265625, 1.7421875, -0.0078125, 0.0078125)}), Box({Rect(9.5, 10.5, -0.5, 0.5)})})
    {
        const complex_mp center = mid(box(0));
        const auto result = Krawczyk(sys, box, Point({center}), Matrix1(C(0)));
        BOOST_CHECK(result.verdict == KrawczykVerdict::Undecided);
        BOOST_CHECK(result.contraction_bound > real_mp("1.41421356"));
        BOOST_CHECK(result.contraction_bound < real_mp("1.41421357"));
        BOOST_CHECK(BoxInBox(result.image, box));
    }
}


BOOST_AUTO_TEST_CASE(a_singular_matrix_never_certifies)
{
    // Theorem 3.6 needs an invertible Y, and the norm condition is what guarantees it.  A rank-one
    // Y on a small box around a regular root: not certified, and not declared empty.
    const System sys = CircleAndHyperbola();
    const auto box = Box({Rect(0.9921875, 1.01171875, -0.009765625, 0.005859375),
                          Rect(1.98828125, 2.00390625, -0.00390625, 0.0078125)});
    const std::vector<Mat<complex_mp>> singular = {
        Matrix2(C(1), C(2), C(2), C(4)),
        Matrix2(C(-0.1640625), C(0.328125), C(0), C(0)),
        Matrix2(C(0.25, 0.5), C(0.5, 1), C(1, -1), C(2, -2))};
    for (auto const& Y : singular)
    {
        const auto result = Krawczyk(sys, box, Point({C(1), C(2)}), Y);
        BOOST_CHECK(result.verdict == KrawczykVerdict::Undecided);
        BOOST_CHECK(result.contraction_bound >= 1);
        BOOST_CHECK(Holds(result.image(0), 1) && Holds(result.image(1), 2));
    }
}


// ======== certified absence ========

BOOST_AUTO_TEST_CASE(a_box_far_from_every_root_is_certified_empty)
{
    const System sys = SquareMinusThree();
    const auto box = Box({Rect(9.5, 10.5, -0.5, 0.5)});
    const auto result = Krawczyk(sys, box);
    BOOST_CHECK(result.verdict == KrawczykVerdict::NoRoot);
    BOOST_CHECK(result.code == SuccessCode::Success);
    BOOST_CHECK(Disjoint(box, result.image));
}


BOOST_AUTO_TEST_CASE(a_real_segment_is_certified_free_of_roots_of_x_squared_plus_one)
{
    const System sys = SquarePlusOne();
    BOOST_CHECK(Krawczyk(sys, Box({Segment(2, 4)})).verdict == KrawczykVerdict::NoRoot);
}


BOOST_AUTO_TEST_CASE(a_box_between_the_four_roots_is_certified_empty)
{
    const System sys = CircleAndHyperbola();
    // around (3, 1/2), where the Jacobian is far from singular (it is singular on x = y)
    const auto box = Box({Rect(2.9375, 3.0625, -0.0625, 0.0625), Rect(0.4375, 0.5625, -0.0625, 0.0625)});
    const auto result = Krawczyk(sys, box);
    BOOST_CHECK(result.verdict == KrawczykVerdict::NoRoot);
    BOOST_CHECK(Disjoint(box, result.image));
}


// ======== precision ========

BOOST_AUTO_TEST_CASE(a_box_of_radius_1e_minus_60_certifies_at_80_digits)
{
    bertini::DefaultPrecision(80);
    const System sys = SquareMinusThree();
    const complex_mp root(sqrt(real_mp(3)));
    const auto box = Box({Around(root, real_mp("1e-60"))});
    const auto result = Krawczyk(sys, box);
    BOOST_CHECK(result.verdict == KrawczykVerdict::UniqueRoot);
    BOOST_CHECK(contains(result.image(0), SqrtThree()));
    BOOST_CHECK(rad(result.image(0).real()) < real_mp("1e-70"));
    BOOST_CHECK_EQUAL(bertini::Precision(result.image(0)), 80u);
}


BOOST_AUTO_TEST_CASE(an_ill_conditioned_root_certifies_at_60_digits_and_is_undecided_at_20)
{
    // x^2 - 2x + 1 - 10^-30 has the roots 1 +- 10^-15.  Written this way each term is of size one,
    // so at 20 digits the rounding of F(c), about 10^-20, times Y, about 5 * 10^14, swamps a box of
    // radius 10^-16.  The answer then is Undecided: never a certificate, and never "no root",
    // because the root is in the box.
    const System sys = Parse("function f; variable_group x; f = x^2 - 2*x + 1 - 1/1000000000000000000000000000000;");

    for (unsigned digits : {20u, 60u})
    {
        bertini::DefaultPrecision(digits);
        const real_mp offset("1e-15"), radius("1e-16");
        const complex_mp upper_center(real_mp(1) + offset), lower_center(real_mp(1) - offset);
        const auto upper_box = Box({Around(upper_center, radius)});
        const auto lower_box = Box({Around(lower_center, radius)});
        const auto Y = Matrix1(complex_mp(real_mp("5e14")));

        const auto at_upper = Krawczyk(sys, upper_box, Point({upper_center}), Y);
        const auto at_lower = Krawczyk(sys, lower_box, Point({lower_center}), -Y);
        if (digits == 20u)
        {
            BOOST_CHECK(at_upper.verdict == KrawczykVerdict::Undecided);
            BOOST_CHECK(at_lower.verdict == KrawczykVerdict::Undecided);
        }
        else
        {
            BOOST_CHECK(at_upper.verdict == KrawczykVerdict::UniqueRoot);
            BOOST_CHECK(at_lower.verdict == KrawczykVerdict::UniqueRoot);
            BOOST_CHECK(Disjoint(upper_box, lower_box));
        }
    }
}


BOOST_AUTO_TEST_CASE(the_test_runs_at_the_largest_precision_among_the_box_and_the_center)
{
    // x^2 / 3 - 4/3 and x y - 2/3 have constants that no float holds, so their enclosures are as
    // wide as the working precision allows.  A box of radius 1e-50 certifies only if the whole test
    // runs at a precision that resolves it, whichever coordinate carries that precision.
    const System one_variable = Parse("function f; variable_group x; f = x^2/3 - 4/3;");
    const System two_variables = Parse("function f1, f2; variable_group x, y; f1 = x^2/3 + y^2/3 - 5/3; f2 = x*y/3 - 2/3;");

    // Boxes whose midpoints are exactly 1 and 2: a midpoint that needed 80 digits to hold would
    // itself raise the precision of the test, the center being the midpoint.
    bertini::DefaultPrecision(80);
    const real_mp radius("1e-50");
    const complex_iv_mp spread(real_iv_mp(-radius, radius), real_iv_mp(-radius, radius));
    const complex_iv_mp around_two = complex_iv_mp(C(2)) + spread, around_one = complex_iv_mp(C(1)) + spread;
    bertini::DefaultPrecision(working_digits);
    BOOST_REQUIRE(mid(around_two) == C(2));
    BOOST_REQUIRE(mid(around_one) == C(1));

    auto with_precisions = [&](unsigned first, unsigned second)
    {
        auto box = Box({around_one, around_two});
        bertini::WorkingPrecision(box(0), first);
        bertini::WorkingPrecision(box(1), second);
        return box;
    };
    // Whichever coordinate carries the 80 digits, the Jacobian over the box is enclosed at 80 too:
    // 1 - Y JF(X) is then as small as the box makes it, about 1e-50, where at 30 digits it would
    // be the rounding of the constants, about 1e-30.
    const unsigned orders[3][2] = {{80, 80}, {80, 30}, {30, 80}};
    for (auto const& order : orders)
    {
        const auto result = Krawczyk(two_variables, with_precisions(order[0], order[1]));
        BOOST_CHECK_MESSAGE(result.verdict == KrawczykVerdict::UniqueRoot, order[0] << ", " << order[1]);
        BOOST_CHECK_MESSAGE(result.contraction_bound < real_mp("1e-45"), order[0] << ", " << order[1] << ": " << result.contraction_bound);
        BOOST_CHECK_EQUAL(bertini::Precision(result.image(0)), 80u);
        BOOST_CHECK_EQUAL(bertini::Precision(result.image(1)), 80u);
    }
    // at 30 digits throughout, the rounding of 1/3 swamps a box of radius 1e-50
    BOOST_CHECK(Krawczyk(two_variables, with_precisions(30, 30)).verdict == KrawczykVerdict::Undecided);

    // a midpoint that needs more digits than the box is tagged with raises the precision too:
    // the same box from two 80-digit bounds, tagged 30 (its working precision: the ball is not
    // rounded), runs at 80 and certifies
    bertini::DefaultPrecision(80);
    auto from_bounds = Box({Around(C(1), radius), Around(C(2), radius)});
    bertini::DefaultPrecision(working_digits);
    bertini::WorkingPrecision(from_bounds(0), 30);
    bertini::WorkingPrecision(from_bounds(1), 30);
    BOOST_CHECK(Krawczyk(two_variables, from_bounds).verdict == KrawczykVerdict::UniqueRoot);

    // a center and a matrix at the low default precision, a box at 80 digits
    const auto box = Box({around_two});
    BOOST_REQUIRE_EQUAL(bertini::Precision(box(0)), 80u);
    const complex_mp low_center = C(2);
    BOOST_REQUIRE_EQUAL(low_center.precision(), working_digits);
    const auto result = Krawczyk(one_variable, box, Point({low_center}), Matrix1(C(0.75)));
    BOOST_CHECK(result.verdict == KrawczykVerdict::UniqueRoot);
    BOOST_CHECK(rad(result.image(0).real()) < real_mp("1e-70"));

    // and the other way about: a box at 30 digits, a center at 80
    auto low_box = Box({around_two});
    bertini::WorkingPrecision(low_box(0), 30);
    bertini::DefaultPrecision(80);
    const complex_mp high_center = C(2);
    bertini::DefaultPrecision(working_digits);
    BOOST_CHECK(Krawczyk(one_variable, low_box, Point({high_center}), Matrix1(C(0.75))).verdict == KrawczykVerdict::UniqueRoot);
}


BOOST_AUTO_TEST_CASE(the_precision_is_as_it_was_after_a_test_at_another_precision)
{
    // The test works at the precision of the box.  The default precision and the thread's are
    // as they were, on every way out.
    const System sys = SquareMinusThree();
    auto box = Box({Rect(1.7265625, 1.7421875, -0.0078125, 0.0078125)});
    bertini::Precision(box(0), 70);

    BOOST_REQUIRE_EQUAL(bertini::ThreadPrecision(), working_digits);
    BOOST_REQUIRE_EQUAL(bertini::DefaultPrecision(), working_digits);

    BOOST_CHECK(Krawczyk(sys, box).verdict == KrawczykVerdict::UniqueRoot);
    BOOST_CHECK_EQUAL(bertini::ThreadPrecision(), working_digits);
    BOOST_CHECK_EQUAL(bertini::DefaultPrecision(), working_digits);

    const complex_mp center = mid(box(0));
    Krawczyk(sys, box, Point({center}), Matrix1(C(0.2890625)));
    BOOST_CHECK_EQUAL(bertini::ThreadPrecision(), working_digits);
    BOOST_CHECK_EQUAL(bertini::DefaultPrecision(), working_digits);

    // after a refusal by the test
    BOOST_CHECK(!RefusalOf([&]{ Krawczyk(sys, box, Point({C(5)}), Matrix1(C(0.2890625))); }).empty());
    BOOST_CHECK_EQUAL(bertini::ThreadPrecision(), working_digits);
    BOOST_CHECK_EQUAL(bertini::DefaultPrecision(), working_digits);

    // after a test that stops at a branch cut, and one that stops at the inverse
    const System with_log = Parse("function f; variable_group x; f = log(x) - 1;");
    for (auto const& cut_box : {Rect(-2.25, -1.75, -0.25, 0.25), Rect(-0.5, 0.5, -0.5, 0.5)})
    {
        auto box_on_the_cut = Box({cut_box});
        bertini::Precision(box_on_the_cut(0), 70);
        BOOST_CHECK(Krawczyk(with_log, box_on_the_cut).undecided_due_to_branch_cut);
        BOOST_CHECK_EQUAL(bertini::ThreadPrecision(), working_digits);
        BOOST_CHECK_EQUAL(bertini::DefaultPrecision(), working_digits);
    }

    // and after a patched system, whose patch works at the precision of the box too
    System patched = Parse("function f; variable_group x; f = x^2 - 3;");
    patched.Homogenize();
    patched.AutoPatch();
    auto patched_box = Box({Rect(0.9375, 1.0625, -0.0625, 0.0625), Rect(1.6875, 1.8125, -0.0625, 0.0625)});
    bertini::Precision(patched_box(0), 70);
    bertini::Precision(patched_box(1), 70);
    BOOST_CHECK_NO_THROW(Krawczyk(patched, patched_box));
    BOOST_CHECK_EQUAL(bertini::ThreadPrecision(), working_digits);
    BOOST_CHECK_EQUAL(bertini::DefaultPrecision(), working_digits);

    // and a new number is made at the precision the caller works at
    BOOST_CHECK_EQUAL(complex_mp(1).precision(), working_digits);
}


BOOST_AUTO_TEST_CASE(a_system_first_compiled_by_the_test_leaves_the_default_precision_alone)
{
    // A system is compiled by its first use.  A caller whose thread precision is not the default
    // must find both as they were, for each way into the test and each way out.  The evaluator's
    // own tests of this are in evaluation_precision_test.cpp (#572).
    const auto box = Box({Rect(1.7265625, 1.7421875, -0.0078125, 0.0078125)});
    const unsigned thread_digits = 70;

    auto check = [&](const char* which, std::function<void(System const&)> const& call)
    {
        bertini::DefaultPrecision(working_digits);
        bertini::ThreadPrecision(thread_digits);
        const System fresh = Parse("function f; variable_group x; f = x^2 - 3;");
        call(fresh);
        BOOST_CHECK_MESSAGE(bertini::DefaultPrecision() == working_digits, which << ": default " << bertini::DefaultPrecision());
        BOOST_CHECK_MESSAGE(bertini::ThreadPrecision() == thread_digits, which << ": thread " << bertini::ThreadPrecision());
    };
    check("customary", [&](System const& s){ BOOST_CHECK(Krawczyk(s, box).verdict == KrawczykVerdict::UniqueRoot); });
    check("supplied", [&](System const& s){ Krawczyk(s, box, Point({C(1.734375)}), Matrix1(C(0.2890625))); });
    check("refused center", [&](System const& s){ BOOST_CHECK(!RefusalOf([&]{ Krawczyk(s, box, Point({C(5)}), Matrix1(C(0.25))); }).empty()); });
    check("wrong size", [&](System const& s){ BOOST_CHECK(!RefusalOf([&]{ Krawczyk(s, Box({box(0), box(0)})); }).empty()); });
    bertini::DefaultPrecision(working_digits);
}


// ======== things that are not finite ========

BOOST_AUTO_TEST_CASE(a_box_that_is_not_finite_is_undecided)
{
    const System sys = SquareMinusThree();
    const complex_iv_mp everything = complex_iv_mp(1) / complex_iv_mp(real_iv_mp(real_mp(-1.0), real_mp(1.0)));
    BOOST_REQUIRE(!is_finite(everything));
    const auto box = Box({everything});

    const auto customary = Krawczyk(sys, box);
    BOOST_CHECK(customary.verdict == KrawczykVerdict::Undecided);
    BOOST_CHECK_EQUAL(customary.image.size(), 0);
    BOOST_CHECK(customary.contraction_bound == std::numeric_limits<real_mp>::infinity());

    const auto supplied = Krawczyk(sys, box, Point({C(1.75)}), Matrix1(C(0.25)));
    BOOST_CHECK(supplied.verdict == KrawczykVerdict::Undecided);
    BOOST_CHECK_EQUAL(supplied.image.size(), 0);
}


BOOST_AUTO_TEST_CASE(a_matrix_or_a_center_that_is_not_finite_is_undecided)
{
    const System sys = SquareMinusThree();
    const auto box = Box({Rect(1.7265625, 1.7421875, -0.0078125, 0.0078125)});
    const real_mp infinity = std::numeric_limits<real_mp>::infinity();
    const real_mp not_a_number = std::numeric_limits<real_mp>::quiet_NaN();

    for (auto const& bad : {complex_mp(infinity, real_mp(0)), complex_mp(real_mp(0), not_a_number)})
    {
        const auto bad_matrix = Krawczyk(sys, box, Point({C(1.734375)}), Matrix1(bad));
        BOOST_CHECK(bad_matrix.verdict == KrawczykVerdict::Undecided);
        BOOST_CHECK(bad_matrix.contraction_bound == infinity);

        const auto bad_center = Krawczyk(sys, box, Point({bad}), Matrix1(C(0.2890625)));
        BOOST_CHECK(bad_center.verdict == KrawczykVerdict::Undecided);
        BOOST_CHECK_EQUAL(bad_center.image.size(), 0);
    }
}


BOOST_AUTO_TEST_CASE(a_singular_jacobian_at_the_midpoint_is_reported_and_undecided)
{
    // the box is symmetric about zero, where the derivative of x^2 - 3 vanishes
    const System sys = SquareMinusThree();
    const auto result = Krawczyk(sys, Box({Rect(-2, 2, -1, 1)}));
    BOOST_CHECK(result.verdict == KrawczykVerdict::Undecided);
    BOOST_CHECK(result.code == SuccessCode::MatrixSolveFailure);
    BOOST_CHECK_EQUAL(result.image.size(), 0);
}


BOOST_AUTO_TEST_CASE(a_function_that_is_not_finite_over_the_box_is_undecided)
{
    // 1/x over a box around zero
    const System sys = Parse("function f; variable_group x; f = 1/x - 2;");
    const auto result = Krawczyk(sys, Box({Rect(-0.25, 0.75, -0.25, 0.25)}));
    BOOST_CHECK(result.verdict == KrawczykVerdict::Undecided);
    // away from the pole the root 1/2 certifies
    BOOST_CHECK(Krawczyk(sys, Box({Rect(0.4921875, 0.50390625, -0.00390625, 0.0078125)})).verdict == KrawczykVerdict::UniqueRoot);
}


// ======== functions with branch cuts ========

BOOST_AUTO_TEST_CASE(systems_with_branch_cut_functions_certify_their_roots_away_from_the_cuts)
{
    // function, the box (re lower, re upper, im lower, im upper), and the root as a decimal string
    struct Case { std::string function; double box[4]; std::string root; };
    const std::vector<Case> cases = {
        {"log(x) - 1",       {2.703125, 2.734375, -0.015625, 0.015625},   "2.7182818284590452353602874713526624977572"},
        {"sqrt(x) - 2",      {3.9375, 4.0625, -0.0625, 0.0625},           "4"},
        {"x^(1/2) - 2",      {3.9375, 4.0625, -0.0625, 0.0625},           "4"},
        {"x^(3/2) - 8",      {3.9375, 4.0625, -0.0625, 0.0625},           "4"},
        {"exp(sqrt(x)) - 2", {0.46875, 0.4921875, -0.0078125, 0.0078125}, "0.4804530139182014246671025263266649717305"},   // (log 2)^2
        {"2^x - 8",          {2.96875, 3.03125, -0.03125, 0.03125},       "3"}};
    for (auto const& item : cases)
    {
        const System sys = Parse("function f; variable_group x; f = " + item.function + ";");
        BOOST_CHECK_MESSAGE(sys.HasBranchCutOperation(), item.function);
        const auto box = Box({Rect(item.box[0], item.box[1], item.box[2], item.box[3])});
        const auto result = Krawczyk(sys, box);
        BOOST_CHECK_MESSAGE(!result.undecided_due_to_branch_cut, item.function);
        BOOST_CHECK_MESSAGE(result.verdict == KrawczykVerdict::UniqueRoot, item.function);
        BOOST_REQUIRE_MESSAGE(result.image.size() == 1, item.function);
        BOOST_CHECK_MESSAGE(overlaps(result.image(0), complex_iv_mp(real_iv_mp(item.root))), item.function);
        BOOST_CHECK_MESSAGE(rad(result.image(0).real()) < real_mp("1e-2"), item.function);
    }

    // the inverse trigonometric functions, which the classic parser does not read
    auto x = Variable::Make("x");
    using Node = std::shared_ptr<bertini::node::Node>;
    struct NodeCase { Node function; double box[4]; std::string root; };
    const std::vector<NodeCase> node_cases = {
        {asin(Node(x)) - 1,          {0.8359375, 0.84765625, -0.0078125, 0.0078125},  "0.8414709848078965066525023216302989996226"},   // sin 1
        {acos(Node(x)) - 1,          {0.53125, 0.546875, -0.0078125, 0.0078125},      "0.5403023058681397174009366074429766037323"},   // cos 1
        {atan(Node(x)) - 1,          {1.546875, 1.5703125, -0.0078125, 0.0078125},    "1.5574077246549022305069748074583601730873"},   // tan 1
        {pow(x, 2) + atan(2 * x),    {-0.0625, 0.0625, -0.0625, 0.0625},              "0"}};
    for (auto const& item : node_cases)
    {
        System sys;
        sys.AddVariableGroup(bertini::VariableGroup{x});
        sys.AddFunction(item.function);
        BOOST_CHECK(sys.HasBranchCutOperation());
        const auto result = Krawczyk(sys, Box({Rect(item.box[0], item.box[1], item.box[2], item.box[3])}));
        BOOST_CHECK_MESSAGE(!result.undecided_due_to_branch_cut, "root " << item.root);
        BOOST_CHECK_MESSAGE(result.verdict == KrawczykVerdict::UniqueRoot, "root " << item.root);
        BOOST_REQUIRE(result.image.size() == 1);
        BOOST_CHECK_MESSAGE(overlaps(result.image(0), complex_iv_mp(real_iv_mp(item.root))), "root " << item.root);
    }
}


BOOST_AUTO_TEST_CASE(a_box_that_meets_a_branch_cut_is_undecided_and_says_so)
{
    // function, the box, and whether the operand of its cut function reaches the cut over the box
    struct Case { std::string function; double box[4]; bool meets; const char* why; };
    const std::vector<Case> cases = {
        // the logarithm, the square root and the power: the non-positive real axis
        {"log(x) - 1",   {-1.0625, -0.9375, -0.0625, 0.0625}, true,  "across the cut"},
        {"log(x) - 1",   {-2, -1, 0, 1},                      true,  "an edge of the box lies on the cut"},
        {"log(x) - 1",   {-2, -1, -1, 0},                     true,  "the other edge lies on the cut"},
        {"log(x) - 1",   {-0.5, 0.5, -0.5, 0.5},              true,  "the branch point is inside"},
        {"log(x) - 1",   {0, 1, -0.125, 0.125},               true,  "the branch point is on an edge"},
        {"log(x) - 1",   {-2, -1, 0.5, 1},                    false, "above the cut"},
        {"log(x) - 1",   {-2, -1, -1, -0.5},                  false, "below the cut"},
        {"log(x) - 1",   {0.0625, 1, -4, 4},                  false, "to the right of the branch point"},
        {"sqrt(x) - 2",  {-4.5, -3.5, -0.25, 0.25},           true,  "across the cut"},
        {"sqrt(x) - 2",  {-4.5, -3.5, 0.25, 0.5},             false, "above the cut"},
        {"x^(1/2) - 2",  {-4.5, -3.5, -0.25, 0.25},           true,  "across the cut"},
        {"x^(3/2) - 8",  {-0.25, 0.25, -0.25, 0.25},          true,  "the branch point is inside"},
        {"x^(3/2) - 8",  {3.5, 4.5, -0.25, 0.25},             false, "on the positive reals"},
        // an operand that is not the variable itself: the cut of log(x + 3) starts at x = -3
        {"x^2 + log(x + 3)", {3.75, 4.25, -0.25, 0.25},       false, "x + 3 stays positive"},
        {"x^2 + log(x + 3)", {-3.5, -2.5, -0.25, 0.25},       true,  "x + 3 reaches zero"},
        {"x^2 + log(x + 3)", {-5, -4, -0.25, 0.25},           true,  "x + 3 is negative"},
        {"exp(sqrt(x)) - 2", {-1, 1, -1, 1},                  true,  "the branch point is inside"},
        // a constant positive base has no cut in the exponent at all
        {"2^x - 8",      {-1, 1, -1, 1},                      false, "the base is the constant 2"},
        {"2^x - 8",      {-40, -39, -1, 1},                   false, "the base is the constant 2"}};
    for (auto const& item : cases)
    {
        const System sys = Parse("function f; variable_group x; f = " + item.function + ";");
        const complex_iv_mp X = Rect(item.box[0], item.box[1], item.box[2], item.box[3]);
        const std::string name = item.function + " over a box " + item.why;

        const auto result = Krawczyk(sys, Box({X}));
        BOOST_CHECK_MESSAGE(result.undecided_due_to_branch_cut == item.meets, name);
        const auto supplied = Krawczyk(sys, Box({X}), Point({mid(X)}), Matrix1(C(1)));
        BOOST_CHECK_MESSAGE(supplied.undecided_due_to_branch_cut == item.meets, name << " (center and matrix supplied)");
        if (item.meets)
        {
            BOOST_CHECK_MESSAGE(result.verdict == KrawczykVerdict::Undecided, name);
            BOOST_CHECK_MESSAGE(result.image.size() == 0, name);
            BOOST_CHECK_MESSAGE(supplied.verdict == KrawczykVerdict::Undecided, name);
            BOOST_CHECK_MESSAGE(supplied.image.size() == 0, name);
        }
    }

    // the inverse trigonometric functions
    auto x = Variable::Make("x");
    using Node = std::shared_ptr<bertini::node::Node>;
    struct NodeCase { Node function; double box[4]; bool meets; const char* why; };
    const std::vector<NodeCase> node_cases = {
        // arcsine and arccosine: the real axis at and beyond -1 and 1
        {asin(Node(x)) - 1, {1.25, 1.75, -0.125, 0.125},   true,  "asin across its cut"},
        {asin(Node(x)) - 1, {-1.75, -1.25, -0.125, 0.125}, true,  "asin across its other cut"},
        {asin(Node(x)) - 1, {0.5, 1, -0.125, 0.125},       true,  "asin with the branch point on an edge"},
        {asin(Node(x)) - 1, {1.25, 1.75, 0.25, 0.5},       false, "asin above its cut"},
        {asin(Node(x)) - 1, {-0.25, 0.25, -0.25, 0.25},    false, "asin between its branch points"},
        {acos(Node(x)) - 1, {1.25, 1.75, -0.125, 0.125},   true,  "acos across its cut"},
        {acos(Node(x)) - 1, {-0.25, 0.25, -0.25, 0.25},    false, "acos between its branch points"},
        // arctangent: the imaginary axis at and beyond -i and i
        {atan(Node(x)) - 1, {-0.125, 0.125, 1.5, 2},       true,  "atan across its cut"},
        {atan(Node(x)) - 1, {-0.125, 0.125, -2, -1.5},     true,  "atan across its other cut"},
        {atan(Node(x)) - 1, {-0.125, 0.125, 0.5, 1},       true,  "atan with the branch point on an edge"},
        {atan(Node(x)) - 1, {0.5, 1, 1.5, 2},              false, "atan beside its cut"},
        {atan(Node(x)) - 1, {-3, 3, -0.5, 0.5},            false, "atan between its branch points"},
        {pow(x, 2) + atan(2 * x), {-0.125, 0.125, 0.25, 0.875}, true, "atan(2 x) with 2 x reaching i"}};
    for (auto const& item : node_cases)
    {
        System sys;
        sys.AddVariableGroup(bertini::VariableGroup{x});
        sys.AddFunction(item.function);
        const auto result = Krawczyk(sys, Box({Rect(item.box[0], item.box[1], item.box[2], item.box[3])}));
        BOOST_CHECK_MESSAGE(result.undecided_due_to_branch_cut == item.meets, item.why);
        if (item.meets)
            BOOST_CHECK_MESSAGE(result.verdict == KrawczykVerdict::Undecided, item.why);
    }
}


BOOST_AUTO_TEST_CASE(a_box_centered_on_a_branch_point_is_marked_though_the_test_stops_at_the_inverse)
{
    // The midpoint is 0, where the logarithm has no derivative to invert.  The test stops there,
    // and still says that the box meets the cut.
    const System sys = Parse("function f; variable_group x; f = log(x) - 1;");
    const auto result = Krawczyk(sys, Box({Rect(-0.5, 0.5, -0.5, 0.5)}));
    BOOST_CHECK(result.verdict == KrawczykVerdict::Undecided);
    BOOST_CHECK(result.code == SuccessCode::MatrixSolveFailure);
    BOOST_CHECK(result.undecided_due_to_branch_cut);

    // a singular midpoint with no cut anywhere near is not marked
    const auto singular = Krawczyk(Parse("function f; variable_group x; f = x^2;"), Box({Rect(-0.5, 0.5, -0.5, 0.5)}));
    BOOST_CHECK(singular.code == SuccessCode::MatrixSolveFailure);
    BOOST_CHECK(!singular.undecided_due_to_branch_cut);
}


BOOST_AUTO_TEST_CASE(the_jacobian_the_test_uses_is_the_derivative)
{
    // A certificate is only as good as the Jacobian under it.  For every kind of function a
    // system may now hold, the Jacobian the System evaluates is compared with a central
    // difference of the System's own values, at 100 digits with a step of 1e-30: the two agree
    // to about 1e-55 when the derivative is right, and to nothing when a term is missing.
    const std::vector<std::string> functions = {
        "x^3*y^2 - x*y", "x/y", "1/(x*y)^2", "exp(x*y)", "sin(x*y)", "cos(x*y)", "tan(x*y)",
        "sqrt(x*y)", "log(x*y + 2)", "x^(3/2)*y", "(x*y)^(1/3)",
        "2^x*y", "x^y", "(x + 2)^(x*y)", "(x*y)^(x + y)", "x^(y^2)", "(2^x)^y"};
    bertini::DefaultPrecision(100);
    const real_mp h("1e-30");
    for (auto const& function : functions)
    {
        const System sys = Parse("function f1, f2; variable_group x, y; f1 = " + function + "; f2 = x + y;");
        Vec<complex_mp> point(2);
        point << complex_mp(real_mp("0.4"), real_mp("0.3")), complex_mp(real_mp("0.7"), real_mp("-0.2"));
        const Mat<complex_mp> J = sys.Jacobian(point);
        for (Eigen::Index k = 0; k < 2; ++k)
        {
            Vec<complex_mp> up = point, down = point;
            up(k) += complex_mp(h);
            down(k) -= complex_mp(h);
            const complex_mp difference = (sys.Eval(up)(0) - sys.Eval(down)(0)) / complex_mp(2 * h);
            BOOST_CHECK_MESSAGE(abs(J(0, k) - difference) < real_mp("1e-45"),
                                function << ", derivative " << k << ": the Jacobian has " << J(0, k) << " and the difference is " << difference);
        }
    }
    bertini::DefaultPrecision(working_digits);

    // the same for the inverse trigonometric functions, which the classic parser does not read
    auto x = Variable::Make("x");
    using Node = std::shared_ptr<bertini::node::Node>;
    bertini::DefaultPrecision(100);
    for (auto const& function : {asin(Node(x) * Node(x)), acos(Node(x) * Node(x)), atan(Node(x) * Node(x)), pow(Node(x), Node(x))})
    {
        System sys;
        sys.AddVariableGroup(bertini::VariableGroup{x});
        sys.AddFunction(function);
        Vec<complex_mp> point(1), up(1), down(1);
        point << complex_mp(real_mp("0.4"), real_mp("0.3"));
        up << point(0) + complex_mp(h);
        down << point(0) - complex_mp(h);
        const complex_mp difference = (sys.Eval(up)(0) - sys.Eval(down)(0)) / complex_mp(2 * h);
        BOOST_CHECK(abs(sys.Jacobian(point)(0, 0) - difference) < real_mp("1e-45"));
    }
    bertini::DefaultPrecision(working_digits);
}


BOOST_AUTO_TEST_CASE(a_power_with_a_variable_base_and_a_variable_exponent)
{
    // x^y = 4 and y = 2: the roots (2, 2) and (-2, 2).  The cut is in the base.  At (2, 2) the box
    // is clear of it and the root certifies; at (-2, 2) the base runs along the cut.
    const System sys = Parse("function f1, f2; variable_group x, y; f1 = x^y - 4; f2 = y - 2;");
    BOOST_CHECK(sys.HasBranchCutOperation());

    const auto away = Krawczyk(sys, Box({Rect(1.96875, 2.03125, -0.03125, 0.03125), Rect(1.96875, 2.03125, -0.03125, 0.03125)}));
    BOOST_CHECK(!away.undecided_due_to_branch_cut);
    BOOST_CHECK(away.verdict == KrawczykVerdict::UniqueRoot);
    BOOST_REQUIRE_EQUAL(away.image.size(), 2);
    BOOST_CHECK(Holds(away.image(0), mpq_rational(2)));
    BOOST_CHECK(Holds(away.image(1), mpq_rational(2)));

    const auto on_the_cut = Krawczyk(sys, Box({Rect(-2.03125, -1.96875, -0.03125, 0.03125), Rect(1.96875, 2.03125, -0.03125, 0.03125)}));
    BOOST_CHECK(on_the_cut.undecided_due_to_branch_cut);
    BOOST_CHECK(on_the_cut.verdict == KrawczykVerdict::Undecided);
}


BOOST_AUTO_TEST_CASE(a_box_is_undecided_due_to_the_cut_of_any_one_function_of_the_system)
{
    // Two equations; only the second has a cut, and only the second coordinate decides.
    const System sys = Parse("function f1, f2; variable_group x, y; f1 = x^2 - 3; f2 = sqrt(y) - x;");
    const complex_iv_mp around_sqrt_three = Rect(1.71875, 1.75, -0.015625, 0.015625);

    const auto clear = Krawczyk(sys, Box({around_sqrt_three, Rect(2.9375, 3.0625, -0.0625, 0.0625)}));       // y = 3
    BOOST_CHECK(!clear.undecided_due_to_branch_cut);
    BOOST_CHECK(clear.verdict == KrawczykVerdict::UniqueRoot);

    const auto on_the_cut = Krawczyk(sys, Box({around_sqrt_three, Rect(-3.0625, -2.9375, -0.0625, 0.0625)}));
    BOOST_CHECK(on_the_cut.undecided_due_to_branch_cut);
    BOOST_CHECK(on_the_cut.verdict == KrawczykVerdict::Undecided);
}


BOOST_AUTO_TEST_CASE(polynomial_systems_and_boxes_that_are_not_finite_are_never_undecided_due_to_a_branch_cut)
{
    BOOST_CHECK(!Krawczyk(SquareMinusThree(), Box({Rect(1.5, 2, -0.25, 0.25)})).undecided_due_to_branch_cut);
    BOOST_CHECK(!Krawczyk(SquareMinusThree(), Box({Rect(10, 11, -0.25, 0.25)})).undecided_due_to_branch_cut);
    BOOST_CHECK(!Krawczyk(Parse("function f; variable_group x; f = exp(x) - 2;"), Box({Rect(-1, 1, -1, 1)})).undecided_due_to_branch_cut);

    // a box that is not finite is Undecided before anything is evaluated, cut or no cut
    const System with_log = Parse("function f; variable_group x; f = log(x) - 1;");
    const complex_iv_mp everything = complex_iv_mp(1) / complex_iv_mp(real_iv_mp(real_mp(-1), real_mp(1)));
    const auto result = Krawczyk(with_log, Box({everything}));
    BOOST_CHECK(result.verdict == KrawczykVerdict::Undecided);
    BOOST_CHECK(!result.undecided_due_to_branch_cut);
}


BOOST_AUTO_TEST_CASE(the_false_certificate_the_cut_detection_prevents)
{
    // The imaginary part of the principal logarithm is at most pi, so F(x) = log(x) - i (pi + 1/1000)
    // has no zero.  Its continuation across the cut has one, at exp(i (pi + 1/1000)), just below -1.
    // Here is the Krawczyk test of a box around -1, which the cut runs through, done by hand from
    // enclosures every one of which is correct: F at the center on the principal branch, and the
    // derivative 1/x over the box.  Both conditions of Theorem 3.6 hold, and there is no root.
    const complex_iv_mp X = Rect(-1.0625, -0.9375, -0.0625, 0.0625);
    const complex_iv_mp c(C(-1));
    const complex_iv_mp Y(C(-1));                                              // 1 / F'(c) = c
    const complex_iv_mp target(real_iv_mp(0), real_iv_mp(std::string("3.1425926535897932")));
    BOOST_REQUIRE(lower(target.imag()) > upper(bertini::PiInterval()));        // above every principal logarithm

    const complex_iv_mp F_at_c = log(c) - target;                              // i pi - i (pi + 1/1000), about
    const complex_iv_mp one_minus_YJ = complex_iv_mp(1) - Y * (complex_iv_mp(1) / X);
    const complex_iv_mp K = c - Y * F_at_c + one_minus_YJ * (X - c);

    BOOST_CHECK(is_finite(K));
    BOOST_CHECK(contains(X, K));                                               // the image is in the box
    BOOST_CHECK(upper(sqrt(real_iv_mp(2)) * abs(one_minus_YJ)) < real_mp(1));  // and the norm condition holds

    // So the test looks at what the logarithm is applied to over the box, finds the cut, and stops.
    const System sys = Parse("function f; variable_group x; f = log(x) - I*3.1425926535897932;");
    const auto box = Box({X});
    for (auto const& result : {Krawczyk(sys, box), Krawczyk(sys, box, Point({C(-1)}), Matrix1(C(-1)))})
    {
        BOOST_CHECK(result.verdict == KrawczykVerdict::Undecided);
        BOOST_CHECK(result.undecided_due_to_branch_cut);
        BOOST_CHECK_EQUAL(result.image.size(), 0);
    }

    // The same equation with a right-hand side the principal logarithm does reach, i (pi - 1/1000):
    // the root is exp(i (pi - 1/1000)), just above -1.  A box around it that stays above the cut
    // certifies it; a box around it that reaches down to the cut does not.
    const System reachable = Parse("function f; variable_group x; f = log(x) - I*3.1405926535897932;");
    const auto above = Krawczyk(reachable, Box({Rect(-1.0009765625, -0.9990234375, 0.00048828125, 0.00146484375)}));
    BOOST_CHECK(!above.undecided_due_to_branch_cut);
    BOOST_CHECK(above.verdict == KrawczykVerdict::UniqueRoot);
    const auto reaching_down = Krawczyk(reachable, Box({Rect(-1.0009765625, -0.9990234375, -0.00048828125, 0.00146484375)}));
    BOOST_CHECK(reaching_down.undecided_due_to_branch_cut);
    BOOST_CHECK(reaching_down.verdict == KrawczykVerdict::Undecided);
}


BOOST_AUTO_TEST_CASE(functions_without_branch_cuts_certify)
{
    // exponential: the root log 2
    {
        const System sys = Parse("function f; variable_group x; f = exp(x) - 2;");
        BOOST_CHECK(!sys.HasBranchCutOperation());
        const auto result = Krawczyk(sys, Box({Rect(0.6875, 0.703125, -0.0078125, 0.0078125)}));
        BOOST_CHECK(result.verdict == KrawczykVerdict::UniqueRoot);
        real_iv_mp two(2);
        two.precision(200);
        BOOST_CHECK(contains(result.image(0), complex_iv_mp(log(two))));
    }
    // cosine and tangent: the roots pi/2 and pi/4
    {
        const System cosine = Parse("function f; variable_group x; f = cos(x);");
        const System tangent = Parse("function f; variable_group x; f = tan(x) - 1;");
        BOOST_CHECK(!cosine.HasBranchCutOperation());
        BOOST_CHECK(!tangent.HasBranchCutOperation());
        const auto at_half_pi = Krawczyk(cosine, Box({Rect(1.5625, 1.578125, -0.0078125, 0.0078125)}));
        const auto at_quarter_pi = Krawczyk(tangent, Box({Rect(0.78125, 0.7890625, -0.00390625, 0.00390625)}));
        BOOST_CHECK(at_half_pi.verdict == KrawczykVerdict::UniqueRoot);
        BOOST_CHECK(at_quarter_pi.verdict == KrawczykVerdict::UniqueRoot);
        BOOST_CHECK(contains(at_half_pi.image(0), Pi() / complex_iv_mp(2)));
        BOOST_CHECK(contains(at_quarter_pi.image(0), Pi() / complex_iv_mp(4)));
    }
    // a quotient and a negative integer power: the roots 1/2
    {
        const System quotient = Parse("function f; variable_group x; f = 1/x - 2;");
        const System power = Parse("function f; variable_group x; f = x^(-2) - 4;");
        BOOST_CHECK(!quotient.HasBranchCutOperation());
        BOOST_CHECK(!power.HasBranchCutOperation());
        const auto box = Box({Rect(0.4921875, 0.50390625, -0.00390625, 0.0078125)});
        BOOST_CHECK(Krawczyk(quotient, box).verdict == KrawczykVerdict::UniqueRoot);
        const auto result = Krawczyk(power, box);
        BOOST_CHECK(result.verdict == KrawczykVerdict::UniqueRoot);
        BOOST_CHECK(Holds(result.image(0), mpq_rational(1, 2)));
    }
    // polynomials
    BOOST_CHECK(!SquareMinusThree().HasBranchCutOperation());
    BOOST_CHECK(!CircleAndHyperbola().HasBranchCutOperation());
}


BOOST_AUTO_TEST_CASE(a_tangent_over_a_box_holding_its_pole_is_undecided)
{
    const System sys = Parse("function f; variable_group x; f = tan(x) - 1;");
    BOOST_CHECK(Krawczyk(sys, Box({Rect(1.5, 1.625, -0.0625, 0.0625)})).verdict == KrawczykVerdict::Undecided);
}


BOOST_AUTO_TEST_CASE(a_branch_cut_function_of_a_constant_never_blocks)
{
    // sqrt(-2) is a number, i sqrt(2), though -2 is on the square root's cut: x^2 = i sqrt(2) is
    // a polynomial equation, with a root at 2^(1/4) (1 + i) / sqrt(2) = 0.8409 (1 + i).
    {
        const System on_the_cut = Parse("function f; variable_group x; f = x^2 - sqrt(-2);");
        BOOST_CHECK(!on_the_cut.HasBranchCutOperation());
        const auto result = Krawczyk(on_the_cut, Box({Rect(0.828125, 0.859375, 0.828125, 0.859375)}));
        BOOST_CHECK(!result.undecided_due_to_branch_cut);
        BOOST_CHECK(result.verdict == KrawczykVerdict::UniqueRoot);
    }

    // sqrt(2) and log(3) are numbers; the system is a polynomial in x
    const System sys = Parse("function f; variable_group x; f = sqrt(2)*x^2 - log(3);");
    BOOST_CHECK(!sys.HasBranchCutOperation());
    // the roots are +- sqrt(log 3 / sqrt 2) = +- 0.88138...
    const auto result = Krawczyk(sys, Box({Rect(0.875, 0.890625, -0.0078125, 0.0078125)}));
    BOOST_CHECK(result.verdict == KrawczykVerdict::UniqueRoot);

    real_iv_mp two(2), three(3);
    two.precision(200);
    three.precision(200);
    BOOST_CHECK(contains(result.image(0), complex_iv_mp(sqrt(log(three) / sqrt(two)))));
}


BOOST_AUTO_TEST_CASE(a_randomized_system_has_no_branch_cut_because_only_polynomial_systems_randomize)
{
    const System over = Parse("function f0, f1, f2; variable_group x, y; "
                              "f0 = x^2 + y^2 - 5; f1 = x*y - 2; f2 = x + y - 3;");
    BOOST_CHECK(!over.HasBranchCutOperation());
    BOOST_CHECK(!over.Randomize().HasBranchCutOperation());

    // a system with a logarithm is not polynomial, and Randomize refuses it before Krawczyk could
    const System with_log = Parse("function f0, f1, f2; variable_group x, y; "
                                  "f0 = x^2 + y^2 - 5; f1 = log(x*y) - log(2); f2 = x + y - 3;");
    BOOST_CHECK(with_log.HasBranchCutOperation());
    BOOST_CHECK(Mentions(RefusalOf([&]{ with_log.Randomize(); }), "not a polynomial"));
}


BOOST_AUTO_TEST_CASE(a_pole_at_the_midpoint_is_undecided)
{
    // 1/x - 2 on a box symmetric about zero: the Jacobian at the midpoint is not a number
    const System sys = Parse("function f; variable_group x; f = 1/x - 2;");
    const auto result = Krawczyk(sys, Box({Rect(-0.5, 0.5, -0.25, 0.25)}));
    BOOST_CHECK(result.verdict == KrawczykVerdict::Undecided);
}


BOOST_AUTO_TEST_CASE(asking_about_branch_cuts_does_not_disturb_a_system_not_yet_evaluated)
{
    // the question compiles the system's program; an evaluation afterwards is the usual one
    const System sys = CircleAndHyperbola();
    BOOST_CHECK(!sys.HasBranchCutOperation());
    BOOST_CHECK(!sys.HasBranchCutOperation());
    const auto box = Box({Rect(0.9921875, 1.01171875, -0.009765625, 0.005859375),
                          Rect(1.98828125, 2.00390625, -0.00390625, 0.0078125)});
    BOOST_CHECK(Krawczyk(sys, box).verdict == KrawczykVerdict::UniqueRoot);

    System homogenized = CircleAndHyperbola();
    homogenized.Homogenize();
    homogenized.AutoPatch();
    BOOST_CHECK(!homogenized.HasBranchCutOperation());
}


// ======== refusals ========

BOOST_AUTO_TEST_CASE(a_system_that_is_not_square_is_refused)
{
    const auto tall = Parse("function f1, f2; variable_group x; f1 = x^2 - 3; f2 = x^3 - 3*x;");
    const auto wide = Parse("function f; variable_group x, y; f = x^2 + y^2 - 3;");
    const auto one = Box({Rect(1.5, 2, -0.25, 0.25)});
    const auto two = Box({Rect(1.5, 2, -0.25, 0.25), Rect(-0.25, 0.25, -0.25, 0.25)});

    BOOST_CHECK(Mentions(RefusalOf([&]{ Krawczyk(tall, one); }), "requires a SQUARE system"));
    BOOST_CHECK(Mentions(RefusalOf([&]{ Krawczyk(wide, two); }), "requires a SQUARE system"));
    BOOST_CHECK(Mentions(RefusalOf([&]{ Krawczyk(tall, one, Point({C(1.75)}), Matrix1(C(0.25))); }), "requires a SQUARE system"));
}


BOOST_AUTO_TEST_CASE(a_system_with_a_path_variable_is_refused)
{
    auto x = Variable::Make("x"), t = Variable::Make("t");
    System sys;
    sys.AddVariableGroup(bertini::VariableGroup{x});
    sys.AddPathVariable(t);
    sys.AddFunction(pow(x,2) - 3*t);
    BOOST_CHECK(Mentions(RefusalOf([&]{ Krawczyk(sys, Box({Rect(1.5, 2, -0.25, 0.25)})); }), "path variable"));
}


BOOST_AUTO_TEST_CASE(a_system_without_variables_is_refused)
{
    const System sys;
    BOOST_CHECK(Mentions(RefusalOf([&]{ Krawczyk(sys, Vec<complex_iv_mp>()); }), "no variables"));
}


BOOST_AUTO_TEST_CASE(a_homogenized_and_patched_system_certifies_in_its_homogeneous_coordinates)
{
    // x^2 - 3 h^2 = 0 with the patch c_h h + c_x x = 1: square in (h, x), with the two roots
    // x = +- sqrt(3) h, h = 1 / (c_h +- sqrt(3) c_x).  Each certifies in a box around it, and the
    // ratio x / h of what is certified is +- sqrt(3).
    System sys = SquareMinusThree();
    sys.Homogenize();
    sys.AutoPatch();
    BOOST_REQUIRE_EQUAL(sys.NumTotalFunctions(), sys.NumVariables());
    BOOST_REQUIRE_EQUAL(sys.NumVariables(), 2u);
    const auto coefficients = sys.GetPatch().Coefficients();
    const Eigen::Index x_index = sys.Variables()[0]->name() == "x" ? 0 : 1, h_index = 1 - x_index;

    std::vector<Vec<complex_iv_mp>> images;
    for (int sign : {1, -1})
    {
        const complex_mp sqrt_three = complex_mp(sign * sqrt(real_mp(3)));
        complex_mp c_h = coefficients[0](h_index), c_x = coefficients[0](x_index);
        c_h.precision(working_digits);
        c_x.precision(working_digits);
        const complex_mp h = complex_mp(1) / (c_h + sqrt_three * c_x);
        Vec<complex_iv_mp> box(2);
        box(h_index) = Around(h, real_mp("1e-10"));
        box(x_index) = Around(sqrt_three * h, real_mp("1e-10"));

        const auto result = Krawczyk(sys, box);
        BOOST_CHECK(result.code == SuccessCode::Success);
        BOOST_CHECK(result.verdict == KrawczykVerdict::UniqueRoot);
        BOOST_REQUIRE_EQUAL(result.image.size(), 2);
        const complex_iv_mp ratio = result.image(x_index) / result.image(h_index);
        BOOST_CHECK(overlaps(ratio, sign == 1 ? SqrtThree() : -SqrtThree()));
        BOOST_CHECK(rad(ratio.real()) < real_mp("1e-15"));
        images.push_back(result.image);
    }
    BOOST_CHECK(Disjoint(images[0], images[1]));

    // a box in the homogeneous coordinates that holds neither root is certified empty
    const auto elsewhere = Box({Rect(5, 5.0625, 5, 5.0625), Rect(-7.0625, -7, 3, 3.0625)});
    BOOST_CHECK(Krawczyk(sys, elsewhere).verdict == KrawczykVerdict::NoRoot);
}


BOOST_AUTO_TEST_CASE(sizes_that_do_not_match_are_refused)
{
    const System sys = CircleAndHyperbola();
    const auto box = Box({Rect(0.9375, 1.0625, -0.0625, 0.0625), Rect(1.9375, 2.0625, -0.0625, 0.0625)});
    const auto center = Point({C(1), C(2)});
    const auto Y = Matrix2(C(-0.25), C(0.5), C(0.5), C(-0.25));

    const auto short_box = Box({Rect(0.9375, 1.0625, -0.0625, 0.0625)});
    BOOST_CHECK(Mentions(RefusalOf([&]{ Krawczyk(sys, short_box); }), "the box has 1 coordinates but the system has 2 variables"));
    BOOST_CHECK(Mentions(RefusalOf([&]{ Krawczyk(sys, short_box, center, Y); }), "the box has 1 coordinates"));
    BOOST_CHECK(Mentions(RefusalOf([&]{ Krawczyk(sys, box, Point({C(1)}), Y); }), "the center has 1 coordinates but the box has 2"));
    BOOST_CHECK(Mentions(RefusalOf([&]{ Krawczyk(sys, box, center, Matrix1(C(1))); }), "the matrix Y is 1 by 1"));

    Mat<complex_mp> wide(2, 3);
    wide.setZero();
    BOOST_CHECK(Mentions(RefusalOf([&]{ Krawczyk(sys, box, center, wide); }), "the matrix Y is 2 by 3"));
}


BOOST_AUTO_TEST_CASE(a_center_outside_the_box_is_refused_and_one_on_its_edge_is_not)
{
    const System sys = SquareMinusThree();
    const auto box = Box({Rect(1.5, 2, -0.25, 0.25)});
    const auto Y = Matrix1(C(0.25));

    BOOST_CHECK(Mentions(RefusalOf([&]{ Krawczyk(sys, box, Point({C(2.5)}), Y); }), "the center is not in the box"));
    BOOST_CHECK(Mentions(RefusalOf([&]{ Krawczyk(sys, box, Point({C(1.75, 0.5)}), Y); }), "the center is not in the box"));
    BOOST_CHECK(Mentions(RefusalOf([&]{ Krawczyk(sys, box, Point({C(1.25, -0.5)}), Y); }), "the center is not in the box"));

    BOOST_CHECK(RefusalOf([&]{ Krawczyk(sys, box, Point({C(2, 0.25)}), Y); }).empty());      // a corner
    BOOST_CHECK(RefusalOf([&]{ Krawczyk(sys, box, Point({C(1.5, 0)}), Y); }).empty());       // an edge
}


// ======== the same question twice ========

BOOST_AUTO_TEST_CASE(the_same_test_twice_gives_the_same_box_bit_for_bit)
{
    const System sys = CircleAndHyperbola();
    const auto box = Box({Rect(0.9921875, 1.01171875, -0.009765625, 0.005859375),
                          Rect(1.98828125, 2.00390625, -0.00390625, 0.0078125)});
    const auto first = Krawczyk(sys, box);

    // other work on the same system in between: a point evaluation, a refinement, a test at
    // another precision and of another box
    Vec<complex_mp> start = Point({C(1.001), C(1.999)});
    bertini::algorithm::NewtonRefine(sys, start, 1e-30, 20);
    auto elsewhere = Box({Rect(2.9375, 3.0625, -0.0625, 0.0625), Rect(0.4375, 0.5625, -0.0625, 0.0625)});
    bertini::Precision(elsewhere(0), 70);
    bertini::Precision(elsewhere(1), 70);
    Krawczyk(sys, elsewhere);

    const auto second = Krawczyk(sys, box);
    BOOST_CHECK(first.verdict == second.verdict);
    BOOST_CHECK(first.contraction_bound == second.contraction_bound);
    BOOST_REQUIRE_EQUAL(first.image.size(), second.image.size());
    for (Eigen::Index k = 0; k < first.image.size(); ++k)
        BOOST_CHECK(identical(first.image(k), second.image(k)));
}


BOOST_AUTO_TEST_CASE(a_copy_of_the_system_gives_the_same_box)
{
    const System sys = CircleAndHyperbola();
    const System copy = sys;
    const auto box = Box({Rect(1.9921875, 2.01171875, -0.009765625, 0.005859375),
                          Rect(0.98828125, 1.00390625, -0.00390625, 0.0078125)});
    const auto from_original = Krawczyk(sys, box);
    const auto from_copy = Krawczyk(copy, box);
    BOOST_CHECK(from_original.verdict == KrawczykVerdict::UniqueRoot);
    BOOST_CHECK(from_copy.verdict == KrawczykVerdict::UniqueRoot);
    for (Eigen::Index k = 0; k < 2; ++k)
        BOOST_CHECK(identical(from_original.image(k), from_copy.image(k)));
}


BOOST_AUTO_TEST_SUITE_END()

} // namespace krawczyk_tests
