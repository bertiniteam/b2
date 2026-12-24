//This file is part of Bertini 2.
//
//interval_evaluation_test.cpp is free software: you can redistribute it and/or modify
//it under the terms of the GNU General Public License as published by
//the Free Software Foundation, either version 3 of the License, or
//(at your option) any later version.
//
//interval_evaluation_test.cpp is distributed in the hope that it will be useful,
//but WITHOUT ANY WARRANTY; without even the implied warranty of
//MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
//GNU General Public License for more details.
//
//You should have received a copy of the GNU General Public License
//along with interval_evaluation_test.cpp.  If not, see <http://www.gnu.org/licenses/>.
//
// Copyright(C) Bertini2 Development Team
//
// See <http://www.gnu.org/licenses/> for a copy of the license,
// as well as COPYING.  Bertini2 is provided with permitted
// additional terms in the b2/licenses/ directory.

// Evaluating a straight-line program and a System over the multiprecision interval type
// (bertiniteam/b2#412): the values and the Jacobian over a box enclose the values and the Jacobian
// at every point of the box.  For polynomials the truth is computed exactly, in Gaussian rationals
// (mpq_rational real and imaginary parts), at rational points of the box including its corners, so
// an enclosure is checked against the true value and not against another rounded computation.
// Transcendental programs have no exact oracle; they are checked against complex_mp at three
// times the working precision, at points strictly inside the box.

#include <boost/test/unit_test.hpp>

#include <boost/archive/text_iarchive.hpp>
#include <boost/archive/text_oarchive.hpp>

#include <chrono>
#include <initializer_list>
#include <sstream>
#include <stdexcept>
#include <string>
#include <thread>
#include <vector>

// interval_mp.hpp first, on purpose: a file that meets Eigen through it must still be able to
// archive a System (an_archived_randomized_system_evaluates_the_same_after_loading does).
#include "bertini2/interval_mp.hpp"
#include "bertini2/system/straight_line_program.hpp"
#include "bertini2/system/system.hpp"
#include "bertini2/system/blocks/blend_block.hpp"
#include "bertini2/system/blocks/linear_forms_block.hpp"
#include "bertini2/system/blocks/products_of_linears_block.hpp"
#include "bertini2/system/patch.hpp"
#include "bertini2/system/start/total_degree_linear_product.hpp"
#include "bertini2/io/parsing/system_parsers.hpp"

// This file's helpers and tests, in a namespace of their own so that test files can share a
// translation unit (unity batches, ADR-0106).
namespace interval_evaluation_test_tests {


namespace {

using bertini::real_iv_mp;
using bertini::complex_iv_mp;
using bertini::real_mp;
using bertini::complex_mp;
using bertini::complex_dbl;
using bertini::mpq_rational;
using bertini::System;
using bertini::VariableGroup;
using SLP = bertini::StraightLineProgram;
template <typename T> using Vec = bertini::Vec<T>;
template <typename T> using Mat = bertini::Mat<T>;

constexpr unsigned working_digits = 30;

// Each test starts at a known thread precision and leaves it as it found it.
struct KnownPrecision
{
    unsigned saved;
    KnownPrecision() : saved(bertini::DefaultPrecision()) { bertini::DefaultPrecision(working_digits); }
    ~KnownPrecision() { bertini::DefaultPrecision(saved); }
};


// ---- the exact oracle: Gaussian rationals ----

struct Qi
{
    mpq_rational re;
    mpq_rational im;
};

Qi operator+(Qi const& a, Qi const& b) { return {a.re + b.re, a.im + b.im}; }
Qi operator-(Qi const& a, Qi const& b) { return {a.re - b.re, a.im - b.im}; }
Qi operator*(Qi const& a, Qi const& b) { return {a.re * b.re - a.im * b.im, a.re * b.im + a.im * b.re}; }

Qi Q(long numerator, long denominator = 1) { return {mpq_rational(numerator, denominator), mpq_rational(0)}; }
Qi Qc(long re, long im) { return {mpq_rational(re), mpq_rational(im)}; }

// The rational a multiprecision float is, exactly.
mpq_rational Exact(real_mp const& x)
{
    mpq_rational q;
    mpfr_get_q(q.backend().data(), x.backend().data());
    return q;
}

Qi Exact(complex_mp const& z)
{
    const real_mp re = z.real();
    const real_mp im = z.imag();
    return {Exact(re), Exact(im)};
}

bool Encloses(complex_iv_mp const& box, Qi const& truth)
{
    return contains(box.real(), truth.re) && contains(box.imag(), truth.im);
}

// Whether both parts of a box are narrower than `bound`: an enclosure that is true only because
// it is enormous proves nothing, so the tests bound the width as well.
bool NarrowerThan(complex_iv_mp const& box, double bound)
{
    return rad(box.real()) < real_mp(bound) && rad(box.imag()) < real_mp(bound);
}


// ---- boxes with dyadic bounds, and rational points in them ----

// A complex box whose four bounds are doubles, so the box holds them exactly.
struct DyadicBox
{
    double re_lower, re_upper, im_lower, im_upper;

    complex_iv_mp Interval() const
    {
        return complex_iv_mp(real_iv_mp(real_mp(re_lower), real_mp(re_upper)),
                             real_iv_mp(real_mp(im_lower), real_mp(im_upper)));
    }

    // The point a fraction k_re/steps, k_im/steps of the way across, exactly.  k = 0 and
    // k = steps are the edges; the others have a denominator no float holds.
    Qi Point(int k_re, int k_im, int steps) const
    {
        const mpq_rational f_re(k_re, steps), f_im(k_im, steps);
        return {mpq_rational(re_lower) + (mpq_rational(re_upper) - mpq_rational(re_lower)) * f_re,
                mpq_rational(im_lower) + (mpq_rational(im_upper) - mpq_rational(im_lower)) * f_im};
    }

    // A point strictly inside, as a complex_mp at the thread's precision (rounded).
    complex_mp InteriorPoint(int k_re, int k_im, int steps) const
    {
        const real_mp f_re = real_mp(k_re) / real_mp(steps), f_im = real_mp(k_im) / real_mp(steps);
        return complex_mp(real_mp(re_lower) + (real_mp(re_upper) - real_mp(re_lower)) * f_re,
                          real_mp(im_lower) + (real_mp(im_upper) - real_mp(im_lower)) * f_im);
    }
};

// x near 5/4 + 3/8 i and y near -7/8 + 9/4 i, each box 1/32 across: distinct, generic, complex.
const DyadicBox x_box{1.234375, 1.265625, 0.359375, 0.390625};
const DyadicBox y_box{-0.890625, -0.859375, 2.234375, 2.265625};

// Every pair of sample points of the two boxes on a (steps+1)^2 grid each, corners included.
template <typename F>
void ForEachPointPair(int steps, F&& visit)
{
    for (int a = 0; a <= steps; ++a)
        for (int b = 0; b <= steps; ++b)
            for (int c = 0; c <= steps; ++c)
                for (int d = 0; d <= steps; ++d)
                    visit(x_box.Point(a, b, steps), y_box.Point(c, d, steps));
}

System Parse(std::string const& text)
{
    System sys;
    const bool parsed = bertini::parsing::classic::parse(text.begin(), text.end(), sys);
    BOOST_REQUIRE(parsed);
    return sys;
}


// ---- a polynomial system and its exact values ----
//
//   f1 = x^2 y - 3 y + 7/5
//   f2 = x y^3 + (2 - 5i) x - 1/3

System PolynomialSystem()
{
    return Parse("function f1, f2; variable_group x, y; "
                 "f1 = x^2*y - 3*y + 7/5; "
                 "f2 = x*y^3 + (2 - 5*I)*x - 1/3;");
}

std::vector<Qi> PolynomialValues(Qi const& x, Qi const& y)
{
    return {x * x * y - Q(3) * y + Q(7, 5),
            x * y * y * y + Qc(2, -5) * x - Q(1, 3)};
}

// Row-major: d f1/dx, d f1/dy, d f2/dx, d f2/dy.
std::vector<Qi> PolynomialJacobian(Qi const& x, Qi const& y)
{
    return {Q(2) * x * y,             x * x - Q(3),
            y * y * y + Qc(2, -5),    Q(3) * x * y * y};
}

Vec<complex_iv_mp> TheBox()
{
    Vec<complex_iv_mp> box(2);
    box << x_box.Interval(), y_box.Interval();
    return box;
}

// Check values F and Jacobian J, computed over TheBox(), against the exact polynomial ones.
void CheckPolynomialEnclosure(Vec<complex_iv_mp> const& F, Mat<complex_iv_mp> const& J)
{
    BOOST_REQUIRE_EQUAL(F.size(), 2);
    BOOST_REQUIRE_EQUAL(J.rows(), 2);
    BOOST_REQUIRE_EQUAL(J.cols(), 2);

    for (Eigen::Index i = 0; i < 2; ++i)
    {
        BOOST_CHECK(is_finite(F(i)));
        BOOST_CHECK(NarrowerThan(F(i), 2.0));
        for (Eigen::Index j = 0; j < 2; ++j)
        {
            BOOST_CHECK(is_finite(J(i, j)));
            BOOST_CHECK(NarrowerThan(J(i, j), 2.0));
        }
    }

    size_t misses = 0;
    ForEachPointPair(3, [&](Qi const& x, Qi const& y)
    {
        const auto f = PolynomialValues(x, y);
        const auto jac = PolynomialJacobian(x, y);
        for (Eigen::Index i = 0; i < 2; ++i)
        {
            if (!Encloses(F(i), f[static_cast<size_t>(i)]))
                ++misses;
            for (Eigen::Index j = 0; j < 2; ++j)
                if (!Encloses(J(i, j), jac[static_cast<size_t>(2 * i + j)]))
                    ++misses;
        }
    });
    BOOST_CHECK_EQUAL(misses, 0u);
}

} // namespace



BOOST_FIXTURE_TEST_SUITE(SLP_interval, KnownPrecision)


BOOST_AUTO_TEST_CASE(polynomial_values_and_jacobian_enclose_every_point_of_the_box)
{
    const System sys = PolynomialSystem();
    SLP slp(sys);

    slp.Eval(TheBox());
    CheckPolynomialEnclosure(slp.GetFuncVals<complex_iv_mp>(), slp.GetJacobian<complex_iv_mp>());
}


BOOST_AUTO_TEST_CASE(a_box_that_is_one_point_gives_a_narrow_enclosure_of_the_value_there)
{
    const System sys = PolynomialSystem();
    SLP slp(sys);

    // x = 5/4 + 3/8 i, y = -7/8 + 9/4 i, both held exactly
    Vec<complex_iv_mp> point(2);
    point << complex_iv_mp(complex_mp(real_mp(1.25), real_mp(0.375))),
             complex_iv_mp(complex_mp(real_mp(-0.875), real_mp(2.25)));
    const Qi x{mpq_rational(5, 4), mpq_rational(3, 8)}, y{mpq_rational(-7, 8), mpq_rational(9, 4)};

    slp.Eval(point);
    const auto F = slp.GetFuncVals<complex_iv_mp>();
    const auto J = slp.GetJacobian<complex_iv_mp>();

    const auto f = PolynomialValues(x, y);
    const auto jac = PolynomialJacobian(x, y);
    for (Eigen::Index i = 0; i < 2; ++i)
    {
        BOOST_CHECK(Encloses(F(i), f[static_cast<size_t>(i)]));
        BOOST_CHECK(NarrowerThan(F(i), 1e-25));
        for (Eigen::Index j = 0; j < 2; ++j)
        {
            BOOST_CHECK(Encloses(J(i, j), jac[static_cast<size_t>(2 * i + j)]));
            BOOST_CHECK(NarrowerThan(J(i, j), 1e-25));
        }
    }
}


BOOST_AUTO_TEST_CASE(integer_constants_are_exact)
{
    // 3 x y - 2 x at dyadic points is a dyadic number of few bits: with exact integer constants
    // every operation is exact, so the enclosure is the single true point.
    const System sys = Parse("function f; variable_group x, y; f = 3*x*y - 2*x;");
    SLP slp(sys);

    Vec<complex_iv_mp> point(2);
    point << complex_iv_mp(complex_mp(real_mp(1.25), real_mp(0.375))),
             complex_iv_mp(complex_mp(real_mp(-0.875), real_mp(2.25)));
    const Qi x{mpq_rational(5, 4), mpq_rational(3, 8)}, y{mpq_rational(-7, 8), mpq_rational(9, 4)};

    slp.Eval(point);
    const auto F = slp.GetFuncVals<complex_iv_mp>();

    BOOST_CHECK(is_exact(F(0)));
    BOOST_CHECK(Encloses(F(0), Q(3) * x * y - Q(2) * x));
}


BOOST_AUTO_TEST_CASE(a_rational_constant_is_enclosed_not_rounded)
{
    // x + 2/3 at x = 5/4 is 23/12, which no float holds: the enclosure contains it and has width
    const System sys = Parse("function f; variable_group x; f = x + 2/3;");
    SLP slp(sys);

    Vec<complex_iv_mp> point(1);
    point << complex_iv_mp(real_mp(1.25));

    slp.Eval(point);
    const auto F = slp.GetFuncVals<complex_iv_mp>();

    BOOST_CHECK(Encloses(F(0), Q(23, 12)));
    BOOST_CHECK(!is_exact(F(0)));
    BOOST_CHECK(NarrowerThan(F(0), 1e-25));
}


BOOST_AUTO_TEST_CASE(pi_is_enclosed)
{
    const System sys = Parse("function f; variable_group x; f = pi*x;");
    SLP slp(sys);

    Vec<complex_iv_mp> point(1);
    point << complex_iv_mp(3);

    slp.Eval(point);
    const auto F = slp.GetFuncVals<complex_iv_mp>();

    // two enclosures of 3 pi must share a point; the second is independent and much narrower
    const complex_iv_mp three_pi(bertini::PiInterval(3 * working_digits) * 3);
    BOOST_CHECK(overlaps(F(0), three_pi));
    BOOST_CHECK(!is_exact(F(0)));
    BOOST_CHECK(NarrowerThan(F(0), 1e-25));
}


BOOST_AUTO_TEST_CASE(a_float_literal_is_the_point_it_is_stored_as_not_rounded_to_the_working_precision)
{
    // A float constant c authored at 60 digits is a float of about 200 bits.  (The classic parser
    // makes a decimal like 0.1 a rational, so the constant is built as a node here.)  The program
    // is c x, and at x = 2 its value is 2 c exactly.  At 30 digits the interval evaluation must
    // still enclose 2 c: it holds c exactly and rounds only the product, outward.  Had c been
    // rounded to 30 digits first, the product would be a single point, and not that one.
    // (x = 2 on purpose: doubling is the one multiplication that rounds nothing, so the two
    // behaviours cannot agree.)
    using bertini::node::Variable;
    bertini::DefaultPrecision(2 * working_digits);
    const complex_mp c(real_mp("0.3"), real_mp("-1.7"));
    BOOST_REQUIRE_EQUAL(bertini::Precision(c), 2 * working_digits);

    auto x = Variable::Make("x");
    System sys;
    sys.AddVariableGroup(VariableGroup{x});
    sys.AddFunction(bertini::node::Complex::Make(c) * x);
    SLP slp(sys);

    bertini::DefaultPrecision(working_digits);
    Vec<complex_iv_mp> two(1);
    two << complex_iv_mp(2);
    BOOST_REQUIRE_EQUAL(Precision(two(0)), working_digits);

    slp.Eval(two);
    const auto F = slp.GetFuncVals<complex_iv_mp>();

    BOOST_CHECK(Encloses(F(0), Q(2) * Exact(c)));
    BOOST_CHECK(!is_exact(F(0)));
    BOOST_CHECK(NarrowerThan(F(0), 1e-25));
}


BOOST_AUTO_TEST_CASE(transcendental_values_and_jacobian_enclose_points_inside_the_box)
{
    // every operation the tape has beyond the field operations, away from the branch cuts
    const System sys = Parse("function f1, f2; variable_group x, y; "
                             "f1 = exp(x)*sin(y) + sqrt(x + 5); "
                             "f2 = log(y + 4)*cos(x) - tan(x/3);");
    SLP slp(sys);
    BOOST_CHECK(slp.Program()->HasTranscendentalOperation());

    slp.Eval(TheBox());
    const Vec<complex_iv_mp> F = slp.GetFuncVals<complex_iv_mp>();
    const Mat<complex_iv_mp> J = slp.GetJacobian<complex_iv_mp>();

    for (Eigen::Index i = 0; i < 2; ++i)
    {
        BOOST_CHECK(is_finite(F(i)));
        BOOST_CHECK(NarrowerThan(F(i), 2.0));
        for (Eigen::Index j = 0; j < 2; ++j)
        {
            BOOST_CHECK(is_finite(J(i, j)));
            BOOST_CHECK(NarrowerThan(J(i, j), 2.0));
        }
    }

    // the truth to 90 digits, at points strictly inside (a rounded value on the boundary of the
    // image could fall a hair outside a correct enclosure)
    bertini::DefaultPrecision(3 * working_digits);
    SLP reference(sys);
    size_t misses = 0;
    const int steps = 5;
    for (int a = 1; a < steps; ++a)
        for (int b = 1; b < steps; ++b)
        {
            Vec<complex_mp> point(2);
            point << x_box.InteriorPoint(a, b, steps), y_box.InteriorPoint(steps - a, b, steps);
            reference.Eval(point);
            const Vec<complex_mp> f = reference.GetFuncVals<complex_mp>();
            const Mat<complex_mp> jac = reference.GetJacobian<complex_mp>();
            for (Eigen::Index i = 0; i < 2; ++i)
            {
                if (!contains(F(i), f(i)))
                    ++misses;
                for (Eigen::Index j = 0; j < 2; ++j)
                    if (!contains(J(i, j), jac(i, j)))
                        ++misses;
            }
        }
    BOOST_CHECK_EQUAL(misses, 0u);
}


BOOST_AUTO_TEST_CASE(a_polynomial_program_has_no_transcendental_operation)
{
    const System sys = PolynomialSystem();
    SLP slp(sys);
    BOOST_CHECK(!slp.Program()->HasTranscendentalOperation());
}


BOOST_AUTO_TEST_CASE(a_quotient_by_a_box_containing_zero_is_not_finite)
{
    const System sys = Parse("function f; variable_group x; f = 3/x;");
    SLP slp(sys);

    Vec<complex_iv_mp> around_zero(1);
    around_zero << DyadicBox{-0.125, 0.25, -0.375, 0.0625}.Interval();

    slp.Eval(around_zero);
    BOOST_CHECK(!is_finite(slp.GetFuncVals<complex_iv_mp>()(0)));
}


// ---- the constants are per number type and per precision ----
//
// The program x (pi + 2/3) has a frozen prologue (the sum of two constants), which an evaluation
// skips when the constants in memory are valid for its number type at its precision.

namespace {

System ConstantPrologueSystem() { return Parse("function f; variable_group x; f = x*(pi + 2/3);"); }

// An enclosure of 2 (pi + 2/3) at three times the working precision, computed without the SLP.
complex_iv_mp TwicePiPlusTwoThirds()
{
    const unsigned digits = 3 * working_digits;
    return complex_iv_mp((bertini::PiInterval(digits) + real_iv_mp(mpq_rational(2, 3), digits)) * 2);
}

} // namespace


BOOST_AUTO_TEST_CASE(a_precision_change_refreshes_the_interval_constants)
{
    const System sys = ConstantPrologueSystem();
    SLP slp(sys);

    Vec<complex_iv_mp> two(1);
    two << complex_iv_mp(2);
    slp.Eval(two);
    const complex_iv_mp at_30 = slp.GetFuncVals<complex_iv_mp>()(0);
    BOOST_CHECK(overlaps(at_30, TwicePiPlusTwoThirds()));
    BOOST_CHECK(NarrowerThan(at_30, 1e-25));

    bertini::DefaultPrecision(2 * working_digits);
    Vec<complex_iv_mp> two_at_60(1);
    two_at_60 << complex_iv_mp(2);
    BOOST_REQUIRE_EQUAL(Precision(two_at_60(0)), 2 * working_digits);

    slp.Eval(two_at_60);
    const complex_iv_mp at_60 = slp.GetFuncVals<complex_iv_mp>()(0);

    // constants left over from 30 digits would leave the result 1e-30 wide
    BOOST_CHECK(overlaps(at_60, TwicePiPlusTwoThirds()));
    BOOST_CHECK(NarrowerThan(at_60, 1e-55));
    BOOST_CHECK_EQUAL(Precision(at_60), 2 * working_digits);
}


BOOST_AUTO_TEST_CASE(a_multiprecision_evaluation_does_not_mark_the_interval_constants_valid)
{
    // Multiprecision first, then intervals, same precision, same memory.  With one "constants are
    // valid" flag for both, the interval evaluation would skip its prologue and read constants
    // nobody computed.
    const System sys = ConstantPrologueSystem();
    SLP slp(sys);

    Vec<complex_mp> two_mp(1);
    two_mp << complex_mp(2);
    slp.Eval(two_mp);
    const complex_mp value_mp = slp.GetFuncVals<complex_mp>()(0);

    Vec<complex_iv_mp> two(1);
    two << complex_iv_mp(2);
    slp.Eval(two);
    const complex_iv_mp enclosure = slp.GetFuncVals<complex_iv_mp>()(0);

    BOOST_CHECK(overlaps(enclosure, TwicePiPlusTwoThirds()));
    BOOST_CHECK(NarrowerThan(enclosure, 1e-25));
    BOOST_CHECK(abs(value_mp - mid(enclosure)) < real_mp("1e-25"));
}


BOOST_AUTO_TEST_CASE(an_interval_evaluation_does_not_mark_the_multiprecision_constants_valid)
{
    // The reverse order.  The multiprecision evaluation after an interval one must give exactly
    // what it gives on a memory no interval evaluation has touched.
    const System sys = ConstantPrologueSystem();

    Vec<complex_mp> three_mp(1);
    three_mp << complex_mp(3);
    Vec<complex_iv_mp> two(1);
    two << complex_iv_mp(2);

    SLP untouched(sys);
    untouched.Eval(three_mp);
    const complex_mp expected = untouched.GetFuncVals<complex_mp>()(0);

    SLP slp(sys);
    slp.Eval(two);
    slp.Eval(three_mp);
    const complex_mp after_intervals = slp.GetFuncVals<complex_mp>()(0);

    BOOST_CHECK(after_intervals == expected);
}


BOOST_AUTO_TEST_CASE(point_and_interval_evaluations_interleave_on_one_memory)
{
    const System sys = PolynomialSystem();
    SLP slp(sys);

    Vec<complex_dbl> point_dbl(2);
    point_dbl << complex_dbl(1.25, 0.375), complex_dbl(-0.875, 2.25);
    Vec<complex_mp> point_mp(2);
    point_mp << complex_mp(real_mp(1.25), real_mp(0.375)), complex_mp(real_mp(-0.875), real_mp(2.25));

    slp.Eval(TheBox());
    const Vec<complex_iv_mp> first = slp.GetFuncVals<complex_iv_mp>();

    slp.Eval(point_dbl);
    const Vec<complex_dbl> value_dbl = slp.GetFuncVals<complex_dbl>();
    slp.Eval(point_mp);
    const Vec<complex_mp> value_mp = slp.GetFuncVals<complex_mp>();

    slp.Eval(TheBox());
    const Vec<complex_iv_mp> second = slp.GetFuncVals<complex_iv_mp>();

    for (Eigen::Index i = 0; i < 2; ++i)
    {
        BOOST_CHECK(identical(first(i), second(i)));
        // the point (5/4 + 3/8 i, -7/8 + 9/4 i) is in the box
        BOOST_CHECK(contains(first(i), value_mp(i)));
        BOOST_CHECK(std::abs(value_dbl(i) - complex_dbl(value_mp(i))) < 1e-12);
    }
}


// Each number family has its own registers and its own record of whether its outputs are those
// of the inputs now set, so one box costs one evaluation however many outputs are asked for.

BOOST_AUTO_TEST_CASE(a_box_already_evaluated_is_not_evaluated_again)
{
    const System sys = PolynomialSystem();
    SLP slp(sys);

    slp.Eval(TheBox());
    const auto after_first = slp.NumEvaluations();
    const Vec<complex_iv_mp> first = slp.GetFuncVals<complex_iv_mp>();
    const Mat<complex_iv_mp> first_jacobian = slp.GetJacobian<complex_iv_mp>();
    BOOST_CHECK_EQUAL(slp.NumEvaluations(), after_first);

    slp.Eval(TheBox());                                       // the same boxes again
    BOOST_CHECK_EQUAL(slp.NumEvaluations(), after_first);
    CheckPolynomialEnclosure(slp.GetFuncVals<complex_iv_mp>(), slp.GetJacobian<complex_iv_mp>());
    BOOST_CHECK_EQUAL(slp.NumEvaluations(), after_first);
}


BOOST_AUTO_TEST_CASE(a_box_that_differs_in_one_radius_only_is_evaluated)
{
    const System sys = PolynomialSystem();
    SLP slp(sys);

    slp.Eval(TheBox());
    const auto after_first = slp.NumEvaluations();
    const Vec<complex_iv_mp> first = slp.GetFuncVals<complex_iv_mp>();

    // the same midpoints; y's imaginary part is half as wide
    Vec<complex_iv_mp> narrower = TheBox();
    narrower(1) = DyadicBox{-0.890625, -0.859375, 2.2421875, 2.2578125}.Interval();
    BOOST_REQUIRE(contains(TheBox()(1), narrower(1)));
    BOOST_REQUIRE(!identical(TheBox()(1), narrower(1)));

    slp.Eval(narrower);
    BOOST_CHECK_EQUAL(slp.NumEvaluations(), after_first + 1);
    const Vec<complex_iv_mp> second = slp.GetFuncVals<complex_iv_mp>();
    for (Eigen::Index i = 0; i < 2; ++i)
    {
        BOOST_CHECK(!identical(first(i), second(i)));
        BOOST_CHECK(overlaps(first(i), second(i)));           // both hold the values over the narrower box
    }

    slp.Eval(TheBox());                                       // and back
    BOOST_CHECK_EQUAL(slp.NumEvaluations(), after_first + 2);
    for (Eigen::Index i = 0; i < 2; ++i)
        BOOST_CHECK(identical(first(i), slp.GetFuncVals<complex_iv_mp>()(i)));
}


BOOST_AUTO_TEST_CASE(the_same_box_at_another_precision_is_evaluated)
{
    const System sys = PolynomialSystem();
    SLP slp(sys);

    slp.Eval(TheBox());
    const auto after_first = slp.NumEvaluations();

    Vec<complex_iv_mp> retagged = TheBox();
    for (Eigen::Index i = 0; i < 2; ++i)
        retagged(i).precision(2 * working_digits);
    BOOST_REQUIRE(identical(retagged(0), TheBox()(0)));       // the same boxes, another precision

    slp.Eval(retagged);
    BOOST_CHECK_EQUAL(slp.NumEvaluations(), after_first + 1);
    BOOST_CHECK_EQUAL(slp.GetFuncVals<complex_iv_mp>()(0).precision(), 2 * working_digits);
    CheckPolynomialEnclosure(slp.GetFuncVals<complex_iv_mp>(), slp.GetJacobian<complex_iv_mp>());
}


BOOST_AUTO_TEST_CASE(evaluations_at_points_leave_the_enclosures_over_the_box_current)
{
    const System sys = PolynomialSystem();
    SLP slp(sys);

    Vec<complex_dbl> point_dbl(2);
    point_dbl << complex_dbl(1.25, 0.375), complex_dbl(-0.875, 2.25);
    Vec<complex_mp> point_mp(2);
    point_mp << complex_mp(real_mp(1.25), real_mp(0.375)), complex_mp(real_mp(-0.875), real_mp(2.25));

    slp.Eval(TheBox());
    const Vec<complex_iv_mp> first = slp.GetFuncVals<complex_iv_mp>();
    const auto after_box = slp.NumEvaluations();

    slp.Eval(point_dbl);
    slp.Eval(point_mp);                                       // at the precision the box was evaluated at
    BOOST_CHECK_EQUAL(slp.NumEvaluations(), after_box + 2);

    const Vec<complex_iv_mp> second = slp.GetFuncVals<complex_iv_mp>();
    BOOST_CHECK_EQUAL(slp.NumEvaluations(), after_box + 2);   // read, not computed again
    for (Eigen::Index i = 0; i < 2; ++i)
        BOOST_CHECK(identical(first(i), second(i)));

    // and the box evaluation left the point outputs current in their own registers
    slp.Eval(TheBox());
    const Vec<complex_mp> value_mp = slp.GetFuncVals<complex_mp>();
    const Vec<complex_dbl> value_dbl = slp.GetFuncVals<complex_dbl>();
    BOOST_CHECK_EQUAL(slp.NumEvaluations(), after_box + 2);
    for (Eigen::Index i = 0; i < 2; ++i)
    {
        BOOST_CHECK(contains(first(i), value_mp(i)));
        BOOST_CHECK(std::abs(value_dbl(i) - complex_dbl(value_mp(i))) < 1e-12);
    }
}


BOOST_AUTO_TEST_CASE(a_point_at_another_precision_makes_the_box_be_evaluated_again)
{
    const System sys = PolynomialSystem();
    SLP slp(sys);

    slp.Eval(TheBox());
    const Vec<complex_iv_mp> first = slp.GetFuncVals<complex_iv_mp>();
    const auto after_box = slp.NumEvaluations();

    // a point at twice the digits moves the memory's precision; the enclosures in memory were
    // computed at the old one
    bertini::DefaultPrecision(2 * working_digits);
    Vec<complex_mp> point_mp(2);
    point_mp << complex_mp(real_mp(1.25), real_mp(0.375)), complex_mp(real_mp(-0.875), real_mp(2.25));
    slp.Eval(point_mp);
    bertini::DefaultPrecision(working_digits);
    BOOST_CHECK_EQUAL(slp.NumEvaluations(), after_box + 1);

    slp.Eval(TheBox());
    BOOST_CHECK_EQUAL(slp.NumEvaluations(), after_box + 2);
    for (Eigen::Index i = 0; i < 2; ++i)
        BOOST_CHECK(identical(first(i), slp.GetFuncVals<complex_iv_mp>()(i)));
}


BOOST_AUTO_TEST_CASE(a_loaded_program_evaluates_over_intervals)
{
    // the interval registers are not archived; a loaded memory sizes them and the first interval
    // evaluation fills their constants
    const System sys = PolynomialSystem();
    SLP slp(sys);
    slp.Eval(TheBox());

    std::stringstream archive;
    {
        boost::archive::text_oarchive out(archive);
        out << slp;
    }
    SLP loaded;
    {
        boost::archive::text_iarchive in(archive);
        in >> loaded;
    }

    loaded.Eval(TheBox());
    CheckPolynomialEnclosure(loaded.GetFuncVals<complex_iv_mp>(), loaded.GetJacobian<complex_iv_mp>());
}


BOOST_AUTO_TEST_CASE(timing_against_complex_mp)
{
    // Reported, not asserted: what an interval evaluation costs beside a multiprecision one.
    const System sys = PolynomialSystem();
    SLP slp(sys);

    Vec<complex_mp> point(2);
    point << complex_mp(real_mp(1.25), real_mp(0.375)), complex_mp(real_mp(-0.875), real_mp(2.25));
    const Vec<complex_iv_mp> box = TheBox();

    const int repetitions = 2000;
    using Clock = std::chrono::steady_clock;

    const auto mp_start = Clock::now();
    for (int k = 0; k < repetitions; ++k)
        slp.Eval(point);
    const auto mp_end = Clock::now();
    for (int k = 0; k < repetitions; ++k)
        slp.Eval(box);
    const auto iv_end = Clock::now();

    const double mp_ns = std::chrono::duration<double, std::nano>(mp_end - mp_start).count() / repetitions;
    const double iv_ns = std::chrono::duration<double, std::nano>(iv_end - mp_end).count() / repetitions;
    BOOST_TEST_MESSAGE("SLP evaluation of a 2x2 polynomial system with its Jacobian at " << working_digits
        << " digits: complex_mp " << mp_ns << " ns, complex_iv_mp " << iv_ns << " ns, ratio " << iv_ns / mp_ns);
    BOOST_CHECK(iv_ns > 0);
}


BOOST_AUTO_TEST_SUITE_END()




BOOST_FIXTURE_TEST_SUITE(system_interval_evaluation, KnownPrecision)


BOOST_AUTO_TEST_CASE(a_polynomial_system_encloses_values_and_jacobian)
{
    const System sys = PolynomialSystem();
    const Vec<complex_iv_mp> box = TheBox();

    const Vec<complex_iv_mp> F = sys.Eval(box);
    const Mat<complex_iv_mp> J = sys.Jacobian(box);
    CheckPolynomialEnclosure(F, J);
}


BOOST_AUTO_TEST_CASE(in_place_forms_enclose_too)
{
    const System sys = PolynomialSystem();
    const Vec<complex_iv_mp> box = TheBox();

    Vec<complex_iv_mp> F(2);
    Mat<complex_iv_mp> J(2, 2);
    sys.EvalInPlace(F, box);
    sys.JacobianInPlace(J, box);
    CheckPolynomialEnclosure(F, J);
}


BOOST_AUTO_TEST_CASE(a_system_evaluates_at_the_precision_of_the_box)
{
    const System sys = PolynomialSystem();

    const Vec<complex_iv_mp> at_30 = sys.Eval(TheBox());
    BOOST_CHECK_EQUAL(Precision(at_30(0)), working_digits);

    bertini::DefaultPrecision(2 * working_digits);
    const Vec<complex_iv_mp> box_at_60 = TheBox();
    BOOST_REQUIRE_EQUAL(Precision(box_at_60(0)), 2 * working_digits);

    const Vec<complex_iv_mp> F = sys.Eval(box_at_60);
    const Mat<complex_iv_mp> J = sys.Jacobian(box_at_60);
    BOOST_CHECK_EQUAL(Precision(F(0)), 2 * working_digits);
    BOOST_CHECK_EQUAL(Precision(J(0, 0)), 2 * working_digits);
    CheckPolynomialEnclosure(F, J);
}


BOOST_AUTO_TEST_CASE(a_homotopy_encloses_values_jacobian_and_time_derivative)
{
    //   h = x^2 t + (3 - t) y,   dh/dx = 2 x t,   dh/dy = 3 - t,   dh/dt = x^2 - y
    using bertini::node::Variable;
    using bertini::node::Integer;
    auto x = Variable::Make("x"), y = Variable::Make("y"), t = Variable::Make("t");
    System sys;
    sys.AddVariableGroup(VariableGroup{x, y});
    sys.AddPathVariable(t);
    sys.AddFunction(x * x * t + (Integer::Make(3) - t) * y);

    const DyadicBox t_box{0.59375, 0.625, -0.15625, -0.125};
    const Vec<complex_iv_mp> box = TheBox();
    const complex_iv_mp time = t_box.Interval();

    const Vec<complex_iv_mp> H = sys.Eval(box, time);
    const Mat<complex_iv_mp> J = sys.Jacobian(box, time);
    const Vec<complex_iv_mp> dH_dt = sys.TimeDerivative(box, time);

    BOOST_REQUIRE_EQUAL(H.size(), 1);
    BOOST_CHECK(NarrowerThan(H(0), 2.0));
    BOOST_CHECK(NarrowerThan(J(0, 0), 2.0));
    BOOST_CHECK(NarrowerThan(J(0, 1), 2.0));
    BOOST_CHECK(NarrowerThan(dH_dt(0), 2.0));

    size_t misses = 0;
    const int steps = 2;
    ForEachPointPair(steps, [&](Qi const& xq, Qi const& yq)
    {
        for (int a = 0; a <= steps; ++a)
            for (int b = 0; b <= steps; ++b)
            {
                const Qi tq = t_box.Point(a, b, steps);
                if (!Encloses(H(0), xq * xq * tq + (Q(3) - tq) * yq)) ++misses;
                if (!Encloses(J(0, 0), Q(2) * xq * tq)) ++misses;
                if (!Encloses(J(0, 1), Q(3) - tq)) ++misses;
                if (!Encloses(dH_dt(0), xq * xq - yq)) ++misses;
            }
    });
    BOOST_CHECK_EQUAL(misses, 0u);
}


BOOST_AUTO_TEST_CASE(a_homogenized_system_without_a_patch_encloses)
{
    // homogenized, the functions are still polynomials; with the homogenizing variable held at
    // the point 1 they are the original ones
    System sys = PolynomialSystem();
    sys.Homogenize();
    BOOST_REQUIRE_EQUAL(sys.NumVariables(), 3u);

    Vec<complex_iv_mp> box(3);
    Eigen::Index x_column = -1, y_column = -1;
    const auto variables = sys.Variables();
    for (Eigen::Index k = 0; k < 3; ++k)
    {
        const std::string name = variables[static_cast<size_t>(k)]->name();
        if (name == "x")      { box(k) = x_box.Interval(); x_column = k; }
        else if (name == "y") { box(k) = y_box.Interval(); y_column = k; }
        else                  { box(k) = complex_iv_mp(1); }
    }
    BOOST_REQUIRE(x_column >= 0);
    BOOST_REQUIRE(y_column >= 0);

    const Vec<complex_iv_mp> F = sys.Eval(box);
    const Mat<complex_iv_mp> J_all = sys.Jacobian(box);
    BOOST_REQUIRE_EQUAL(J_all.cols(), 3);

    Mat<complex_iv_mp> J(2, 2);
    J.col(0) = J_all.col(x_column);
    J.col(1) = J_all.col(y_column);
    CheckPolynomialEnclosure(F, J);
}


// ---- randomization ----

namespace {

//   f0 = x^2 + y^2 - 6,   f1 = 3 x - 2 y,   f2 = 2 x y - 5      (three functions, two variables)
System OverdeterminedSystem()
{
    return Parse("function f0, f1, f2; variable_group x, y; "
                 "f0 = x^2 + y^2 - 6; f1 = 3*x - 2*y; f2 = 2*x*y - 5;");
}

std::vector<Qi> OverdeterminedValues(Qi const& x, Qi const& y)
{
    return {x * x + y * y - Q(6), Q(3) * x - Q(2) * y, Q(2) * x * y - Q(5)};
}

// Row-major 3 x 2.
std::vector<Qi> OverdeterminedJacobian(Qi const& x, Qi const& y)
{
    return {Q(2) * x, Q(2) * y,
            Q(3),     Q(-2),
            Q(2) * y, Q(2) * x};
}

} // namespace


BOOST_AUTO_TEST_CASE(a_randomized_system_encloses_R_times_the_values_and_R_times_the_jacobian)
{
    const System over = OverdeterminedSystem();

    // a dense R with distinct complex entries, none a float can hold short
    Mat<complex_mp> R(2, 3);
    R << complex_mp(real_mp("0.3"), real_mp("-1.7")), complex_mp(real_mp("2.1"), real_mp("0.9")),  complex_mp(real_mp("-0.6"), real_mp("1.3")),
         complex_mp(real_mp("1.9"), real_mp("0.2")),  complex_mp(real_mp("-0.4"), real_mp("-2.3")), complex_mp(real_mp("0.7"), real_mp("1.1"));
    const System randomized = over.Randomize(R);
    BOOST_REQUIRE_EQUAL(randomized.NumNaturalFunctions(), 2u);

    const Vec<complex_iv_mp> box = TheBox();
    const Vec<complex_iv_mp> G = randomized.Eval(box);
    const Mat<complex_iv_mp> DG = randomized.Jacobian(box);
    BOOST_REQUIRE_EQUAL(G.size(), 2);
    BOOST_REQUIRE_EQUAL(DG.rows(), 2);
    BOOST_REQUIRE_EQUAL(DG.cols(), 2);

    for (Eigen::Index i = 0; i < 2; ++i)
    {
        BOOST_CHECK(NarrowerThan(G(i), 4.0));
        for (Eigen::Index j = 0; j < 2; ++j)
            BOOST_CHECK(NarrowerThan(DG(i, j), 4.0));
    }

    // the truth: the matrix as it is stored, exactly, times the exact values
    size_t misses = 0;
    ForEachPointPair(3, [&](Qi const& x, Qi const& y)
    {
        const auto f = OverdeterminedValues(x, y);
        const auto df = OverdeterminedJacobian(x, y);
        for (Eigen::Index i = 0; i < 2; ++i)
        {
            Qi g = Q(0);
            Qi dg_dx = Q(0), dg_dy = Q(0);
            for (Eigen::Index j = 0; j < 3; ++j)
            {
                const Qi r = Exact(R(i, j));
                g = g + r * f[static_cast<size_t>(j)];
                dg_dx = dg_dx + r * df[static_cast<size_t>(2 * j)];
                dg_dy = dg_dy + r * df[static_cast<size_t>(2 * j + 1)];
            }
            if (!Encloses(G(i), g)) ++misses;
            if (!Encloses(DG(i, 0), dg_dx)) ++misses;
            if (!Encloses(DG(i, 1), dg_dy)) ++misses;
        }
    });
    BOOST_CHECK_EQUAL(misses, 0u);
}


BOOST_AUTO_TEST_CASE(the_interval_randomization_matrix_is_the_stored_one_not_a_rounded_copy)
{
    // R authored at 60 digits: its entries c, d are floats of about 200 bits.  With
    // R = [c 0 0; 0 d 0] the randomized functions are c f0 and d f1, and f0 = x, f1 = y at
    // x = 2, y = 4 make the true values 2 c and 4 d exactly.  At 30 digits the enclosure must
    // contain them: the block multiplies by c and d as stored and rounds the product outward.
    // A copy of R rounded to 30 digits would give the single points 2 round(c) and 4 round(d),
    // which are not those values.  (Powers of two on purpose, as for the float literal above.)
    const System over = Parse("function f0, f1, f2; variable_group x, y; f0 = x; f1 = y; f2 = x*y;");

    bertini::DefaultPrecision(2 * working_digits);
    Mat<complex_mp> R(2, 3);
    R << complex_mp(real_mp("0.3"), real_mp("-1.7")), complex_mp(0), complex_mp(0),
         complex_mp(0), complex_mp(real_mp("-0.4"), real_mp("2.3")), complex_mp(0);
    const System randomized = over.Randomize(R);
    const Qi c = Exact(R(0, 0)), d = Exact(R(1, 1));

    bertini::DefaultPrecision(working_digits);
    Vec<complex_iv_mp> point(2);
    point << complex_iv_mp(2), complex_iv_mp(4);
    BOOST_REQUIRE_EQUAL(Precision(point(0)), working_digits);

    const Vec<complex_iv_mp> G = randomized.Eval(point);
    BOOST_CHECK(Encloses(G(0), Q(2) * c));
    BOOST_CHECK(Encloses(G(1), Q(4) * d));
    BOOST_CHECK(!is_exact(G(0)));
    BOOST_CHECK(!is_exact(G(1)));
    BOOST_CHECK(NarrowerThan(G(0), 1e-25));
    BOOST_CHECK(NarrowerThan(G(1), 1e-25));

    // the Jacobian is R itself here (d f0/dx = 1, d f1/dy = 1): its entries are exact points
    const Mat<complex_iv_mp> DG = randomized.Jacobian(point);
    BOOST_CHECK(Encloses(DG(0, 0), c));
    BOOST_CHECK(Encloses(DG(1, 1), d));
}


// ---- what does not evaluate over intervals yet says so ----

namespace {

// The message of the std::runtime_error that evaluating `sys` over a box throws, or "" if none.
template <typename Evaluate>
std::string RefusalOf(Evaluate&& evaluate)
{
    try { evaluate(); }
    catch (std::runtime_error const& e) { return e.what(); }
    return "";
}

} // namespace


// ---- the patch and the structured blocks (#567) ----

namespace patch_and_blocks {

// A third box, for a homogenizing variable: near 3/4 - i/2.
const DyadicBox h_box{0.75, 0.78125, -0.5, -0.46875};

// The points of a DyadicBox on a (steps+1)^2 grid, corners included.
std::vector<Qi> GridOf(DyadicBox const& box, int steps)
{
    std::vector<Qi> points;
    for (int a = 0; a <= steps; ++a)
        for (int b = 0; b <= steps; ++b)
            points.push_back(box.Point(a, b, steps));
    return points;
}

// The homogenized, patched polynomial system, and the same system before the patch.
struct PatchedPair
{
    System unpatched;
    System patched;
};

PatchedPair MakePatchedPair()
{
    PatchedPair pair;
    pair.unpatched = PolynomialSystem();
    pair.unpatched.Homogenize();
    pair.patched = pair.unpatched;
    pair.patched.AutoPatch();
    return pair;
}

Vec<complex_iv_mp> ThreeBoxes()
{
    Vec<complex_iv_mp> box(3);
    box << h_box.Interval(), x_box.Interval(), y_box.Interval();
    return box;
}

const DyadicBox three_boxes[3] = {h_box, x_box, y_box};

} // namespace patch_and_blocks


BOOST_AUTO_TEST_CASE(a_patched_system_encloses_its_patch_and_leaves_the_other_rows_as_they_were)
{
    using namespace patch_and_blocks;
    const PatchedPair pair = MakePatchedPair();
    BOOST_REQUIRE_EQUAL(pair.patched.NumVariables(), 3u);
    BOOST_REQUIRE_EQUAL(pair.patched.NumTotalFunctions(), 3u);
    const Vec<complex_iv_mp> box = ThreeBoxes();

    const Vec<complex_iv_mp> F = pair.patched.Eval(box);
    const Mat<complex_iv_mp> J = pair.patched.Jacobian(box);
    const Vec<complex_iv_mp> F_unpatched = pair.unpatched.Eval(box);
    const Mat<complex_iv_mp> J_unpatched = pair.unpatched.Jacobian(box);
    BOOST_REQUIRE_EQUAL(F.size(), 3);
    BOOST_REQUIRE_EQUAL(J.rows(), 3);
    BOOST_REQUIRE_EQUAL(J.cols(), 3);

    // the rows of the functions are the rows of the system without its patch
    for (Eigen::Index i = 0; i < 2; ++i)
    {
        BOOST_CHECK(identical(F(i), F_unpatched(i)));
        for (Eigen::Index j = 0; j < 3; ++j)
            BOOST_CHECK(identical(J(i, j), J_unpatched(i, j)));
    }

    // the patch row: sum_j c_j x_j - 1, with the coefficients exactly as the patch stores them
    const auto coefficients = pair.patched.GetPatch().Coefficients();
    BOOST_REQUIRE_EQUAL(coefficients.size(), 1u);
    BOOST_REQUIRE_EQUAL(coefficients[0].size(), 3);
    std::vector<Qi> c;
    for (Eigen::Index j = 0; j < 3; ++j)
        c.push_back(Exact(coefficients[0](j)));

    BOOST_CHECK(is_finite(F(2)));
    BOOST_CHECK(NarrowerThan(F(2), 1.0));
    size_t misses = 0;
    for (auto const& h : GridOf(h_box, 2))
        for (auto const& x : GridOf(x_box, 2))
            for (auto const& y : GridOf(y_box, 2))
                if (!Encloses(F(2), c[0] * h + c[1] * x + c[2] * y - Q(1)))
                    ++misses;
    BOOST_CHECK_EQUAL(misses, 0u);

    // the Jacobian's patch row is the coefficients: the very numbers the patch stores, as points
    for (Eigen::Index j = 0; j < 3; ++j)
    {
        BOOST_CHECK(is_exact(J(2, j)));
        BOOST_CHECK(Encloses(J(2, j), c[static_cast<size_t>(j)]));
    }
}

BOOST_AUTO_TEST_CASE(the_interval_patch_coefficients_are_the_stored_ones_not_rounded_to_the_working_precision)
{
    using namespace patch_and_blocks;
    const PatchedPair pair = MakePatchedPair();
    const auto coefficients = pair.patched.GetPatch().Coefficients();
    BOOST_REQUIRE(coefficients[0](0).precision() > 4 * working_digits);      // stored at far more than 30 digits

    // rounded to 30 digits, a coefficient is another number; the Jacobian must hold the stored one
    complex_mp rounded = coefficients[0](1);
    rounded.precision(working_digits);
    BOOST_REQUIRE(!(Exact(rounded).re == Exact(coefficients[0](1)).re));

    for (unsigned digits : {working_digits, 70u, 16u, working_digits})
    {
        Vec<complex_iv_mp> box = ThreeBoxes();
        for (Eigen::Index k = 0; k < 3; ++k)
            Precision(box(k), digits);
        const Mat<complex_iv_mp> J = pair.patched.Jacobian(box);
        const Vec<complex_iv_mp> F = pair.patched.Eval(box);
        for (Eigen::Index j = 0; j < 3; ++j)
        {
            BOOST_CHECK_MESSAGE(is_exact(J(2, j)), "at " << digits << " digits");
            BOOST_CHECK_MESSAGE(Encloses(J(2, j), Exact(coefficients[0](j))), "at " << digits << " digits");
            BOOST_CHECK_EQUAL(Precision(J(2, j)), digits);
        }
        BOOST_CHECK_EQUAL(Precision(F(2)), digits);
        const Qi at_a_corner = Exact(coefficients[0](0)) * h_box.Point(0, 2, 2) + Exact(coefficients[0](1)) * x_box.Point(2, 0, 2)
                               + Exact(coefficients[0](2)) * y_box.Point(2, 2, 2) - Q(1);
        BOOST_CHECK_MESSAGE(Encloses(F(2), at_a_corner), "at " << digits << " digits");
    }
}

BOOST_AUTO_TEST_CASE(a_patched_system_evaluates_points_and_boxes_in_turn)
{
    using namespace patch_and_blocks;
    const PatchedPair pair = MakePatchedPair();
    const Vec<complex_iv_mp> box = ThreeBoxes();
    const Vec<complex_iv_mp> first = pair.patched.Eval(box);

    Vec<complex_mp> point(3);
    for (Eigen::Index k = 0; k < 3; ++k)
        point(k) = three_boxes[k].InteriorPoint(1, 1, 3);
    const Vec<complex_mp> at_point = pair.patched.Eval(point);
    for (Eigen::Index i = 0; i < 3; ++i)
        BOOST_CHECK(contains(first(i), at_point(i)));      // the point is in the box, so its values are in the enclosure

    Vec<complex_dbl> double_point(3);
    double_point << complex_dbl(0.76, -0.48), complex_dbl(1.25, 0.37), complex_dbl(-0.87, 2.25);
    BOOST_CHECK_NO_THROW(pair.patched.Eval(double_point));

    const Vec<complex_iv_mp> again = pair.patched.Eval(box);
    for (Eigen::Index i = 0; i < 3; ++i)
        BOOST_CHECK(identical(first(i), again(i)));
}

BOOST_AUTO_TEST_CASE(an_archived_patched_system_evaluates_the_same_after_loading_and_so_does_a_copy)
{
    using namespace patch_and_blocks;
    const PatchedPair pair = MakePatchedPair();
    const Vec<complex_iv_mp> box = ThreeBoxes();
    const Vec<complex_iv_mp> before = pair.patched.Eval(box);
    const Mat<complex_iv_mp> jacobian_before = pair.patched.Jacobian(box);

    std::stringstream archive;
    {
        boost::archive::text_oarchive out(archive);
        out << pair.patched;
    }
    System loaded;
    {
        boost::archive::text_iarchive in(archive);
        in >> loaded;
    }
    const System copy = pair.patched;       // copied after its interval coefficients were made

    for (System const* other : std::initializer_list<System const*>{&loaded, &copy})
    {
        const Vec<complex_iv_mp> after = other->Eval(box);
        const Mat<complex_iv_mp> jacobian_after = other->Jacobian(box);
        BOOST_REQUIRE_EQUAL(after.size(), before.size());
        for (Eigen::Index i = 0; i < 3; ++i)
        {
            BOOST_CHECK(identical(before(i), after(i)));
            for (Eigen::Index j = 0; j < 3; ++j)
                BOOST_CHECK(identical(jacobian_before(i, j), jacobian_after(i, j)));
        }
    }
}

BOOST_AUTO_TEST_CASE(a_patch_on_its_own_encloses_over_two_variable_groups)
{
    // sizes 2 and 3: two patch equations, each on its own group's variables
    const bertini::Patch patch(std::vector<unsigned>{2, 3});
    const DyadicBox boxes[5] = {patch_and_blocks::h_box, x_box, y_box, DyadicBox{-3.03125, -3.0, 2.0, 2.03125}, DyadicBox{4.0, 4.03125, -1.03125, -1.0}};
    Vec<complex_iv_mp> box(5);
    for (Eigen::Index k = 0; k < 5; ++k)
        box(k) = boxes[k].Interval();

    const Vec<complex_iv_mp> values = patch.Eval(box);
    const Mat<complex_iv_mp> J = patch.Jacobian(box);
    BOOST_REQUIRE_EQUAL(values.size(), 2);
    BOOST_REQUIRE_EQUAL(J.rows(), 2);
    BOOST_REQUIRE_EQUAL(J.cols(), 5);

    const auto c = patch.Coefficients();
    for (int corner = 0; corner <= 2; corner += 2)
    {
        const Qi first = Exact(c[0](0)) * boxes[0].Point(corner, 2 - corner, 2) + Exact(c[0](1)) * boxes[1].Point(corner, corner, 2) - Q(1);
        const Qi second = Exact(c[1](0)) * boxes[2].Point(corner, 2 - corner, 2) + Exact(c[1](1)) * boxes[3].Point(2 - corner, corner, 2)
                          + Exact(c[1](2)) * boxes[4].Point(corner, corner, 2) - Q(1);
        BOOST_CHECK(Encloses(values(0), first));
        BOOST_CHECK(Encloses(values(1), second));
    }
    // each row has its own group's coefficients, and exact zeros in the other group's columns
    for (Eigen::Index j = 0; j < 2; ++j)
    {
        BOOST_CHECK(Encloses(J(0, j), Exact(c[0](j))));
        BOOST_CHECK(J(1, j) == complex_iv_mp(0));
    }
    for (Eigen::Index j = 0; j < 3; ++j)
    {
        BOOST_CHECK(Encloses(J(1, 2 + j), Exact(c[1](j))));
        BOOST_CHECK(J(0, 2 + j) == complex_iv_mp(0));
    }
}


BOOST_AUTO_TEST_CASE(a_products_of_linears_block_encloses_values_and_jacobian)
{
    // f = (2 x + 3 y + 5)(7 x - 4 y + 6) and g = (x - y)(x + y + 1)(3 x + 2): two and three factors
    using bertini::node::Variable;
    System sys;
    sys.AddVariableGroup(VariableGroup{Variable::Make("x"), Variable::Make("y")});
    Mat<complex_mp> two_factors(2, 3), three_factors(3, 3);
    two_factors << complex_mp(2), complex_mp(3),  complex_mp(5),
                   complex_mp(7), complex_mp(-4), complex_mp(6);
    three_factors << complex_mp(1), complex_mp(-1), complex_mp(0),
                     complex_mp(1), complex_mp(1),  complex_mp(1),
                     complex_mp(3), complex_mp(0),  complex_mp(2);
    sys.AddBlock(bertini::blocks::ProductsOfLinearsBlock(2, std::vector<Mat<complex_mp>>{two_factors, three_factors}));

    const Vec<complex_iv_mp> F = sys.Eval(TheBox());
    const Mat<complex_iv_mp> J = sys.Jacobian(TheBox());
    BOOST_REQUIRE_EQUAL(F.size(), 2);
    BOOST_REQUIRE_EQUAL(J.rows(), 2);
    BOOST_REQUIRE_EQUAL(J.cols(), 2);
    for (Eigen::Index i = 0; i < 2; ++i)
    {
        BOOST_CHECK(is_finite(F(i)));
        BOOST_CHECK(NarrowerThan(F(i), 8.0));
    }

    size_t misses = 0;
    ForEachPointPair(3, [&](Qi const& x, Qi const& y)
    {
        const Qi L0 = Q(2) * x + Q(3) * y + Q(5), L1 = Q(7) * x - Q(4) * y + Q(6);
        const Qi M0 = x - y, M1 = x + y + Q(1), M2 = Q(3) * x + Q(2);
        if (!Encloses(F(0), L0 * L1)) ++misses;
        if (!Encloses(F(1), M0 * M1 * M2)) ++misses;
        if (!Encloses(J(0, 0), Q(2) * L1 + Q(7) * L0)) ++misses;
        if (!Encloses(J(0, 1), Q(3) * L1 - Q(4) * L0)) ++misses;
        if (!Encloses(J(1, 0), M1 * M2 + M0 * M2 + Q(3) * M0 * M1)) ++misses;
        if (!Encloses(J(1, 1), Q(0) - M1 * M2 + M0 * M2)) ++misses;
    });
    BOOST_CHECK_EQUAL(misses, 0u);
}

BOOST_AUTO_TEST_CASE(the_interval_factors_of_a_product_are_the_stored_coefficients_not_rounded)
{
    // f = ((1/3) x + y + 1)(x - (1/7) y + 2), with 1/3 and 1/7 held at 100 digits: neither is the
    // number its rounding to the working precision is, and the enclosure must be of the product
    // as stored.
    using bertini::node::Variable;
    bertini::DefaultPrecision(100);
    const complex_mp third = complex_mp(real_mp(1) / real_mp(3)), seventh = complex_mp(real_mp(1) / real_mp(7));
    bertini::DefaultPrecision(working_digits);
    BOOST_REQUIRE_EQUAL(third.precision(), 100u);

    System sys;
    sys.AddVariableGroup(VariableGroup{Variable::Make("x"), Variable::Make("y")});
    Mat<complex_mp> factors(2, 3);
    factors << third,         complex_mp(1), complex_mp(1),
               complex_mp(1), -seventh,      complex_mp(2);
    sys.AddBlock(bertini::blocks::ProductsOfLinearsBlock(2, std::vector<Mat<complex_mp>>{factors}));

    // a box that is one point: the enclosure is then narrow enough to tell the stored
    // coefficients from their rounding, which differ in the thirtieth digit
    const Qi x = x_box.Point(1, 1, 2), y = y_box.Point(1, 1, 2);
    Vec<complex_iv_mp> point_box(2);
    point_box << x_box.Interval(), y_box.Interval();
    point_box(0) = complex_iv_mp(mid(point_box(0)));
    point_box(1) = complex_iv_mp(mid(point_box(1)));
    for (unsigned digits : {working_digits, 80u})
    {
        Vec<complex_iv_mp> box = point_box;
        Precision(box(0), digits);
        Precision(box(1), digits);
        const Vec<complex_iv_mp> F = sys.Eval(box);
        const Mat<complex_iv_mp> J = sys.Jacobian(box);
        const Qi L0 = Exact(third) * x + y + Q(1), L1 = x - Exact(seventh) * y + Q(2);
        BOOST_CHECK_MESSAGE(Encloses(F(0), L0 * L1), "at " << digits << " digits");
        BOOST_CHECK_MESSAGE(Encloses(J(0, 0), Exact(third) * L1 + L0), "at " << digits << " digits");
        BOOST_CHECK_MESSAGE(Encloses(J(0, 1), L1 - Exact(seventh) * L0), "at " << digits << " digits");
        BOOST_CHECK(NarrowerThan(F(0), 1e-25));
    }
}

BOOST_AUTO_TEST_CASE(a_total_degree_start_system_encloses_at_one_of_its_start_points)
{
    // A start system is products of linears with random coefficients.  Over a small box around
    // one of its start points, the enclosure of each function holds zero to within the box's size,
    // and the Jacobian's enclosure holds the Jacobian at the point.
    using namespace patch_and_blocks;
    const PatchedPair pair = MakePatchedPair();
    const bertini::start_system::TotalDegreeLinearProduct start(pair.patched);
    BOOST_REQUIRE(start.NumStartPoints() > 0);

    const Vec<complex_mp> point = start.StartPoint<complex_mp>(0);
    Vec<complex_iv_mp> box(point.size());
    const real_mp r("1e-12");
    for (Eigen::Index k = 0; k < point.size(); ++k)
    {
        const real_mp re = point(k).real(), im = point(k).imag();
        box(k) = complex_iv_mp(real_iv_mp(re - r, re + r), real_iv_mp(im - r, im + r));
    }

    const Vec<complex_iv_mp> F = start.Eval(box);
    const Mat<complex_iv_mp> J = start.Jacobian(box);
    const Vec<complex_mp> F_at_point = start.Eval(point);
    const Mat<complex_mp> J_at_point = start.Jacobian(point);
    for (Eigen::Index i = 0; i < F.size(); ++i)
    {
        BOOST_CHECK(is_finite(F(i)));
        BOOST_CHECK(contains(F(i), F_at_point(i)));
        BOOST_CHECK(upper(abs(F(i))) < real_mp("1e-8"));
        for (Eigen::Index j = 0; j < J.cols(); ++j)
        {
            // an entry that is a stored coefficient (the patch's row) is that coefficient exactly,
            // of which the point evaluation holds a rounding
            if (is_exact(J(i, j)))
                BOOST_CHECK(abs(mid(J(i, j)) - J_at_point(i, j)) < real_mp("1e-25"));
            else
                BOOST_CHECK(contains(J(i, j), J_at_point(i, j)));
        }
    }
}


BOOST_AUTO_TEST_CASE(a_linear_forms_block_encloses_values_and_its_jacobian_is_its_coefficients)
{
    // f = (2 + i) x + 3 y + 5 and g = x - 4 y + (1 - 2 i)
    using bertini::node::Variable;
    System sys;
    sys.AddVariableGroup(VariableGroup{Variable::Make("x"), Variable::Make("y")});
    Mat<complex_mp> forms(2, 3);
    forms << complex_mp(real_mp(2), real_mp(1)), complex_mp(3),  complex_mp(5),
             complex_mp(1),                      complex_mp(-4), complex_mp(real_mp(1), real_mp(-2));
    sys.AddBlock(bertini::blocks::LinearFormsBlock(2, forms));

    const Vec<complex_iv_mp> F = sys.Eval(TheBox());
    const Mat<complex_iv_mp> J = sys.Jacobian(TheBox());
    BOOST_REQUIRE_EQUAL(F.size(), 2);
    BOOST_REQUIRE_EQUAL(J.rows(), 2);
    BOOST_REQUIRE_EQUAL(J.cols(), 2);

    size_t misses = 0;
    ForEachPointPair(3, [&](Qi const& x, Qi const& y)
    {
        if (!Encloses(F(0), Qc(2, 1) * x + Q(3) * y + Q(5))) ++misses;
        if (!Encloses(F(1), x - Q(4) * y + Qc(1, -2))) ++misses;
    });
    BOOST_CHECK_EQUAL(misses, 0u);
    BOOST_CHECK(NarrowerThan(F(0), 1.0));

    BOOST_CHECK(J(0, 0) == complex_iv_mp(real_iv_mp(2), real_iv_mp(1)));
    BOOST_CHECK(J(0, 1) == complex_iv_mp(3));
    BOOST_CHECK(J(1, 0) == complex_iv_mp(1));
    BOOST_CHECK(J(1, 1) == complex_iv_mp(-4));
}

BOOST_AUTO_TEST_CASE(the_interval_linear_forms_are_the_stored_coefficients_and_homogenize_with_the_block)
{
    // 1/3 at 100 digits is not 1/3 at 30 digits; the block must enclose with the number it stores
    using bertini::node::Variable;
    bertini::DefaultPrecision(100);
    const complex_mp third = complex_mp(real_mp(1) / real_mp(3));
    bertini::DefaultPrecision(working_digits);
    BOOST_REQUIRE_EQUAL(third.precision(), 100u);

    System sys;
    sys.AddVariableGroup(VariableGroup{Variable::Make("x"), Variable::Make("y")});
    Mat<complex_mp> forms(1, 3);
    forms << third, complex_mp(3), complex_mp(5);
    sys.AddBlock(bertini::blocks::LinearFormsBlock(2, forms));

    const Mat<complex_iv_mp> J = sys.Jacobian(TheBox());
    BOOST_CHECK(is_exact(J(0, 0)));
    BOOST_CHECK(Encloses(J(0, 0), Exact(third)));
    BOOST_CHECK_EQUAL(Precision(J(0, 0)), working_digits);
    const Vec<complex_iv_mp> F = sys.Eval(TheBox());
    const Qi x = x_box.Point(0, 2, 2), y = y_box.Point(2, 0, 2);
    BOOST_CHECK(Encloses(F(0), Exact(third) * x + Q(3) * y + Q(5)));

    // homogenized: f = 5 h + (1/3) x + 3 y, the constant on the homogenizing variable, which comes first
    sys.Homogenize();
    BOOST_REQUIRE_EQUAL(sys.NumVariables(), 3u);
    const Vec<complex_iv_mp> box = patch_and_blocks::ThreeBoxes();
    const Vec<complex_iv_mp> F_homogenized = sys.Eval(box);
    const Mat<complex_iv_mp> J_homogenized = sys.Jacobian(box);
    const Qi h = patch_and_blocks::h_box.Point(2, 2, 2);
    BOOST_CHECK(Encloses(F_homogenized(0), Q(5) * h + Exact(third) * x + Q(3) * y));
    BOOST_CHECK(J_homogenized(0, 0) == complex_iv_mp(5));
    BOOST_CHECK(Encloses(J_homogenized(0, 1), Exact(third)));
    BOOST_CHECK(J_homogenized(0, 2) == complex_iv_mp(3));
}


BOOST_AUTO_TEST_CASE(a_blend_block_encloses_values_jacobian_and_time_derivative)
{
    // H = (1 - t)(x + 2 y) + t x y, over the two boxes and a box of times
    using bertini::node::Variable;
    using Blend = bertini::blocks::BlendBlock<System>;
    auto x = Variable::Make("x");
    auto y = Variable::Make("y");
    auto t = Variable::Make("t");
    auto A = std::make_shared<System>();
    A->AddVariableGroup(VariableGroup{x, y});
    A->AddFunction(x + 2 * y);
    auto B = std::make_shared<System>();
    B->AddVariableGroup(VariableGroup{x, y});
    B->AddFunction(x * y);
    const Blend blend(t, std::vector<std::shared_ptr<bertini::node::Node>>{bertini::node::Integer::Make(1) - t, t},
                      std::vector<std::shared_ptr<const System>>{A, B});

    const DyadicBox t_box{0.25, 0.5, -0.125, 0.125};
    const Vec<complex_iv_mp> box = TheBox();
    Vec<complex_iv_mp> value(1), time_derivative(1);
    Mat<complex_iv_mp> J(1, 2);
    blend.EvalInPlace<complex_iv_mp>(value, box, t_box.Interval());
    blend.JacobianInPlace<complex_iv_mp>(J, box, t_box.Interval());
    blend.TimeDerivInPlace<complex_iv_mp>(time_derivative, box, t_box.Interval());

    BOOST_CHECK(is_finite(value(0)));
    BOOST_CHECK(NarrowerThan(value(0), 4.0));
    size_t misses = 0;
    for (auto const& time : patch_and_blocks::GridOf(t_box, 2))
        ForEachPointPair(2, [&](Qi const& px, Qi const& py)
        {
            const Qi one_minus_t = Q(1) - time;
            if (!Encloses(value(0), one_minus_t * (px + Q(2) * py) + time * px * py)) ++misses;
            if (!Encloses(J(0, 0), one_minus_t + time * py)) ++misses;
            if (!Encloses(J(0, 1), Q(2) * one_minus_t + time * px)) ++misses;
            if (!Encloses(time_derivative(0), px * py - px - Q(2) * py)) ++misses;
        });
    BOOST_CHECK_EQUAL(misses, 0u);

    // and as a block of a System, which is how a homotopy holds it
    System homotopy;
    homotopy.AddVariableGroup(VariableGroup{x, y});
    homotopy.AddPathVariable(t);
    homotopy.AddBlock(blend);
    Vec<complex_iv_mp> system_value(1), system_time_derivative(1);
    Mat<complex_iv_mp> system_J(1, 2);
    homotopy.SetAndReset<complex_iv_mp>(box, t_box.Interval());
    homotopy.EvalInPlace(system_value);
    homotopy.JacobianInPlace(system_J);
    homotopy.TimeDerivativeInPlace(system_time_derivative);
    BOOST_CHECK(identical(system_value(0), value(0)));
    BOOST_CHECK(identical(system_J(0, 0), J(0, 0)));
    BOOST_CHECK(identical(system_J(0, 1), J(0, 1)));
    BOOST_CHECK(identical(system_time_derivative(0), time_derivative(0)));
}


BOOST_AUTO_TEST_SUITE_END()




// Edge conditions: the ways an interval evaluation could come back wrong without saying so.

namespace {

// 1 / q, exactly.  The denominator must not be zero.
Qi Inverse(Qi const& q)
{
    const mpq_rational n = q.re * q.re + q.im * q.im;
    return {q.re / n, mpq_rational(-q.im / n)};
}

Qi Power(Qi const& base, unsigned exponent)
{
    Qi result = Q(1);
    for (unsigned k = 0; k < exponent; ++k)
        result = result * base;
    return result;
}

// A box far from TheBox(): x near -3 + 2 i, y near 4 - i.  Nothing true of one is true of the other.
const DyadicBox other_x_box{-3.03125, -3.0, 2.0, 2.03125};
const DyadicBox other_y_box{4.0, 4.03125, -1.03125, -1.0};

Vec<complex_iv_mp> TheOtherBox()
{
    Vec<complex_iv_mp> box(2);
    box << other_x_box.Interval(), other_y_box.Interval();
    return box;
}

// Whether F encloses the polynomial system's values at the grid points of two given boxes.
bool EnclosesPolynomialValuesOver(Vec<complex_iv_mp> const& F, DyadicBox const& bx, DyadicBox const& by)
{
    for (int a = 0; a <= 2; ++a)
        for (int b = 0; b <= 2; ++b)
            for (int c = 0; c <= 2; ++c)
                for (int d = 0; d <= 2; ++d)
                {
                    const auto f = PolynomialValues(bx.Point(a, b, 2), by.Point(c, d, 2));
                    if (!Encloses(F(0), f[0]) || !Encloses(F(1), f[1]))
                        return false;
                }
    return true;
}

template <typename Callable>
std::string MessageOf(Callable&& call)
{
    try { call(); }
    catch (std::exception const& e) { return e.what(); }
    return "";
}

} // namespace


BOOST_FIXTURE_TEST_SUITE(interval_evaluation_edges, KnownPrecision)


// ---- an evaluation in one number type is not an evaluation in another ----

BOOST_AUTO_TEST_CASE(a_multiprecision_evaluation_does_not_pass_for_an_interval_one)
{
    // Intervals at one box, then a NEW box is set, then the program is evaluated in complex_mp
    // (which marks the memory "evaluated"), then the interval values are asked for.  They must be
    // the values over the new box.  A memory that only remembers "evaluated", not "as what",
    // hands back the first box's values: an enclosure of the wrong thing.
    const System sys = PolynomialSystem();
    SLP slp(sys);

    slp.Eval(TheBox());
    BOOST_REQUIRE(EnclosesPolynomialValuesOver(slp.GetFuncVals<complex_iv_mp>(), x_box, y_box));

    Vec<complex_mp> point(2);
    point << complex_mp(real_mp(1.25), real_mp(0.375)), complex_mp(real_mp(-0.875), real_mp(2.25));
    slp.SetVariableValues(point);
    slp.SetVariableValues(TheOtherBox());
    slp.EvalFunctions<complex_mp>();

    const Vec<complex_iv_mp> F = slp.GetFuncVals<complex_iv_mp>();
    BOOST_CHECK(EnclosesPolynomialValuesOver(F, other_x_box, other_y_box));
    BOOST_CHECK(!EnclosesPolynomialValuesOver(F, x_box, y_box));

    const Mat<complex_iv_mp> J = slp.GetJacobian<complex_iv_mp>();
    const auto jac = PolynomialJacobian(other_x_box.Point(1, 1, 2), other_y_box.Point(1, 1, 2));
    BOOST_CHECK(Encloses(J(0, 0), jac[0]));
    BOOST_CHECK(Encloses(J(1, 1), jac[3]));
}


BOOST_AUTO_TEST_CASE(an_interval_evaluation_does_not_pass_for_a_point_one)
{
    // the same trap the other way round, for both point types
    const System sys = PolynomialSystem();
    SLP slp(sys);
    SLP fresh(sys);

    Vec<complex_mp> point_mp(2);
    point_mp << complex_mp(real_mp(-3.0), real_mp(2.0)), complex_mp(real_mp(4.0), real_mp(-1.0));
    Vec<complex_dbl> point_dbl(2);
    point_dbl << complex_dbl(-3.0, 2.0), complex_dbl(4.0, -1.0);

    fresh.Eval(point_mp);
    const Vec<complex_mp> expected_mp = fresh.GetFuncVals<complex_mp>();
    fresh.Eval(point_dbl);
    const Vec<complex_dbl> expected_dbl = fresh.GetFuncVals<complex_dbl>();

    slp.SetVariableValues(point_mp);
    slp.SetVariableValues(point_dbl);
    slp.SetVariableValues(TheBox());
    slp.EvalFunctions<complex_iv_mp>();

    const Vec<complex_mp> value_mp = slp.GetFuncVals<complex_mp>();
    const Vec<complex_dbl> value_dbl = slp.GetFuncVals<complex_dbl>();
    for (Eigen::Index i = 0; i < 2; ++i)
    {
        BOOST_CHECK(value_mp(i) == expected_mp(i));
        BOOST_CHECK(value_dbl(i) == expected_dbl(i));
    }
}


// ---- nothing staged ----

BOOST_AUTO_TEST_CASE(evaluating_with_no_point_staged_throws_for_every_number_type)
{
    // the forms that take no point use the one staged before; with none staged they read past
    // the end of an empty vector
    const System sys = PolynomialSystem();

    BOOST_CHECK(MessageOf([&]{ sys.Eval<complex_iv_mp>(); }).find("no point has been set") != std::string::npos);
    BOOST_CHECK(MessageOf([&]{ sys.Jacobian<complex_iv_mp>(); }).find("no point has been set") != std::string::npos);
    BOOST_CHECK(MessageOf([&]{ sys.Eval<complex_mp>(); }).find("no point has been set") != std::string::npos);
    BOOST_CHECK(MessageOf([&]{ sys.Eval<complex_dbl>(); }).find("no point has been set") != std::string::npos);
    BOOST_CHECK(MessageOf([&]{ sys.Jacobian<complex_dbl>(); }).find("no point has been set") != std::string::npos);

    // a point staged in one type is not a point staged in another
    Vec<complex_mp> point(2);
    point << complex_mp(real_mp(1.25), real_mp(0.375)), complex_mp(real_mp(-0.875), real_mp(2.25));
    sys.SetVariables(point);
    BOOST_CHECK_NO_THROW(sys.Eval<complex_mp>());
    BOOST_CHECK(MessageOf([&]{ sys.Eval<complex_iv_mp>(); }).find("no point has been set") != std::string::npos);

    sys.SetVariables(TheBox());
    Mat<complex_iv_mp> J;
    BOOST_CHECK_NO_THROW(J = sys.Jacobian<complex_iv_mp>());
    CheckPolynomialEnclosure(sys.Eval<complex_iv_mp>(), J);
}


BOOST_AUTO_TEST_CASE(a_box_of_the_wrong_length_throws)
{
    const System sys = PolynomialSystem();
    Vec<complex_iv_mp> short_box(1), long_box(3), empty_box(0);
    short_box << x_box.Interval();
    long_box << x_box.Interval(), y_box.Interval(), x_box.Interval();

    BOOST_CHECK_THROW(sys.Eval(short_box), std::runtime_error);
    BOOST_CHECK_THROW(sys.Eval(long_box), std::runtime_error);
    BOOST_CHECK_THROW(sys.Eval(empty_box), std::runtime_error);
    BOOST_CHECK_THROW(sys.Jacobian(short_box), std::runtime_error);
    BOOST_CHECK_THROW(sys.Jacobian(long_box), std::runtime_error);
}


// ---- precision ----

BOOST_AUTO_TEST_CASE(a_box_whose_entries_differ_in_precision_encloses)
{
    const System sys = PolynomialSystem();

    bertini::DefaultPrecision(2 * working_digits);
    const complex_iv_mp x_at_60 = x_box.Interval();
    const complex_iv_mp y_at_60 = y_box.Interval();
    bertini::DefaultPrecision(working_digits);

    Vec<complex_iv_mp> first_is_low(2), first_is_high(2);
    first_is_low << x_box.Interval(), y_at_60;
    first_is_high << x_at_60, y_box.Interval();
    BOOST_REQUIRE_EQUAL(Precision(first_is_low(0)), working_digits);
    BOOST_REQUIRE_EQUAL(Precision(first_is_low(1)), 2 * working_digits);

    CheckPolynomialEnclosure(sys.Eval(first_is_low), sys.Jacobian(first_is_low));
    CheckPolynomialEnclosure(sys.Eval(first_is_high), sys.Jacobian(first_is_high));
}


BOOST_AUTO_TEST_CASE(lowering_the_precision_evaluates_at_the_lower_precision)
{
    // up to 60 digits and back down to 30 on one memory: the second evaluation must not keep the
    // 60-digit constants (it would work, and report, at 60)
    const System sys = SLP_interval::ConstantPrologueSystem();
    SLP slp(sys);

    bertini::DefaultPrecision(2 * working_digits);
    Vec<complex_iv_mp> two_at_60(1);
    two_at_60 << complex_iv_mp(2);
    slp.Eval(two_at_60);
    BOOST_REQUIRE(NarrowerThan(slp.GetFuncVals<complex_iv_mp>()(0), 1e-55));

    bertini::DefaultPrecision(working_digits);
    Vec<complex_iv_mp> two(1);
    two << complex_iv_mp(2);
    slp.Eval(two);
    const complex_iv_mp at_30 = slp.GetFuncVals<complex_iv_mp>()(0);

    BOOST_CHECK_EQUAL(Precision(at_30), working_digits);
    BOOST_CHECK(overlaps(at_30, SLP_interval::TwicePiPlusTwoThirds()));
    BOOST_CHECK(NarrowerThan(at_30, 1e-25));
    BOOST_CHECK(!NarrowerThan(at_30, 1e-45));     // really at 30 digits
}


BOOST_AUTO_TEST_CASE(a_system_compiled_at_a_high_default_precision_evaluates_a_low_precision_box)
{
    bertini::DefaultPrecision(2 * working_digits);
    const System sys = PolynomialSystem();
    Vec<complex_mp> point(2);
    point << complex_mp(real_mp(1.25), real_mp(0.375)), complex_mp(real_mp(-0.875), real_mp(2.25));
    sys.Eval(point);                       // compiles, and leaves the memory at 60 digits

    bertini::DefaultPrecision(working_digits);
    const Vec<complex_iv_mp> box = TheBox();
    const Vec<complex_iv_mp> F = sys.Eval(box);
    BOOST_CHECK_EQUAL(Precision(F(0)), working_digits);
    CheckPolynomialEnclosure(F, sys.Jacobian(box));
}


BOOST_AUTO_TEST_CASE(a_time_at_a_higher_precision_than_the_box_encloses)
{
    using bertini::node::Variable;
    using bertini::node::Integer;
    auto x = Variable::Make("x"), y = Variable::Make("y"), t = Variable::Make("t");
    System sys;
    sys.AddVariableGroup(VariableGroup{x, y});
    sys.AddPathVariable(t);
    sys.AddFunction(x * x * t + (Integer::Make(3) - t) * y);

    const DyadicBox t_box{0.59375, 0.625, -0.15625, -0.125};
    bertini::DefaultPrecision(2 * working_digits);
    const complex_iv_mp time_at_60 = t_box.Interval();
    bertini::DefaultPrecision(working_digits);
    const Vec<complex_iv_mp> box = TheBox();

    const Vec<complex_iv_mp> H = sys.Eval(box, time_at_60);
    const Vec<complex_iv_mp> dH_dt = sys.TimeDerivative(box, time_at_60);
    size_t misses = 0;
    ForEachPointPair(2, [&](Qi const& xq, Qi const& yq)
    {
        for (int a = 0; a <= 2; ++a)
        {
            const Qi tq = t_box.Point(a, 2 - a, 2);
            if (!Encloses(H(0), xq * xq * tq + (Q(3) - tq) * yq)) ++misses;
            if (!Encloses(dH_dt(0), xq * xq - yq)) ++misses;
        }
    });
    BOOST_CHECK_EQUAL(misses, 0u);
}


// ---- shapes and structure of the program ----

BOOST_AUTO_TEST_CASE(jacobians_that_are_not_square_put_every_entry_in_its_place)
{
    // three functions of two variables, then one function of three
    const System tall = Parse("function f0, f1, f2; variable_group x, y; "
                              "f0 = x^2 + y^2 - 6; f1 = 3*x - 2*y; f2 = 2*x*y - 5;");
    const Mat<complex_iv_mp> J_tall = tall.Jacobian(TheBox());
    BOOST_REQUIRE_EQUAL(J_tall.rows(), 3);
    BOOST_REQUIRE_EQUAL(J_tall.cols(), 2);

    const System wide = Parse("function f; variable_group x, y, z; f = x*y^2*z^3 - 4*x*z;");
    const DyadicBox z_box{0.4375, 0.46875, -1.21875, -1.1875};
    Vec<complex_iv_mp> box3(3);
    box3 << x_box.Interval(), y_box.Interval(), z_box.Interval();
    const Mat<complex_iv_mp> J_wide = wide.Jacobian(box3);
    BOOST_REQUIRE_EQUAL(J_wide.rows(), 1);
    BOOST_REQUIRE_EQUAL(J_wide.cols(), 3);

    size_t misses = 0;
    ForEachPointPair(2, [&](Qi const& x, Qi const& y)
    {
        const std::vector<Qi> tall_truth = {Q(2) * x, Q(2) * y, Q(3), Q(-2), Q(2) * y, Q(2) * x};
        for (Eigen::Index i = 0; i < 3; ++i)
            for (Eigen::Index j = 0; j < 2; ++j)
                if (!Encloses(J_tall(i, j), tall_truth[static_cast<size_t>(2 * i + j)])) ++misses;

        for (int a = 0; a <= 2; ++a)
        {
            const Qi z = z_box.Point(a, 2 - a, 2);
            if (!Encloses(J_wide(0, 0), y * y * z * z * z - Q(4) * z)) ++misses;
            if (!Encloses(J_wide(0, 1), Q(2) * x * y * z * z * z)) ++misses;
            if (!Encloses(J_wide(0, 2), Q(3) * x * y * y * z * z - Q(4) * x)) ++misses;
        }
    });
    BOOST_CHECK_EQUAL(misses, 0u);
}


BOOST_AUTO_TEST_CASE(a_function_that_ignores_a_variable_has_an_exactly_zero_derivative)
{
    const System sys = Parse("function f, g; variable_group x, y; f = 7; g = 3*x^2 - 2/5;");
    const Vec<complex_iv_mp> box = TheBox();
    const Vec<complex_iv_mp> F = sys.Eval(box);
    const Mat<complex_iv_mp> J = sys.Jacobian(box);

    BOOST_CHECK(is_exact(F(0)));
    BOOST_CHECK(Encloses(F(0), Q(7)));
    for (Eigen::Index j = 0; j < 2; ++j)
    {
        BOOST_CHECK(is_exact(J(0, j)));
        BOOST_CHECK(Encloses(J(0, j), Q(0)));
    }
    BOOST_CHECK(is_exact(J(1, 1)));
    BOOST_CHECK(Encloses(J(1, 1), Q(0)));
    BOOST_CHECK(Encloses(J(1, 0), Q(6) * x_box.Point(1, 2, 3)));
}


BOOST_AUTO_TEST_CASE(a_shared_constant_subexpression_encloses)
{
    const System sys = Parse("constant c; c = 3/7; function f, g; variable_group x, y; "
                             "f = c*x + c^2*y; g = (c*x)*(c*x) - c;");
    const Vec<complex_iv_mp> F = sys.Eval(TheBox());
    const Qi c = Q(3, 7);
    size_t misses = 0;
    ForEachPointPair(2, [&](Qi const& x, Qi const& y)
    {
        if (!Encloses(F(0), c * x + c * c * y)) ++misses;
        if (!Encloses(F(1), c * x * c * x - c)) ++misses;
    });
    BOOST_CHECK_EQUAL(misses, 0u);
}


BOOST_AUTO_TEST_CASE(integer_powers_high_zero_and_negative)
{
    const System sys = Parse("function f0, f1, f2, f3; variable_group x, y; "
                             "f0 = x^7*y^5; f1 = x^0 + y^0; f2 = x^(-2); f3 = (x*y)^(-3);");
    const Vec<complex_iv_mp> box = TheBox();          // away from zero
    const Vec<complex_iv_mp> F = sys.Eval(box);
    const Mat<complex_iv_mp> J = sys.Jacobian(box);

    BOOST_CHECK(Encloses(F(1), Q(2)));
    size_t misses = 0;
    ForEachPointPair(2, [&](Qi const& x, Qi const& y)
    {
        if (!Encloses(F(0), Power(x, 7) * Power(y, 5))) ++misses;
        if (!Encloses(F(2), Inverse(x * x))) ++misses;
        if (!Encloses(F(3), Inverse(Power(x * y, 3)))) ++misses;
        if (!Encloses(J(0, 0), Q(7) * Power(x, 6) * Power(y, 5))) ++misses;
        if (!Encloses(J(2, 0), Q(-2) * Inverse(Power(x, 3)))) ++misses;
        if (!Encloses(J(3, 1), Q(-3) * Inverse(Power(x, 3) * Power(y, 4)))) ++misses;
    });
    BOOST_CHECK_EQUAL(misses, 0u);

    // over a box containing zero: a zeroth power is still 1, a negative power cannot be bounded
    Vec<complex_iv_mp> around_zero(2);
    around_zero << DyadicBox{-0.125, 0.25, -0.375, 0.0625}.Interval(), DyadicBox{-0.5, 0.125, -0.0625, 0.25}.Interval();
    const Vec<complex_iv_mp> G = sys.Eval(around_zero);
    BOOST_CHECK(Encloses(G(1), Q(2)));
    BOOST_CHECK(is_finite(G(0)));
    BOOST_CHECK(Encloses(G(0), Q(0)));
    BOOST_CHECK(!is_finite(G(2)));
    BOOST_CHECK(!is_finite(G(3)));
}


BOOST_AUTO_TEST_CASE(a_real_box_through_a_real_polynomial_has_an_exactly_zero_imaginary_part)
{
    // the box is a segment of the real axis: imaginary parts the exact point zero
    const System sys = Parse("function f, g; variable_group x, y; f = x^2*y - 3*y + 7/5; g = x*y^3 + 2*x - 1/3;");
    Vec<complex_iv_mp> real_box(2);
    real_box << complex_iv_mp(real_iv_mp(real_mp(1.234375), real_mp(1.265625))),
                complex_iv_mp(real_iv_mp(real_mp(-0.890625), real_mp(-0.859375)));

    const Vec<complex_iv_mp> F = sys.Eval(real_box);
    const Mat<complex_iv_mp> J = sys.Jacobian(real_box);
    for (Eigen::Index i = 0; i < 2; ++i)
    {
        BOOST_CHECK(is_exact(F(i).imag()));
        BOOST_CHECK(contains(F(i).imag(), mpq_rational(0)));
        BOOST_CHECK(!is_exact(F(i).real()));
        for (Eigen::Index j = 0; j < 2; ++j)
            BOOST_CHECK(is_exact(J(i, j).imag()) && contains(J(i, j).imag(), mpq_rational(0)));
    }
    const Qi x = Q(5, 4), y = Q(-7, 8);
    BOOST_CHECK(Encloses(F(0), x * x * y - Q(3) * y + Q(7, 5)));
}


// ---- inputs and operations that cannot be bounded ----

BOOST_AUTO_TEST_CASE(a_box_that_is_not_finite_gives_values_that_are_not_finite_and_no_exception)
{
    const System sys = PolynomialSystem();
    Vec<complex_iv_mp> box = TheBox();
    box(0) = complex_iv_mp(1) / complex_iv_mp(real_iv_mp(real_mp(-1.0), real_mp(1.0)));     // everything
    BOOST_REQUIRE(!is_finite(box(0)));

    Vec<complex_iv_mp> F;
    Mat<complex_iv_mp> J;
    BOOST_CHECK_NO_THROW(F = sys.Eval(box));
    BOOST_CHECK_NO_THROW(J = sys.Jacobian(box));
    BOOST_CHECK(!is_finite(F(0)));
    BOOST_CHECK(!is_finite(F(1)));
    BOOST_CHECK(is_finite(J(0, 1)) == false);       // x^2 - 3 over an unbounded x
    BOOST_CHECK(is_finite(J(1, 0)));                // y^3 + 2 - 5i does not involve x

    // and the next evaluation, over a finite box, is clean again
    CheckPolynomialEnclosure(sys.Eval(TheBox()), sys.Jacobian(TheBox()));
}


BOOST_AUTO_TEST_CASE(across_a_branch_cut_the_enclosure_holds_both_sides_or_is_not_finite)
{
    // x straddles the negative real axis, where the principal square root, logarithm and
    // non-integer power jump.  An enclosure over the box must hold the values on BOTH sides of
    // the jump (or admit it cannot bound them); the value on one side alone would be a lie.
    const System sys = Parse("function f0, f1, f2; variable_group x; f0 = sqrt(x); f1 = log(x); f2 = x^(1/2) + x^(5/2);");
    const DyadicBox cut_box{-2.25, -1.75, -0.25, 0.25};
    Vec<complex_iv_mp> box(1);
    box << cut_box.Interval();

    const Vec<complex_iv_mp> F = sys.Eval(box);
    const Mat<complex_iv_mp> J = sys.Jacobian(box);

    bertini::DefaultPrecision(3 * working_digits);
    SLP reference(sys);
    size_t misses = 0;
    const int steps = 8;
    for (int a = 1; a < steps; ++a)
        for (int b = 1; b < steps; ++b)
        {
            if (2 * b == steps)
                continue;               // on the cut itself the principal value is a convention
            Vec<complex_mp> point(1);
            point << cut_box.InteriorPoint(a, b, steps);
            reference.Eval(point);
            const Vec<complex_mp> f = reference.GetFuncVals<complex_mp>();
            const Mat<complex_mp> df = reference.GetJacobian<complex_mp>();
            for (Eigen::Index i = 0; i < 3; ++i)
            {
                if (is_finite(F(i)) && !contains(F(i), f(i))) ++misses;
                if (is_finite(J(i, 0)) && !contains(J(i, 0), df(i, 0))) ++misses;
            }
        }
    BOOST_CHECK_EQUAL(misses, 0u);

    // the two sides really differ: sqrt is near +i sqrt(2) above the cut and -i sqrt(2) below
    BOOST_CHECK(!is_finite(F(0)) || !NarrowerThan(F(0), 1.0));
    BOOST_TEST_MESSAGE("sqrt, log, x^(1/2)+x^(5/2) across the cut: " << F(0) << "  " << F(1) << "  " << F(2));
}


BOOST_AUTO_TEST_CASE(a_logarithm_of_a_box_containing_zero_is_not_finite)
{
    const System sys = Parse("function f; variable_group x; f = log(x)*x;");
    Vec<complex_iv_mp> around_zero(1);
    around_zero << DyadicBox{-0.125, 0.25, -0.375, 0.0625}.Interval();
    BOOST_CHECK(!is_finite(sys.Eval(around_zero)(0)));
}


BOOST_AUTO_TEST_CASE(an_evaluation_over_a_box_reports_whether_it_met_a_branch_cut)
{
    const System sys = Parse("function f0, f1, f2; variable_group x; f0 = sqrt(x); f1 = log(x); f2 = x^(1/2) + x^(5/2);");
    Vec<complex_iv_mp> across(1), clear(1);
    across << DyadicBox{-2.25, -1.75, -0.25, 0.25}.Interval();
    clear << DyadicBox{1.75, 2.25, -0.25, 0.25}.Interval();

    sys.Eval(across);
    BOOST_CHECK(sys.IntervalEvaluationMetBranchCut());
    sys.Eval(clear);                    // the report is of the last evaluation, and of none before it
    BOOST_CHECK(!sys.IntervalEvaluationMetBranchCut());
    sys.Jacobian(across);
    BOOST_CHECK(sys.IntervalEvaluationMetBranchCut());
    sys.Jacobian(clear);
    BOOST_CHECK(!sys.IntervalEvaluationMetBranchCut());
    sys.Jacobian(clear);                // the same box again: nothing is evaluated anew, and the report stands
    BOOST_CHECK(!sys.IntervalEvaluationMetBranchCut());
    sys.Eval(across);
    sys.Eval(across);
    BOOST_CHECK(sys.IntervalEvaluationMetBranchCut());
}

BOOST_AUTO_TEST_CASE(each_function_with_a_cut_reports_its_own_cut_and_no_other)
{
    // One function per system, over three boxes: across the negative reals, across the reals
    // beyond 1, and across the imaginary axis beyond i.  Each function meets its own cut only.
    using bertini::node::Variable;
    using Node = std::shared_ptr<bertini::node::Node>;
    auto x = Variable::Make("x");
    const DyadicBox negative_reals{-2.25, -1.75, -0.25, 0.25};
    const DyadicBox reals_beyond_one{1.75, 2.25, -0.25, 0.25};
    const DyadicBox imaginaries_beyond_i{-0.25, 0.25, 1.75, 2.25};
    const DyadicBox clear_of_all{0.25, 0.5, 0.25, 0.5};

    struct Case { const char* name; Node function; bool on_negative_reals, on_reals_beyond_one, on_imaginaries_beyond_i; };
    const std::vector<Case> cases = {
        {"sqrt",  sqrt(Node(x)),                    true,  false, false},
        {"log",   log(Node(x)),                     true,  false, false},
        {"power", pow(Node(x), Node(x)),            true,  false, false},
        {"asin",  asin(Node(x)),                    true,  true,  false},      // its cuts are both ends of the real axis
        {"acos",  acos(Node(x)),                    true,  true,  false},
        {"atan",  atan(Node(x)),                    false, false, true},
        {"exp",   exp(Node(x)),                     false, false, false},
        {"sin",   sin(Node(x)),                     false, false, false},
        {"cube",  pow(x, 3),                        false, false, false}};
    for (auto const& item : cases)
    {
        System sys;
        sys.AddVariableGroup(VariableGroup{x});
        sys.AddFunction(item.function);
        auto met = [&](DyadicBox const& b){
            Vec<complex_iv_mp> box(1);
            box << b.Interval();
            sys.Jacobian(box);
            return sys.IntervalEvaluationMetBranchCut();
        };
        BOOST_CHECK_MESSAGE(met(negative_reals) == item.on_negative_reals, item.name << " across the negative reals");
        BOOST_CHECK_MESSAGE(met(reals_beyond_one) == item.on_reals_beyond_one, item.name << " across the reals beyond 1");
        BOOST_CHECK_MESSAGE(met(imaginaries_beyond_i) == item.on_imaginaries_beyond_i, item.name << " across the imaginary axis beyond i");
        BOOST_CHECK_MESSAGE(!met(clear_of_all), item.name << " clear of every cut");
    }
}

BOOST_AUTO_TEST_CASE(a_cut_function_of_a_constant_meets_no_cut_whatever_the_box)
{
    // sqrt(-2), log(-3) and (-2)^(1/2) are numbers: -2 and -3 are on the cuts, and nothing of the
    // variable is.  The same report after the first evaluation (which computes the constants) and
    // after a later one (which reuses them).
    const System sys = Parse("function f; variable_group x; f = sqrt(-2)*x^2 + log(-3)*x + (-2)^(1/2);");
    Vec<complex_iv_mp> box(1);
    box << DyadicBox{-2.25, -1.75, -0.25, 0.25}.Interval();
    sys.Jacobian(box);
    BOOST_CHECK(!sys.IntervalEvaluationMetBranchCut());
    box << DyadicBox{-0.25, 0.25, -0.25, 0.25}.Interval();
    sys.Jacobian(box);
    BOOST_CHECK(!sys.IntervalEvaluationMetBranchCut());
    BOOST_CHECK(is_finite(sys.Eval(box)(0)));
}

BOOST_AUTO_TEST_CASE(the_report_of_a_branch_cut_is_refused_until_there_is_an_evaluation_over_intervals)
{
    const System sys = Parse("function f; variable_group x; f = log(x) - 1;");
    BOOST_CHECK_THROW(sys.IntervalEvaluationMetBranchCut(), bertini::InvalidOperation);       // never evaluated

    Vec<complex_mp> point(1);
    point << complex_mp(real_mp(-2), real_mp(0));
    sys.Eval(point);
    BOOST_CHECK_THROW(sys.IntervalEvaluationMetBranchCut(), bertini::InvalidOperation);       // a point is no box

    Vec<bertini::complex_dbl> double_point(1);
    double_point << bertini::complex_dbl(-2, 0);
    sys.Eval(double_point);
    BOOST_CHECK_THROW(sys.IntervalEvaluationMetBranchCut(), bertini::InvalidOperation);
}

BOOST_AUTO_TEST_CASE(the_report_of_a_branch_cut_is_that_of_the_enclosures_the_system_holds)
{
    // each number family has its own registers: a point evaluated after a box leaves the
    // enclosures over the box, and the report that goes with them, as they were
    const System sys = Parse("function f; variable_group x; f = log(x) - 1;");

    Vec<complex_iv_mp> across(1), clear(1);
    across << DyadicBox{-2.25, -1.75, -0.25, 0.25}.Interval();
    clear << DyadicBox{1.75, 2.25, -0.25, 0.25}.Interval();
    Vec<complex_mp> point(1);
    point << complex_mp(real_mp(2), real_mp(0));
    Vec<bertini::complex_dbl> double_point(1);
    double_point << bertini::complex_dbl(2, 0);

    sys.Eval(across);
    BOOST_CHECK(sys.IntervalEvaluationMetBranchCut());
    sys.Eval(point);
    sys.Eval(double_point);
    BOOST_CHECK(sys.IntervalEvaluationMetBranchCut());                               // still the box across the cut

    sys.Eval(clear);
    BOOST_CHECK(!sys.IntervalEvaluationMetBranchCut());
    sys.Eval(point);
    sys.Eval(double_point);
    BOOST_CHECK(!sys.IntervalEvaluationMetBranchCut());

    sys.Eval(across);                                                                // a new box, a new report
    BOOST_CHECK(sys.IntervalEvaluationMetBranchCut());
}

BOOST_AUTO_TEST_CASE(the_report_of_a_branch_cut_is_refused_after_the_precision_moves)
{
    // a point at another precision moves the precision of the system's memory, and the
    // enclosures it held were computed at the old one: there is nothing to report until a box
    // is evaluated again
    const System sys = Parse("function f; variable_group x; f = log(x) - 1;");

    Vec<complex_iv_mp> across(1);
    across << DyadicBox{-2.25, -1.75, -0.25, 0.25}.Interval();
    sys.Eval(across);
    BOOST_CHECK(sys.IntervalEvaluationMetBranchCut());

    bertini::DefaultPrecision(2 * working_digits);
    Vec<complex_mp> point(1);
    point << complex_mp(real_mp(2), real_mp(0));
    sys.Eval(point);
    bertini::DefaultPrecision(working_digits);
    BOOST_CHECK_THROW(sys.IntervalEvaluationMetBranchCut(), bertini::InvalidOperation);

    sys.Eval(across);
    BOOST_CHECK(sys.IntervalEvaluationMetBranchCut());
}

BOOST_AUTO_TEST_CASE(a_polynomial_system_meets_no_branch_cut_and_copies_report_for_themselves)
{
    const System polynomial = PolynomialSystem();
    polynomial.Jacobian(TheBox());
    BOOST_CHECK(!polynomial.IntervalEvaluationMetBranchCut());

    const System original = Parse("function f; variable_group x; f = log(x) - 1;");
    const System copy = original;
    Vec<complex_iv_mp> across(1), clear(1);
    across << DyadicBox{-2.25, -1.75, -0.25, 0.25}.Interval();
    clear << DyadicBox{1.75, 2.25, -0.25, 0.25}.Interval();
    original.Eval(across);
    copy.Eval(clear);
    BOOST_CHECK(original.IntervalEvaluationMetBranchCut());
    BOOST_CHECK(!copy.IntervalEvaluationMetBranchCut());
}


// ---- randomization with homogenizing-variable powers ----

BOOST_AUTO_TEST_CASE(a_homogenized_randomized_system_encloses)
{
    // functions of degrees 2, 1, 2 squared down to two, then homogenized: the block multiplies
    // each term by a power of the homogenizing variable, and its Jacobian gains a column
    const System over = system_interval_evaluation::OverdeterminedSystem();
    Mat<complex_mp> R(2, 3);
    R << complex_mp(real_mp("0.3"), real_mp("-1.7")), complex_mp(real_mp("2.1"), real_mp("0.9")),  complex_mp(real_mp("-0.6"), real_mp("1.3")),
         complex_mp(real_mp("1.9"), real_mp("0.2")),  complex_mp(real_mp("-0.4"), real_mp("-2.3")), complex_mp(real_mp("0.7"), real_mp("1.1"));
    System randomized = over.Randomize(R);
    randomized.Homogenize();
    BOOST_REQUIRE_EQUAL(randomized.NumVariables(), 3u);

    // the homogenizing variable gets a box too, away from 1
    const DyadicBox h_box{0.71875, 0.75, 0.40625, 0.4375};
    const std::vector<DyadicBox> boxes = {h_box, x_box, y_box};
    Vec<complex_iv_mp> box(3);
    std::vector<size_t> box_of_variable(3);
    const auto variables = randomized.Variables();
    for (Eigen::Index k = 0; k < 3; ++k)
    {
        const std::string name = variables[static_cast<size_t>(k)]->name();
        box_of_variable[static_cast<size_t>(k)] = (name == "x") ? 1 : (name == "y") ? 2 : 0;
        box(k) = boxes[box_of_variable[static_cast<size_t>(k)]].Interval();
    }

    const Vec<complex_iv_mp> G = randomized.Eval(box);
    const Mat<complex_iv_mp> DG = randomized.Jacobian(box);
    BOOST_REQUIRE_EQUAL(DG.cols(), 3);
    for (Eigen::Index i = 0; i < G.size(); ++i)
        BOOST_CHECK(NarrowerThan(G(i), 8.0));

    // the truth to 90 digits at interior points; at 90 digits the block's matrix is R exactly
    bertini::DefaultPrecision(3 * working_digits);
    size_t misses = 0, checked = 0;
    const int steps = 4;
    for (int a = 1; a < steps; ++a)
        for (int b = 1; b < steps; ++b)
            for (int c = 1; c < steps; ++c)
            {
                Vec<complex_mp> point(3);
                const int fraction[3] = {a, b, c};
                for (Eigen::Index k = 0; k < 3; ++k)
                    point(k) = boxes[box_of_variable[static_cast<size_t>(k)]].InteriorPoint(fraction[k], steps - fraction[k], steps);
                const Vec<complex_mp> g = randomized.Eval(point);
                const Mat<complex_mp> dg = randomized.Jacobian(point);
                for (Eigen::Index i = 0; i < G.size(); ++i)
                {
                    ++checked;
                    if (!contains(G(i), g(i))) ++misses;
                    for (Eigen::Index j = 0; j < 3; ++j)
                        if (!contains(DG(i, j), dg(i, j))) ++misses;
                }
            }
    BOOST_CHECK(checked > 0);
    BOOST_CHECK_EQUAL(misses, 0u);
}


// ---- copies, archives, threads ----

BOOST_AUTO_TEST_CASE(a_copy_of_a_system_evaluates_on_its_own_memory)
{
    const System sys = PolynomialSystem();
    const Vec<complex_iv_mp> first = sys.Eval(TheBox());

    const System copy = sys;
    const Vec<complex_iv_mp> from_copy = copy.Eval(TheOtherBox());
    BOOST_CHECK(EnclosesPolynomialValuesOver(from_copy, other_x_box, other_y_box));

    // the original still answers for its own box
    const Vec<complex_iv_mp> again = sys.Eval(TheBox());
    for (Eigen::Index i = 0; i < 2; ++i)
        BOOST_CHECK(identical(first(i), again(i)));
}


BOOST_AUTO_TEST_CASE(an_archived_randomized_system_evaluates_the_same_after_loading)
{
    // the block's interval matrix and the program's interval registers are not archived; both
    // are rebuilt, and must give the same enclosure
    const System over = system_interval_evaluation::OverdeterminedSystem();
    Mat<complex_mp> R(2, 3);
    R << complex_mp(real_mp("0.3"), real_mp("-1.7")), complex_mp(real_mp("2.1"), real_mp("0.9")),  complex_mp(real_mp("-0.6"), real_mp("1.3")),
         complex_mp(real_mp("1.9"), real_mp("0.2")),  complex_mp(real_mp("-0.4"), real_mp("-2.3")), complex_mp(real_mp("0.7"), real_mp("1.1"));
    const System randomized = over.Randomize(R);
    const Vec<complex_iv_mp> box = TheBox();
    const Vec<complex_iv_mp> before = randomized.Eval(box);
    const Mat<complex_iv_mp> jacobian_before = randomized.Jacobian(box);

    std::stringstream archive;
    {
        boost::archive::text_oarchive out(archive);
        out << randomized;
    }
    System loaded;
    {
        boost::archive::text_iarchive in(archive);
        in >> loaded;
    }

    const Vec<complex_iv_mp> after = loaded.Eval(box);
    const Mat<complex_iv_mp> jacobian_after = loaded.Jacobian(box);
    BOOST_REQUIRE_EQUAL(after.size(), before.size());
    for (Eigen::Index i = 0; i < before.size(); ++i)
    {
        BOOST_CHECK(identical(before(i), after(i)));
        for (Eigen::Index j = 0; j < 2; ++j)
            BOOST_CHECK(identical(jacobian_before(i, j), jacobian_after(i, j)));
    }
}


BOOST_AUTO_TEST_CASE(threads_evaluating_their_own_copies_agree_with_one_thread)
{
    // pi in the program: FLINT keeps its constants in a per-thread cache
    const System sys = Parse("function f, g; variable_group x, y; f = pi*x^2*y - 2/3; g = x*y - pi;");
    const Vec<complex_iv_mp> box = TheBox();
    const Vec<complex_iv_mp> expected_values = sys.Eval(box);
    const Mat<complex_iv_mp> expected_jacobian = sys.Jacobian(box);

    const int num_threads = 4;
    std::vector<int> disagreements(static_cast<size_t>(num_threads), 0);
    std::vector<std::thread> threads;
    for (int k = 0; k < num_threads; ++k)
        threads.emplace_back([&, k]
        {
            bertini::SetThreadPrecision(working_digits);
            {
                const System mine = sys;                     // its own memory
                for (int repeat = 0; repeat < 100; ++repeat)
                {
                    const Vec<complex_iv_mp> F = mine.Eval(box);
                    const Mat<complex_iv_mp> J = mine.Jacobian(box);
                    for (Eigen::Index i = 0; i < 2; ++i)
                    {
                        if (!identical(F(i), expected_values(i))) ++disagreements[static_cast<size_t>(k)];
                        for (Eigen::Index j = 0; j < 2; ++j)
                            if (!identical(J(i, j), expected_jacobian(i, j))) ++disagreements[static_cast<size_t>(k)];
                    }
                }
            }
            bertini::ReleaseThreadIntervalCaches();
        });
    for (auto& thread : threads)
        thread.join();

    for (int k = 0; k < num_threads; ++k)
        BOOST_CHECK_EQUAL(disagreements[static_cast<size_t>(k)], 0);
}


BOOST_AUTO_TEST_SUITE_END()

} // namespace interval_evaluation_test_tests
