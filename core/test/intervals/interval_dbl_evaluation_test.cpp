//This file is part of Bertini 2.
//
//interval_dbl_evaluation_test.cpp is free software: you can redistribute it and/or modify
//it under the terms of the GNU General Public License as published by
//the Free Software Foundation, either version 3 of the License, or
//(at your option) any later version.
//
//interval_dbl_evaluation_test.cpp is distributed in the hope that it will be useful,
//but WITHOUT ANY WARRANTY; without even the implied warranty of
//MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
//GNU General Public License for more details.
//
//You should have received a copy of the GNU General Public License
//along with interval_dbl_evaluation_test.cpp.  If not, see <http://www.gnu.org/licenses/>.
//
// Copyright(C) Bertini2 Development Team
//
// See <http://www.gnu.org/licenses/> for a copy of the license,
// as well as COPYING.  Bertini2 is provided with permitted
// additional terms in the b2/licenses/ directory.

/**
\file interval_dbl_evaluation_test.cpp

\brief Tests of evaluating a straight-line program, a System, its blocks and its patch over the
double interval type complex_iv_dbl, and of the interval storage being made only when used.

How an enclosure is checked.  A box here has dyadic ends, so its corners and its middle are
doubles, and a point made of them is held exactly at any precision.  The system is evaluated at
such a point in multiple precision at one hundred digits, which gives each value to about a
hundred digits, and the double interval enclosure over the box must contain it.  One test checks
against exact rational arithmetic instead, so that not everything rests on the point evaluation.
*/

#include <boost/test/unit_test.hpp>

#include <boost/archive/text_iarchive.hpp>
#include <boost/archive/text_oarchive.hpp>

#include <cmath>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#include "bertini2/interval_dbl.hpp"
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
namespace interval_dbl_evaluation_test_tests {


namespace {

using bertini::real_iv_dbl;
using bertini::complex_iv_dbl;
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
constexpr unsigned checking_digits = 100;

// Each test starts at a known thread precision and leaves it as it found it.
struct KnownPrecision
{
    unsigned saved;
    KnownPrecision() : saved(bertini::DefaultPrecision()) { bertini::DefaultPrecision(working_digits); }
    ~KnownPrecision() { bertini::DefaultPrecision(saved); }
};

// A rectangle with dyadic ends.
struct Box
{
    double re_lower, re_upper, im_lower, im_upper;

    complex_iv_dbl Interval() const { return complex_iv_dbl(real_iv_dbl(re_lower, re_upper), real_iv_dbl(im_lower, im_upper)); }

    complex_iv_mp MultiprecisionInterval() const
    {
        return complex_iv_mp(real_iv_mp(real_mp(re_lower), real_mp(re_upper)), real_iv_mp(real_mp(im_lower), real_mp(im_upper)));
    }

    // Its four corners and its middle: doubles, exactly.
    std::vector<complex_dbl> Samples() const
    {
        return {complex_dbl(re_lower, im_lower), complex_dbl(re_lower, im_upper), complex_dbl(re_upper, im_lower),
                complex_dbl(re_upper, im_upper), complex_dbl(0.5 * (re_lower + re_upper), 0.5 * (im_lower + im_upper))};
    }
};

// x near 5/4 + 3/8 i, y near -7/8 + 9/4 i, and a third coordinate near 23/32 + 27/64 i, each box 1/32 across.
const Box x_box{1.234375, 1.265625, 0.359375, 0.390625};
const Box y_box{-0.890625, -0.859375, 2.234375, 2.265625};
const Box h_box{0.71875, 0.75, 0.40625, 0.4375};

Vec<complex_iv_dbl> Intervals(std::vector<Box> const& boxes)
{
    Vec<complex_iv_dbl> X(static_cast<Eigen::Index>(boxes.size()));
    for (size_t k = 0; k < boxes.size(); ++k)
        X(static_cast<Eigen::Index>(k)) = boxes[k].Interval();
    return X;
}

mpq_rational Exact(double x) { return mpq_rational(x); }

System Parse(std::string const& text)
{
    System sys;
    const bool parsed = bertini::parsing::classic::parse(text.begin(), text.end(), sys);
    BOOST_REQUIRE(parsed);
    return sys;
}

// Whether the rectangle contains a value computed in multiple precision: an exact comparison of
// the number that was computed with the rectangle's ends.
bool Holds(complex_iv_dbl const& enclosure, complex_mp const& value)
{
    return contains(enclosure.real(), mpq_rational(value.real())) && contains(enclosure.imag(), mpq_rational(value.imag()));
}

double Width(complex_iv_dbl const& z)
{
    return std::max(upper(z.real()) - lower(z.real()), upper(z.imag()) - lower(z.imag()));
}

// Every point whose coordinates are samples of the boxes, as a multiprecision point at the checking precision.
template <typename Visit>
void ForEachSamplePoint(std::vector<Box> const& boxes, Visit&& visit)
{
    const size_t n = boxes.size();
    std::vector<std::vector<complex_dbl>> samples;
    for (auto const& b : boxes)
        samples.push_back(b.Samples());
    std::vector<size_t> index(n, 0);
    for (;;)
    {
        Vec<complex_mp> point(static_cast<Eigen::Index>(n));
        for (size_t k = 0; k < n; ++k)
        {
            const complex_dbl z = samples[k][index[k]];
            complex_mp entry(real_mp(z.real()), real_mp(z.imag()));
            entry.precision(checking_digits);
            point(static_cast<Eigen::Index>(k)) = entry;
        }
        visit(point);
        size_t k = 0;
        while (k < n && ++index[k] == samples[k].size())
            index[k++] = 0;
        if (k == n)
            break;
    }
}

// The values and the Jacobian of `sys` over the boxes, in double intervals, contain the values and
// the Jacobian at every sample point, and are narrower than `widest`.  Returns the number of misses.
size_t MissesOverBoxes(System const& sys, std::vector<Box> const& boxes, double widest)
{
    const Vec<complex_iv_dbl> X = Intervals(boxes);
    const Vec<complex_iv_dbl> F = sys.Eval(X);
    const Mat<complex_iv_dbl> J = sys.Jacobian(X);
    BOOST_REQUIRE_EQUAL(F.size(), static_cast<Eigen::Index>(sys.NumTotalFunctions()));
    BOOST_REQUIRE_EQUAL(J.rows(), F.size());
    BOOST_REQUIRE_EQUAL(J.cols(), X.size());

    size_t misses = 0;
    for (Eigen::Index i = 0; i < F.size(); ++i)
    {
        BOOST_CHECK_MESSAGE(is_finite(F(i)) && Width(F(i)) <= widest, "function " << i << " has an enclosure " << Width(F(i)) << " wide");
        for (Eigen::Index j = 0; j < J.cols(); ++j)
            BOOST_CHECK_MESSAGE(is_finite(J(i, j)) && Width(J(i, j)) <= widest,
                                "derivative " << i << ", " << j << " has an enclosure " << Width(J(i, j)) << " wide");
    }

    const bertini::scoped_thread_precision at_checking_digits(checking_digits);
    ForEachSamplePoint(boxes, [&](Vec<complex_mp> const& point)
    {
        const Vec<complex_mp> f = sys.Eval(point);
        const Mat<complex_mp> jac = sys.Jacobian(point);
        for (Eigen::Index i = 0; i < F.size(); ++i)
        {
            if (!Holds(F(i), f(i))) ++misses;
            for (Eigen::Index j = 0; j < J.cols(); ++j)
                if (!Holds(J(i, j), jac(i, j))) ++misses;
        }
    });
    return misses;
}

System PolynomialSystem()
{
    return Parse("function f1, f2; variable_group x, y; "
                 "f1 = x^2*y - 3*y + 7/5; "
                 "f2 = x*y^3 + (2 - 5*I)*x - 1/3;");
}

} // namespace



BOOST_FIXTURE_TEST_SUITE(interval_dbl_evaluation, KnownPrecision)


// ---- programs and systems of sums, products, quotients and integer powers ----

BOOST_AUTO_TEST_CASE(a_polynomial_program_encloses_values_and_jacobian)
{
    const System sys = PolynomialSystem();
    SLP slp(sys);
    const Vec<complex_iv_dbl> X = Intervals({x_box, y_box});
    slp.Eval(X);
    const Vec<complex_iv_dbl> F = slp.GetFuncVals<complex_iv_dbl>();
    const Mat<complex_iv_dbl> J = slp.GetJacobian<complex_iv_dbl>();
    BOOST_REQUIRE_EQUAL(F.size(), 2);
    BOOST_REQUIRE_EQUAL(J.rows(), 2);
    BOOST_REQUIRE_EQUAL(J.cols(), 2);

    // against exact rational arithmetic, at the corners and the middle of the two boxes
    size_t misses = 0, points = 0;
    for (complex_dbl const& xd : x_box.Samples())
        for (complex_dbl const& yd : y_box.Samples())
        {
            ++points;
            const mpq_rational a(xd.real()), b(xd.imag()), c(yd.real()), d(yd.imag());
            // x^2 = (a^2 - b^2) + 2ab i
            const mpq_rational x2_re = a * a - b * b, x2_im = 2 * a * b;
            // f1 = x^2 y - 3 y + 7/5
            const mpq_rational f1_re = x2_re * c - x2_im * d - 3 * c + mpq_rational(7, 5);
            const mpq_rational f1_im = x2_re * d + x2_im * c - 3 * d;
            if (!contains(F(0).real(), f1_re) || !contains(F(0).imag(), f1_im)) ++misses;
            // d f1 / dx = 2 x y,  d f1 / dy = x^2 - 3
            if (!contains(J(0, 0).real(), 2 * (a * c - b * d)) || !contains(J(0, 0).imag(), 2 * (a * d + b * c))) ++misses;
            if (!contains(J(0, 1).real(), x2_re - 3) || !contains(J(0, 1).imag(), x2_im)) ++misses;
            // y^3 = (c^3 - 3 c d^2) + (3 c^2 d - d^3) i
            const mpq_rational y3_re = c * c * c - 3 * c * d * d, y3_im = 3 * c * c * d - d * d * d;
            // f2 = x y^3 + (2 - 5i) x - 1/3
            const mpq_rational f2_re = a * y3_re - b * y3_im + 2 * a + 5 * b - mpq_rational(1, 3);
            const mpq_rational f2_im = a * y3_im + b * y3_re + 2 * b - 5 * a;
            if (!contains(F(1).real(), f2_re) || !contains(F(1).imag(), f2_im)) ++misses;
            // d f2 / dx = y^3 + (2 - 5i)
            if (!contains(J(1, 0).real(), y3_re + 2) || !contains(J(1, 0).imag(), y3_im - 5)) ++misses;
        }
    BOOST_CHECK_EQUAL(points, 25u);
    BOOST_CHECK_EQUAL(misses, 0u);
    for (Eigen::Index i = 0; i < 2; ++i)
    {
        BOOST_CHECK_MESSAGE(is_finite(F(i)) && Width(F(i)) < 4.0, "function " << i << " has an enclosure " << Width(F(i)) << " wide");
        for (Eigen::Index j = 0; j < 2; ++j)
            BOOST_CHECK_MESSAGE(is_finite(J(i, j)) && Width(J(i, j)) < 4.0, "derivative has an enclosure " << Width(J(i, j)) << " wide");
    }
}

BOOST_AUTO_TEST_CASE(a_polynomial_system_encloses_at_every_sample_point)
{
    BOOST_CHECK_EQUAL(MissesOverBoxes(PolynomialSystem(), {x_box, y_box}, 4.0), 0u);
}

BOOST_AUTO_TEST_CASE(a_box_that_is_one_point_gives_enclosures_a_few_units_in_the_last_place_wide)
{
    const System sys = PolynomialSystem();
    Vec<complex_iv_dbl> X(2);
    X << complex_iv_dbl(complex_dbl(1.25, 0.375)), complex_iv_dbl(complex_dbl(-0.875, 2.25));
    const Vec<complex_iv_dbl> F = sys.Eval(X);
    const Mat<complex_iv_dbl> J = sys.Jacobian(X);
    for (Eigen::Index i = 0; i < 2; ++i)
    {
        BOOST_CHECK(Width(F(i)) < 1e-12);
        BOOST_CHECK(Width(F(i)) > 0.0);                              // rounding is accounted for
        for (Eigen::Index j = 0; j < 2; ++j)
            BOOST_CHECK(Width(J(i, j)) < 1e-12);
    }
    Vec<complex_mp> point(2);
    point << complex_mp(real_mp(1.25), real_mp(0.375)), complex_mp(real_mp(-0.875), real_mp(2.25));
    const bertini::scoped_thread_precision at_checking_digits(checking_digits);
    for (Eigen::Index i = 0; i < 2; ++i)
    {
        point(i).precision(checking_digits);
    }
    const Vec<complex_mp> f = sys.Eval(point);
    BOOST_CHECK(Holds(F(0), f(0)) && Holds(F(1), f(1)));
}

BOOST_AUTO_TEST_CASE(quotients_and_integer_powers_enclose)
{
    const System sys = Parse("function f, g, h; variable_group x, y; "
                             "f = (x^2 + 1)/(y - 3) + 1/x; "
                             "g = x^7 - y^(-2) + (x + y)^3; "
                             "h = (2*x - y/5)/(x*y + 4) + x^0;");
    BOOST_CHECK(!sys.HasTranscendentalOperation());
    BOOST_CHECK_EQUAL(MissesOverBoxes(sys, {x_box, y_box}, 16.0), 0u);
}

BOOST_AUTO_TEST_CASE(a_quotient_by_a_box_holding_zero_is_not_finite_and_does_not_throw)
{
    const System sys = Parse("function f; variable_group x; f = 1/(x - 1);");
    Vec<complex_iv_dbl> X(1);
    X << Box{0.75, 1.25, -0.25, 0.25}.Interval();
    const Vec<complex_iv_dbl> F = sys.Eval(X);
    BOOST_CHECK(!is_finite(F(0)));
    BOOST_CHECK(!is_finite(sys.Jacobian(X)(0, 0)));
}

BOOST_AUTO_TEST_CASE(a_box_that_is_not_finite_gives_values_that_are_not_finite)
{
    const System sys = PolynomialSystem();
    Vec<complex_iv_dbl> X(2);
    X << complex_iv_dbl(real_iv_dbl(1.0, std::numeric_limits<double>::infinity()), real_iv_dbl(0.5)), y_box.Interval();
    BOOST_CHECK(!is_finite(sys.Eval(X)(0)));
}


BOOST_AUTO_TEST_CASE(a_real_box_through_a_system_with_real_coefficients_stays_exactly_real)
{
    // sums, products, quotients and powers of rectangles on the real axis are on the real axis,
    // exactly: this is what lets a root be certified real in double arithmetic
    const System sys = Parse("function f, g; variable_group x, y; "
                             "f = x^3*y - 7/5*x*y^2 + 2/3; "
                             "g = (x^2 + y)/(y - 3) - x*y + 1/7;");
    Vec<complex_iv_dbl> X(2);
    X << complex_iv_dbl(real_iv_dbl(1.234375, 1.265625)), complex_iv_dbl(real_iv_dbl(-0.890625, -0.859375));
    const Vec<complex_iv_dbl> F = sys.Eval(X);
    const Mat<complex_iv_dbl> J = sys.Jacobian(X);
    for (Eigen::Index i = 0; i < 2; ++i)
    {
        BOOST_CHECK(F(i).imag() == real_iv_dbl());
        BOOST_CHECK(is_finite(F(i)) && !is_exact(F(i).real()));
        for (Eigen::Index j = 0; j < 2; ++j)
            BOOST_CHECK(J(i, j).imag() == real_iv_dbl());
    }
    // and with one complex coefficient it does not
    const System complex_coefficient = Parse("function f; variable_group x; f = x^2 + (1 + 2*I)*x;");
    Vec<complex_iv_dbl> one(1);
    one << complex_iv_dbl(real_iv_dbl(1.234375, 1.265625));
    BOOST_CHECK(!contains(complex_coefficient.Eval(one)(0).imag(), 0.0));
}


// ---- constants are enclosed, never rounded ----

BOOST_AUTO_TEST_CASE(a_rational_constant_is_enclosed)
{
    // f = x + 1/3 at the point x = 0: the value is the constant
    const System sys = Parse("function f; variable_group x; f = x + 1/3;");
    Vec<complex_iv_dbl> X(1);
    X << complex_iv_dbl(0);
    const complex_iv_dbl value = sys.Eval(X)(0);
    BOOST_CHECK(contains(value.real(), mpq_rational(1, 3)));
    BOOST_CHECK(!is_exact(value.real()));
    BOOST_CHECK(Width(value) < 1e-15);
}

BOOST_AUTO_TEST_CASE(a_decimal_literal_is_enclosed_as_the_number_the_system_holds)
{
    // 0.1 is stored at the precision it was read at, thirty digits: a number no double holds
    const System sys = Parse("function f; variable_group x; f = 0.1*x + 0.7*I;");
    Vec<complex_iv_dbl> X(1);
    X << complex_iv_dbl(1);
    const complex_iv_dbl value = sys.Eval(X)(0);

    Vec<complex_mp> one(1);
    one << complex_mp(1);
    const complex_mp held = sys.Eval(one)(0);
    BOOST_CHECK(Holds(value, held));
    BOOST_CHECK(!is_exact(value.real()) && !is_exact(value.imag()));
    BOOST_CHECK_MESSAGE(Width(value) < 1e-14, "the enclosure is " << Width(value) << " wide");
    // and it is not the double nearest one tenth, taken as a point
    BOOST_CHECK(lower(value.real()) < 0.1 || upper(value.real()) > 0.1);
}

BOOST_AUTO_TEST_CASE(an_integer_constant_is_a_point_and_a_literal_a_double_holds_is_too)
{
    const System sys = Parse("function f, g; variable_group x; f = 0*x + 37; g = 0*x + 0.375;");
    Vec<complex_iv_dbl> X(1);
    X << complex_iv_dbl(0);
    const Mat<complex_iv_dbl> J = sys.Jacobian(X);
    const Vec<complex_iv_dbl> F = sys.Eval(X);
    BOOST_CHECK(contains(F(0), complex_dbl(37, 0)));
    BOOST_CHECK(contains(F(1), complex_dbl(0.375, 0)));
    BOOST_CHECK(Width(F(0)) < 1e-12 && Width(F(1)) < 1e-12);
    (void)J;
}

BOOST_AUTO_TEST_CASE(pi_is_enclosed)
{
    const System sys = Parse("function f; variable_group x; f = pi*x;");
    BOOST_CHECK(!sys.HasTranscendentalOperation());                    // a constant, not an operation
    Vec<complex_iv_dbl> X(1);
    X << complex_iv_dbl(1);
    const complex_iv_dbl value = sys.Eval(X)(0);
    const real_iv_mp pi = bertini::PiInterval(60);
    BOOST_CHECK(Exact(lower(value.real())) <= mpq_rational(lower(pi)));
    BOOST_CHECK(mpq_rational(upper(pi)) <= Exact(upper(value.real())));
    BOOST_CHECK(Width(value) < 1e-14);
}


// ---- what the double intervals do not have ----

BOOST_AUTO_TEST_CASE(a_system_with_a_function_the_double_intervals_lack_is_refused_and_says_so)
{
    Vec<complex_iv_dbl> X(1);
    X << Box{1.25, 1.5, 0.25, 0.5}.Interval();
    Vec<complex_iv_mp> X_mp(1);
    X_mp << Box{1.25, 1.5, 0.25, 0.5}.MultiprecisionInterval();
    for (std::string const& expression : {"exp(x)", "sin(x)", "cos(x)", "tan(x)", "log(x)", "sqrt(x)",
                                          "x^(1/2)", "x^x", "2^x", "x*sqrt(2)", "x + exp(1)", "x^2 + sin(x)*x"})
    {
        const System sys = Parse("function f; variable_group x; f = " + expression + ";");
        BOOST_CHECK_MESSAGE(sys.HasTranscendentalOperation(), expression);
        BOOST_CHECK_EXCEPTION(sys.Eval(X), std::runtime_error, [](std::runtime_error const& e){
            return std::string(e.what()).find("double interval") != std::string::npos
                && std::string(e.what()).find("complex_iv_mp") != std::string::npos; });
        BOOST_CHECK_THROW(sys.Jacobian(X), std::runtime_error);
        // the multiprecision intervals evaluate it, on the same System, after the refusal
        BOOST_CHECK_MESSAGE(is_finite(sys.Eval(X_mp)(0)), expression);
        // and the refusal is repeated, not remembered as an evaluation
        BOOST_CHECK_THROW(sys.Eval(X), std::runtime_error);
    }
}

BOOST_AUTO_TEST_CASE(systems_of_field_operations_have_no_transcendental_operation)
{
    for (std::string const& expression : {"x^3 - 2", "1/x", "x^(-4) + x", "(x + 1)^5/(x - 7)", "pi*x", "x*(2/3 + 5*I)", "x^0"})
    {
        const System sys = Parse("function f; variable_group x; f = " + expression + ";");
        BOOST_CHECK_MESSAGE(!sys.HasTranscendentalOperation(), expression);
    }
    System blocks_only;
    blocks_only.AddVariableGroup(VariableGroup{bertini::node::Variable::Make("x"), bertini::node::Variable::Make("y")});
    Mat<complex_mp> forms(1, 3);
    forms << complex_mp(2), complex_mp(3), complex_mp(5);
    blocks_only.AddBlock(bertini::blocks::LinearFormsBlock(2, forms));
    BOOST_CHECK(!blocks_only.HasTranscendentalOperation());
}


// ---- one family's evaluation is not another's ----

BOOST_AUTO_TEST_CASE(a_box_already_evaluated_in_double_intervals_is_not_evaluated_again)
{
    const System sys = PolynomialSystem();
    SLP slp(sys);
    const Vec<complex_iv_dbl> X = Intervals({x_box, y_box});

    slp.Eval(X);
    const auto after_first = slp.NumEvaluations();
    const Vec<complex_iv_dbl> first = slp.GetFuncVals<complex_iv_dbl>();
    slp.GetJacobian<complex_iv_dbl>();
    slp.Eval(X);
    BOOST_CHECK_EQUAL(slp.NumEvaluations(), after_first);

    Vec<complex_iv_dbl> narrower = X;                                  // one end of one part moved
    narrower(1) = Box{-0.890625, -0.859375, 2.234375, 2.25}.Interval();
    slp.Eval(narrower);
    BOOST_CHECK_EQUAL(slp.NumEvaluations(), after_first + 1);
    BOOST_CHECK(!identical(first(0), slp.GetFuncVals<complex_iv_dbl>()(0)));
    BOOST_CHECK(contains(first(0), slp.GetFuncVals<complex_iv_dbl>()(0)) || overlaps(first(0), slp.GetFuncVals<complex_iv_dbl>()(0)));

    slp.Eval(X);
    BOOST_CHECK_EQUAL(slp.NumEvaluations(), after_first + 2);
    for (Eigen::Index i = 0; i < 2; ++i)
        BOOST_CHECK(identical(first(i), slp.GetFuncVals<complex_iv_dbl>()(i)));
}

BOOST_AUTO_TEST_CASE(the_four_number_families_interleave_on_one_memory)
{
    const System sys = PolynomialSystem();
    SLP slp(sys);
    const Vec<complex_iv_dbl> X = Intervals({x_box, y_box});
    Vec<complex_iv_mp> X_mp(2);
    X_mp << x_box.MultiprecisionInterval(), y_box.MultiprecisionInterval();
    Vec<complex_dbl> point_dbl(2);
    point_dbl << complex_dbl(1.25, 0.375), complex_dbl(-0.875, 2.25);
    Vec<complex_mp> point_mp(2);
    point_mp << complex_mp(real_mp(1.25), real_mp(0.375)), complex_mp(real_mp(-0.875), real_mp(2.25));

    slp.Eval(X);
    const Vec<complex_iv_dbl> first = slp.GetFuncVals<complex_iv_dbl>();
    const auto after_box = slp.NumEvaluations();

    slp.Eval(point_dbl);
    slp.Eval(point_mp);
    slp.Eval(X_mp);
    BOOST_CHECK_EQUAL(slp.NumEvaluations(), after_box + 3);
    const Vec<complex_dbl> value_dbl = slp.GetFuncVals<complex_dbl>();
    const Vec<complex_mp> value_mp = slp.GetFuncVals<complex_mp>();
    const Vec<complex_iv_mp> value_iv_mp = slp.GetFuncVals<complex_iv_mp>();
    const Vec<complex_iv_dbl> second = slp.GetFuncVals<complex_iv_dbl>();     // read, not computed again
    BOOST_CHECK_EQUAL(slp.NumEvaluations(), after_box + 3);

    for (Eigen::Index i = 0; i < 2; ++i)
    {
        BOOST_CHECK(identical(first(i), second(i)));
        BOOST_CHECK(Holds(first(i), value_mp(i)));                     // the point is in the box
        BOOST_CHECK(contains(first(i), value_dbl(i)) || std::abs(value_dbl(i) - complex_dbl(value_mp(i))) < 1e-12);
        BOOST_CHECK(contains(value_iv_mp(i), value_mp(i)));
        // the two interval families enclose the same set of values
        BOOST_CHECK(overlaps(complex_iv_dbl(value_iv_mp(i)), first(i)));
    }

    // a change of the multiprecision families' precision leaves the double interval outputs current
    bertini::DefaultPrecision(2 * working_digits);
    Vec<complex_mp> point_at_sixty(2);
    point_at_sixty << complex_mp(real_mp(1.25), real_mp(0.375)), complex_mp(real_mp(-0.875), real_mp(2.25));
    slp.Eval(point_at_sixty);
    bertini::DefaultPrecision(working_digits);
    const auto after_precision_change = slp.NumEvaluations();
    slp.Eval(X);
    BOOST_CHECK_EQUAL(slp.NumEvaluations(), after_precision_change);
    BOOST_CHECK(identical(first(0), slp.GetFuncVals<complex_iv_dbl>()(0)));
}

BOOST_AUTO_TEST_CASE(an_evaluation_over_double_intervals_leaves_the_precision_alone)
{
    const System sys = PolynomialSystem();
    bertini::DefaultPrecision(47);
    const Vec<complex_iv_dbl> F = sys.Eval(Intervals({x_box, y_box}));
    BOOST_CHECK_EQUAL(bertini::DefaultPrecision(), 47u);
    BOOST_CHECK_EQUAL(bertini::ThreadPrecision(), 47u);
    BOOST_CHECK(is_finite(F(0)));
}


// ---- interval storage is made by the first use, and only for the family used ----

BOOST_AUTO_TEST_CASE(a_program_holds_no_interval_registers_until_it_is_evaluated_over_intervals)
{
    const System sys = PolynomialSystem();
    SLP slp(sys);
    BOOST_CHECK(slp.NumRegisters<complex_dbl>() > 0);
    BOOST_CHECK_EQUAL(slp.NumRegisters<complex_mp>(), slp.NumRegisters<complex_dbl>());
    BOOST_CHECK_EQUAL(slp.NumRegisters<complex_iv_mp>(), 0u);
    BOOST_CHECK_EQUAL(slp.NumRegisters<real_iv_mp>(), 0u);
    BOOST_CHECK_EQUAL(slp.NumRegisters<complex_iv_dbl>(), 0u);
    BOOST_CHECK_EQUAL(slp.NumRegisters<real_iv_dbl>(), 0u);

    Vec<complex_dbl> point_dbl(2);
    point_dbl << complex_dbl(1.25, 0.375), complex_dbl(-0.875, 2.25);
    Vec<complex_mp> point_mp(2);
    point_mp << complex_mp(real_mp(1.25), real_mp(0.375)), complex_mp(real_mp(-0.875), real_mp(2.25));
    slp.Eval(point_dbl);
    slp.Eval(point_mp);
    slp.GetJacobian<complex_mp>();
    BOOST_CHECK_EQUAL(slp.NumRegisters<complex_iv_mp>(), 0u);          // points made no interval registers
    BOOST_CHECK_EQUAL(slp.NumRegisters<complex_iv_dbl>(), 0u);

    slp.Eval(Intervals({x_box, y_box}));
    BOOST_CHECK_EQUAL(slp.NumRegisters<complex_iv_dbl>(), slp.NumRegisters<complex_dbl>());
    BOOST_CHECK_EQUAL(slp.NumRegisters<real_iv_dbl>(), slp.NumRegisters<complex_dbl>());
    BOOST_CHECK_EQUAL(slp.NumRegisters<complex_iv_mp>(), 0u);          // one family's use is not the other's

    Vec<complex_iv_mp> X_mp(2);
    X_mp << x_box.MultiprecisionInterval(), y_box.MultiprecisionInterval();
    slp.Eval(X_mp);
    BOOST_CHECK_EQUAL(slp.NumRegisters<complex_iv_mp>(), slp.NumRegisters<complex_dbl>());
    BOOST_CHECK_EQUAL(slp.NumRegisters<real_iv_mp>(), slp.NumRegisters<complex_dbl>());
}

BOOST_AUTO_TEST_CASE(a_copy_of_a_program_carries_what_the_original_held_and_a_loaded_one_holds_none)
{
    const System sys = PolynomialSystem();
    SLP slp(sys);
    const Vec<complex_iv_dbl> X = Intervals({x_box, y_box});
    slp.Eval(X);
    const Vec<complex_iv_dbl> original = slp.GetFuncVals<complex_iv_dbl>();

    SLP copy = slp;
    BOOST_CHECK_EQUAL(copy.NumRegisters<complex_iv_dbl>(), slp.NumRegisters<complex_iv_dbl>());
    copy.Eval(X);
    BOOST_CHECK(identical(copy.GetFuncVals<complex_iv_dbl>()(0), original(0)));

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
    BOOST_CHECK_EQUAL(loaded.NumRegisters<complex_iv_dbl>(), 0u);
    BOOST_CHECK_EQUAL(loaded.NumRegisters<complex_iv_mp>(), 0u);
    loaded.Eval(X);
    for (Eigen::Index i = 0; i < 2; ++i)
        BOOST_CHECK(identical(loaded.GetFuncVals<complex_iv_dbl>()(i), original(i)));
}

BOOST_AUTO_TEST_CASE(a_block_makes_the_interval_copy_of_its_coefficients_at_its_first_evaluation_over_that_family)
{
    using bertini::blocks::LinearFormsBlock;
    using bertini::blocks::ProductsOfLinearsBlock;
    Mat<complex_mp> forms(2, 3);
    forms << complex_mp(real_mp(2), real_mp(1)), complex_mp(3),  complex_mp(5),
             complex_mp(1),                      complex_mp(-4), complex_mp(real_mp(1), real_mp(-2));
    const LinearFormsBlock linear(2, forms);
    const ProductsOfLinearsBlock products(2, std::vector<Mat<complex_mp>>{forms, forms});

    BOOST_CHECK(!linear.HoldsIntervalCopy<complex_iv_mp>() && !linear.HoldsIntervalCopy<complex_iv_dbl>());
    BOOST_CHECK(!products.HoldsIntervalCopy<complex_iv_mp>() && !products.HoldsIntervalCopy<complex_iv_dbl>());

    // point evaluations make none
    Vec<complex_dbl> point_dbl(2);
    point_dbl << complex_dbl(1.25, 0.375), complex_dbl(-0.875, 2.25);
    Vec<complex_mp> point_mp(2);
    point_mp << complex_mp(real_mp(1.25), real_mp(0.375)), complex_mp(real_mp(-0.875), real_mp(2.25));
    Vec<complex_dbl> out_dbl(2);
    Vec<complex_mp> out_mp(2);
    linear.EvalInPlace<complex_dbl>(out_dbl, point_dbl, complex_dbl(0));
    linear.EvalInPlace<complex_mp>(out_mp, point_mp, complex_mp(0));
    products.EvalInPlace<complex_dbl>(out_dbl, point_dbl, complex_dbl(0));
    products.EvalInPlace<complex_mp>(out_mp, point_mp, complex_mp(0));
    BOOST_CHECK(!linear.HoldsIntervalCopy<complex_iv_mp>() && !linear.HoldsIntervalCopy<complex_iv_dbl>());
    BOOST_CHECK(!products.HoldsIntervalCopy<complex_iv_mp>() && !products.HoldsIntervalCopy<complex_iv_dbl>());

    // the double intervals make the double interval copy, and only it
    const Vec<complex_iv_dbl> X = Intervals({x_box, y_box});
    Vec<complex_iv_dbl> out(2);
    linear.EvalInPlace<complex_iv_dbl>(out, X, complex_iv_dbl(0));
    products.EvalInPlace<complex_iv_dbl>(out, X, complex_iv_dbl(0));
    BOOST_CHECK(linear.HoldsIntervalCopy<complex_iv_dbl>() && !linear.HoldsIntervalCopy<complex_iv_mp>());
    BOOST_CHECK(products.HoldsIntervalCopy<complex_iv_dbl>() && !products.HoldsIntervalCopy<complex_iv_mp>());

    // and the multiprecision intervals theirs
    Vec<complex_iv_mp> X_mp(2), out_iv_mp(2);
    X_mp << x_box.MultiprecisionInterval(), y_box.MultiprecisionInterval();
    linear.EvalInPlace<complex_iv_mp>(out_iv_mp, X_mp, complex_iv_mp(0));
    products.EvalInPlace<complex_iv_mp>(out_iv_mp, X_mp, complex_iv_mp(0));
    BOOST_CHECK(linear.HoldsIntervalCopy<complex_iv_mp>() && products.HoldsIntervalCopy<complex_iv_mp>());
}

BOOST_AUTO_TEST_CASE(a_block_forgets_its_interval_copies_when_its_coefficients_change_and_makes_them_again)
{
    // homogenizing a linear-forms block folds its constant column onto the new variable: the
    // coefficients change shape, and a copy made before is not a copy of them
    using bertini::node::Variable;
    System sys;
    auto x = Variable::Make("x");
    auto y = Variable::Make("y");
    sys.AddVariableGroup(VariableGroup{x, y});
    Mat<complex_mp> forms(2, 3);
    forms << complex_mp(real_mp(2), real_mp(1)), complex_mp(3),  complex_mp(5),
             complex_mp(1),                      complex_mp(-4), complex_mp(real_mp(1), real_mp(-2));
    sys.AddBlock(bertini::blocks::LinearFormsBlock(2, forms));

    BOOST_CHECK_EQUAL(MissesOverBoxes(sys, {x_box, y_box}, 1.0), 0u);   // makes the copy
    sys.Homogenize();
    BOOST_REQUIRE_EQUAL(sys.NumVariables(), 3u);
    BOOST_CHECK_EQUAL(MissesOverBoxes(sys, {h_box, x_box, y_box}, 1.0), 0u);
}

BOOST_AUTO_TEST_CASE(a_patch_makes_the_interval_copy_of_its_coefficients_for_the_family_used)
{
    const bertini::Patch patch(std::vector<unsigned>{2, 3});
    BOOST_CHECK(!patch.HoldsIntervalCoefficients<complex_iv_mp>() && !patch.HoldsIntervalCoefficients<complex_iv_dbl>());

    const std::vector<Box> boxes = {h_box, x_box, y_box, Box{-3.03125, -3.0, 2.0, 2.03125}, Box{4.0, 4.03125, -1.03125, -1.0}};
    const Vec<complex_iv_dbl> X = Intervals(boxes);
    const Vec<complex_iv_dbl> values = patch.Eval(X);
    BOOST_CHECK(patch.HoldsIntervalCoefficients<complex_iv_dbl>());
    BOOST_CHECK(!patch.HoldsIntervalCoefficients<complex_iv_mp>());

    Vec<complex_iv_mp> X_mp(5);
    for (Eigen::Index k = 0; k < 5; ++k)
        X_mp(k) = boxes[static_cast<size_t>(k)].MultiprecisionInterval();
    patch.Eval(X_mp);
    BOOST_CHECK(patch.HoldsIntervalCoefficients<complex_iv_mp>());
    BOOST_CHECK_EQUAL(values.size(), 2);
}


// ---- the blocks and the patch enclose ----

BOOST_AUTO_TEST_CASE(a_patch_on_its_own_encloses_over_two_variable_groups)
{
    const bertini::Patch patch(std::vector<unsigned>{2, 3});
    const std::vector<Box> boxes = {h_box, x_box, y_box, Box{-3.03125, -3.0, 2.0, 2.03125}, Box{4.0, 4.03125, -1.03125, -1.0}};
    const Vec<complex_iv_dbl> X = Intervals(boxes);
    const Vec<complex_iv_dbl> values = patch.Eval(X);
    const Mat<complex_iv_dbl> J = patch.Jacobian(X);
    BOOST_REQUIRE_EQUAL(values.size(), 2);
    BOOST_REQUIRE_EQUAL(J.rows(), 2);
    BOOST_REQUIRE_EQUAL(J.cols(), 5);

    // the random coefficients are no doubles: their enclosures hold them and are not points
    const auto c = patch.Coefficients();
    for (Eigen::Index j = 0; j < 2; ++j)
    {
        BOOST_CHECK(Holds(J(0, j), c[0](j)));
        BOOST_CHECK(!is_exact(J(0, j)));
        BOOST_CHECK(Width(J(0, j)) < 1e-14);
        BOOST_CHECK(J(1, j) == complex_iv_dbl(0));
    }
    for (Eigen::Index j = 0; j < 3; ++j)
    {
        BOOST_CHECK(Holds(J(1, 2 + j), c[1](j)));
        BOOST_CHECK(J(0, 2 + j) == complex_iv_dbl(0));
    }

    size_t misses = 0;
    const bertini::scoped_thread_precision at_checking_digits(checking_digits);
    ForEachSamplePoint(boxes, [&](Vec<complex_mp> const& point)
    {
        const Vec<complex_mp> exact = patch.Eval(point);
        if (!Holds(values(0), exact(0)) || !Holds(values(1), exact(1))) ++misses;
    });
    BOOST_CHECK_EQUAL(misses, 0u);
    BOOST_CHECK(Width(values(0)) < 1.0 && Width(values(1)) < 1.0);
}

BOOST_AUTO_TEST_CASE(a_patched_homogenized_system_encloses)
{
    System sys = PolynomialSystem();
    sys.Homogenize();
    sys.AutoPatch();
    BOOST_REQUIRE_EQUAL(sys.NumVariables(), 3u);
    BOOST_REQUIRE_EQUAL(sys.NumTotalFunctions(), 3u);
    BOOST_CHECK(!sys.HasTranscendentalOperation());
    BOOST_CHECK_EQUAL(MissesOverBoxes(sys, {h_box, x_box, y_box}, 4.0), 0u);
}

BOOST_AUTO_TEST_CASE(a_products_of_linears_block_encloses)
{
    // f = (2 x + 3 y + 5)(7 x - 4 y + 6) and g = (x - y)(x + y + 1)(3 x + 2)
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
    BOOST_CHECK_EQUAL(MissesOverBoxes(sys, {x_box, y_box}, 16.0), 0u);
}

BOOST_AUTO_TEST_CASE(a_products_of_linears_block_encloses_coefficients_no_double_holds)
{
    // factors with coefficients like 1/3 at fifty digits: the double interval copy must enclose
    // them, and a copy rounded to doubles and taken as points would not
    using bertini::node::Variable;
    bertini::DefaultPrecision(50);
    System sys;
    sys.AddVariableGroup(VariableGroup{Variable::Make("x"), Variable::Make("y")});
    Mat<complex_mp> factors(2, 3);
    factors << complex_mp(real_mp(1) / real_mp(3), real_mp(2) / real_mp(7)), complex_mp(real_mp(-5) / real_mp(9)), complex_mp(real_mp(1) / real_mp(11)),
               complex_mp(real_mp(3) / real_mp(13)), complex_mp(real_mp(1) / real_mp(17), real_mp(-1) / real_mp(19)), complex_mp(real_mp(2) / real_mp(3));
    sys.AddBlock(bertini::blocks::ProductsOfLinearsBlock(2, std::vector<Mat<complex_mp>>{factors}));
    bertini::DefaultPrecision(working_digits);

    // over a box that is one point the enclosure is a few units in the last place wide, so a
    // coefficient rounded to a double would put the value outside it
    Vec<complex_iv_dbl> X(2);
    X << complex_iv_dbl(complex_dbl(1.25, 0.375)), complex_iv_dbl(complex_dbl(-0.875, 2.25));
    const Vec<complex_iv_dbl> F = sys.Eval(X);
    BOOST_CHECK(Width(F(0)) < 1e-13);

    const bertini::scoped_thread_precision at_checking_digits(checking_digits);
    Vec<complex_mp> point(2);
    point << complex_mp(real_mp(1.25), real_mp(0.375)), complex_mp(real_mp(-0.875), real_mp(2.25));
    point(0).precision(checking_digits);
    point(1).precision(checking_digits);
    const Vec<complex_mp> exact = sys.Eval(point);
    BOOST_CHECK(Holds(F(0), exact(0)));
}

BOOST_AUTO_TEST_CASE(a_linear_forms_block_encloses_and_its_jacobian_is_its_coefficients)
{
    using bertini::node::Variable;
    System sys;
    sys.AddVariableGroup(VariableGroup{Variable::Make("x"), Variable::Make("y")});
    Mat<complex_mp> forms(2, 3);
    forms << complex_mp(real_mp(2), real_mp(1)), complex_mp(3),  complex_mp(5),
             complex_mp(1),                      complex_mp(-4), complex_mp(real_mp(1), real_mp(-2));
    sys.AddBlock(bertini::blocks::LinearFormsBlock(2, forms));
    BOOST_CHECK_EQUAL(MissesOverBoxes(sys, {x_box, y_box}, 1.0), 0u);

    // coefficients a double holds come through as the points they are
    const Mat<complex_iv_dbl> J = sys.Jacobian(Intervals({x_box, y_box}));
    BOOST_CHECK(J(0, 0) == complex_iv_dbl(complex_dbl(2, 1)));
    BOOST_CHECK(J(0, 1) == complex_iv_dbl(3));
    BOOST_CHECK(J(1, 0) == complex_iv_dbl(1));
    BOOST_CHECK(J(1, 1) == complex_iv_dbl(-4));
}

BOOST_AUTO_TEST_CASE(a_randomized_homogenized_system_encloses)
{
    // degrees 2, 1, 2 squared down to two by a matrix of decimals no double holds, then homogenized
    const System over = Parse("function f0, f1, f2; variable_group x, y; "
                              "f0 = x^2 + y^2 - 6; f1 = 3*x - 2*y; f2 = 2*x*y - 5;");
    Mat<complex_mp> R(2, 3);
    R << complex_mp(real_mp("0.3"), real_mp("-1.7")), complex_mp(real_mp("2.1"), real_mp("0.9")),  complex_mp(real_mp("-0.6"), real_mp("1.3")),
         complex_mp(real_mp("1.9"), real_mp("0.2")),  complex_mp(real_mp("-0.4"), real_mp("-2.3")), complex_mp(real_mp("0.7"), real_mp("1.1"));
    System randomized = over.Randomize(R);
    BOOST_CHECK(!randomized.HasTranscendentalOperation());
    BOOST_CHECK_EQUAL(MissesOverBoxes(randomized, {x_box, y_box}, 8.0), 0u);

    randomized.Homogenize();
    BOOST_REQUIRE_EQUAL(randomized.NumVariables(), 3u);
    // the variable ordering puts the homogenizing variable somewhere; every coordinate gets a box
    std::vector<Box> boxes(3);
    const auto variables = randomized.Variables();
    for (size_t k = 0; k < 3; ++k)
    {
        const std::string name = variables[k]->name();
        boxes[k] = (name == "x") ? x_box : (name == "y") ? y_box : h_box;
    }
    BOOST_CHECK_EQUAL(MissesOverBoxes(randomized, boxes, 16.0), 0u);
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
    BOOST_CHECK(!blend.HasTranscendentalOperation());

    const Box t_box{0.25, 0.5, -0.125, 0.125};
    const Vec<complex_iv_dbl> X = Intervals({x_box, y_box});
    Vec<complex_iv_dbl> value(1), time_derivative(1);
    Mat<complex_iv_dbl> J(1, 2);
    blend.EvalInPlace<complex_iv_dbl>(value, X, t_box.Interval());
    blend.JacobianInPlace<complex_iv_dbl>(J, X, t_box.Interval());
    blend.TimeDerivInPlace<complex_iv_dbl>(time_derivative, X, t_box.Interval());
    BOOST_CHECK(is_finite(value(0)) && is_finite(J(0, 0)) && is_finite(J(0, 1)) && is_finite(time_derivative(0)));
    BOOST_CHECK_MESSAGE(Width(value(0)) < 4.0, "the enclosure is " << Width(value(0)) << " wide");

    // exactly, at the corners and middles of the three boxes
    size_t misses = 0;
    for (complex_dbl const& xd : x_box.Samples())
        for (complex_dbl const& yd : y_box.Samples())
            for (complex_dbl const& td : t_box.Samples())
            {
                const mpq_rational a(xd.real()), b(xd.imag()), c(yd.real()), d(yd.imag()), p(td.real()), q(td.imag());
                // u = x + 2y, v = x y, H = (1 - t) u + t v
                const mpq_rational u_re = a + 2 * c, u_im = b + 2 * d, v_re = a * c - b * d, v_im = a * d + b * c;
                const mpq_rational H_re = (1 - p) * u_re + q * u_im + p * v_re - q * v_im;
                const mpq_rational H_im = (1 - p) * u_im - q * u_re + p * v_im + q * v_re;
                if (!contains(value(0).real(), H_re) || !contains(value(0).imag(), H_im)) ++misses;
                // dH/dt = v - u
                if (!contains(time_derivative(0).real(), v_re - u_re) || !contains(time_derivative(0).imag(), v_im - u_im)) ++misses;
                // dH/dx = (1 - t) + t y
                if (!contains(J(0, 0).real(), (1 - p) + p * c - q * d) || !contains(J(0, 0).imag(), -q + p * d + q * c)) ++misses;
                // dH/dy = 2 (1 - t) + t x
                if (!contains(J(0, 1).real(), 2 * (1 - p) + p * a - q * b) || !contains(J(0, 1).imag(), -2 * q + p * b + q * a)) ++misses;
            }
    BOOST_CHECK_EQUAL(misses, 0u);
}

BOOST_AUTO_TEST_CASE(a_total_degree_start_system_encloses_near_a_start_point)
{
    System target = PolynomialSystem();
    target.Homogenize();
    target.AutoPatch();
    const bertini::start_system::TotalDegreeLinearProduct start(target);
    BOOST_REQUIRE(start.NumStartPoints() > 0);
    BOOST_CHECK(!start.HasTranscendentalOperation());

    // a box 2^-30 across around the double nearest each coordinate of a start point
    const Vec<complex_dbl> point = start.StartPoint<complex_dbl>(0);
    const double r = std::ldexp(1.0, -31);
    Vec<complex_iv_dbl> X(point.size());
    Vec<complex_mp> center(point.size());
    for (Eigen::Index k = 0; k < point.size(); ++k)
    {
        X(k) = complex_iv_dbl(real_iv_dbl(point(k).real() - r, point(k).real() + r), real_iv_dbl(point(k).imag() - r, point(k).imag() + r));
        center(k) = complex_mp(real_mp(point(k).real()), real_mp(point(k).imag()));
    }
    const Vec<complex_iv_dbl> F = start.Eval(X);
    const Mat<complex_iv_dbl> J = start.Jacobian(X);

    const bertini::scoped_thread_precision at_checking_digits(checking_digits);
    for (Eigen::Index k = 0; k < center.size(); ++k)
        center(k).precision(checking_digits);
    const Vec<complex_mp> f = start.Eval(center);
    const Mat<complex_mp> jac = start.Jacobian(center);
    for (Eigen::Index i = 0; i < F.size(); ++i)
    {
        BOOST_CHECK(Holds(F(i), f(i)));
        BOOST_CHECK(Width(F(i)) < 1e-4);
        for (Eigen::Index j = 0; j < J.cols(); ++j)
            BOOST_CHECK(Holds(J(i, j), jac(i, j)));
    }
}

BOOST_AUTO_TEST_CASE(an_archived_system_evaluates_the_same_over_double_intervals_after_loading_and_so_does_a_copy)
{
    System sys = PolynomialSystem();
    sys.Homogenize();
    sys.AutoPatch();
    const Vec<complex_iv_dbl> X = Intervals({h_box, x_box, y_box});
    const Vec<complex_iv_dbl> F = sys.Eval(X);
    const Mat<complex_iv_dbl> J = sys.Jacobian(X);

    const System copy = sys;
    const Vec<complex_iv_dbl> F_copy = copy.Eval(X);

    std::stringstream archive;
    {
        boost::archive::text_oarchive out(archive);
        out << sys;
    }
    System loaded;
    {
        boost::archive::text_iarchive in(archive);
        in >> loaded;
    }
    const Vec<complex_iv_dbl> F_loaded = loaded.Eval(X);
    const Mat<complex_iv_dbl> J_loaded = loaded.Jacobian(X);
    for (Eigen::Index i = 0; i < F.size(); ++i)
    {
        BOOST_CHECK(identical(F(i), F_copy(i)));
        BOOST_CHECK(identical(F(i), F_loaded(i)));
        for (Eigen::Index j = 0; j < J.cols(); ++j)
            BOOST_CHECK(identical(J(i, j), J_loaded(i, j)));
    }
}

BOOST_AUTO_TEST_CASE(evaluating_with_no_box_staged_and_with_a_box_of_the_wrong_length_throws)
{
    const System sys = PolynomialSystem();
    BOOST_CHECK_THROW(sys.Eval<complex_iv_dbl>(), std::runtime_error);
    Vec<complex_iv_dbl> too_short(1);
    too_short << x_box.Interval();
    BOOST_CHECK_THROW(sys.Eval(too_short), std::runtime_error);
}


BOOST_AUTO_TEST_SUITE_END()

} // namespace interval_dbl_evaluation_test_tests
