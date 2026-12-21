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
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#include "bertini2/interval_mp.hpp"
#include "bertini2/system/straight_line_program.hpp"
#include "bertini2/system/system.hpp"
#include "bertini2/system/blocks/linear_forms_block.hpp"
#include "bertini2/system/blocks/products_of_linears_block.hpp"
#include "bertini2/io/parsing/system_parsers.hpp"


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


BOOST_AUTO_TEST_CASE(a_patched_system_refuses)
{
    System sys = PolynomialSystem();
    sys.Homogenize();
    sys.AutoPatch();

    Vec<complex_iv_mp> box(static_cast<Eigen::Index>(sys.NumVariables()));
    for (Eigen::Index k = 0; k < box.size(); ++k)
        box(k) = x_box.Interval();

    const std::string from_eval = RefusalOf([&]{ sys.Eval(box); });
    const std::string from_jacobian = RefusalOf([&]{ sys.Jacobian(box); });
    BOOST_CHECK_EQUAL(from_eval, "interval evaluation is not yet supported for a patched system");
    BOOST_CHECK_EQUAL(from_jacobian, "interval evaluation is not yet supported for a patched system");

    // the point types are unaffected
    Vec<complex_mp> point(box.size());
    for (Eigen::Index k = 0; k < point.size(); ++k)
        point(k) = complex_mp(real_mp(1.25), real_mp(0.375));
    BOOST_CHECK_NO_THROW(sys.Eval(point));
}


BOOST_AUTO_TEST_CASE(a_products_of_linears_block_refuses)
{
    using bertini::node::Variable;
    System sys;
    sys.AddVariableGroup(VariableGroup{Variable::Make("x"), Variable::Make("y")});
    Mat<complex_mp> factors(2, 3);
    factors << complex_mp(2), complex_mp(3),  complex_mp(5),
               complex_mp(7), complex_mp(-4), complex_mp(6);
    sys.AddBlock(bertini::blocks::ProductsOfLinearsBlock(2, std::vector<Mat<complex_mp>>{factors}));

    const Vec<complex_iv_mp> box = TheBox();
    BOOST_CHECK_EQUAL(RefusalOf([&]{ sys.Eval(box); }),
        "interval evaluation is not yet supported for a products-of-linears block");
    BOOST_CHECK_EQUAL(RefusalOf([&]{ sys.Jacobian(box); }),
        "interval evaluation is not yet supported for a products-of-linears block");
}


BOOST_AUTO_TEST_CASE(a_linear_forms_block_refuses)
{
    using bertini::node::Variable;
    System sys;
    sys.AddVariableGroup(VariableGroup{Variable::Make("x"), Variable::Make("y")});
    Mat<complex_mp> forms(1, 3);
    forms << complex_mp(2), complex_mp(3), complex_mp(5);
    sys.AddBlock(bertini::blocks::LinearFormsBlock(2, forms));

    const Vec<complex_iv_mp> box = TheBox();
    BOOST_CHECK_EQUAL(RefusalOf([&]{ sys.Eval(box); }),
        "interval evaluation is not yet supported for a linear-forms block");
    BOOST_CHECK_EQUAL(RefusalOf([&]{ sys.Jacobian(box); }),
        "interval evaluation is not yet supported for a linear-forms block");
}


BOOST_AUTO_TEST_SUITE_END()
