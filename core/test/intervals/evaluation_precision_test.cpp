//This file is part of Bertini 2.
//
//evaluation_precision_test.cpp is free software: you can redistribute it and/or modify
//it under the terms of the GNU General Public License as published by
//the Free Software Foundation, either version 3 of the License, or
//(at your option) any later version.
//
//evaluation_precision_test.cpp is distributed in the hope that it will be useful,
//but WITHOUT ANY WARRANTY; without even the implied warranty of
//MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
//GNU General Public License for more details.
//
//You should have received a copy of the GNU General Public License
//along with evaluation_precision_test.cpp.  If not, see <http://www.gnu.org/licenses/>.
//
// Copyright(C) Bertini2 Development Team
//
// See <http://www.gnu.org/licenses/> for a copy of the license,
// as well as COPYING.  Bertini2 is provided with permitted
// additional terms in the b2/licenses/ directory.

// An evaluation leaves the precision of its caller alone (#572).
//
// A System evaluates at the precision of the point it is handed.  Doing so is not a request to
// change the precision new numbers are made at: after an evaluation, the default precision and
// the thread's precision are what they were, whether or not the evaluation was the system's first
// (the one that compiles it).  And what an evaluation returns does not depend on the precision in
// force around it.

#include <boost/test/unit_test.hpp>

#include <string>
#include <thread>
#include <vector>

#include "bertini2/interval_mp.hpp"
#include "bertini2/system/straight_line_program.hpp"
#include "bertini2/system/system.hpp"
#include "bertini2/system/start/total_degree_linear_product.hpp"
#include "bertini2/nag_algorithms/newton_refine.hpp"
#include "bertini2/io/parsing/system_parsers.hpp"

// This file's helpers and tests, in a namespace of their own so that test files can share a
// translation unit (unity batches, ADR-0106).
namespace evaluation_precision_test_tests {


namespace {

using bertini::complex_mp;
using bertini::complex_iv_mp;
using bertini::real_iv_mp;
using bertini::real_mp;
using bertini::System;
template <typename T> using Vec = bertini::Vec<T>;
template <typename T> using Mat = bertini::Mat<T>;

constexpr unsigned ambient_digits = 30;
constexpr unsigned point_digits = 70;

// Each test starts at a known precision and leaves the precision as it found it.
struct KnownPrecision
{
    unsigned saved;
    KnownPrecision() : saved(bertini::DefaultPrecision()) { bertini::DefaultPrecision(ambient_digits); }
    ~KnownPrecision() { bertini::DefaultPrecision(saved); }
};

System Parse(std::string const& text)
{
    System sys;
    const bool parsed = bertini::parsing::classic::parse(text.begin(), text.end(), sys);
    BOOST_REQUIRE(parsed);
    return sys;
}

// The three things a caller can observe of the precision in force.
struct PrecisionInForce
{
    unsigned default_digits;
    unsigned thread_digits;
    unsigned digits_of_a_new_number;
};

PrecisionInForce InForce()
{
    return {static_cast<unsigned>(bertini::DefaultPrecision()), bertini::ThreadPrecision(), complex_mp(1).precision()};
}

void CheckInForce(unsigned default_digits, unsigned thread_digits, std::string const& after)
{
    const PrecisionInForce now = InForce();
    BOOST_CHECK_MESSAGE(now.default_digits == default_digits, "after " << after << ": the default precision is " << now.default_digits << ", was " << default_digits);
    BOOST_CHECK_MESSAGE(now.thread_digits == thread_digits, "after " << after << ": the thread's precision is " << now.thread_digits << ", was " << thread_digits);
    BOOST_CHECK_MESSAGE(now.digits_of_a_new_number == thread_digits, "after " << after << ": a new number has " << now.digits_of_a_new_number << " digits, not " << thread_digits);
}

// A point with every coordinate at `digits`, whatever the precision in force: coordinate k is
// (3 k + 2) / 7 + i (k + 1) / 9, correctly rounded at `digits`.
Vec<complex_mp> PointAt(Eigen::Index n, unsigned digits)
{
    Vec<complex_mp> point(n);
    for (Eigen::Index k = 0; k < n; ++k)
        point(k) = mid(complex_iv_mp(real_iv_mp(bertini::mpq_rational(3 * k + 2, 7), digits),
                                     real_iv_mp(bertini::mpq_rational(k + 1, 9), digits)));
    return point;
}

Vec<complex_iv_mp> BoxAt(Eigen::Index n, unsigned digits)
{
    const Vec<complex_mp> point = PointAt(n, digits);
    Vec<complex_iv_mp> box(n);
    for (Eigen::Index k = 0; k < n; ++k)
        box(k) = complex_iv_mp(point(k));
    return box;
}

// Exact constants only: a float literal is rounded at the precision in force when the system is
// parsed (#546), which is not what these tests are about.
const std::string two_quadrics = "function f1, f2; variable_group x, y; f1 = x^2 + 3*y^2 - 47/10; f2 = x*y - 1/3;";

System Patched()
{
    System sys = Parse(two_quadrics);
    sys.Homogenize();
    sys.AutoPatch();
    return sys;
}

template <typename T>
bool SameBits(Vec<T> const& a, Vec<T> const& b)
{
    if (a.size() != b.size())
        return false;
    for (Eigen::Index k = 0; k < a.size(); ++k)
        if (!(a(k) == b(k)) || a(k).precision() != b(k).precision())
            return false;
    return true;
}

bool SameBits(Mat<complex_mp> const& a, Mat<complex_mp> const& b)
{
    if (a.rows() != b.rows() || a.cols() != b.cols())
        return false;
    for (Eigen::Index i = 0; i < a.rows(); ++i)
        for (Eigen::Index j = 0; j < a.cols(); ++j)
            if (!(a(i, j) == b(i, j)) || a(i, j).precision() != b(i, j).precision())
                return false;
    return true;
}

} // namespace


BOOST_FIXTURE_TEST_SUITE(evaluation_leaves_precision_alone, KnownPrecision)


BOOST_AUTO_TEST_CASE(function_values_at_a_higher_precision_point)
{
    const System sys = Parse(two_quadrics);
    const Vec<complex_mp> point = PointAt(2, point_digits);
    CheckInForce(ambient_digits, ambient_digits, "making the point");

    Vec<complex_mp> values(2);
    sys.SetAndReset<complex_mp>(point);
    sys.EvalInPlace(values);                 // the system's first use: it is compiled here
    CheckInForce(ambient_digits, ambient_digits, "the first evaluation");
    BOOST_CHECK_EQUAL(values(0).precision(), point_digits);

    sys.SetAndReset<complex_mp>(point);
    sys.EvalInPlace(values);
    CheckInForce(ambient_digits, ambient_digits, "a second evaluation");
}

BOOST_AUTO_TEST_CASE(a_straight_line_program_evaluated_on_its_own)
{
    // Without a System around it: the program's own evaluation, and its own first sizing of its
    // registers, leave the precision alone.
    const System sys = Parse(two_quadrics);
    bertini::StraightLineProgram slp(sys);
    CheckInForce(ambient_digits, ambient_digits, "compiling a program");

    slp.Eval(PointAt(2, point_digits));
    CheckInForce(ambient_digits, ambient_digits, "a program's evaluation at a point");
    BOOST_CHECK_EQUAL(slp.GetFuncVals<complex_mp>()(0).precision(), point_digits);

    slp.Eval(BoxAt(2, point_digits));
    CheckInForce(ambient_digits, ambient_digits, "a program's evaluation over a box");

    // and on a thread whose precision is not the default
    bertini::SetThreadPrecision(50);
    bertini::StraightLineProgram second(sys);
    second.Eval(PointAt(2, point_digits));
    CheckInForce(ambient_digits, 50, "compiling and evaluating a program on a thread at 50 digits");
    bertini::DefaultPrecision(ambient_digits);
}

BOOST_AUTO_TEST_CASE(jacobian_at_a_higher_precision_point)
{
    const System sys = Parse(two_quadrics);
    Mat<complex_mp> J(2, 2);
    sys.SetAndReset<complex_mp>(PointAt(2, point_digits));
    sys.JacobianInPlace(J);
    CheckInForce(ambient_digits, ambient_digits, "the Jacobian as first use");
    BOOST_CHECK_EQUAL(J(1, 0).precision(), point_digits);
}

BOOST_AUTO_TEST_CASE(the_forms_that_take_the_point_and_return_the_result)
{
    const System sys = Parse(two_quadrics);
    const Vec<complex_mp> point = PointAt(2, point_digits);
    const Vec<complex_mp> values = sys.Eval(point);
    CheckInForce(ambient_digits, ambient_digits, "Eval(point)");
    const Mat<complex_mp> J = sys.Jacobian(point);
    CheckInForce(ambient_digits, ambient_digits, "Jacobian(point)");
    BOOST_CHECK_EQUAL(values(1).precision(), point_digits);
    BOOST_CHECK_EQUAL(J(0, 1).precision(), point_digits);
}

BOOST_AUTO_TEST_CASE(a_lower_precision_point_than_the_precision_in_force)
{
    bertini::DefaultPrecision(90);
    const System sys = Parse(two_quadrics);
    Vec<complex_mp> values(2);
    sys.SetAndReset<complex_mp>(PointAt(2, 40));
    sys.EvalInPlace(values);
    CheckInForce(90, 90, "an evaluation at 40 digits under 90");
    BOOST_CHECK_EQUAL(values(0).precision(), 40u);
}

BOOST_AUTO_TEST_CASE(evaluation_over_a_box_at_a_higher_precision)
{
    const System sys = Parse(two_quadrics);
    Vec<complex_iv_mp> values(2);
    Mat<complex_iv_mp> J(2, 2);
    sys.SetAndReset<complex_iv_mp>(BoxAt(2, point_digits));
    sys.EvalInPlace(values);
    CheckInForce(ambient_digits, ambient_digits, "the values over a box as first use");
    sys.JacobianInPlace(J);
    CheckInForce(ambient_digits, ambient_digits, "the Jacobian over a box");
    BOOST_CHECK_EQUAL(Precision(values(0)), point_digits);
    BOOST_CHECK_EQUAL(Precision(J(0, 0)), point_digits);
}

BOOST_AUTO_TEST_CASE(a_homogenized_and_patched_system)
{
    const System sys = Patched();
    const Vec<complex_mp> point = PointAt(3, point_digits);
    Vec<complex_mp> values(sys.NumTotalFunctions());
    Mat<complex_mp> J(sys.NumTotalFunctions(), 3);
    sys.SetAndReset<complex_mp>(point);
    sys.EvalInPlace(values);
    CheckInForce(ambient_digits, ambient_digits, "the values of a patched system");
    sys.JacobianInPlace(J);
    CheckInForce(ambient_digits, ambient_digits, "the Jacobian of a patched system");
}

BOOST_AUTO_TEST_CASE(a_homotopy_and_its_time_derivative)
{
    const System sys = Parse("variable_group x, y; function f1, f2; pathvariable t; parameter p; p = 1 - t; f1 = x^2 - p*y - 2; f2 = x*y + t;");
    const Vec<complex_mp> point = PointAt(2, point_digits);
    complex_mp time = point(0);
    Vec<complex_mp> values(2), derivative(2);
    Mat<complex_mp> J(2, 2);
    sys.SetAndReset<complex_mp>(point, time);
    sys.EvalInPlace(values);
    sys.JacobianInPlace(J);
    sys.TimeDerivativeInPlace(derivative);
    CheckInForce(ambient_digits, ambient_digits, "values, Jacobian and time derivative of a homotopy");
    BOOST_CHECK_EQUAL(derivative(0).precision(), point_digits);
}

BOOST_AUTO_TEST_CASE(a_total_degree_start_system)
{
    const System target = Patched();
    const bertini::start_system::TotalDegreeLinearProduct start(target);
    const Vec<complex_mp> point = PointAt(3, point_digits);
    Vec<complex_mp> values(start.NumTotalFunctions());
    Mat<complex_mp> J(start.NumTotalFunctions(), 3);
    start.SetAndReset<complex_mp>(point);
    start.EvalInPlace(values);
    start.JacobianInPlace(J);
    CheckInForce(ambient_digits, ambient_digits, "values and Jacobian of a start system");
}

BOOST_AUTO_TEST_CASE(the_first_use_of_a_system_on_a_thread_whose_precision_is_not_the_default)
{
    // The case that used to write the process-wide default: the thread at one precision, the
    // default at another, and a system compiled by its first evaluation.
    for (unsigned thread_digits : {50u, 70u, 120u})
    {
        bertini::DefaultPrecision(ambient_digits);
        bertini::SetThreadPrecision(thread_digits);
        const System sys = Parse(two_quadrics);
        Vec<complex_mp> values(2);
        sys.SetAndReset<complex_mp>(PointAt(2, point_digits));
        sys.EvalInPlace(values);
        CheckInForce(ambient_digits, thread_digits, "a first evaluation at 70 digits on a thread at " + std::to_string(thread_digits));
        BOOST_CHECK_EQUAL(values(0).precision(), point_digits);
    }
    bertini::DefaultPrecision(ambient_digits);
}

BOOST_AUTO_TEST_CASE(what_an_evaluation_returns_does_not_depend_on_the_precision_in_force)
{
    // Copies of one system (a patch is random, so the copies share one) at the same 70-digit
    // point, each copied and first evaluated under 20, 30, 70 or 200 digits in force: the values
    // and the Jacobian are the same numbers, bit for bit, at 70 digits.
    for (bool patched : {false, true})
    {
        const System original = patched ? Patched() : Parse(two_quadrics);
        std::vector<Vec<complex_mp>> all_values;
        std::vector<Mat<complex_mp>> all_jacobians;
        for (unsigned in_force : {20u, 30u, 70u, 200u})
        {
            bertini::DefaultPrecision(in_force);
            const System sys = original;
            const Eigen::Index n = static_cast<Eigen::Index>(sys.NumVariables());
            const Vec<complex_mp> point = PointAt(n, point_digits);
            Vec<complex_mp> values(sys.NumTotalFunctions());
            Mat<complex_mp> J(sys.NumTotalFunctions(), n);
            sys.SetAndReset<complex_mp>(point);
            sys.EvalInPlace(values);
            sys.JacobianInPlace(J);
            BOOST_CHECK_EQUAL(values(0).precision(), point_digits);
            all_values.push_back(values);
            all_jacobians.push_back(J);
        }
        bertini::DefaultPrecision(ambient_digits);
        for (size_t k = 1; k < all_values.size(); ++k)
        {
            BOOST_CHECK_MESSAGE(SameBits(all_values[0], all_values[k]), (patched ? "patched" : "plain") << ": values differ under precision " << k);
            BOOST_CHECK_MESSAGE(SameBits(all_jacobians[0], all_jacobians[k]), (patched ? "patched" : "plain") << ": Jacobians differ under precision " << k);
        }
    }
}

BOOST_AUTO_TEST_CASE(newton_refinement_works_at_the_precision_of_its_point_and_leaves_the_callers)
{
    // x^2 = 3 from 1.7, with the point at 70 digits and 30 in force: the root comes out good to
    // 70 digits, and the precision in force is still 30.
    const System sys = Parse("function f; variable_group x; f = x^2 - 3;");
    Vec<complex_mp> start(1);
    start(0) = complex_mp(real_mp("1.7"));
    start(0).precision(point_digits);

    const auto refined = bertini::algorithm::NewtonRefine(sys, start, bertini::NumErrorT(1e-60), 20u);
    CheckInForce(ambient_digits, ambient_digits, "Newton refinement at 70 digits");
    BOOST_CHECK(refined.code == bertini::SuccessCode::Success);
    BOOST_REQUIRE_EQUAL(refined.point(0).precision(), point_digits);

    bertini::DefaultPrecision(point_digits);
    const complex_mp residual = refined.point(0) * refined.point(0) - complex_mp(3);
    BOOST_CHECK(abs(residual) < real_mp("1e-66"));
    bertini::DefaultPrecision(ambient_digits);
}

BOOST_AUTO_TEST_CASE(newton_refinement_returns_the_same_point_whatever_the_precision_in_force)
{
    // The same system and the same 70-digit start under 20, 30, 70 and 200 digits in force: the
    // refined point is the same number, bit for bit.
    std::vector<Vec<complex_mp>> points;
    for (unsigned in_force : {20u, 30u, 70u, 200u})
    {
        bertini::DefaultPrecision(in_force);
        const System sys = Parse("function f1, f2; variable_group x, y; f1 = x^2 + 3*y^2 - 47/10; f2 = x*y - 1/3;");
        Vec<complex_mp> start(2);
        start(0) = mid(complex_iv_mp(real_iv_mp(bertini::mpq_rational(21, 10), point_digits)));
        start(1) = mid(complex_iv_mp(real_iv_mp(bertini::mpq_rational(1, 6), point_digits)));
        const auto refined = bertini::algorithm::NewtonRefine(sys, start, bertini::NumErrorT(1e-60), 20u);
        BOOST_CHECK(refined.code == bertini::SuccessCode::Success);
        points.push_back(refined.point);
    }
    bertini::DefaultPrecision(ambient_digits);
    for (size_t k = 1; k < points.size(); ++k)
        BOOST_CHECK_MESSAGE(SameBits(points[0], points[k]), "the refined point differs under precision " << k);
}

BOOST_AUTO_TEST_CASE(a_system_first_used_on_another_thread)
{
    // A worker thread compiles and evaluates a system the main thread built.  The main thread's
    // precision and the default are untouched, and the worker's own precision is, after the
    // evaluation, what it was before.
    const System sys = Parse(two_quadrics);
    const Vec<complex_mp> point = PointAt(2, point_digits);
    unsigned worker_before = 0, worker_after = 0, value_digits = 0;
    bool worker_started_with_a_precision = false;

    std::thread worker([&]{
        worker_before = bertini::ThreadPrecision();
        worker_started_with_a_precision = worker_before != 0;
        Vec<complex_mp> values(2);
        sys.SetAndReset<complex_mp>(point);
        sys.EvalInPlace(values);
        worker_after = bertini::ThreadPrecision();
        value_digits = values(0).precision();
    });
    worker.join();

    CheckInForce(ambient_digits, ambient_digits, "an evaluation on another thread");
    BOOST_CHECK_EQUAL(value_digits, point_digits);
    if (worker_started_with_a_precision)
        BOOST_CHECK_EQUAL(worker_after, worker_before);
    else
        BOOST_CHECK(worker_after != 0);      // a thread that had none is left with one it can work at
}

BOOST_AUTO_TEST_CASE(the_guard_restores_the_threads_precision_and_never_writes_the_default)
{
    {
        const bertini::scoped_thread_precision guard(95);
        BOOST_CHECK_EQUAL(bertini::ThreadPrecision(), 95u);
        BOOST_CHECK_EQUAL(bertini::DefaultPrecision(), ambient_digits);
        BOOST_CHECK_EQUAL(complex_mp(1).precision(), 95u);
        {
            const bertini::scoped_thread_precision inner(40);
            BOOST_CHECK_EQUAL(bertini::ThreadPrecision(), 40u);
        }
        BOOST_CHECK_EQUAL(bertini::ThreadPrecision(), 95u);
    }
    CheckInForce(ambient_digits, ambient_digits, "the guard");

    // a guard at the precision already in force changes nothing, in or out
    {
        const bertini::scoped_thread_precision same(ambient_digits);
        BOOST_CHECK_EQUAL(bertini::ThreadPrecision(), ambient_digits);
    }
    CheckInForce(ambient_digits, ambient_digits, "a guard at the precision in force");
}


BOOST_AUTO_TEST_SUITE_END()

} // namespace evaluation_precision_test_tests
