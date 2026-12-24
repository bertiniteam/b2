//This file is part of Bertini 2.
//
//test/nag_algorithms/newton_refine.cpp is free software: you can redistribute it and/or modify
//it under the terms of the GNU General Public License as published by
//the Free Software Foundation, either version 3 of the License, or
//(at your option) any later version.
//
//test/nag_algorithms/newton_refine.cpp is distributed in the hope that it will be useful,
//but WITHOUT ANY WARRANTY; without even the implied warranty of
//MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
//GNU General Public License for more details.
//
//You should have received a copy of the GNU General Public License
//along with test/nag_algorithms/newton_refine.cpp.  If not, see <http://www.gnu.org/licenses/>.
//
// silviana amethyst, university of wisconsin eau claire

/**
\file test/nag_algorithms/newton_refine.cpp

Tests for the standalone NewtonRefine -- above all, refinement of SINGULAR points on
DEFLATED systems, which is the whole point: deflation restores quadratic convergence
exactly where the plain system cannot converge.  The specimens walk the isosingular
hierarchy: the double cone's isolated singularity (one deflation), a non-origin point
of the whitney umbrella's handle (a smooth point of the singular curve; one deflation
plus a pinning slice), and the umbrella's origin (the pinch point -- a singular point
OF the singular embedded curve, needing the SECOND deflation stage).

The first specimens square their overdetermined deflated systems by randomization with hardcoded
small-prime matrices whose nonsingularity at the target point is verified by hand in comments.
The Gauss-Newton suite (#544) refines the same deflated systems as they are, overdetermined, and
checks the rates of convergence that say whether deflation was needed and whether it finished.
*/

#include <boost/test/unit_test.hpp>
#include <iostream>

#include "bertini2/nag_algorithms/newton_refine.hpp"
#include "bertini2/system/system.hpp"
#include "bertini2/io/parsing/system_parsers.hpp"

// This file's helpers and tests, in a namespace of their own so that test files can share a
// translation unit (unity batches, ADR-0106).
namespace newton_refine_tests {

using bertini::System;
using bertini::Vec;
using bertini::Mat;
using bertini::complex_mp;
using bertini::DefaultPrecision;
using bertini::node::Variable;
using bertini::algorithm::NewtonRefine;
using bertini::SuccessCode;

BOOST_AUTO_TEST_SUITE(standalone_newton_refine)


// a nonsingular root: full quadratic convergence, achieved accuracy at the ask
BOOST_AUTO_TEST_CASE(nonsingular_root_refines_quadratically)
{
    DefaultPrecision(60);
    auto x = Variable::Make("x");
    System S;
    S.AddUngroupedVariable(x);
    S.AddFunction(pow(x,2) - 2);

    Vec<complex_mp> start(1);
    start << complex_mp("1.4142");           // ~1.4e-5 from sqrt(2)

    auto r = NewtonRefine(S, start, 1e-40, 50);
    BOOST_CHECK(r.code == SuccessCode::Success);
    BOOST_CHECK(r.achieved <= 1e-40);
    BOOST_CHECK(r.iterations <= 10);         // quadratic: ~3 doublings needed
    using mpfr_float = bertini::real_mp;
    mpfr_float residual = abs(pow(r.point(0),2) - complex_mp(2));
    BOOST_CHECK(residual < mpfr_float("1e-38"));
}


// #490: a system read at 16 digits, refined at 70, converges to the root of the system as written,
// not of its decimals rounded to the precision they were read at.
BOOST_AUTO_TEST_CASE(a_refinement_converges_to_the_root_of_the_decimals_as_written)
{
    DefaultPrecision(16);
    System S("function f, g; variable_group x, y; f = 0.37*x^2 + 0.91*y^2 - 1.3; g = y - 0.71*x;");

    DefaultPrecision(300);
    using mpfr_float = bertini::real_mp;
    mpfr_float const xr = sqrt(mpfr_float(130) / (mpfr_float(37) + mpfr_float(91) * pow(mpfr_float("0.71"), 2)));
    mpfr_float const yr = mpfr_float("0.71") * xr;

    DefaultPrecision(70);
    Vec<complex_mp> start(2);
    start << complex_mp(mpfr_float(xr + mpfr_float("3e-14"))), complex_mp(mpfr_float(yr - mpfr_float("2e-14")));
    DefaultPrecision(16);
    auto r = NewtonRefine(S, start, 1e-60, 8);
    BOOST_CHECK(r.code == SuccessCode::Success);

    DefaultPrecision(300);
    BOOST_CHECK(abs(r.point(0) - complex_mp(xr)) < mpfr_float("1e-65"));
    BOOST_CHECK(abs(r.point(1) - complex_mp(yr)) < mpfr_float("1e-65"));
}


// a system with fewer functions than variables has no isolated solution to refine to
BOOST_AUTO_TEST_CASE(underdetermined_system_is_refused)
{
    DefaultPrecision(30);
    auto x = Variable::Make("x");
    auto y = Variable::Make("y");
    System S;
    S.AddVariableGroup(bertini::VariableGroup{x, y});
    S.AddFunction(pow(x,2) + pow(y,2) - 1);

    Vec<complex_mp> start(2);
    start << complex_mp("0.5"), complex_mp("0.5");
    BOOST_CHECK_THROW(NewtonRefine(S, start, 1e-20, 10), bertini::UnsuitableSystem);
}


// the disease, isolated: at a double root the plain system converges only
// linearly (steps halve), so a tight tolerance is out of reach in few iterations
BOOST_AUTO_TEST_CASE(plain_newton_stalls_at_a_double_root)
{
    DefaultPrecision(60);
    auto x = Variable::Make("x");
    System S;
    S.AddUngroupedVariable(x);
    S.AddFunction(pow(x,2));

    Vec<complex_mp> start(1);
    start << complex_mp("1e-6");
    auto r = NewtonRefine(S, start, 1e-40, 25);
    BOOST_CHECK(r.code == SuccessCode::FailedToConverge);
    BOOST_CHECK(r.achieved > 1e-40);         // ~1e-6/2^25 ~ 3e-14: nowhere near
}


// silviana specimen 1: the double cone x^2+y^2-z^2, singular at the origin.
// Deflation appends the gradient; the overdetermined [f; grad f] (4 fns, 3 vars)
// is squared by the hardcoded randomization
//     R = [ 1  2  3  5 ]
//         [ 7 11 13 17 ]
//         [19 23 29 31 ]
// At the origin grad f = 0 and J([f;fx;fy;fz]) has rows 0,(2,0,0),(0,2,0),(0,0,-2),
// so J(R.F)(0) has rows 2*(2,3,-5), 2*(11,13,-17), 2*(23,29,-31) with
// det(base) = -70 != 0: the deflated randomized system is REGULAR at the origin.
BOOST_AUTO_TEST_CASE(double_cone_singularity_refines_on_deflated_system)
{
    DefaultPrecision(60);
    auto x = Variable::Make("x");
    auto y = Variable::Make("y");
    auto z = Variable::Make("z");
    auto f  = pow(x,2) + pow(y,2) - pow(z,2);
    auto fx = 2*x;
    auto fy = 2*y;
    auto fz = -2*z;

    System S;
    bertini::VariableGroup vg{x, y, z};
    S.AddVariableGroup(vg);
    S.AddFunction( 1*f +  2*fx +  3*fy +  5*fz);
    S.AddFunction( 7*f + 11*fx + 13*fy + 17*fz);
    S.AddFunction(19*f + 23*fx + 29*fy + 31*fz);

    Vec<complex_mp> start(3);
    start << complex_mp("1e-6"), complex_mp("-2e-6"), complex_mp("5e-7");

    auto r = NewtonRefine(S, start, 1e-45, 50);
    BOOST_CHECK(r.code == SuccessCode::Success);
    BOOST_CHECK(r.achieved <= 1e-45);
    using mpfr_float = bertini::real_mp;
    mpfr_float dist = max(abs(r.point(0)), max(abs(r.point(1)), abs(r.point(2))));
    BOOST_CHECK(dist < mpfr_float("1e-40"));  // landed ON the singularity
}


// silviana specimen 2: a NON-ORIGIN point of the whitney umbrella's handle.
// f = x^2 - y^2 z is singular along the whole handle x=y=0; the point (0,0,1) is a
// SMOOTH point of that singular curve.  One deflation (the gradient
// {2x, -2yz, -y^2}) plus the pinning slice z-1 gives 4 fns over 3 vars, squared by
//     R = [ 1  2  3  5 ]
//         [ 7 11 13 17 ]
//         [19 23 29 31 ]
// At (0,0,1) the stacked Jacobian has rows (2,0,0),(0,-2,0),(0,0,0),(0,0,1), so
// J(R.F) has rows (2,-4,5),(14,-22,17),(38,-46,31) with det = 312 != 0: REGULAR.
BOOST_AUTO_TEST_CASE(whitney_handle_point_refines_on_deflated_system)
{
    DefaultPrecision(60);
    auto x = Variable::Make("x");
    auto y = Variable::Make("y");
    auto z = Variable::Make("z");
    auto g1 = 2*x;              // f_x
    auto g2 = -2*y*z;           // f_y
    auto g3 = -pow(y,2);        // f_z
    auto g4 = z - 1;            // the pinning slice through the target point

    System S;
    bertini::VariableGroup vg{x, y, z};
    S.AddVariableGroup(vg);
    S.AddFunction( 1*g1 +  2*g2 +  3*g3 +  5*g4);
    S.AddFunction( 7*g1 + 11*g2 + 13*g3 + 17*g4);
    S.AddFunction(19*g1 + 23*g2 + 29*g3 + 31*g4);

    Vec<complex_mp> start(3);
    start << complex_mp("1e-7"), complex_mp("-1e-7"),
             complex_mp(1) + complex_mp("1e-7");

    auto r = NewtonRefine(S, start, 1e-45, 50);
    BOOST_CHECK(r.code == SuccessCode::Success);
    BOOST_CHECK(r.achieved <= 1e-45);
    using mpfr_float = bertini::real_mp;
    mpfr_float dist = max(abs(r.point(0)),
                          max(abs(r.point(1)), abs(r.point(2) - complex_mp(1))));
    BOOST_CHECK(dist < mpfr_float("1e-40"));  // landed ON the handle point
}


// silviana specimen 3: the whitney umbrella's ORIGIN -- the pinch point, a singular
// point OF the singular embedded curve.  The first deflation F1 = {2x, -2yz, -y^2}
// is itself singular there (its Jacobian has rank 1 at 0), so the SECOND stage
// appends 2x2 minors of J(F1): det[[2,0],[0,-2z]] = -4z and the row-1/row-3
// minor -4y.  F2 = {2x, -2yz, -y^2, -4z, -4y} (5 fns, 3 vars), squared by
//     R = [ 1  2  3  5  7 ]
//         [11 13 17 19 23 ]
//         [29 31 37 41 43 ]
// At the origin the stacked Jacobian has rows (2,0,0),0,0,(0,0,-4),(0,-4,0), so
// J(R.F2)(0) has rows (2,-28,-20),(22,-92,-76),(58,-172,-164); factoring 2 from
// column 1, det(base) = -2304 != 0: the SECOND-stage system is REGULAR.
BOOST_AUTO_TEST_CASE(whitney_pinch_point_needs_and_gets_second_deflation)
{
    DefaultPrecision(60);
    auto x = Variable::Make("x");
    auto y = Variable::Make("y");
    auto z = Variable::Make("z");
    auto g1 = 2*x;
    auto g2 = -2*y*z;
    auto g3 = -pow(y,2);
    auto m1 = -4*z;             // second-stage minor
    auto m2 = -4*y;             // second-stage minor

    // control: the FIRST-stage deflation alone, square as-is, is still singular at
    // the pinch point -- Newton limps and cannot reach a tight tolerance
    {
        System S1;
        bertini::VariableGroup vg{x, y, z};
        S1.AddVariableGroup(vg);
        S1.AddFunction(g1);
        S1.AddFunction(g2);
        S1.AddFunction(g3);
        Vec<complex_mp> start(3);
        start << complex_mp("1e-7"), complex_mp("1e-7"), complex_mp("1e-7");
        auto r1 = NewtonRefine(S1, start, 1e-45, 25);
        BOOST_CHECK(r1.code != SuccessCode::Success);
    }

    // the second-stage deflated randomized system nails it
    System S2;
    bertini::VariableGroup vg{x, y, z};
    S2.AddVariableGroup(vg);
    S2.AddFunction( 1*g1 +  2*g2 +  3*g3 +  5*m1 +  7*m2);
    S2.AddFunction(11*g1 + 13*g2 + 17*g3 + 19*m1 + 23*m2);
    S2.AddFunction(29*g1 + 31*g2 + 37*g3 + 41*m1 + 43*m2);

    Vec<complex_mp> start(3);
    start << complex_mp("1e-7"), complex_mp("1e-7"), complex_mp("1e-7");

    auto r = NewtonRefine(S2, start, 1e-45, 50);
    BOOST_CHECK(r.code == SuccessCode::Success);
    BOOST_CHECK(r.achieved <= 1e-45);
    using mpfr_float = bertini::real_mp;
    mpfr_float dist = max(abs(r.point(0)), max(abs(r.point(1)), abs(r.point(2))));
    BOOST_CHECK(dist < mpfr_float("1e-40"));  // landed ON the pinch point
}


BOOST_AUTO_TEST_SUITE_END()




// ---------------------------------------------------------------------------------------------
// Gauss-Newton (#544): an overdetermined system is refined as it is, by least-squares steps.
// ---------------------------------------------------------------------------------------------

namespace {

System Parse(std::string const& text)
{
    System sys;
    const bool parsed = bertini::parsing::classic::parse(text.begin(), text.end(), sys);
    BOOST_REQUIRE(parsed);
    return sys;
}

// Three curves through (1, 2), meeting transversally there: 3 functions over 2 variables, with a
// Jacobian of full column rank at the root.
System ThreeCurvesThroughOneTwo()
{
    return Parse("function f1, f2, f3; variable_group x, y; "
                 "f1 = x^2 + y^2 - 5; f2 = (x-1)^2 + y^2 - 4; f3 = x*y - 2;");
}

// Whether each step is at most a constant times the square of the one before, over the steps
// that are not yet at the working precision's floor.
bool StepsDecayQuadratically(std::vector<bertini::NumErrorT> const& steps, double floor)
{
    unsigned compared = 0;
    for (std::size_t k = 1; k < steps.size(); ++k)
    {
        if (steps[k] <= floor || steps[k-1] <= floor)
            break;
        if (steps[k] > 10 * steps[k-1] * steps[k-1])
            return false;
        ++compared;
    }
    return compared >= 2;
}

} // namespace

BOOST_AUTO_TEST_SUITE(gauss_newton_refine)


BOOST_AUTO_TEST_CASE(a_square_system_still_takes_newtons_steps)
{
    DefaultPrecision(30);
    const System S = Parse("function f1, f2; variable_group x, y; f1 = x^2 + y^2 - 5; f2 = x*y - 2;");
    Vec<complex_mp> start(2);
    start << complex_mp("1.01"), complex_mp("1.98");
    auto r = NewtonRefine(S, start, 1e-25, 20);
    BOOST_CHECK(r.code == SuccessCode::Success);
    BOOST_CHECK(!r.least_squares);
}


BOOST_AUTO_TEST_CASE(an_overdetermined_root_of_full_column_rank_converges_quadratically_in_multiple_precision)
{
    DefaultPrecision(60);
    const System S = ThreeCurvesThroughOneTwo();
    Vec<complex_mp> start(2);
    start << complex_mp("1.01", "0.003"), complex_mp("1.98", "-0.002");

    auto r = NewtonRefine(S, start, 1e-50, 20);
    BOOST_CHECK(r.code == SuccessCode::Success);
    BOOST_CHECK(r.least_squares);
    BOOST_CHECK(r.iterations <= 8);
    BOOST_CHECK(StepsDecayQuadratically(r.step_norms, 1e-55));
    BOOST_CHECK(r.function_residual < 1e-50);
    BOOST_CHECK(abs(r.point(0) - complex_mp(1)) < bertini::real_mp("1e-50"));
    BOOST_CHECK(abs(r.point(1) - complex_mp(2)) < bertini::real_mp("1e-50"));
    BOOST_CHECK_EQUAL(r.precision, 60u);
}


BOOST_AUTO_TEST_CASE(an_overdetermined_root_of_full_column_rank_converges_quadratically_in_double)
{
    const System S = ThreeCurvesThroughOneTwo();
    Vec<bertini::complex_dbl> start(2);
    start << bertini::complex_dbl(1.01, 0.003), bertini::complex_dbl(1.98, -0.002);

    auto r = NewtonRefine(S, start, 1e-13, 20);
    BOOST_CHECK(r.code == SuccessCode::Success);
    BOOST_CHECK(r.least_squares);
    BOOST_CHECK(r.iterations <= 6);
    BOOST_CHECK(StepsDecayQuadratically(r.step_norms, 1e-13));
    BOOST_CHECK(std::abs(r.point(0) - 1.0) < 1e-13);
    BOOST_CHECK(std::abs(r.point(1) - 2.0) < 1e-13);
}


// The double cone's singular origin, deflated by its gradient and refined as the 4 x 3 system it
// is, with no random matrix: quadratic convergence onto the singularity.
BOOST_AUTO_TEST_CASE(the_double_cone_deflated_converges_quadratically_without_randomization)
{
    DefaultPrecision(60);
    const System S = Parse("function f, fx, fy, fz; variable_group x, y, z; "
                           "f = x^2 + y^2 - z^2; fx = 2*x; fy = 2*y; fz = -2*z;");
    Vec<complex_mp> start(3);
    start << complex_mp("1e-3"), complex_mp("-2e-3"), complex_mp("5e-4");

    auto r = NewtonRefine(S, start, 1e-45, 20);
    BOOST_CHECK(r.code == SuccessCode::Success);
    BOOST_CHECK(r.least_squares);
    using mpfr_float = bertini::real_mp;
    mpfr_float dist = max(abs(r.point(0)), max(abs(r.point(1)), abs(r.point(2))));
    BOOST_CHECK(dist < mpfr_float("1e-45"));
}


// The whitney umbrella's handle at (0,0,1): the function, its gradient and the pinning slice, five
// functions over three variables.
BOOST_AUTO_TEST_CASE(the_whitney_handle_deflated_converges_without_randomization)
{
    DefaultPrecision(60);
    const System S = Parse("function f, fx, fy, fz, s; variable_group x, y, z; "
                           "f = x^2 - y^2*z; fx = 2*x; fy = -2*y*z; fz = -y^2; s = z - 1;");
    Vec<complex_mp> start(3);
    start << complex_mp("1e-3"), complex_mp("-2e-3"), complex_mp("1.0005");

    auto r = NewtonRefine(S, start, 1e-45, 20);
    BOOST_CHECK(r.code == SuccessCode::Success);
    BOOST_CHECK(r.iterations <= 8);
    BOOST_CHECK(abs(r.point(2) - complex_mp(1)) < bertini::real_mp("1e-45"));
    BOOST_CHECK(max(abs(r.point(0)), abs(r.point(1))) < bertini::real_mp("1e-45"));
}


// Before deflation the steps shrink by half each time; after it, quadratically.  The rate is the
// evidence, read from the system itself.
BOOST_AUTO_TEST_CASE(a_singular_root_converges_linearly_before_deflation_and_quadratically_after)
{
    DefaultPrecision(60);
    Vec<complex_mp> start(1);
    start << complex_mp("0.01");

    const System before = Parse("function f1, f2; variable_group x; f1 = x^2; f2 = x^3;");
    auto r = NewtonRefine(before, start, 1e-45, 30);
    BOOST_CHECK(r.code == SuccessCode::FailedToConverge);
    BOOST_REQUIRE(r.step_norms.size() >= 10);
    for (std::size_t k = 5; k < 10; ++k)
    {
        double const ratio = r.step_norms[k] / r.step_norms[k-1];
        BOOST_CHECK_CLOSE(ratio, 0.5, 1.0);   // within 1%
    }

    const System after = Parse("function f1, f2, g; variable_group x; f1 = x^2; f2 = x^3; g = 2*x;");
    auto d = NewtonRefine(after, start, 1e-45, 30);
    BOOST_CHECK(d.code == SuccessCode::Success);
    BOOST_CHECK(d.iterations <= 8);
    BOOST_CHECK(abs(d.point(0)) < bertini::real_mp("1e-45"));
}


// With no common root, Gauss-Newton stops at the least-squares point, and the residual says so.
BOOST_AUTO_TEST_CASE(without_a_root_it_stops_at_a_stationary_point_and_reports_the_residual)
{
    DefaultPrecision(30);
    const System S = Parse("function f1, f2, f3; variable_group x, y; f1 = x - 1; f2 = x - 2; f3 = y;");
    Vec<complex_mp> start(2);
    start << complex_mp("0.3"), complex_mp("0.7");

    auto r = NewtonRefine(S, start, 1e-25, 10);
    BOOST_CHECK(r.code == SuccessCode::Success);
    BOOST_CHECK(abs(r.point(0) - complex_mp("1.5")) < bertini::real_mp("1e-25"));
    BOOST_CHECK(abs(r.point(1)) < bertini::real_mp("1e-25"));
    BOOST_CHECK_CLOSE(static_cast<double>(r.function_residual), 0.5, 1e-10);
}


// Columns dependent at working precision: there is no step, and the refinement stops rather than
// take a truncated one.  The caller deflates.
BOOST_AUTO_TEST_CASE(dependent_columns_stop_the_refinement)
{
    DefaultPrecision(30);
    const System S = Parse("function f1, f2, f3; variable_group x, y; "
                           "f1 = x + y - 1; f2 = 2*x + 2*y - 2; f3 = (x + y - 1)^2;");
    Vec<complex_mp> start(2);
    start << complex_mp("0.3"), complex_mp("0.4");
    BOOST_CHECK(NewtonRefine(S, start, 1e-25, 10).code == SuccessCode::MatrixSolveFailure);

    Vec<bertini::complex_dbl> start_dbl(2);
    start_dbl << bertini::complex_dbl(0.3), bertini::complex_dbl(0.4);
    BOOST_CHECK(NewtonRefine(S, start_dbl, 1e-13, 10).code == SuccessCode::MatrixSolveFailure);
}


// The margin is the LU's, not a rank judgement: columns dependent only to 1e-8 still give a step.
BOOST_AUTO_TEST_CASE(nearly_dependent_columns_still_take_a_step)
{
    const System S = Parse("function f1, f2, f3; variable_group x, y; "
                           "f1 = x + y - 1; f2 = x + 1.00000001*y - 1; f3 = (x + y - 1)^2;");
    Vec<bertini::complex_dbl> start(2);
    start << bertini::complex_dbl(0.3), bertini::complex_dbl(0.4);
    auto r = NewtonRefine(S, start, 1e-6, 10);
    BOOST_CHECK(r.code != SuccessCode::MatrixSolveFailure);
    BOOST_CHECK(!r.step_norms.empty());
}


// Patch equations are rows like any other: a homogenized, patched overdetermined system converges,
// and its point dehomogenizes to the root.
BOOST_AUTO_TEST_CASE(a_patched_projective_overdetermined_system_converges)
{
    DefaultPrecision(40);
    System S = ThreeCurvesThroughOneTwo();
    S.Homogenize();
    S.AutoPatch();
    BOOST_REQUIRE_EQUAL(S.NumTotalFunctions(), 4u);
    BOOST_REQUIRE_EQUAL(S.NumVariables(), 3u);

    Vec<complex_mp> affine(2);
    affine << complex_mp("1.01", "0.003"), complex_mp("1.98", "-0.002");
    Vec<complex_mp> start = S.RescalePointToFitPatch(Vec<complex_mp>(S.HomogenizePoint(affine)));

    auto r = NewtonRefine(S, start, 1e-35, 20);
    BOOST_CHECK(r.code == SuccessCode::Success);
    BOOST_CHECK(r.least_squares);
    Vec<complex_mp> const user = S.DehomogenizePoint(r.point);
    BOOST_CHECK(abs(user(0) - complex_mp(1)) < bertini::real_mp("1e-35"));
    BOOST_CHECK(abs(user(1) - complex_mp(2)) < bertini::real_mp("1e-35"));
}


BOOST_AUTO_TEST_SUITE_END()

} // namespace newton_refine_tests
