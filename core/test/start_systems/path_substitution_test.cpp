//This file is part of Bertini 2.
//
//path_substitution_test.cpp is free software: you can redistribute it and/or modify
//it under the terms of the GNU General Public License as published by
//the Free Software Foundation, either version 3 of the License, or
//(at your option) any later version.
//
//path_substitution_test.cpp is distributed in the hope that it will be useful,
//but WITHOUT ANY WARRANTY; without even the implied warranty of
//MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
//GNU General Public License for more details.
//
//You should have received a copy of the GNU General Public License
//along with this file.  If not, see <http://www.gnu.org/licenses/>.
//
// Copyright(C) Bertini2 Development Team

/**
\file path_substitution_test.cpp

\brief System::SubstitutePathVariable: H(x, t) becomes H(x, t(w)), tracked in w (#542).

For every kind of homotopy, the substituted system at (x, w) must equal the original at
(x, t(w)) in its values and Jacobian, and its derivative in w must be H_t(x, t(w)) * t'(w).  The
substitution used is the log-polar one the Cauchy endgame needs, t = c + e^w, with c not zero so
that the shift is exercised too.
*/

#include <boost/test/unit_test.hpp>

#include "bertini2/system/system.hpp"
#include "bertini2/system/blocks/block.hpp"
#include "bertini2/system/blocks/linear_forms_block.hpp"

// This file's helpers and tests, in a namespace of their own so that test files can share a
// translation unit (unity batches, ADR-0106).
namespace path_substitution_test_tests {

BOOST_AUTO_TEST_SUITE(path_substitution)

using namespace bertini;
using bertini::node::Variable;


static bertini::Gamma FixedGamma()
{
    return bertini::Gamma::Value(bertini::ExactNumber(complex_mp("0.6", "0.8")));
}

// t = c + e^w
std::shared_ptr<node::Node> LogPolar(std::shared_ptr<Variable> const& w, complex_mp const& c)
{
    return node::Complex::Make(c) + exp(std::static_pointer_cast<node::Node>(w));
}

// The substituted system agrees with the original at t = c + e^w, in double and multiple precision.
void AgreesAtTheMappedTime(System const& H, System const& Hw, complex_mp const& c)
{
    BOOST_REQUIRE_EQUAL(H.NumNaturalFunctions(), Hw.NumNaturalFunctions());
    BOOST_REQUIRE_EQUAL(H.NumVariables(), Hw.NumVariables());
    const Eigen::Index nv = static_cast<Eigen::Index>(H.NumVariables());

    for (auto const& w : {complex_dbl(-3.0, 0.0), complex_dbl(-2.5, 2.0), complex_dbl(-7.0, -1.3)})
    {
        Vec<complex_dbl> p(nv);
        for (Eigen::Index k = 0; k < nv; ++k)
            p(k) = complex_dbl(0.3 + 0.13 * static_cast<double>(k), 0.4 - 0.07 * static_cast<double>(k));
        const complex_dbl ew = std::exp(w);
        const complex_dbl t = complex_dbl(c) + ew;

        Vec<complex_dbl> a = Hw.Eval(p, w), b = H.Eval(p, t);
        for (Eigen::Index i = 0; i < a.size(); ++i)
            BOOST_CHECK_SMALL(std::abs(a(i) - b(i)), 1e-12);

        Mat<complex_dbl> ja = Hw.Jacobian(p, w), jb = H.Jacobian(p, t);
        for (Eigen::Index i = 0; i < ja.rows(); ++i)
            for (Eigen::Index j = 0; j < ja.cols(); ++j)
                BOOST_CHECK_SMALL(std::abs(ja(i, j) - jb(i, j)), 1e-12);

        // dH/dw = H_t * dt/dw, and dt/dw = e^w
        Vec<complex_dbl> da = Hw.TimeDerivative(p, w), db = H.TimeDerivative(p, t);
        for (Eigen::Index i = 0; i < da.size(); ++i)
            BOOST_CHECK_SMALL(std::abs(da(i) - db(i) * ew), 1e-12);
    }

    DefaultPrecision(40);
    Vec<complex_mp> pm(nv);
    for (Eigen::Index k = 0; k < nv; ++k)
        pm(k) = complex_mp(real_mp("0.3") + real_mp("0.13") * k, real_mp("0.4") - real_mp("0.07") * k);
    complex_mp wm("-4.5", "1.25");
    complex_mp ewm = exp(wm);
    complex_mp tm = c + ewm;
    Vec<complex_mp> am = Hw.Eval(pm, wm), bm = H.Eval(pm, tm);
    for (Eigen::Index i = 0; i < am.size(); ++i)
        BOOST_CHECK(abs(am(i) - bm(i)) < real_mp("1e-35"));
    Vec<complex_mp> dam = Hw.TimeDerivative(pm, wm), dbm = H.TimeDerivative(pm, tm);
    for (Eigen::Index i = 0; i < dam.size(); ++i)
        BOOST_CHECK(abs(dam(i) - dbm(i) * ewm) < real_mp("1e-35"));
}

System Plain(std::shared_ptr<Variable> const& x, std::shared_ptr<Variable> const& y,
             std::shared_ptr<node::Node> const& f, std::shared_ptr<node::Node> const& g)
{
    System s;
    s.AddVariableGroup(VariableGroup{x, y});
    s.AddFunction(f);
    s.AddFunction(g);
    return s;
}



// Both ends polynomial: MakeStraightLineHomotopy fuses them into one polynomial block, t in its functions.
BOOST_AUTO_TEST_CASE(a_polynomial_block_homotopy)
{
    DefaultPrecision(30);
    auto x = Variable::Make("x"), y = Variable::Make("y");
    auto one = node::Integer::Make(1);
    System target = Plain(x, y, x*x + y*y - one, x*y - node::Integer::Make(2));
    System start  = Plain(x, y, x*x - one, y*y - one);
    System H = MakeStraightLineHomotopy(target, start, FixedGamma(), "t");

    auto w = Variable::Make("w");
    complex_mp const c("0.25", "-0.5");
    System Hw = H.SubstitutePathVariable(w, LogPolar(w, c));

    BOOST_CHECK_EQUAL(Hw.GetPathVariable()->name(), "w");
    BOOST_CHECK(Hw.IsPolynomial());           // still polynomial in the space variables
    BOOST_CHECK(H.GetPathVariable()->name() == "t");   // the original is unchanged
    AgreesAtTheMappedTime(H, Hw, c);
}

// A structured end makes MakeStraightLineHomotopy blend whole systems, t in the blend's coefficients.
BOOST_AUTO_TEST_CASE(a_blend_block_homotopy)
{
    DefaultPrecision(30);
    auto x = Variable::Make("x"), y = Variable::Make("y");
    System target = Plain(x, y, x*x + y*y - node::Integer::Make(1), x - y);
    System start;
    start.AddVariableGroup(VariableGroup{x, y});
    Mat<complex_mp> M(2, 3);
    M << complex_mp("1"), complex_mp("0.5"), complex_mp("-0.25", "0.75"),
         complex_mp("0.3", "0.1"), complex_mp("1"), complex_mp("2");
    start.AddBlock(blocks::LinearFormsBlock(2, M));
    System H = MakeStraightLineHomotopy(target, start, FixedGamma(), "t");
    BOOST_REQUIRE(H.HasStructuredBlocks());

    auto w = Variable::Make("w");
    complex_mp const c("-0.125", "0.375");
    System Hw = H.SubstitutePathVariable(w, LogPolar(w, c));
    AgreesAtTheMappedTime(H, Hw, c);
}

// MakeStraightLineHomotopy with fixed rows keeps them as their own block and blends only the others.
BOOST_AUTO_TEST_CASE(a_moving_homotopy)
{
    DefaultPrecision(30);
    auto x = Variable::Make("x"), y = Variable::Make("y");
    System fixed; fixed.AddVariableGroup(VariableGroup{x, y});
    fixed.AddFunction(x*x + y*y - node::Integer::Make(1));
    System start_moving; start_moving.AddVariableGroup(VariableGroup{x, y}); start_moving.AddFunction(y);
    System end_moving;   end_moving.AddVariableGroup(VariableGroup{x, y});   end_moving.AddFunction(y - x);
    System H = MakeStraightLineHomotopy(end_moving, start_moving, fixed, FixedGamma(), "t");

    auto w = Variable::Make("w");
    complex_mp const c("0", "0");
    System Hw = H.SubstitutePathVariable(w, LogPolar(w, c));
    AgreesAtTheMappedTime(H, Hw, c);
}

// A randomization whose operand is itself a homotopy cannot be evaluated (the block passes its
// operand no time), so substituting into one is refused rather than done invisibly wrong.
BOOST_AUTO_TEST_CASE(a_randomized_homotopy_is_refused)
{
    DefaultPrecision(30);
    auto x = Variable::Make("x"), y = Variable::Make("y");
    auto t = Variable::Make("t");
    auto one = node::Integer::Make(1);
    System over;
    over.AddVariableGroup(VariableGroup{x, y});
    over.AddFunction(x*x + y*y - one + t*x);
    over.AddFunction(x*y - t);
    over.AddFunction(x - y + t*t);
    over.AddPathVariable(t);
    System H = over.Randomize();
    BOOST_REQUIRE(H.HasStructuredBlocks());

    auto w = Variable::Make("w");
    BOOST_CHECK_THROW(H.SubstitutePathVariable(w, LogPolar(w, complex_mp("0.5", "0"))), InvalidOperation);
}

BOOST_AUTO_TEST_CASE(refuses_what_would_change_more_than_time)
{
    DefaultPrecision(30);
    auto x = Variable::Make("x"), y = Variable::Make("y");
    System target = Plain(x, y, x*x - node::Integer::Make(2), y - x);
    System start  = Plain(x, y, x*x - node::Integer::Make(1), y*y - node::Integer::Make(1));
    System H = MakeStraightLineHomotopy(target, start, FixedGamma(), "t");
    auto w = Variable::Make("w");

    // an expression that uses a space variable would change the functions of x
    BOOST_CHECK_THROW(H.SubstitutePathVariable(w, std::static_pointer_cast<node::Node>(w) + x), InvalidArgument);
    // the new path variable may not be a system variable
    BOOST_CHECK_THROW(H.SubstitutePathVariable(x, exp(std::static_pointer_cast<node::Node>(x))), InvalidArgument);
    // nor the old one
    BOOST_CHECK_THROW(H.SubstitutePathVariable(H.GetPathVariable(), exp(std::static_pointer_cast<node::Node>(H.GetPathVariable()))), InvalidArgument);
    // a system with no path variable has nothing to substitute
    BOOST_CHECK_THROW(target.SubstitutePathVariable(w, exp(std::static_pointer_cast<node::Node>(w))), InvalidOperation);
}

BOOST_AUTO_TEST_SUITE_END()

} // namespace path_substitution_test_tests
