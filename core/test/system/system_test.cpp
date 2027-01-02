//This file is part of Bertini 2.
//
//system_test.cpp is free software: you can redistribute it and/or modify
//it under the terms of the GNU General Public License as published by
//the Free Software Foundation, either version 3 of the License, or
//(at your option) any later version.
//
//system_test.cpp is distributed in the hope that it will be useful,
//but WITHOUT ANY WARRANTY; without even the implied warranty of
//MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
//GNU General Public License for more details.
//
//You should have received a copy of the GNU General Public License
//along with system_test.cpp.  If not, see <http://www.gnu.org/licenses/>.
//
// Copyright(C) Bertini2 Development Team
//
// See <http://www.gnu.org/licenses/> for a copy of the license,
// as well as COPYING.  Bertini2 is provided with permitted
// additional terms in the b2/licenses/ directory.

//  system_test.cpp
//
//  Created by Collins, James B. on 4/30/15.
//  Copyright (c) 2015 West Texas A&M University. All rights reserved.

/**
\file system_test.cpp Unit testing for the bertini::System class.
*/

#include <boost/test/unit_test.hpp>
#include <boost/archive/text_iarchive.hpp>
#include <boost/archive/text_oarchive.hpp>



#include <cmath>
#include <random>
#include <sstream>

#include "bertini2/system/system.hpp"
#include "bertini2/system/blocks/blend_block.hpp"
#include "bertini2/system/precon.hpp"
#include "bertini2/system/slice.hpp"
#include "bertini2/io/parsing/system_parsers.hpp"

#include "test/utility/class_globals.hpp"
#include "test/utility/eval_helper.hpp"

// This file's helpers and tests, in a namespace of their own so that test files can share a
// translation unit (unity batches, ADR-0106).
namespace system_test_tests {

namespace utf = boost::unit_test;

using Variable = bertini::node::Variable;


BOOST_AUTO_TEST_SUITE(system_class)

using Var = std::shared_ptr<bertini::node::Variable>;

using mpfr = bertini::complex_mp;

using namespace bertini;
/**
\class bertini::System
\test \b system_make_a_system_at_all Confirms that can default construct a System.
*/
BOOST_AUTO_TEST_CASE(system_make_a_system_at_all)
{
    System S;
}


/**
\class bertini::System
\test \b system_create_parser Confirms that can parse a system defined by a Bertini Classic style string.
*/
BOOST_AUTO_TEST_CASE(system_create_parser)
{
    System sys;
    std::string str = "variable_group x, y, z; \nfunction f1, f2;\n  f1 = x*y*z;\n f2 = x+y+z;\n";

    bool s = bertini::parsing::classic::parse(str.begin(), str.end(), sys);

    BOOST_CHECK(s);
    BOOST_CHECK(!sys.IsHomogeneous());

}


/**
\class bertini::System
\test \b parsed_system_has_functions_and_evaluates A parsed system must actually contain its
functions and evaluate them.  (Regression: when classic functions became eager-bound, a parse
path that skipped the post-parse emit produced a silently empty, size-0 system -- the earlier
parse tests only checked parse success / homogeneity, never the function count or a value.)
*/
BOOST_AUTO_TEST_CASE(parsed_system_has_functions_and_evaluates)
{
    System sys;
    std::string str = "variable_group x, y; function f, g; f = x*y; g = x + y;";
    bool ok = bertini::parsing::classic::parse(str.begin(), str.end(), sys);

    BOOST_CHECK(ok);
    BOOST_CHECK_EQUAL(sys.NumNaturalFunctions(), 2u);

    Vec<complex_dbl> pt(2); pt << complex_dbl(2,0), complex_dbl(3,0);
    auto v = sys.Eval(pt);
    BOOST_REQUIRE_EQUAL(v.size(), 2);
    BOOST_CHECK_SMALL(std::abs(v(0) - complex_dbl(6,0)), 1e-12);   // x*y at (2,3)
    BOOST_CHECK_SMALL(std::abs(v(1) - complex_dbl(5,0)), 1e-12);   // x+y at (2,3)
}


/**
\class bertini::System
\test \b parsed_subfunction_is_a_named_expression A `s = expr` subfunction parses to an immutable
NamedExpression embedded in the function that references it; the System evaluates correctly, prints
the function with `s` by name, and lists the named subexpression's value below (discovered, not stored).
*/
BOOST_AUTO_TEST_CASE(parsed_subfunction_is_a_named_expression)
{
    System sys;
    std::string str = "variable_group x, y; function f; s = x*y; f = s + x;";
    bool ok = bertini::parsing::classic::parse(str.begin(), str.end(), sys);

    BOOST_CHECK(ok);
    BOOST_CHECK_EQUAL(sys.NumNaturalFunctions(), 1u);

    // f = s + x = x*y + x; at (2,3) -> 6 + 2 = 8
    Vec<complex_dbl> pt(2); pt << complex_dbl(2,0), complex_dbl(3,0);
    auto v = sys.Eval(pt);
    BOOST_REQUIRE_EQUAL(v.size(), 1);
    BOOST_CHECK_SMALL(std::abs(v(0) - complex_dbl(8,0)), 1e-12);

    std::stringstream ss; ss << sys;
    const std::string text = ss.str();
    BOOST_CHECK(text.find("named subexpression") != std::string::npos);  // discovered + shown
    BOOST_CHECK(text.find("s = x*y") != std::string::npos);              // its value
}





/**
\class bertini::System
\test \b system_parse_xyz_f1f2_t_pq Confirms that can parse a system defined by a Bertini Classic style string, containing two functions, powers, parameters, a path variable, and three variables.
*/
BOOST_AUTO_TEST_CASE(system_parse_xyz_f1f2_t_pq)
{

    std::string str = "variable_group x, y, z;\n function f1, f2;\n pathvariable t;\n parameter p, q;\n p = t;\n q = 1-t;\n f1 = x*y*z;\n\nf2 = p*q*x - 2^(-5);\n";




    bertini::System sys;
    bool s = bertini::parsing::classic::parse(str.begin(), str.end(), sys);
    BOOST_CHECK(s);

}


/**
\class bertini::System
\test \b system_parse_with_subfunctions Confirms that can parse a system with a subfunction.
*/
BOOST_AUTO_TEST_CASE(system_parse_with_subfunctions)
{

    std::string str = "function f; variable_group x1, x2; y = x1*x2; f = y*y;";

    bertini::System sys;
    bool s = bertini::parsing::classic::parse(str.begin(), str.end(), sys);
    BOOST_CHECK(s);

    BOOST_CHECK(!sys.IsHomogeneous());
}


/**
\class bertini::System
\test \b system_parse_around_the_unit_circle Tests parsing a system with cosine, sine, \f$\pi\f$, \f$i\f$, and subfunctions.
*/
BOOST_AUTO_TEST_CASE(system_parse_around_the_unit_circle)
{
    std::string str =
 "variable z;\nfunction H;\nparameter q1,q2;\npathvariable t;\nq1 = cos(2*Pi*(1-t));\nq2 = sin(2*Pi*(1-t));\ns = q1 + I*q2;\nH = z^2 - s;\n";



    bertini::System sys;
    bool s = bertini::parsing::classic::parse(str.begin(), str.end(), sys);
    BOOST_CHECK(s);

    BOOST_CHECK(!sys.IsHomogeneous());
}



/**
\class bertini::System
\test \b system_parse_around_the_unit_circle_alt Tests parsing an exponential function with time in it as a parameter.
*/
BOOST_AUTO_TEST_CASE(system_parse_around_the_unit_circle_alt)
{
    std::string str = " variable z; function H; parameter s; pathvariable t; s = exp(2*Pi*I*(1-t)); H = z^2 - s; ";


    bertini::System sys;
    bool s = bertini::parsing::classic::parse(str.begin(), str.end(), sys);
    BOOST_CHECK(s);

}



//TODO: uncomment this test once error handling has been done for the parsers.
// BOOST_AUTO_TEST_CASE(system_parse_x_y_not_xy)
// {
//  std::string str = " variable x, y; function f; f = xy;";


//  bertini::System sys;
//  std::string::const_iterator iter = str.begin();
//  std::string::const_iterator end = str.end();
//  bertini::SystemParser<std::string::const_iterator> S;
//  bool s = phrase_parse(iter, end, S, boost::spirit::ascii::space, sys);
//  BOOST_CHECK(!s && iter!=end);

// }



/**
\class bertini::System
\test \b system_differentiate_x Create a system with two functions, and check that can compute and evaluate its Jacobian.
*/
BOOST_AUTO_TEST_CASE(system_differentiate_x)
{
    Var x = Variable::Make("x");
    auto f1 = pow(x,2);
    auto f2 = x-1;

    bertini::System S;
    S.AddUngroupedVariable(x);
    S.AddFunction(f1);
    S.AddFunction(f2);

    Vec<complex_dbl> v(1);
    v << 1.0;

    auto J = S.Jacobian(v);

    BOOST_CHECK_EQUAL(J(0),2.0);
    BOOST_CHECK_EQUAL(J(1),1.0);
}


/**
\class bertini::System
\test \b system_differentiate_x_and_y Create a system with two functions and two variables, and check that can compute and evaluate its Jacobian.
*/
BOOST_AUTO_TEST_CASE(system_differentiate_x_and_y)
{
    Var x = Variable::Make("x");
    Var y = Variable::Make("y");
    auto f1 = pow(x,2)*y/2;
    auto f2 = x-y;

    bertini::System S;
    S.AddUngroupedVariable(x);
    S.AddUngroupedVariable(y);
    S.AddFunction(f1);
    S.AddFunction(f2);

    Vec<complex_dbl> v(2);
    v << 1.0 , 2.0;

    auto J = S.Jacobian(v);

    BOOST_CHECK_THROW(S.Jacobian(v,complex_dbl(0.5)), std::runtime_error);
}


/**
\class bertini::System
\test \b system_differentiate_x_and_t Create a system with two functions, one variable, one time variable, and check that can compute and evaluate its Jacobian.
*/
BOOST_AUTO_TEST_CASE(system_differentiate_x_and_t)
{
    Var x = Variable::Make("x");
    Var t = Variable::Make("t");
    auto f1 = (1-t)*x + t*(1-x);
    auto f2 = x-t;

    bertini::System S;
    S.AddUngroupedVariable(x);
    S.AddPathVariable(t);
    S.AddFunction(f1);
    S.AddFunction(f2);

    Vec<complex_dbl> v(1);
    v << 1.0;
    complex_dbl time(0.5,0.2);
    bertini::Mat<complex_dbl> J = S.Jacobian(v,time);

    BOOST_CHECK_THROW(S.Jacobian(v), std::runtime_error);
}




/**
\class bertini::System
\test \b system_homogenize_multiple_variable_groups Homogenize a system with multiple variable groups.
*/
BOOST_AUTO_TEST_CASE(system_homogenize_multiple_variable_groups)
{
    Var x1 = Variable::Make("x1");
    Var x2 = Variable::Make("x2");

    Var y1 = Variable::Make("y1");
    Var y2 = Variable::Make("y2");


    bertini::VariableGroup v1{x1, x2};
    bertini::VariableGroup v2{y1, y2};

    auto f1 = x1*y1 + x1;
    auto f2 = x2*x1 + y1*y2 + x1 + y2 - 1;


    bertini::System S;
    S.AddVariableGroup(v1);
    S.AddVariableGroup(v2);

    S.AddFunction(f1);
    S.AddFunction(f2);

    BOOST_CHECK(!S.IsHomogeneous());

    BOOST_CHECK_EQUAL(S.NumHomVariables(),0);

    S.Homogenize();

    BOOST_CHECK(S.IsHomogeneous());
}



/**
\class bertini::System
\test \b system_reorder_by_degree_decreasing For a system with four functions, re-order the functions so they are in decreasing degree.
*/
BOOST_AUTO_TEST_CASE(system_reorder_by_degree_decreasing)
{
    Var x1 = Variable::Make("x1");
    Var x2 = Variable::Make("x2");

    Var y1 = Variable::Make("y1");
    Var y2 = Variable::Make("y2");


    bertini::VariableGroup v1{x1, x2};
    bertini::VariableGroup v2{y1, y2};

    auto f1 = x1*y1 + x1;
    auto f2 = x2*pow(x1,2) + y1*y2 + x1 + y2 - 1;

    bertini::System S;
    S.AddVariableGroup(v1);
    S.AddVariableGroup(v2);

    S.AddFunction(f1); // deg 2
    S.AddFunction(f2); // deg 3
    S.AddFunction(pow(x1,4) + pow(y2,5)); // deg 5
    S.AddFunction(x1 + x2 + y1 + y2); // deg 1


    BOOST_CHECK(!S.IsHomogeneous());
    S.ReorderFunctionsByDegreeDecreasing();

    auto degs = S.Degrees();

    for (auto d = degs.begin(); d != degs.end()-1; d++)
    {
        BOOST_CHECK(*d >= *(d+1));
    }

}



/**
\class bertini::System
\test \b system_reorder_by_degree_increasing For a system with four functions, re-order the functions so they are in increasing degree.
*/
BOOST_AUTO_TEST_CASE(system_reorder_by_degree_increasing)
{
    Var x1 = Variable::Make("x1");
    Var x2 = Variable::Make("x2");

    Var y1 = Variable::Make("y1");
    Var y2 = Variable::Make("y2");


    bertini::VariableGroup v1{x1, x2};
    bertini::VariableGroup v2{y1, y2};

    auto f1 = x1*y1 + x1;
    auto f2 = x2*pow(x1,2) + y1*y2 + x1 + y2 - 1;


    bertini::System S;
    S.AddVariableGroup(v1);
    S.AddVariableGroup(v2);

    S.AddFunction(f1);
    S.AddFunction(f2);

    BOOST_CHECK(!S.IsHomogeneous());
    S.ReorderFunctionsByDegreeIncreasing();

    auto degs = S.Degrees();

    for (auto d = degs.begin(); d != degs.end()-1; d++)
    {
        BOOST_CHECK(*d <= *(d+1));
    }

}





/**
\class bertini::System
\test \b system_evaluate_double Evaluate a system in double precision.
*/
BOOST_AUTO_TEST_CASE(system_evaluate_double)
{

    std::string str = "function f; variable_group x1, x2; y = x1*x2; f = y*y;";

    bertini::System sys;
    [[maybe_unused]] bool s = bertini::parsing::classic::parse(str.begin(), str.end(), sys);

    Vec<complex_dbl> values(2);

    values(0) = complex_dbl(2.0);
    values(1) = complex_dbl(3.0);

    Vec<complex_dbl> v = sys.Eval(values);

    BOOST_CHECK_EQUAL(v(0), 36.0);


    auto J = sys.Jacobian(values);

    double x1 = 2;
    double x2 = 3;

    BOOST_CHECK_EQUAL(J(0,0), 2*x1*x2*x2);
    BOOST_CHECK_EQUAL(J(0,1), x1*x1*2*x2);
}


/**
\class bertini::System
\test \b system_evaluate_mpfr Evaluate a system in multiple precision.
*/
BOOST_AUTO_TEST_CASE(system_evaluate_mpfr)
{
    bertini::DefaultPrecision(CLASS_TEST_MPFR_DEFAULT_DIGITS);

    std::string str = "function f; variable_group x1, x2; y = x1*x2; f = y*y;";

    bertini::System sys;
    [[maybe_unused]] bool s = bertini::parsing::classic::parse(str.begin(), str.end(), sys);

    Vec<mpfr> values(2);

    values(0) = mpfr(2);
    values(1) = mpfr(3);

    Vec<mpfr> v = sys.Eval(values);

    BOOST_CHECK_EQUAL(v(0), mpfr(36));


    auto J = sys.Jacobian(values);

    mpfr x1(2);
    mpfr x2(3);

    BOOST_CHECK_EQUAL(J(0,0), mpfr(2.0)*x1*x2*x2);
    BOOST_CHECK_EQUAL(J(0,1), x1*x1*mpfr(2.0)*x2);
}


BOOST_AUTO_TEST_CASE(system_jacobian)
{
    auto x = Variable::Make("x");
    auto y = Variable::Make("y");
    auto z = Variable::Make("z");

    // Modest magnitudes keep the high-degree SLP-vs-analytic rounding comfortably inside the
    // 1e-15 tolerance below.
    complex_dbl a(0.5,  0.25);
    complex_dbl b(0.4, -0.30);
    complex_dbl c(0.6,  0.20);

    System sys;

    sys.AddVariableGroup(VariableGroup{x, y, z});

    sys.AddFunction(pow(x,2)*pow(y,3)*pow(z,4) + 1);
    sys.AddFunction(pow(x,3)*pow(y,4)*pow(z,5) + 4);

    Vec<complex_dbl> v(3);
    v << a, b, c;

    auto J = sys.Jacobian(v);


    BOOST_CHECK_SMALL(J(0,0).real() - (2.*a*pow(b,3)*pow(c,4)).real(),        1e-15);
    BOOST_CHECK_SMALL(J(0,1).real() - (3.*pow(a,2)*pow(b,2)*pow(c,4)).real(), 1e-15);
    BOOST_CHECK_SMALL(J(0,2).real() - (4.*pow(a,2)*pow(b,3)*pow(c,3)).real(), 1e-15);

    BOOST_CHECK_SMALL(J(1,0).real() - (3.*pow(a,2)*pow(b,4)*pow(c,5)).real(), 1e-15);
    BOOST_CHECK_SMALL(J(1,1).real() - (4.*pow(a,3)*pow(b,3)*pow(c,5)).real(), 1e-15);
    BOOST_CHECK_SMALL(J(1,2).real() - (5.*pow(a,3)*pow(b,4)*pow(c,4)).real(), 1e-15);

    BOOST_CHECK_SMALL(J(0,0).imag() - (2.*a*pow(b,3)*pow(c,4)).imag(),        1e-15);
    BOOST_CHECK_SMALL(J(0,1).imag() - (3.*pow(a,2)*pow(b,2)*pow(c,4)).imag(), 1e-15);
    BOOST_CHECK_SMALL(J(0,2).imag() - (4.*pow(a,2)*pow(b,3)*pow(c,3)).imag(), 1e-15);

    BOOST_CHECK_SMALL(J(1,0).imag() - (3.*pow(a,2)*pow(b,4)*pow(c,5)).imag(), 1e-15);
    BOOST_CHECK_SMALL(J(1,1).imag() - (4.*pow(a,3)*pow(b,3)*pow(c,5)).imag(), 1e-15);
    BOOST_CHECK_SMALL(J(1,2).imag() - (5.*pow(a,3)*pow(b,4)*pow(c,4)).imag(), 1e-15);


}


/**
\class bertini::System
\test \b add_two_systems Test the arithmetic sum of two Systems.
*/
BOOST_AUTO_TEST_CASE(add_two_systems)
{
    bertini::System sys1, sys2;
    Var x = Variable::Make("x"), y = Variable::Make("y");

    VariableGroup vars;
    vars.push_back(x); vars.push_back(y);

    sys1.AddVariableGroup(vars);
    sys1.AddFunction(y+1);
    sys1.AddFunction(x*y);

    sys2.AddVariableGroup(vars);
    sys2.AddFunction(-y-1);
    sys2.AddFunction(-x*y);

    sys1+=sys2;


    Vec<complex_dbl> values(2);

    values << complex_dbl(2.0), complex_dbl(3.0);

    auto v = sys1.Eval(values);

    BOOST_CHECK_EQUAL(v(0), 0.0);
    BOOST_CHECK_EQUAL(v(1), 0.0);

    auto deg = sys1.Degrees();

    BOOST_CHECK_EQUAL(deg.size(),2);
    if (deg.size()==2)
    {
        BOOST_CHECK_EQUAL(deg[0],1);
        BOOST_CHECK_EQUAL(deg[1],2);
    }


}


/**
\class bertini::System
\test \b add_two_systems_evaluated_in_mpfr Sibling of add_two_systems, but
exercises the Vec<mpfr> evaluation path. This is the C++ analog of the
Python test_add_systems that surfaced the macos-15-intel SIGABRT — the C++
suite previously only covered the Vec<complex_dbl> path.
*/
BOOST_AUTO_TEST_CASE(add_two_systems_evaluated_in_mpfr)
{
    bertini::DefaultPrecision(CLASS_TEST_MPFR_DEFAULT_DIGITS);

    bertini::System sys1, sys2;
    Var x = Variable::Make("x"), y = Variable::Make("y");

    VariableGroup vars;
    vars.push_back(x); vars.push_back(y);

    sys1.AddVariableGroup(vars);
    sys1.AddFunction(y+1);
    sys1.AddFunction(x*y);

    sys2.AddVariableGroup(vars);
    sys2.AddFunction(-y-1);
    sys2.AddFunction(-x*y);

    sys1+=sys2;

    Vec<mpfr> values(2);
    values << mpfr(2), mpfr(3);

    auto v = sys1.Eval(values);

    BOOST_CHECK_EQUAL(v(0), mpfr(0));
    BOOST_CHECK_EQUAL(v(1), mpfr(0));
}


/**
\class bertini::System
\test \b add_system_to_self_doubles_under_function_tree_eval Self-add of a
System should double every function. Forces FunctionTree eval to bypass any
SLP caching, isolating the question "does the symbolic mutation in
operator+= work for an aliased rhs?" to just the function-tree level.
*/
BOOST_AUTO_TEST_CASE(add_system_to_self_doubles_under_function_tree_eval)
{
    bertini::System sys;
    Var x = Variable::Make("x"), y = Variable::Make("y");

    VariableGroup vars;
    vars.push_back(x); vars.push_back(y);

    sys.AddVariableGroup(vars);
    sys.AddFunction(y+1);
    sys.AddFunction(x*y);

    Vec<complex_dbl> values(2);
    values << complex_dbl(2.0), complex_dbl(3.0);
    auto before = sys.Eval(values);   // [4, 6]

    sys += sys;                       // self-add

    auto after = sys.Eval(values);    // expected [8, 12]
    BOOST_CHECK_EQUAL(after(0), 2.0 * before(0));
    BOOST_CHECK_EQUAL(after(1), 2.0 * before(1));
}


/**
\class bertini::System
\test \b operator_plus_equals_invalidates_slp_cache System::operator+=
mutates each Function's entry_node_ via SetRoot. The cached
StraightLineProgram (the default eval method) is built lazily on first
Differentiate(); if we don't invalidate is_differentiated_ here, a
subsequent Eval reads stale values. Pin this so it doesn't regress.
*/
BOOST_AUTO_TEST_CASE(operator_plus_equals_invalidates_slp_cache)
{
    bertini::System sys;
    Var x = Variable::Make("x"), y = Variable::Make("y");

    VariableGroup vars;
    vars.push_back(x); vars.push_back(y);

    sys.AddVariableGroup(vars);
    sys.AddFunction(y+1);
    sys.AddFunction(x*y);

    Vec<complex_dbl> values(2);
    values << complex_dbl(2.0), complex_dbl(3.0);
    (void) sys.Eval(values);          // primes the SLP cache: [y+1, x*y]

    sys += sys;                       // mutates tree to [2(y+1), 2xy] but cache stale

    auto after = sys.Eval(values);    // expected [8, 12], currently [4, 6]
    BOOST_CHECK_EQUAL(after(0), complex_dbl(8.0));
    BOOST_CHECK_EQUAL(after(1), complex_dbl(12.0));
}


/**
\class bertini::System
\test \b operator_mult_equals_invalidates_slp_cache Sibling of the
operator+= cache-invalidation test. operator*= multiplies each function
by a Node and must also invalidate is_differentiated_.
*/
BOOST_AUTO_TEST_CASE(operator_mult_equals_invalidates_slp_cache)
{
    using bertini::node::Complex;

    bertini::System sys;
    Var x = Variable::Make("x"), y = Variable::Make("y");

    VariableGroup vars;
    vars.push_back(x); vars.push_back(y);

    sys.AddVariableGroup(vars);
    sys.AddFunction(x+y);

    Vec<complex_dbl> values(2);
    values << complex_dbl(1.0), complex_dbl(2.0);
    (void) sys.Eval(values);          // primes SLP for f = x+y

    sys *= Complex::Make("3.0");        // f should now be 3*(x+y)

    auto after = sys.Eval(values);    // expected [9], currently [3]
    BOOST_CHECK_EQUAL(after(0), complex_dbl(9.0));
}


/**
\class bertini::System
\test \b reorder_functions_decreasing_invalidates_slp_cache The function
ordering inside the SLP corresponds to the order of functions_ at SLP
build time. ReorderFunctionsByDegreeDecreasing swaps entries in functions_
and must invalidate is_differentiated_ so the SLP is rebuilt to match.
*/
BOOST_AUTO_TEST_CASE(reorder_functions_decreasing_invalidates_slp_cache)
{
    bertini::System sys;
    Var x = Variable::Make("x"), y = Variable::Make("y");

    VariableGroup vars;
    vars.push_back(x); vars.push_back(y);
    sys.AddVariableGroup(vars);

    sys.AddFunction(x+y);             // degree 1, initially at position 0
    sys.AddFunction(x*y);             // degree 2, initially at position 1

    Vec<complex_dbl> values(2);
    values << complex_dbl(2.0), complex_dbl(3.0);
    (void) sys.Eval(values);          // primes SLP with the [degree1, degree2] order

    sys.ReorderFunctionsByDegreeDecreasing();   // now [degree2, degree1] = [x*y, x+y]

    auto after = sys.Eval(values);
    BOOST_CHECK_EQUAL(after(0), complex_dbl(6.0));      // x*y at position 0
    BOOST_CHECK_EQUAL(after(1), complex_dbl(5.0));      // x+y at position 1
}


/**
\class bertini::System
\test \b reorder_functions_increasing_invalidates_slp_cache Sibling of the
decreasing test. Reorders an already-cached system into ascending degree
order and verifies the SLP follows.
*/
BOOST_AUTO_TEST_CASE(reorder_functions_increasing_invalidates_slp_cache)
{
    bertini::System sys;
    Var x = Variable::Make("x"), y = Variable::Make("y");

    VariableGroup vars;
    vars.push_back(x); vars.push_back(y);
    sys.AddVariableGroup(vars);

    sys.AddFunction(x*y);             // degree 2, initially at position 0
    sys.AddFunction(x+y);             // degree 1, initially at position 1

    Vec<complex_dbl> values(2);
    values << complex_dbl(2.0), complex_dbl(3.0);
    (void) sys.Eval(values);          // primes SLP with the [degree2, degree1] order

    sys.ReorderFunctionsByDegreeIncreasing();   // now [degree1, degree2] = [x+y, x*y]

    auto after = sys.Eval(values);
    BOOST_CHECK_EQUAL(after(0), complex_dbl(5.0));      // x+y at position 0
    BOOST_CHECK_EQUAL(after(1), complex_dbl(6.0));      // x*y at position 1
}


/**
\class bertini::System
\test \b eval_wrong_size_input_throws Verifies that passing a variable
vector of the wrong size to System::Eval throws std::runtime_error rather
than reading past the end or producing garbage.
*/
BOOST_AUTO_TEST_CASE(eval_wrong_size_input_throws)
{
    bertini::System sys;
    Var x = Variable::Make("x"), y = Variable::Make("y");

    VariableGroup vars;
    vars.push_back(x); vars.push_back(y);

    sys.AddVariableGroup(vars);
    sys.AddFunction(x+y);

    Vec<complex_dbl> too_small(1);
    too_small << complex_dbl(1.0);
    BOOST_CHECK_THROW(sys.Eval(too_small), std::runtime_error);

    Vec<complex_dbl> too_big(3);
    too_big << complex_dbl(1.0), complex_dbl(2.0), complex_dbl(3.0);
    BOOST_CHECK_THROW(sys.Eval(too_big), std::runtime_error);
}


/**
\class bertini::System
\test \b add_systems_chain Verifies operator+= return-by-reference and that
chained += accumulates correctly. C++ groups `a += b += c` as `a += (b += c)`,
so b is mutated to b+c, then a becomes a+b+c.
*/
BOOST_AUTO_TEST_CASE(add_systems_chain)
{
    bertini::System sys1, sys2, sys3;
    Var x = Variable::Make("x"), y = Variable::Make("y");

    VariableGroup vars;
    vars.push_back(x); vars.push_back(y);

    for (auto* s : {&sys1, &sys2, &sys3})
        s->AddVariableGroup(vars);

    sys1.AddFunction(x);       sys1.AddFunction(y);
    sys2.AddFunction(y);       sys2.AddFunction(x);
    sys3.AddFunction(x*y);     sys3.AddFunction(x+y);

    sys1 += sys2 += sys3;      // sys2 becomes sys2+sys3; sys1 becomes sys1+sys2+sys3

    Vec<complex_dbl> v(2);
    v << complex_dbl(2.0), complex_dbl(3.0);

    // sys1 originally: [x, y] = [2, 3]
    // sys2 originally: [y, x] = [3, 2]
    // sys3 originally: [xy, x+y] = [6, 5]
    // sys1 final:      [2+3+6, 3+2+5] = [11, 10]
    auto v1 = sys1.Eval(v);
    BOOST_CHECK_EQUAL(v1(0), complex_dbl(11.0));
    BOOST_CHECK_EQUAL(v1(1), complex_dbl(10.0));

    // sys2 final:      [3+6, 2+5] = [9, 7]
    auto v2 = sys2.Eval(v);
    BOOST_CHECK_EQUAL(v2(0), complex_dbl(9.0));
    BOOST_CHECK_EQUAL(v2(1), complex_dbl(7.0));
}


/**
\class bertini::System
\test \b add_incompatible_systems_throws Exercises the four guard clauses in
System::operator+= for mismatched function count, variable count, and
variable group count. Each branch should throw std::runtime_error.
*/
BOOST_AUTO_TEST_CASE(add_incompatible_systems_throws)
{
    Var x = Variable::Make("x"), y = Variable::Make("y"), z = Variable::Make("z");

    VariableGroup vars2; vars2.push_back(x); vars2.push_back(y);
    VariableGroup vars3; vars3.push_back(x); vars3.push_back(y); vars3.push_back(z);

    // Mismatched function count: 2 fns vs 1 fn, same vars.
    {
        bertini::System a, b;
        a.AddVariableGroup(vars2);  a.AddFunction(x);  a.AddFunction(y);
        b.AddVariableGroup(vars2);  b.AddFunction(x+y);
        BOOST_CHECK_THROW(a += b, std::runtime_error);
    }

    // Mismatched variable count: 2 vars vs 3 vars, same fn count.
    {
        bertini::System a, b;
        a.AddVariableGroup(vars2);  a.AddFunction(x+y);
        b.AddVariableGroup(vars3);  b.AddFunction(x+y+z);
        BOOST_CHECK_THROW(a += b, std::runtime_error);
    }

    // Mismatched variable group count: one VG of 2 vs two VGs of 1 each.
    {
        VariableGroup vg_x; vg_x.push_back(x);
        VariableGroup vg_y; vg_y.push_back(y);
        bertini::System a, b;
        a.AddVariableGroup(vars2);              a.AddFunction(x+y);
        b.AddVariableGroup(vg_x);  b.AddVariableGroup(vg_y);  b.AddFunction(x+y);
        BOOST_CHECK_THROW(a += b, std::runtime_error);
    }
}


/**
\class bertini::System
\test \b system_differentiate_wrt_time_linear Test the arithmetic sum of two Systems.
*/
BOOST_AUTO_TEST_CASE(system_differentiate_wrt_time_linear)
{
    Var x = Variable::Make("x");
    Var t = Variable::Make("t");
    auto f1 = (1-t)*x + t*(1-x);
    auto f2 = x-t;

    bertini::System S;
    S.AddUngroupedVariable(x);
    S.AddPathVariable(t);
    S.AddFunction(f1);
    S.AddFunction(f2);

    Vec<complex_dbl> v(1);
    v << 1.0;
    complex_dbl time(0.5,0.2);
    auto dS_dt = S.TimeDerivative(v,time);

    BOOST_CHECK_CLOSE( dS_dt(0).real(), complex_dbl(-1).real(), threshold_clearance_d);
    BOOST_CHECK_CLOSE( dS_dt(1).imag(), complex_dbl(-1).imag(), threshold_clearance_d);


}





/**
\class bertini::System
\test \b system_dehomogenize_FIFO_one_aff_group Test the dehomogenization of a point using the first-in-first-out variable ordering which is standard in Bertini 1.
*/
BOOST_AUTO_TEST_CASE(system_dehomogenize_FIFO_one_aff_group)
{
    bertini::System sys;
    Var x = Variable::Make("x"), y = Variable::Make("y");
    VariableGroup vars{x, y};
    sys.AddVariableGroup(vars);

    sys.Homogenize();

    Vec<complex_dbl> v(3);
    v << complex_dbl(2,3), complex_dbl(3,4), complex_dbl(4,5);

    auto d = sys.DehomogenizePoint(v);

    BOOST_CHECK_EQUAL(d.size(),2);

    BOOST_CHECK(abs(d(0) - v(1)/v(0)) < threshold_clearance_d);
    BOOST_CHECK(abs(d(1) - v(2)/v(0)) < threshold_clearance_d);
}


// A dehomogenized point is at the precision of the point, whatever the thread's (#656): the
// quotients used to be made at the thread's precision, so a point that ended in double came back
// at whatever precision the thread had.
BOOST_AUTO_TEST_CASE(a_dehomogenized_point_is_at_the_precision_of_the_point)
{
    bertini::DefaultPrecision(30);
    bertini::System sys;
    Var x = Variable::Make("x"), y = Variable::Make("y");
    sys.AddVariableGroup(VariableGroup{x, y});
    sys.Homogenize();

    for (unsigned point_digits : {16u, 30u, 50u})
        for (unsigned thread_digits : {16u, 30u, 70u})
        {
            Vec<complex_mp> v(3);
            v << complex_mp(2,3), complex_mp(3,4), complex_mp(4,5);
            bertini::Precision(v, point_digits);
            const bertini::ScopedThreadPrecision at_thread(thread_digits);
            const auto d = sys.DehomogenizePoint(v);
            BOOST_CHECK_EQUAL(bertini::PrecisionRequireUniform(d), point_digits);
            BOOST_CHECK_EQUAL(bertini::ThreadPrecision(), thread_digits);
        }
}

/**
\class bertini::System
\test \b system_dehomogenize_FIFO_two_aff_groups Test the dehomogenization of a point using the first-in-first-out variable ordering which is standard in Bertini 1.
*/
BOOST_AUTO_TEST_CASE(system_dehomogenize_FIFO_two_aff_groups)
{
    bertini::System sys;
    Var x = Variable::Make("x"), y = Variable::Make("y");
    Var z = Variable::Make("z"), w = Variable::Make("w");
    VariableGroup vars{x, y};
    VariableGroup vars2{z, w};
    sys.AddVariableGroup(vars);
    sys.AddVariableGroup(vars2);

    sys.Homogenize();

    Vec<complex_dbl> v(6);
    v << complex_dbl(2,3), complex_dbl(3,4), complex_dbl(4,5),
         complex_dbl(5,6), complex_dbl(6,7), complex_dbl(7,8);

    auto d = sys.DehomogenizePoint(v);


    BOOST_CHECK_EQUAL(d.size(),4);

    BOOST_CHECK(abs(d(0) - v(1)/v(0)) < threshold_clearance_d);
    BOOST_CHECK(abs(d(1) - v(2)/v(0)) < threshold_clearance_d);

    BOOST_CHECK(abs(d(2) - v(4)/v(3)) < threshold_clearance_d);
    BOOST_CHECK(abs(d(3) - v(5)/v(3)) < threshold_clearance_d);
}



/**
\class bertini::System
\test \b system_dehomogenize_FIFO_two_aff_groups_one_hom_group Test the dehomogenization of a point using the first-in-first-out variable ordering which is standard in Bertini 1.
*/
BOOST_AUTO_TEST_CASE(system_dehomogenize_FIFO_two_aff_groups_one_hom_group)
{
    bertini::System sys;
    Var x = Variable::Make("x"), y = Variable::Make("y");
    Var z = Variable::Make("z"), w = Variable::Make("w");
    Var h1 = Variable::Make("h1"), h2 = Variable::Make("h2");
    VariableGroup vars{x, y};
    VariableGroup vars2{h1,h2};
    VariableGroup vars3{z, w};
    sys.AddVariableGroup(vars);
    sys.AddHomVariableGroup(vars2);
    sys.AddVariableGroup(vars3);

    sys.Homogenize();

    Vec<complex_dbl> v(8);
    v << complex_dbl(2,3), complex_dbl(3,4), complex_dbl(4,5),
         complex_dbl(10,11), complex_dbl(11,12),
         complex_dbl(5,6), complex_dbl(6,7), complex_dbl(7,8);

    auto d = sys.DehomogenizePoint(v);


    BOOST_CHECK_EQUAL(d.size(),6);

    BOOST_CHECK(abs(d(0) - v(1)/v(0)) < threshold_clearance_d);
    BOOST_CHECK(abs(d(1) - v(2)/v(0)) < threshold_clearance_d);

    BOOST_CHECK(abs(d(2) - v(3)) < threshold_clearance_d);
    BOOST_CHECK(abs(d(3) - v(4)) < threshold_clearance_d);

    BOOST_CHECK(abs(d(4) - v(6)/v(5)) < threshold_clearance_d);
    BOOST_CHECK(abs(d(5) - v(7)/v(5)) < threshold_clearance_d);
}


/**
\class bertini::System
\test \b the_user_variable_ordering_names_each_coordinate_of_a_dehomogenized_point
UserVariableOrdering is VariableOrdering without the homogenizing variables, the groups in the order
they were added, the same before and after homogenizing, with one variable for each coordinate
DehomogenizePoint gives.
*/
BOOST_AUTO_TEST_CASE(the_user_variable_ordering_names_each_coordinate_of_a_dehomogenized_point)
{
    bertini::System sys;
    Var x = Variable::Make("x"), y = Variable::Make("y");
    Var z = Variable::Make("z"), w = Variable::Make("w");
    Var h1 = Variable::Make("h1"), h2 = Variable::Make("h2");
    Var u = Variable::Make("u");
    sys.AddVariableGroup(VariableGroup{x, y});
    sys.AddHomVariableGroup(VariableGroup{h1, h2});
    sys.AddUngroupedVariable(u);
    sys.AddVariableGroup(VariableGroup{z, w});

    VariableGroup const expected{x, y, h1, h2, u, z, w};
    BOOST_CHECK(sys.UserVariableOrdering() == expected);

    sys.Homogenize();
    BOOST_CHECK(sys.UserVariableOrdering() == expected);
    BOOST_CHECK_EQUAL(sys.VariableOrdering().size(), expected.size() + 2);

    Vec<complex_dbl> v(sys.NumVariables());
    for (Eigen::Index ii = 0; ii < v.size(); ++ii)
        v(ii) = complex_dbl(ii + 1, 1);
    BOOST_CHECK_EQUAL(sys.DehomogenizePoint(v).size(), static_cast<Eigen::Index>(expected.size()));
}


/**
\class bertini::System
\test \b dehomogenizing_a_point_of_a_system_not_homogenized_reads_each_affine_group_at_its_own_size
A system that is not homogenized, with two affine variable groups of different sizes, gives back
its point unchanged, in either order of the groups.  Each group after the first used to be read
at the first group's size, which read and wrote past the end of the point.
*/
BOOST_AUTO_TEST_CASE(dehomogenizing_a_point_of_a_system_not_homogenized_reads_each_affine_group_at_its_own_size)
{
    Var x = Variable::Make("x"), y = Variable::Make("y"), mu = Variable::Make("mu");

    bertini::System larger_first;
    larger_first.AddVariableGroup(VariableGroup{x, y});
    larger_first.AddVariableGroup(VariableGroup{mu});

    bertini::System smaller_first;
    smaller_first.AddVariableGroup(VariableGroup{mu});
    smaller_first.AddVariableGroup(VariableGroup{x, y});

    Vec<complex_dbl> v(3);
    v << complex_dbl(2,3), complex_dbl(3,4), complex_dbl(4,5);

    for (auto const* sys : {&larger_first, &smaller_first})
    {
        auto const d = sys->DehomogenizePoint(v);
        BOOST_REQUIRE_EQUAL(d.size(), 3);
        for (Eigen::Index ii = 0; ii < 3; ++ii)
            BOOST_CHECK_EQUAL(d(ii), v(ii));
    }
}



/**
\class bertini::System
\test \b system_dehomogenize_FIFO_one_hom_group Test the dehomogenization of a point using the first-in-first-out variable ordering which is standard in Bertini 1.
*/
BOOST_AUTO_TEST_CASE(system_dehomogenize_FIFO_one_hom_group)
{
    bertini::System sys;
    Var x = Variable::Make("x"), y = Variable::Make("y");
    VariableGroup vars{x, y};
    sys.AddHomVariableGroup(vars);

    sys.Homogenize();

    Vec<complex_dbl> v(2);
    v << complex_dbl(2,3), complex_dbl(3,4);

    auto d = sys.DehomogenizePoint(v);

    BOOST_CHECK_EQUAL(d.size(),2);

    BOOST_CHECK(abs(d(0) - v(0)) < threshold_clearance_d);
    BOOST_CHECK(abs(d(1) - v(1)) < threshold_clearance_d);
}


/**
\class bertini::System
\test \b dehomogenization_error_growth_bounds_the_users_error DehomogenizationErrorGrowth bounds how far
the user's point moves when every internal coordinate moves by at most delta, the bound is reached,
and it is taken group by group: a group whose internal coordinates are much larger than its user
coordinates (a nearly degenerate patch, b2#605) has a growth below 1 and does not lower another's.
*/
BOOST_AUTO_TEST_CASE(dehomogenization_error_growth_bounds_the_users_error)
{
    bertini::System sys;
    Var x = Variable::Make("x"), y = Variable::Make("y");
    Var z = Variable::Make("z"), w = Variable::Make("w");
    Var h1 = Variable::Make("h1"), h2 = Variable::Make("h2");
    sys.AddVariableGroup(VariableGroup{x, y});
    sys.AddHomVariableGroup(VariableGroup{h1, h2});
    sys.AddVariableGroup(VariableGroup{z, w});
    sys.Homogenize();

    // first affine group: internal coordinates about 40 times its user coordinates (i, 0.5)
    // second affine group: homogenizing coordinate 0.5, user coordinates (2, -4i)
    Vec<complex_dbl> v(8);
    v << complex_dbl(40,0), complex_dbl(0,40), complex_dbl(20,0),
         complex_dbl(0.3,0.1), complex_dbl(-0.2,0.7),
         complex_dbl(0.5,0), complex_dbl(1,0), complex_dbl(0,-2);

    double const first = (40. + 40.) / (40. * 40.);   // (1 + |u|) / |h| = 0.05
    double const second = (0.5 + 2.) / (0.5 * 0.5);  // 10
    double const growth = sys.DehomogenizationErrorGrowth(v);
    BOOST_CHECK_CLOSE(growth, std::max({first, 1., second}), 1e-12);

    // the bound holds for any perturbation of size delta, to first order ...
    double const delta = 1e-8;
    auto const d = sys.DehomogenizePoint(v);
    std::mt19937 generator(605);
    double const two_pi = 2 * std::acos(-1.0);    // M_PI is not standard C++ (MSVC's cmath lacks it)
    std::uniform_real_distribution<double> angle(0, two_pi), size(0, 1);
    for (int trial = 0; trial < 200; ++trial)
    {
        Vec<complex_dbl> dv(8);
        for (int k = 0; k < 8; ++k)
            dv(k) = std::polar(delta * size(generator), angle(generator));
        double const moved = (sys.DehomogenizePoint(Vec<complex_dbl>(v + dv)) - d).lpNorm<Eigen::Infinity>();
        BOOST_CHECK_LE(moved, growth * delta * (1 + 1e-6));
    }

    // ... and is reached: move the second group's largest coordinate by delta in the direction of
    // its user coordinate u = -4i, and the homogenizing coordinate by -delta, so that
    // du = (dy - u dh) / h = (-i delta - 4i delta) / 0.5 = -10i delta
    Vec<complex_dbl> worst = v;
    worst(7) += delta * complex_dbl(0,-1);
    worst(5) -= delta;
    double const reached = (sys.DehomogenizePoint(worst) - d).lpNorm<Eigen::Infinity>();
    BOOST_CHECK_CLOSE(reached, growth * delta, 1e-4);

    // a system whose only affine group is the degenerate one has growth below 1
    bertini::System alone;
    alone.AddVariableGroup(VariableGroup{x, y});
    alone.Homogenize();
    Vec<complex_dbl> a(3);
    a << complex_dbl(40,0), complex_dbl(0,40), complex_dbl(20,0);
    BOOST_CHECK_CLOSE(alone.DehomogenizationErrorGrowth(a), first, 1e-12);

    // the same in multiple precision
    Vec<complex_mp> a_mp(3);
    for (int k = 0; k < 3; ++k) a_mp(k) = complex_mp(a(k).real(), a(k).imag());
    BOOST_CHECK_CLOSE(static_cast<double>(alone.DehomogenizationErrorGrowth(a_mp)), first, 1e-12);

    // a point at infinity in that group
    a(0) = 0;
    BOOST_CHECK(std::isinf(alone.DehomogenizationErrorGrowth(a)));
}


/**
\class bertini::System
\test \b the_conjugate_patch_puts_a_point_at_unit_length_in_each_group The conjugate patch at a point
(b2#651): the point, rescaled to fit it, has length 1 in each variable group and satisfies it; a real
point has a real patch; SetPatch replaces a patched system's patch and refuses an unpatched system,
a patch on other groups, and a zero group.
*/
BOOST_AUTO_TEST_CASE(the_conjugate_patch_puts_a_point_at_unit_length_in_each_group)
{
    bertini::System sys;
    Var x = Variable::Make("x"), y = Variable::Make("y"), z = Variable::Make("z");
    sys.AddVariableGroup(VariableGroup{x, y});
    sys.AddVariableGroup(VariableGroup{z});
    sys.AddFunction(x * z - y);
    sys.AddFunction(y - 1);
    sys.Homogenize();
    sys.AutoPatch();

    Vec<complex_dbl> v(5);   // (h1, x, y), (h2, z)
    v << complex_dbl(40,0), complex_dbl(0,40), complex_dbl(20,-3), complex_dbl(0.3,0.1), complex_dbl(-2,0.7);

    auto const patch = sys.ConjugatePatchAt(v);
    auto const on_it = patch.RescalePoint(v);
    BOOST_CHECK_SMALL(on_it.head(3).norm() - 1, 1e-14);
    BOOST_CHECK_SMALL(on_it.tail(2).norm() - 1, 1e-14);
    BOOST_CHECK_SMALL(patch.Eval(on_it).lpNorm<Eigen::Infinity>(), 1e-14);
    // the same projective point: each group is a positive multiple of the original
    BOOST_CHECK_SMALL(std::abs(on_it(1) / on_it(0) - v(1) / v(0)), 1e-14);
    BOOST_CHECK_SMALL(std::abs(on_it(4) / on_it(3) - v(4) / v(3)), 1e-14);

    // the system takes it, and its patch is then the new one
    sys.SetPatch(patch);
    BOOST_CHECK(sys.GetPatch() == patch);
    BOOST_CHECK_SMALL(sys.RescalePointToFitPatch(v).head(3).norm() - 1, 1e-14);

    // in multiprecision, at the point's precision
    {
        bertini::DefaultPrecision(50);
        Vec<complex_mp> w(5);
        for (int k = 0; k < 5; ++k)
            w(k) = complex_mp(v(k).real(), v(k).imag());
        auto const patch_mp = sys.ConjugatePatchAt(w);
        auto const on_it_mp = patch_mp.RescalePoint(w);
        BOOST_CHECK_SMALL(static_cast<double>(abs(patch_mp.Eval(on_it_mp)(0))), 1e-45);
        bertini::DefaultPrecision(16);
    }

    // a real point has a real patch, so a real path stays real
    Vec<complex_dbl> real_point(5);
    real_point << 1., 2., -3., 0.5, 4.;
    // named: Coefficients() refers into the patch, which a temporary would not outlive the loop
    auto const real_patch = Patch::ConjugateAt(std::vector<unsigned>{3, 2}, real_point);
    for (auto const& group : real_patch.Coefficients())
        for (Eigen::Index k = 0; k < group.size(); ++k)
            BOOST_CHECK(group(k).imag() == 0);

    // refusals
    Vec<complex_dbl> zero_group = v;
    zero_group.tail(2).setZero();
    BOOST_CHECK_THROW(sys.ConjugatePatchAt(zero_group), bertini::InvalidArgument);
    BOOST_CHECK_THROW(sys.SetPatch(Patch::ConjugateAt(std::vector<unsigned>{2, 3}, v)), bertini::InvalidArgument);

    bertini::System unpatched;
    unpatched.AddVariableGroup(VariableGroup{x, y});
    unpatched.AddFunction(x - y);
    BOOST_CHECK_THROW(unpatched.SetPatch(patch), bertini::InvalidOperation);
    BOOST_CHECK_THROW(unpatched.ConjugatePatchAt(v), bertini::InvalidOperation);
}


/**
\class bertini::System
\test \b the_jacobian_in_user_coordinates_is_the_users_own The two measurements behind an endpoint's
condition numbers (b2#645, b2#653), on a system with an affine group and a projective one.
JacobianInUserCoordinates at a homogenized, patched point is the Jacobian the user's own system
(never homogenized) has at the user's point, with the projective group at unit length and the
conjugate patch's row for it.  UnitRepresentative has length 1 in each patched group, and the
singular values of the functions' Jacobian there do not depend on the scale the point came in with,
so not on the patch it was on.
*/
BOOST_AUTO_TEST_CASE(the_jacobian_in_user_coordinates_is_the_users_own)
{
    Var x = Variable::Make("x"), y = Variable::Make("y"), u = Variable::Make("u"), v = Variable::Make("v");
    auto make = [&]()
    {
        bertini::System s;
        s.AddVariableGroup(VariableGroup{x, y});
        s.AddHomVariableGroup(VariableGroup{u, v});
        s.AddFunction(x * y - 2);
        s.AddFunction(x * u - y * v);
        s.AddFunction(u * u - 3 * v * v + x * u * v);
        return s;
    };
    bertini::System users = make();     // the user's, as written
    bertini::System sys = make();
    sys.Homogenize();
    sys.AutoPatch();

    Vec<complex_dbl> p(4);    // a user point (x, y, u, v); the Jacobian identity holds at any point
    p << complex_dbl(1.5, -0.25), complex_dbl(-0.75, 2), complex_dbl(3, 1), complex_dbl(-0.5, 0.125);
    Vec<complex_dbl> const internal = sys.HomogenizePoint(p);   // (h, x, y, u, v), on the random patch

    // the projective group of the user's point at unit length: the user's coordinates there have no scale
    Vec<complex_dbl> q = p;
    q.tail(2) /= p.tail(2).norm();
    Mat<complex_dbl> expected(4, 4);
    expected.topRows(3) = users.Jacobian(q);
    expected.row(3) << 0, 0, std::conj(q(2)), std::conj(q(3));

    Mat<complex_dbl> const got = sys.JacobianInUserCoordinates(internal);
    BOOST_REQUIRE_EQUAL(got.rows(), 4);
    BOOST_REQUIRE_EQUAL(got.cols(), 4);
    // the projective group's phase is the patch's to choose: compare up to it.  The conjugate row
    // carries the conjugate of the phase.
    complex_dbl const phase = std::conj(got(3, 2) / expected(3, 2));
    BOOST_CHECK_SMALL(std::abs(std::abs(phase) - 1), 1e-13);
    Mat<complex_dbl> aligned = expected;
    for (int row = 0; row < 3; ++row)     // f2 has degree 1 in (u, v), f3 degree 2: undo the phase each row picked up
    {
        int const degree = row;           // f1: 0, f2: 1, f3: 2
        aligned.row(row).head(2) *= std::pow(phase, degree);
        aligned.row(row).tail(2) *= std::pow(phase, degree - 1);
    }
    aligned.row(3) *= std::conj(phase);
    BOOST_CHECK_SMALL((got - aligned).norm() / aligned.norm(), 1e-13);

    // the unit representative: length 1 in each patched group, the same projective point
    Vec<complex_dbl> const unit = sys.UnitRepresentative(internal);
    BOOST_CHECK_SMALL(unit.head(3).norm() - 1, 1e-14);
    BOOST_CHECK_SMALL(unit.tail(2).norm() - 1, 1e-14);
    BOOST_CHECK_SMALL(std::abs(unit(1) / unit(0) - p(0)), 1e-13);

    // the functions' singular values there do not depend on the scale of the point, group by group
    Vec<complex_dbl> rescaled = internal;
    rescaled.head(3) *= complex_dbl(-40, 3);
    rescaled.tail(2) *= complex_dbl(0.01, -0.02);
    auto functions_singular_values = [&sys](Vec<complex_dbl> const& w)
    {
        Mat<complex_dbl> const J = sys.Jacobian(sys.UnitRepresentative(w)).topRows(sys.NumNaturalFunctions());
        return Eigen::JacobiSVD<Mat<complex_dbl>>(J).singularValues().eval();
    };
    BOOST_CHECK_SMALL((functions_singular_values(internal) - functions_singular_values(rescaled)).norm(), 1e-13);

    // an unhomogenized, unpatched system's user coordinates are its own: its Jacobian, plus the
    // conjugate row of its projective group
    Mat<complex_dbl> const own = users.JacobianInUserCoordinates(q);
    BOOST_CHECK_SMALL((own - expected).norm() / expected.norm(), 1e-14);
}


/**
\class bertini::System
\test \b system_homogenize_point_unhomogenized_is_identity HomogenizePoint on an unhomogenized, unpatched system returns the point unchanged.
*/
BOOST_AUTO_TEST_CASE(system_homogenize_point_unhomogenized_is_identity)
{
    bertini::System sys;
    Var x = Variable::Make("x"), y = Variable::Make("y");
    VariableGroup vars{x, y};
    sys.AddVariableGroup(vars);

    Vec<complex_dbl> p(2);
    p << complex_dbl(3,4), complex_dbl(4,5);

    auto h = sys.HomogenizePoint(p);

    BOOST_CHECK_EQUAL(h.size(),2);
    BOOST_CHECK(abs(h(0) - p(0)) < threshold_clearance_d);
    BOOST_CHECK(abs(h(1) - p(1)) < threshold_clearance_d);
}


/**
\class bertini::System
\test \b system_homogenize_point_FIFO_one_aff_group HomogenizePoint inserts the homogenizing coordinate with value 1, and dehomogenization inverts it.
*/
BOOST_AUTO_TEST_CASE(system_homogenize_point_FIFO_one_aff_group)
{
    bertini::System sys;
    Var x = Variable::Make("x"), y = Variable::Make("y");
    VariableGroup vars{x, y};
    sys.AddVariableGroup(vars);

    sys.Homogenize();

    Vec<complex_dbl> p(2);
    p << complex_dbl(3,4), complex_dbl(4,5);

    auto h = sys.HomogenizePoint(p);

    BOOST_CHECK_EQUAL(h.size(),3);
    BOOST_CHECK(abs(h(0) - complex_dbl(1)) < threshold_clearance_d);
    BOOST_CHECK(abs(h(1) - p(0)) < threshold_clearance_d);
    BOOST_CHECK(abs(h(2) - p(1)) < threshold_clearance_d);

    auto p_again = sys.DehomogenizePoint(h);
    BOOST_CHECK_EQUAL(p_again.size(),2);
    BOOST_CHECK(abs(p_again(0) - p(0)) < threshold_clearance_d);
    BOOST_CHECK(abs(p_again(1) - p(1)) < threshold_clearance_d);
}


/**
\class bertini::System
\test \b system_homogenize_point_FIFO_mixed_groups HomogenizePoint handles affine groups, hom groups, and dehomogenization inverts it, with multiple group types in play.
*/
BOOST_AUTO_TEST_CASE(system_homogenize_point_FIFO_mixed_groups)
{
    bertini::System sys;
    Var x = Variable::Make("x"), y = Variable::Make("y");
    Var z = Variable::Make("z"), w = Variable::Make("w");
    Var h1 = Variable::Make("h1"), h2 = Variable::Make("h2");
    VariableGroup vars{x, y};
    VariableGroup vars2{h1,h2};
    VariableGroup vars3{z, w};
    sys.AddVariableGroup(vars);
    sys.AddHomVariableGroup(vars2);
    sys.AddVariableGroup(vars3);

    sys.Homogenize();

    Vec<complex_dbl> p(6);
    p << complex_dbl(3,4), complex_dbl(4,5),
         complex_dbl(10,11), complex_dbl(11,12),
         complex_dbl(6,7), complex_dbl(7,8);

    auto h = sys.HomogenizePoint(p);

    BOOST_CHECK_EQUAL(h.size(),8);
    // [hom0, x, y, hom-group passthrough, hom1, z, w]
    BOOST_CHECK(abs(h(0) - complex_dbl(1)) < threshold_clearance_d);
    BOOST_CHECK(abs(h(1) - p(0)) < threshold_clearance_d);
    BOOST_CHECK(abs(h(2) - p(1)) < threshold_clearance_d);
    BOOST_CHECK(abs(h(3) - p(2)) < threshold_clearance_d);
    BOOST_CHECK(abs(h(4) - p(3)) < threshold_clearance_d);
    BOOST_CHECK(abs(h(5) - complex_dbl(1)) < threshold_clearance_d);
    BOOST_CHECK(abs(h(6) - p(4)) < threshold_clearance_d);
    BOOST_CHECK(abs(h(7) - p(5)) < threshold_clearance_d);

    auto p_again = sys.DehomogenizePoint(h);
    BOOST_CHECK_EQUAL(p_again.size(),6);
    for (int ii = 0; ii < 6; ++ii)
        BOOST_CHECK(abs(p_again(ii) - p(ii)) < threshold_clearance_d);
}




/**
\class bertini::System
\test \b system_dehomogenize_FIFO_one_hom_group_two_ungrouped_vars Test the dehomogenization of a point using the first-in-first-out variable ordering which is standard in Bertini 1.
*/
BOOST_AUTO_TEST_CASE(system_dehomogenize_FIFO_one_hom_group_two_ungrouped_vars)
{
    bertini::System sys;
    Var x = Variable::Make("x"), y = Variable::Make("y");
    Var z = Variable::Make("z"), w = Variable::Make("w");
    VariableGroup vars{x, y};

    sys.AddHomVariableGroup(vars);
    sys.AddUngroupedVariable(z);
    sys.AddUngroupedVariable(w);

    sys.Homogenize();

    Vec<complex_dbl> v(4);
    v << complex_dbl(2,3), complex_dbl(3,4), complex_dbl(4,5), complex_dbl(5,6);

    auto d = sys.DehomogenizePoint(v);

    BOOST_CHECK_EQUAL(d.size(),4);

    BOOST_CHECK(abs(d(0) - v(0)) < threshold_clearance_d);
    BOOST_CHECK(abs(d(1) - v(1)) < threshold_clearance_d);
    BOOST_CHECK(abs(d(2) - v(2)) < threshold_clearance_d);
    BOOST_CHECK(abs(d(3) - v(3)) < threshold_clearance_d);
}

/**
\class bertini::System
\test \b system_dehomogenize_FIFO_one_aff_group_two_ungrouped_vars_another_aff_grp_hom_grp Test the dehomogenization of a point using the first-in-first-out variable ordering which is standard in Bertini 1.
*/
BOOST_AUTO_TEST_CASE(system_dehomogenize_FIFO_one_aff_group_two_ungrouped_vars_another_aff_grp_hom_grp)
{
    bertini::System sys;
    Var x = Variable::Make("x"), y = Variable::Make("y");
    Var z = Variable::Make("z"), w = Variable::Make("w");
    Var h1 = Variable::Make("h1"), h2 = Variable::Make("h2");
    Var u1 = Variable::Make("u1"), u2 = Variable::Make("u2");

    VariableGroup vars{x,y};
    VariableGroup vars2{z,w};

    VariableGroup vars3{h1,h2};

    sys.AddVariableGroup(vars);
    sys.AddUngroupedVariable(u1);
    sys.AddUngroupedVariable(u2);
    sys.AddVariableGroup(vars2);
    sys.AddHomVariableGroup(vars3);

    sys.Homogenize();

    Vec<complex_dbl> v(10);
    v << complex_dbl(2,3), complex_dbl(3,4), complex_dbl(4,5),
         complex_dbl(10,11), complex_dbl(11,12),
         complex_dbl(5,6), complex_dbl(6,7), complex_dbl(7,8),
         complex_dbl(12,13), complex_dbl(13,14);

    auto d = sys.DehomogenizePoint(v);

    BOOST_CHECK_EQUAL(d.size(),8);

    BOOST_CHECK(abs(d(0) - v(1)/v(0)) < threshold_clearance_d);
    BOOST_CHECK(abs(d(1) - v(2)/v(0)) < threshold_clearance_d);

    BOOST_CHECK(abs(d(2) - v(3)) < threshold_clearance_d);
    BOOST_CHECK(abs(d(3) - v(4)) < threshold_clearance_d);

    BOOST_CHECK(abs(d(4) - v(6)/v(5)) < threshold_clearance_d);
    BOOST_CHECK(abs(d(5) - v(7)/v(5)) < threshold_clearance_d);

    BOOST_CHECK(abs(d(6) - v(8)) < threshold_clearance_d);
    BOOST_CHECK(abs(d(7) - v(9)) < threshold_clearance_d);
}










/**
\class bertini::System
\test \b system_estimate_coeff_bound_linear Test the estimation of the largest coefficient in a system, including its derivatives.
*/
BOOST_AUTO_TEST_CASE(system_estimate_coeff_bound_linear)
{
    bertini::DefaultPrecision(CLASS_TEST_MPFR_DEFAULT_DIGITS);

    Var x = Variable::Make("x");
    Var t = Variable::Make("t");

    bertini::System S;
    S.AddUngroupedVariable(x);
    S.AddPathVariable(t);
    S.AddFunction((1-t)*x + t*(1-x));
    S.AddFunction(x-t);

    real_mp coefficient_bound = S.CoefficientBound<mpfr>();
    BOOST_CHECK(coefficient_bound < real_mp("10"));
    BOOST_CHECK(coefficient_bound > real_mp("0.5"));
}


/**
\class bertini::System
\test \b system_estimate_coeff_bound_quartic Test the estimation of the largest coefficient in a system, including its derivatives.
*/
BOOST_AUTO_TEST_CASE(system_estimate_coeff_bound_quartic)
{
    bertini::DefaultPrecision(CLASS_TEST_MPFR_DEFAULT_DIGITS);

    bertini::System sys;
    Var x = Variable::Make("x"), y = Variable::Make("y"), z = Variable::Make("z");

    VariableGroup vars{x,y,z};

    sys.AddVariableGroup(vars);
    sys.AddFunction(y+x*y + real_mp("0.5"));
    sys.AddFunction(pow(x,3)+x*y+bertini::node::E());
    sys.AddFunction(pow(x,2)*pow(y,2)+x*y*z*z - 1);

    real_mp coefficient_bound = sys.CoefficientBound<mpfr>();
    BOOST_CHECK(coefficient_bound < real_mp("5"));
    BOOST_CHECK(coefficient_bound > real_mp("2"));
}



/**
\class bertini::System
\test \b system_estimate_coeff_bound_quartic Test the estimation of the largest coefficient in a system, including its derivatives.
*/
BOOST_AUTO_TEST_CASE(system_estimate_coeff_bound_homogenized_quartic)
{
    bertini::DefaultPrecision(CLASS_TEST_MPFR_DEFAULT_DIGITS);

    // AutoPatch coefficients come from RandomBoundedModulus; seeding makes this test's draws
    // (and hence the <10 threshold below) deterministic regardless of which other
    // tests ran first.  The draws honor SetGlobalSeed (it draws from the thread's draw stream).
    bertini::SetGlobalSeed(1u);

    bertini::System sys;
    Var x = Variable::Make("x"), y = Variable::Make("y"), z = Variable::Make("z");

    VariableGroup vars{x,y,z};

    sys.AddVariableGroup(vars);
    sys.AddFunction(y+x*y + real_mp("0.5"));
    sys.AddFunction(pow(x,3)+x*y+bertini::node::E());
    sys.AddFunction(pow(x,2)*pow(y,2)+x*y*z*z - 1);

    sys.Homogenize();
    sys.AutoPatch();

    real_mp coefficient_bound = sys.CoefficientBound<mpfr>();
    BOOST_CHECK(coefficient_bound < real_mp("10"));
    BOOST_CHECK(coefficient_bound > real_mp("2"));
}


/**
\class bertini::System
\test \b system_homogenize_point_lands_on_patch On a patched system, HomogenizePoint produces a point ON the patch (rescaling it again is the identity), and dehomogenizing recovers the user point.
*/
BOOST_AUTO_TEST_CASE(system_homogenize_point_lands_on_patch)
{
    bertini::System sys;
    Var x = Variable::Make("x"), y = Variable::Make("y");
    VariableGroup vars{x, y};
    sys.AddVariableGroup(vars);

    sys.Homogenize();
    sys.AutoPatch();

    Vec<complex_dbl> p(2);
    p << complex_dbl(3,4), complex_dbl(4,5);

    auto h = sys.HomogenizePoint(p);
    BOOST_CHECK_EQUAL(h.size(),3);

    // already on the patch: rescaling is the identity
    auto h_rescaled = sys.RescalePointToFitPatch(h);
    for (int ii = 0; ii < 3; ++ii)
        BOOST_CHECK(abs(h_rescaled(ii) - h(ii)) < threshold_clearance_d);

    // projectively the same point: dehomogenizing recovers the user coordinates
    auto p_again = sys.DehomogenizePoint(h);
    BOOST_CHECK(abs(p_again(0) - p(0)) < threshold_clearance_d);
    BOOST_CHECK(abs(p_again(1) - p(1)) < threshold_clearance_d);

    // and the round trip from an on-patch internal point is exact:
    // Hom(Dehom(s)) == s for s on the patch
    Vec<complex_dbl> v(3);
    v << complex_dbl(2,3), complex_dbl(3,4), complex_dbl(4,5);
    auto s = sys.RescalePointToFitPatch(v);
    auto s_again = sys.HomogenizePoint(sys.DehomogenizePoint(s));
    for (int ii = 0; ii < 3; ++ii)
        BOOST_CHECK(abs(s_again(ii) - s(ii)) < threshold_clearance_d);
}

/**
\class bertini::System
\test \b system_estimate_degree_bound_linear Test the estimation of the degree in a system, including its derivatives.
*/
BOOST_AUTO_TEST_CASE(system_estimate_degree_bound_linear)
{
    bertini::DefaultPrecision(CLASS_TEST_MPFR_DEFAULT_DIGITS);

    Var x = Variable::Make("x");
    Var t = Variable::Make("t");

    bertini::System S;
    S.AddUngroupedVariable(x);
    S.AddPathVariable(t);
    S.AddFunction((1-t)*x + t*(1-x));
    S.AddFunction(x-t);

    real_mp degree_bound = S.DegreeBound();
    BOOST_CHECK(degree_bound == real_mp("1"));
}


/**
\class bertini::System
\test \b system_estimate_degree_bound_quartic Test the estimation of the degree in a system, including its derivatives.
*/
BOOST_AUTO_TEST_CASE(system_estimate_degree_bound_quartic)
{
    bertini::DefaultPrecision(CLASS_TEST_MPFR_DEFAULT_DIGITS);

    bertini::System sys;
    Var x = Variable::Make("x"), y = Variable::Make("y"), z = Variable::Make("z");

    VariableGroup vars{x,y,z};

    sys.AddVariableGroup(vars);
    sys.AddFunction(y+x*y + real_mp("0.5"));
    sys.AddFunction(pow(x,3)+x*y+bertini::node::E());
    sys.AddFunction(pow(x,2)*pow(y,2)+x*y*z*z - 1);

    real_mp degree_bound = sys.DegreeBound();
    BOOST_CHECK(degree_bound == real_mp("4"));
}




/**
\class bertini::System
\test \b system_multiply_by_node Ensure that multiplication of a system by a node doesn't affect other copies of a system
*/
BOOST_AUTO_TEST_CASE(system_multiply_by_node)
{
    bertini::DefaultPrecision(CLASS_TEST_MPFR_DEFAULT_DIGITS);

    bertini::System sys1, sys2;
    Var x = Variable::Make("x"), y = Variable::Make("y"), z = Variable::Make("z");

    VariableGroup vars{x,y,z};

    sys1.AddVariableGroup(vars);
    sys1.AddFunction(x);
    sys1.AddFunction(y);
    sys1.AddFunction(z);

    sys2.AddVariableGroup(vars);
    sys2.AddFunction(y+x*y + real_mp("0.5"));
    sys2.AddFunction(pow(x,3)+x*y+bertini::node::E());
    sys2.AddFunction(pow(x,2)*pow(y,2)+x*y*z*z - 1);

    Var t = Variable::Make("t");

    auto sys_copy1 = t*sys1;
    auto sys_copy2 = (1-t)*sys2;

    auto sys_copy3 = sys_copy1 + sys_copy2; // this line couples the two systems...  this coupling is total garbage!!!  this 'homotopy' should never be used.
}



/**
\class bertini::System
\test \b concatenate_two_systems Test that contactenation of two systems works correctly
*/
BOOST_AUTO_TEST_CASE(concatenate_two_systems)
{
    bertini::System sys1, sys2;
    Var x = Variable::Make("x"), y = Variable::Make("y"), z = Variable::Make("z");

    VariableGroup vars{x,y,z};

    sys1.AddVariableGroup(vars);
    sys1.AddFunction(x);
    sys1.AddFunction(y);
    sys1.AddFunction(z);

    sys2.AddVariableGroup(vars);
    sys2.AddFunction(y+x*y + real_mp("0.5"));
    sys2.AddFunction(pow(x,3)+x*y+bertini::node::E());
    sys2.AddFunction(pow(x,2)*pow(y,2)+x*y*z*z - 1);


    auto sys3 = Concatenate(sys1, sys2);

    BOOST_CHECK_EQUAL(sys3.NumNaturalFunctions(),6);
}

/**
\class bertini::System
\test \b concatenate_accepts_a_structured_block_system  Concatenate must append the functions of a
system whose rows live in a structured block (a linear-forms slice), not only PolynomialBlock rows.
Regression: it iterated sys2.Function(ii) -- which reads only the PolynomialBlock -- so a structured
operand was skipped (and null-deref/segfaulted when it had no polynomial block).
*/
BOOST_AUTO_TEST_CASE(concatenate_accepts_a_structured_block_system)
{
    Var x = Variable::Make("x"), y = Variable::Make("y");
    bertini::VariableGroup vars{x,y};

    bertini::System sys1;
    sys1.AddVariableGroup(vars);
    sys1.AddFunction(x*x + y*y - 1);          // a polynomial: f0 = x^2 + y^2 - 1

    // a system whose two functions live in a LinearFormsBlock (a slice): f = 2x+3y+1, x-y+4
    bertini::Mat<bertini::complex_mp> M(2,3);
    M << bertini::complex_mp(2), bertini::complex_mp(3),  bertini::complex_mp(1),
         bertini::complex_mp(1), bertini::complex_mp(-1), bertini::complex_mp(4);
    auto sys2 = bertini::Slice::FromCoefficients(vars, M).AsSystem();

    auto sys3 = Concatenate(sys1, sys2);      // used to segfault on the structured operand
    BOOST_CHECK_EQUAL(sys3.NumNaturalFunctions(), 3);

    // at (x,y) = (1,1):  f0 = 1,  f1 = 6,  f2 = 4
    bertini::Vec<bertini::complex_dbl> p(2); p << bertini::complex_dbl(1), bertini::complex_dbl(1);
    auto v = sys3.Eval(p);
    BOOST_CHECK_EQUAL(v.size(), 3);
    BOOST_CHECK_CLOSE(v(0).real(), 1.0, 1e-11);
    BOOST_CHECK_CLOSE(v(1).real(), 6.0, 1e-11);
    BOOST_CHECK_CLOSE(v(2).real(), 4.0, 1e-11);
}

/**
\class bertini::System
\test \b concatenate_copies_patch_from_patched_operand When exactly one operand is patched,
Concatenate must give the result that operand's patch.  Regression: Concatenate used to call
sys1.CopyPatches(sys1) -- copying patches from itself, a no-op -- so the patch was silently
dropped and the result came out unpatched.
*/
BOOST_AUTO_TEST_CASE(concatenate_copies_patch_from_patched_operand)
{
    bertini::SetGlobalSeed(1u); // AutoPatch draws random patch coefficients

    Var x = Variable::Make("x"), y = Variable::Make("y");
    VariableGroup vars{x,y};

    bertini::System base;
    base.AddVariableGroup(vars);
    base.AddFunction(x*x + y*y - 1);
    base.Homogenize();

    // Two systems with identical variable ordering (clones share the node DAG), only one patched.
    auto sys1 = Clone(base);              // unpatched
    auto sys2 = Clone(base);
    sys2.AutoPatch();                     // patched

    BOOST_CHECK(!sys1.IsPatched());
    BOOST_CHECK(sys2.IsPatched());

    auto sys3 = Concatenate(sys1, sys2);
    BOOST_CHECK(sys3.IsPatched());
    BOOST_CHECK(sys3.GetPatch() == sys2.GetPatch());
}

/**
\class bertini::System
\test \b parsed_system_evaluates_correctly
*/
BOOST_AUTO_TEST_CASE(parsed_system_evaluates_correctly)
{

    std::string str = "function f; variable_group x1, x2; y = x1*x2; f = y*y;";

    bertini::System sys;
    [[maybe_unused]] bool s = bertini::parsing::classic::parse(str.begin(), str.end(), sys);

    Vec<complex_dbl> values(2);

    values(0) = complex_dbl(2.0);
    values(1) = complex_dbl(3.0);

    Vec<complex_dbl> v(sys.NumNaturalFunctions());
    sys.EvalInPlace(v, values);

    BOOST_CHECK_EQUAL(v(0), 36.0);


    auto J = sys.Jacobian(values);

    double x1 = 2;
    double x2 = 3;

    BOOST_CHECK_EQUAL(J(0,0), 2*x1*x2*x2);
    BOOST_CHECK_EQUAL(J(0,1), x1*x1*2*x2);
}






BOOST_AUTO_TEST_CASE(variable_group_sizes_and_degrees_homvargrp)
{
    Var x = Variable::Make("x");
    Var y = Variable::Make("y");

    System sys;

    VariableGroup v1{x};
    VariableGroup v2{y};

    sys.AddHomVariableGroup(v1);
    sys.AddHomVariableGroup(v2);

    sys.AddFunction(x*y - 1);
    sys.AddFunction(pow(x,2) - 1);

    auto size_of_each_var_gp = sys.VariableGroupSizes();

    BOOST_CHECK_EQUAL(size_of_each_var_gp[0], 1);
    BOOST_CHECK_EQUAL(size_of_each_var_gp[1], 1);

    BOOST_CHECK(!sys.IsHomogeneous());
}

BOOST_AUTO_TEST_CASE(variable_group_sizes_and_degrees_affvargrp)
{
    Var x = Variable::Make("x");
    Var y = Variable::Make("y");

    System sys;

    VariableGroup v1{x};
    VariableGroup v2{y};

    sys.AddVariableGroup(v1);
    sys.AddVariableGroup(v2);

    sys.AddFunction(x*y - 1);
    sys.AddFunction(pow(x,2) - 1);

    auto size_of_each_var_gp = sys.VariableGroupSizes();

    BOOST_CHECK_EQUAL(size_of_each_var_gp[0], 1);
    BOOST_CHECK_EQUAL(size_of_each_var_gp[1], 1);


    sys.Homogenize();

    size_of_each_var_gp = sys.VariableGroupSizes();

    BOOST_CHECK_EQUAL(size_of_each_var_gp[0], 2);
    BOOST_CHECK_EQUAL(size_of_each_var_gp[1], 2);
}



BOOST_AUTO_TEST_CASE(clone_system_new_variables_evaluation)
{
    bertini::DefaultPrecision(CLASS_TEST_MPFR_DEFAULT_DIGITS);
    auto sys = bertini::system::Precon::GriewankOsborn();
    Vec<mpfr> x1(2), x2(2);
    x1(0) = bertini::RandomUnit<mpfr>();
    x1(1) = bertini::RandomUnit<mpfr>();

    auto f = sys.Eval(x1);

    auto sys_clone = bertini::Clone(sys);

    x2(0) = mpfr{2};
    x2(1) = mpfr{3};

    auto f_clone = sys_clone.Eval(x2);

    BOOST_CHECK_EQUAL(mpfr(2.5), f_clone(0));
    BOOST_CHECK_EQUAL(mpfr(-1), f_clone(1));

    auto f_clone2 = sys_clone.Eval(x1);
    auto f2 = sys.Eval<mpfr>();

    BOOST_CHECK_EQUAL(f,f2);
    BOOST_CHECK_EQUAL(f_clone2,f2);
}



/**
\class bertini::node
\test \b gather_variables_alphabetical GatherVariables returns the distinct
variables of a set of functions, de-duplicated and sorted alphabetically by name.
*/
BOOST_AUTO_TEST_CASE(gather_variables_alphabetical)
{
    Var x = Variable::Make("x");
    Var y = Variable::Make("y");
    Var z = Variable::Make("z");

    // note: declared out of alphabetical order, x used twice
    auto f1 = (pow(z,2) + y*x);
    auto f2 = (x - y);

    auto found = bertini::node::GatherVariables(std::vector<std::shared_ptr<bertini::node::Node>>{f1, f2});

    BOOST_CHECK_EQUAL(found.size(), 3);
    BOOST_CHECK_EQUAL(found[0]->name(), "x");
    BOOST_CHECK_EQUAL(found[1]->name(), "y");
    BOOST_CHECK_EQUAL(found[2]->name(), "z");
}


/**
\class bertini::System
\test \b system_construct_from_functions Constructing a System from a list of
functions auto-discovers the variables into a single affine variable group.
*/
BOOST_AUTO_TEST_CASE(system_construct_from_functions)
{
    Var x = Variable::Make("x");
    Var y = Variable::Make("y");
    Var z = Variable::Make("z");

    auto f1 = (x*y*z);
    auto f2 = (x + y + z);

    bertini::System sys(std::vector<std::shared_ptr<bertini::node::Node>>{f1, f2});

    BOOST_CHECK_EQUAL(sys.NumTotalFunctions(), 2);
    BOOST_CHECK_EQUAL(sys.NumVariableGroups(), 1);
    BOOST_CHECK_EQUAL(sys.NumVariables(), 3);

    auto const& ordering = sys.Variables();
    BOOST_CHECK_EQUAL(ordering[0]->name(), "x");
    BOOST_CHECK_EQUAL(ordering[1]->name(), "y");
    BOOST_CHECK_EQUAL(ordering[2]->name(), "z");
}


/**
\class bertini::System
\test \b system_set_variable_groups SetVariableGroups replaces the whole
variable-group structure with the supplied affine groups.
*/
BOOST_AUTO_TEST_CASE(system_set_variable_groups)
{
    Var x = Variable::Make("x");
    Var y = Variable::Make("y");
    Var z = Variable::Make("z");

    auto f1 = (x*y*z);

    bertini::System sys(std::vector<std::shared_ptr<bertini::node::Node>>{f1});
    BOOST_CHECK_EQUAL(sys.NumVariableGroups(), 1);

    bertini::VariableGroup g1{x};
    bertini::VariableGroup g2{y, z};
    sys.SetVariableGroups(std::vector<bertini::VariableGroup>{g1, g2});

    BOOST_CHECK_EQUAL(sys.NumVariableGroups(), 2);
    BOOST_CHECK_EQUAL(sys.NumVariables(), 3);
}


// ---- Symbolic Jacobian (matrix of expression nodes) -------------------------------------------

/**
\class bertini::System
\test \b symbolic_jacobian_free_function The free SymbolicJacobian(functions, variables) builds the
matrix of partial-derivative expressions, row-major, with the right shape and entries.
*/
BOOST_AUTO_TEST_CASE(symbolic_jacobian_free_function)
{
    Var x = Variable::Make("x");
    Var y = Variable::Make("y");
    auto f0 = pow(x,2)*y;        // d/dx = 2xy,  d/dy = x^2
    auto f1 = x*y - pow(y,2);    // d/dx = y,    d/dy = x - 2y

    bertini::VariableGroup vars{x, y};
    auto J = bertini::SymbolicJacobian(std::vector<std::shared_ptr<bertini::node::Node>>{f0, f1}, vars);

    BOOST_CHECK_EQUAL(J.rows, 2u);
    BOOST_CHECK_EQUAL(J.cols, 2u);
    BOOST_CHECK_EQUAL(J.entries.size(), 4u);

    std::map<std::string, complex_dbl> pt{{"x", complex_dbl(2)}, {"y", complex_dbl(3)}};
    BOOST_CHECK_SMALL(std::abs(bertini::test::EvalAt<complex_dbl>(J.entries[0], pt) - complex_dbl(12)), 1e-12); // 2*2*3
    BOOST_CHECK_SMALL(std::abs(bertini::test::EvalAt<complex_dbl>(J.entries[1], pt) - complex_dbl(4)),  1e-12); // 2^2
    BOOST_CHECK_SMALL(std::abs(bertini::test::EvalAt<complex_dbl>(J.entries[2], pt) - complex_dbl(3)),  1e-12); // y
    BOOST_CHECK_SMALL(std::abs(bertini::test::EvalAt<complex_dbl>(J.entries[3], pt) - complex_dbl(-4)), 1e-12); // 2 - 2*3
}

/**
\class bertini::System
\test \b system_symbolic_jacobian_usercoordinates System::SymbolicJacobian(true) differentiates the
declared functions w.r.t. the affine variable groups, matching the free function.
*/
BOOST_AUTO_TEST_CASE(system_symbolic_jacobian_usercoordinates)
{
    Var x = Variable::Make("x");
    Var y = Variable::Make("y");
    auto f0 = pow(x,2)*y;
    auto f1 = x*y - pow(y,2);

    bertini::System S;
    S.AddVariableGroup(bertini::VariableGroup{x, y});
    S.AddFunction(f0);
    S.AddFunction(f1);

    auto J = S.SymbolicJacobian(true);
    BOOST_CHECK_EQUAL(J.rows, 2u);
    BOOST_CHECK_EQUAL(J.cols, 2u);

    std::map<std::string, complex_dbl> pt{{"x", complex_dbl(2)}, {"y", complex_dbl(3)}};
    BOOST_CHECK_SMALL(std::abs(bertini::test::EvalAt<complex_dbl>(J.entries[0], pt) - complex_dbl(12)), 1e-12);
    BOOST_CHECK_SMALL(std::abs(bertini::test::EvalAt<complex_dbl>(J.entries[3], pt) - complex_dbl(-4)), 1e-12);
}

/**
\class bertini::System
\test \b system_symbolic_jacobian_usercoordinates_after_homogenize After homogenization, the
user-coordinate Jacobian still differentiates the *natural* functions: no homogenizing variable
appears, and the entries match the affine partials.
*/
BOOST_AUTO_TEST_CASE(system_symbolic_jacobian_usercoordinates_after_homogenize)
{
    Var x = Variable::Make("x");
    Var y = Variable::Make("y");
    auto f0 = pow(x,2)*y;
    auto f1 = x*y - pow(y,2);

    bertini::System S;
    S.AddVariableGroup(bertini::VariableGroup{x, y});
    S.AddFunction(f0);
    S.AddFunction(f1);
    S.Homogenize();

    auto J = S.SymbolicJacobian(true);
    BOOST_CHECK_EQUAL(J.rows, 2u);
    BOOST_CHECK_EQUAL(J.cols, 2u);   // only x and y -- NOT the homogenizing variable

    for (auto const& e : J.entries)
        for (auto const& v : bertini::node::GatherVariables(e))
            BOOST_CHECK(v->name() != "HOM_VAR_0");

    std::map<std::string, complex_dbl> pt{{"x", complex_dbl(2)}, {"y", complex_dbl(3)}};
    BOOST_CHECK_SMALL(std::abs(bertini::test::EvalAt<complex_dbl>(J.entries[0], pt) - complex_dbl(12)), 1e-12);
    BOOST_CHECK_SMALL(std::abs(bertini::test::EvalAt<complex_dbl>(J.entries[1], pt) - complex_dbl(4)),  1e-12);
}

/**
\class bertini::System
\test \b system_symbolic_jacobian_internal_includes_patch The internal-coordinate Jacobian keeps the
homogenizing variable as a column and appends one patch row per variable group.
*/
BOOST_AUTO_TEST_CASE(system_symbolic_jacobian_internal_includes_patch)
{
    Var x = Variable::Make("x");
    Var y = Variable::Make("y");
    auto f0 = pow(x,2)*y;
    auto f1 = x*y - pow(y,2);

    bertini::System S;
    S.AddVariableGroup(bertini::VariableGroup{x, y});
    S.AddFunction(f0);
    S.AddFunction(f1);
    S.Homogenize();
    S.AutoPatch();

    auto Juser = S.SymbolicJacobian(true);
    BOOST_CHECK_EQUAL(Juser.cols, 2u);

    auto Jint = S.SymbolicJacobian(false);
    BOOST_CHECK_EQUAL(Jint.cols, static_cast<size_t>(S.NumVariables())); // includes the homogenizing variable
    BOOST_CHECK_EQUAL(Jint.rows, 2u + 1u);                                // 2 functions + 1 patch row (one variable group)
}


// ---- variable-name validation ----
// A Variable's name must be a well-formed identifier; an expression, operator,
// whitespace, leading digit, or empty string is rejected at construction.

BOOST_AUTO_TEST_CASE(variable_name_expression_is_rejected)
{
    BOOST_CHECK_THROW(Variable::Make("x^2+1"), std::runtime_error);
    BOOST_CHECK_THROW(Variable::Make("2x"),    std::runtime_error);
    BOOST_CHECK_THROW(Variable::Make("a b"),   std::runtime_error);
    BOOST_CHECK_THROW(Variable::Make(""),      std::runtime_error);
    BOOST_CHECK_THROW(Variable::Make(") ; x"), std::runtime_error);
}

BOOST_AUTO_TEST_CASE(variable_name_valid_identifiers_accepted)
{
    BOOST_CHECK_NO_THROW(Variable::Make("x"));
    BOOST_CHECK_NO_THROW(Variable::Make("x_1"));
    BOOST_CHECK_NO_THROW(Variable::Make("x[0]"));
    BOOST_CHECK_NO_THROW(Variable::Make("\xCE\xA9"));         // Ω
    BOOST_CHECK_NO_THROW(Variable::Make("\xF0\x9F\x8E\x89")); // 🎉 (emoji)
}


// ---- path-variable / user-variable collision avoidance ----
// An auto-constructed homotopy's path variable must never share a name with a user
// variable.  UniquePathVariableName generates a collision-free name; AddPathVariable
// throws if a chosen name collides (the backstop all homotopy builders funnel through).

BOOST_AUTO_TEST_CASE(unique_path_variable_name_passes_through_when_free)
{
    Var x = Variable::Make("x");
    Var y = Variable::Make("y");
    System sys;
    sys.AddVariableGroup(VariableGroup{x, y});
    BOOST_CHECK_EQUAL(UniquePathVariableName(sys, "t"), std::string("t"));
}

BOOST_AUTO_TEST_CASE(unique_path_variable_name_avoids_existing_t)
{
    Var t  = Variable::Make("t");
    Var t1 = Variable::Make("t_1");
    System sys;
    sys.AddVariableGroup(VariableGroup{t});
    BOOST_CHECK_EQUAL(UniquePathVariableName(sys, "t"), std::string("t_1"));

    System sys2;
    sys2.AddVariableGroup(VariableGroup{t, t1});
    BOOST_CHECK_EQUAL(UniquePathVariableName(sys2, "t"), std::string("t_2"));
}

BOOST_AUTO_TEST_CASE(add_path_variable_colliding_name_throws)
{
    Var x = Variable::Make("x");
    Var t = Variable::Make("t");
    System S;
    S.AddVariableGroup(VariableGroup{x, t});   // user variable named "t"
    Var collider = Variable::Make("t");
    BOOST_CHECK_THROW(S.AddPathVariable(collider), std::runtime_error);
}

BOOST_AUTO_TEST_CASE(add_path_variable_noncolliding_ok)
{
    Var x = Variable::Make("x");
    System S;
    S.AddVariableGroup(VariableGroup{x});
    Var s = Variable::Make("s");
    BOOST_CHECK_NO_THROW(S.AddPathVariable(s));
    BOOST_CHECK(S.HavePathVariable());
}

BOOST_AUTO_TEST_CASE(make_homotopy_auto_names_a_safe_path_variable)
{
    Var x = Variable::Make("x");
    System target;
    target.AddVariableGroup(VariableGroup{x});
    target.AddFunction(x*x - 1);
    System start;
    start.AddVariableGroup(VariableGroup{x});
    start.AddFunction(x - 1);

    auto H = MakeStraightLineHomotopy(target, start, bertini::Gamma::Random());   // no name: the builder chooses
    BOOST_CHECK(H.HavePathVariable());
    BOOST_CHECK_EQUAL(H.GetPathVariable()->name(), std::string("t")); // "t" is free (only variable is x)
}

BOOST_AUTO_TEST_CASE(make_homotopy_with_no_name_avoids_a_variable_named_t_in_either_end)
{
    Var x = Variable::Make("x"), t = Variable::Make("t");
    System target;
    target.AddVariableGroup(VariableGroup{x, t});
    target.AddFunction(x*x - 1);
    target.AddFunction(t*t - 4);
    System start;
    start.AddVariableGroup(VariableGroup{x, t});
    start.AddFunction(x*x - 9);
    start.AddFunction(t*t - 16);
    BOOST_CHECK_EQUAL(MakeStraightLineHomotopy(target, start, bertini::Gamma::None()).GetPathVariable()->name(),
                      std::string("t_1"));

    // an end that declares no variables is over the other's, whose t the name must avoid too
    System undeclared_target;
    undeclared_target.AddFunction(x*x - 1);
    undeclared_target.AddFunction(t*t - 4);
    BOOST_CHECK_EQUAL(MakeStraightLineHomotopy(undeclared_target, start, bertini::Gamma::None()).GetPathVariable()->name(),
                      std::string("t_1"));

    System fixed;
    fixed.AddVariableGroup(VariableGroup{x, t});
    fixed.AddFunction(x*x - 1);
    System moving_target, moving_start;
    moving_target.AddVariableGroup(VariableGroup{x, t});
    moving_target.AddFunction(t*t - 4);
    moving_start.AddVariableGroup(VariableGroup{x, t});
    moving_start.AddFunction(t*t - 16);
    BOOST_CHECK_EQUAL(MakeStraightLineHomotopy(moving_target, moving_start, fixed, bertini::Gamma::None()).GetPathVariable()->name(),
                      std::string("t_1"));
}

BOOST_AUTO_TEST_CASE(make_homotopy_refuses_an_empty_path_variable_name)
{
    Var x = Variable::Make("x"), y = Variable::Make("y");
    System target, start, fixed;
    for (System* s : {&target, &start, &fixed})
        s->AddVariableGroup(VariableGroup{x, y});
    target.AddFunction(x*x - 1);
    start.AddFunction(x - 1);
    fixed.AddFunction(y - 2);
    BOOST_CHECK_THROW(MakeStraightLineHomotopy(target, start, bertini::Gamma::None(), ""), InvalidArgument);
    BOOST_CHECK_THROW(MakeStraightLineHomotopy(target, start, fixed, bertini::Gamma::None(), ""), InvalidArgument);
    BOOST_CHECK_EQUAL(MakeStraightLineHomotopy(target, start, bertini::Gamma::None(), "s").GetPathVariable()->name(),
                      std::string("s"));
}

BOOST_AUTO_TEST_CASE(make_homotopy_with_colliding_pathvar_throws)
{
    Var x = Variable::Make("x");
    System target;
    target.AddVariableGroup(VariableGroup{x});
    target.AddFunction(x*x - 1);
    System start;
    start.AddVariableGroup(VariableGroup{x});
    start.AddFunction(x - 1);

    // Forcing the path variable to be "x" collides with the user variable x.
    BOOST_CHECK_THROW(MakeStraightLineHomotopy(target, start, bertini::Gamma::Random(), "x"), std::runtime_error);
}


// issue #297: CopyFunctions appends another system's functions (sugar behind sys.copy_functions).
BOOST_AUTO_TEST_CASE(copy_functions_appends_another_systems_functions)
{
    Var x = Variable::Make("x");
    Var y = Variable::Make("y");

    System a;
    a.AddFunction(pow(x, 2) + y);
    a.AddFunction(x - y);
    a.AddVariableGroup(VariableGroup{x, y});
    BOOST_CHECK_EQUAL(a.GetNaturalFunctions().size(), 2u);

    // build a new system up from a's equations
    System b;
    b.CopyFunctions(a);
    BOOST_CHECK_EQUAL(b.GetNaturalFunctions().size(), 2u);

    // and keep adding
    b.AddFunction(x + y);
    BOOST_CHECK_EQUAL(b.GetNaturalFunctions().size(), 3u);
    BOOST_CHECK_EQUAL(a.GetNaturalFunctions().size(), 2u);   // a is untouched
}


// Cluster G: CoordinatesRestrictedToGroup / FIFOIndexOfGroup -- project a user-coordinate point onto one
// variable group.  A system with an affine group [x,y] (FIFO 0) and a projective group [u,v] (FIFO 1).
BOOST_AUTO_TEST_CASE(coordinates_of_group_projection)
{
    Var x = Variable::Make("x");
    Var y = Variable::Make("y");
    Var u = Variable::Make("u");
    Var v = Variable::Make("v");

    System sys;
    sys.AddFunction(x + y);
    sys.AddFunction(u - v);
    sys.AddVariableGroup(VariableGroup{x, y});        // FIFO group 0 (affine)
    sys.AddHomVariableGroup(VariableGroup{u, v});     // FIFO group 1 (projective)

    // user-coordinate point [x, y, u, v] = [1, 2, 3, 4]
    Vec<complex_mp> pt(4);
    pt << complex_mp(1), complex_mp(2), complex_mp(3), complex_mp(4);

    // by FIFO index: group 0 -> the affine coords (1,2); group 1 -> the projective coords (3,4)
    auto g0 = sys.CoordinatesRestrictedToGroup(pt, 0);
    BOOST_CHECK_EQUAL(g0.size(), 2);
    BOOST_CHECK_EQUAL(g0(0), complex_mp(1));
    BOOST_CHECK_EQUAL(g0(1), complex_mp(2));

    auto g1 = sys.CoordinatesRestrictedToGroup(pt, 1);
    BOOST_CHECK_EQUAL(g1.size(), 2);
    BOOST_CHECK_EQUAL(g1(0), complex_mp(3));
    BOOST_CHECK_EQUAL(g1(1), complex_mp(4));

    // by group object (identity match)
    BOOST_CHECK_EQUAL(sys.FIFOIndexOfGroup(VariableGroup{x, y}), 0u);
    BOOST_CHECK_EQUAL(sys.FIFOIndexOfGroup(VariableGroup{u, v}), 1u);

    // out-of-range index / unknown group throw
    BOOST_CHECK_THROW(sys.CoordinatesRestrictedToGroup(pt, 2), std::out_of_range);
    BOOST_CHECK_THROW(sys.FIFOIndexOfGroup(VariableGroup{x, u}), std::runtime_error);
}


/**
\class bertini::System
\test \b is_polynomial_sees_ungrouped_variables A function transcendental in an UNGROUPED
variable used to be invisible, because a variable outside every group has degree 0 with respect
to every group.  IsPolynomial iterated only the groups, so it reported such a system polynomial.
*/
BOOST_AUTO_TEST_CASE(is_polynomial_sees_ungrouped_variables)
{
    Var x = Variable::Make("x"), t = Variable::Make("t");

    bertini::System s;
    s.AddVariableGroup(VariableGroup{x});
    s.AddUngroupedVariable(t);
    s.AddFunction(sin(t)*pow(x,2) - 1);

    // The masking that used to hide it: with respect to the declared group the sine is a
    // constant, so the function honestly has degree 2 there.
    BOOST_CHECK_EQUAL(s.Degrees(VariableGroup{x})[0], 2);
    // ... but the system as a whole is not a polynomial one, and now says so.
    BOOST_CHECK(!s.IsPolynomial());
}

/**
\class bertini::System
\test \b is_polynomial_is_not_vacuous_without_variable_groups With no variable groups at all both
loops ran zero times and every system was polynomial, however transcendental.
*/
BOOST_AUTO_TEST_CASE(is_polynomial_is_not_vacuous_without_variable_groups)
{
    Var t = Variable::Make("t");

    bertini::System s;
    s.AddUngroupedVariable(t);
    s.AddFunction(exp(t) - 2);

    BOOST_CHECK_EQUAL(s.NumVariableGroups(), 0u);
    BOOST_CHECK(!s.IsPolynomial());

    // A grouped, genuinely polynomial system is unaffected.
    bertini::System p;
    p.AddUngroupedVariable(t);
    p.AddFunction(pow(t,3) - 2);
    BOOST_CHECK(p.IsPolynomial());
    BOOST_CHECK_EQUAL(p.DegreeBound(), 3);
}

/**
\class bertini::System
\test \b degree_bound_refuses_a_system_that_has_none A degree bound exists to be multiplied, and a
non-polynomial function's -1 is a sentinel, not a number: it is hidden by a maximum whenever
another function has positive degree, and poisons the arithmetic wherever it survives.
*/
BOOST_AUTO_TEST_CASE(degree_bound_refuses_a_system_that_has_none)
{
    Var x = Variable::Make("x"), y = Variable::Make("y");

    bertini::System all_transcendental;
    all_transcendental.AddVariableGroup(VariableGroup{x});
    all_transcendental.AddFunction(sin(x) - 1);
    BOOST_CHECK_THROW(all_transcendental.DegreeBound(), std::runtime_error);

    // The mixed case is the one that looked fine: the maximum reported 2 and said nothing.
    bertini::System mixed;
    mixed.AddVariableGroup(VariableGroup{x, y});
    mixed.AddFunction(pow(x,2) + pow(y,2) - 1);
    mixed.AddFunction(sin(x) - y);
    BOOST_CHECK_THROW(mixed.DegreeBound(), std::runtime_error);

    // An ordinary system still answers, and a system with no functions still answers 0.
    bertini::System poly;
    poly.AddVariableGroup(VariableGroup{x, y});
    poly.AddFunction(pow(x,3) + y);
    BOOST_CHECK_EQUAL(poly.DegreeBound(), 3);
    BOOST_CHECK_EQUAL(bertini::System().DegreeBound(), 0);
}

/**
\class bertini::System
\test \b randomize_refuses_a_non_polynomial_system Squaring up compensates degree differences with
powers of a homogenizing variable.  A function with no degree has nothing to compensate; the
target degree used to clamp its -1 to 0 and hand it exactly one such power for no reason.
*/
BOOST_AUTO_TEST_CASE(randomize_refuses_a_non_polynomial_system)
{
    Var x = Variable::Make("x"), y = Variable::Make("y");

    bertini::System s;
    s.AddVariableGroup(VariableGroup{x, y});
    s.AddFunction(pow(x,2) + pow(y,2) - 1);
    s.AddFunction(x - y);
    s.AddFunction(sin(x) + y);

    BOOST_CHECK_THROW(s.Randomize(), std::runtime_error);
}

/**
\class bertini::System
\test \b homogenize_refuses_a_system_containing_a_blend A blend's operands are fixed when it is
built, so its Homogenize is a no-op.  Homogenizing the rest of the system around it used to be
accepted, leaving the parts disagreeing about the variable count -- the system reported the new
one and evaluated against the old, saying nothing until evaluation failed.  b2#463.
*/
BOOST_AUTO_TEST_CASE(homogenize_refuses_a_system_containing_a_blend)
{
    Var x = Variable::Make("x"), y = Variable::Make("y"), t = Variable::Make("t");

    auto target = std::make_shared<bertini::System>();
    target->AddVariableGroup(VariableGroup{x, y});
    target->AddFunction(pow(x,2) + pow(y,2) - 1);
    target->AddFunction(x - y);

    auto start = std::make_shared<bertini::System>();
    start->AddVariableGroup(VariableGroup{x, y});
    start->AddFunction(pow(x,2) - 1);
    start->AddFunction(y - 1);

    bertini::System H;
    H.AddVariableGroup(VariableGroup{x, y});
    H.AddPathVariable(t);
    std::vector<std::shared_ptr<bertini::node::Node>> coeffs{ 1 - t, t };
    std::vector<std::shared_ptr<const bertini::System>> operands{ target, start };
    H.AddBlock(bertini::blocks::BlendBlock<bertini::System>(t, coeffs, operands));

    BOOST_CHECK_THROW(H.Homogenize(), std::runtime_error);

    // and the refusal left it alone: still usable, still affine
    BOOST_CHECK_EQUAL(H.NumVariables(), 2u);
    Vec<complex_dbl> p(2);
    p << complex_dbl(0.3, 0.1), complex_dbl(0.7, -0.2);
    BOOST_CHECK_NO_THROW(H.Eval(p, complex_dbl(0.5, 0)));
}



/**
\class bertini::System
\test \b randomize_does_not_depend_on_the_precision_it_is_called_at  Randomize draws its matrix at
the ceiling of adaptive precision, like a patch, a slice and gamma, so under one seed it returns the same
system, digest and matrix included, whatever the default precision is.  Regression (#673): the matrix was
drawn at the default precision in force, so a randomized system depended on the precision it was built at.
*/
BOOST_AUTO_TEST_CASE(randomize_does_not_depend_on_the_precision_it_is_called_at)
{
    Var x = Variable::Make("x"), y = Variable::Make("y");
    auto randomized_at = [&](unsigned digits, bool two_groups) {
        bertini::ScopedDefaultPrecision at(digits);
        bertini::SetGlobalSeed(11u);
        bertini::System s;
        if (two_groups)
        {
            s.AddVariableGroup(bertini::VariableGroup{x});
            s.AddVariableGroup(bertini::VariableGroup{y});
        }
        else
            s.AddVariableGroup(bertini::VariableGroup{x, y});
        s.AddFunction(x*x + y*y - 1); s.AddFunction(x*y - 2); s.AddFunction(x - y); s.AddFunction(x*y*y - x);
        return s.Randomize();
    };
    for (bool two_groups : {false, true})
    {
        auto const reference = randomized_at(30, two_groups);
        for (unsigned digits : {16u, 20u, 50u, 300u})
        {
            auto const other = randomized_at(digits, two_groups);
            BOOST_CHECK(other.ContentDigest() == reference.ContentDigest());
            auto const& R = other.RandomizationMatrix();
            auto const& Rref = reference.RandomizationMatrix();
            BOOST_REQUIRE_EQUAL(R.size(), Rref.size());
            for (Eigen::Index ii = 0; ii < R.size(); ++ii)
            {
                BOOST_CHECK(R(ii) == Rref(ii));
                BOOST_CHECK_EQUAL(R(ii).precision(), bertini::MaxPrecisionAllowed());
            }
        }
    }
}


/**
\class bertini::System
\test \b an_evaluation_does_not_depend_on_the_precisions_the_system_was_at_before  Each holder of
coefficients (a patch, a linear-forms block such as a slice, a products-of-linears block, a
randomization block) keeps its coefficients at full precision and a working copy at the working
precision.  The working copy is the full-precision one rounded once, so a system evaluated at a
precision gives the same values and Jacobian whether it is new, has been at another precision before
(higher, lower, or double's 16 digits), is a copy, or was loaded from an archive.  Regression (#673): a
new holder kept the full-precision digits until its first change of precision, a lower precision was
reached by rounding the working copy again, and a copied patch kept the full-precision digits while
taking the default precision as its own, so refining several points against one system gave other
last digits than refining each against a system of its own.
*/
BOOST_AUTO_TEST_CASE(an_evaluation_does_not_depend_on_the_precisions_the_system_was_at_before)
{
    using bertini::complex_mp; using bertini::real_mp; using bertini::Vec; using bertini::Mat;
    Var x = Variable::Make("x"), y = Variable::Make("y"), z = Variable::Make("z");
    bertini::VariableGroup vars{x, y, z};

    auto random_matrix = [](Eigen::Index rows, Eigen::Index cols) {
        Mat<complex_mp> M(rows, cols);
        for (Eigen::Index r = 0; r < rows; ++r)
            for (Eigen::Index c = 0; c < cols; ++c)
            {
                bertini::ScopedThreadPrecision const at_the_ceiling(bertini::MaxPrecisionAllowed());
                M(r, c) = bertini::RandomBoundedModulus<complex_mp>();
            }
        return M;
    };

    // the four holders of coefficients, each made at the precision current when it is built
    auto build = [&](std::string const& kind) {
        bertini::SetGlobalSeed(5u);
        bertini::System s;
        s.AddVariableGroup(vars);
        if (kind == "slice")
            s = bertini::Slice::RandomComplex(vars, 3).AsSystem();
        else if (kind == "patch")
        {
            s.AddFunction(x*x + y*y - 1);
            s.AddFunction(x*y - z);
            s.Homogenize();
            s.AutoPatch();
        }
        else if (kind == "products of linears")
            s.AddBlock(bertini::blocks::ProductsOfLinearsBlock(3, {random_matrix(2, 4), random_matrix(1, 4), random_matrix(3, 4)}));
        else  // randomization
        {
            s.AddFunction(x*x + y*y - 1); s.AddFunction(x*y - z); s.AddFunction(x - y*z); s.AddFunction(z*z - x);
            s = s.Randomize();
        }
        return s;
    };
    auto point_at = [](bertini::System const& s, unsigned digits) {
        bertini::ScopedDefaultPrecision at(digits);
        Vec<complex_mp> v(s.NumVariables());
        for (int ii = 0; ii < v.size(); ++ii)
            v(ii) = complex_mp(real_mp(1 + ii) / 7, real_mp(2 - 3 * ii) / 11);
        return v;
    };
    // the values and the Jacobian, as one vector
    auto evaluate = [&](bertini::System const& s, unsigned digits) {
        auto const v = point_at(s, digits);
        auto const f = s.Eval(v);
        auto const J = s.Jacobian(v);
        Vec<complex_mp> all(f.size() + J.size());
        all << f, J.reshaped();
        return all;
    };
    auto identical = [](Vec<complex_mp> const& a, Vec<complex_mp> const& b) {
        if (a.size() != b.size())
            return false;
        for (Eigen::Index ii = 0; ii < a.size(); ++ii)
            if (!(a(ii) == b(ii)) || a(ii).precision() != b(ii).precision())
                return false;
        return true;
    };

    for (std::string const kind : {"slice", "patch", "products of linears", "randomization"})
        for (unsigned P = 21; P <= 30; ++P)   // neighbouring digit counts are a few bits apart, where rounding twice differs most often
        {
            BOOST_TEST_CONTEXT(kind << " at " << P << " digits")
            {
                bertini::DefaultPrecision(P);
                auto const fresh = build(kind);
                auto const expected = evaluate(fresh, P);

                for (unsigned before : {P + 1, P - 1, 16u, 50u})
                {
                    auto travelled = build(kind);
                    evaluate(travelled, before);
                    BOOST_TEST_CONTEXT("after " << before << " digits")
                        BOOST_CHECK(identical(evaluate(travelled, P), expected));
                }

                auto const copied = fresh;
                BOOST_CHECK(identical(evaluate(copied, P), expected));
                BOOST_CHECK(identical(evaluate(bertini::Clone(fresh), P), expected));

                std::stringstream archive;
                {
                    boost::archive::text_oarchive out(archive);
                    out << fresh;
                }
                bertini::System loaded;
                {
                    boost::archive::text_iarchive in(archive);
                    in >> loaded;
                }
                BOOST_CHECK(identical(evaluate(loaded, P), expected));
            }
        }
    bertini::DefaultPrecision(16);
}

BOOST_AUTO_TEST_SUITE_END()

} // namespace system_test_tests
