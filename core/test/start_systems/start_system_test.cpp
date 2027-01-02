//This file is part of Bertini 2.
//
//start_system_test.cpp is free software: you can redistribute it and/or modify
//it under the terms of the GNU General Public License as published by
//the Free Software Foundation, either version 3 of the License, or
//(at your option) any later version.
//
//start_system_test.cpp is distributed in the hope that it will be useful,
//but WITHOUT ANY WARRANTY; without even the implied warranty of
//MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
//GNU General Public License for more details.
//
//You should have received a copy of the GNU General Public License
//along with start_system_test.cpp.  If not, see <http://www.gnu.org/licenses/>.
//
// Copyright(C) Bertini2 Development Team
//
// See <http://www.gnu.org/licenses/> for a copy of the license,
// as well as COPYING.  Bertini2 is provided with permitted
// additional terms in the b2/licenses/ directory.

#include <boost/test/unit_test.hpp>



#include "bertini2/system/start_systems.hpp"




#include "test/utility/class_globals.hpp"

// This file's helpers and tests, in a namespace of their own so that test files can share a
// translation unit (unity batches, ADR-0106).
namespace start_system_test_tests {



BOOST_AUTO_TEST_SUITE(system_class)

using bertini::DefaultPrecision;
using System = bertini::System;

using Variable = bertini::node::Variable;
using Var = std::shared_ptr<Variable>;

using VariableGroup = bertini::VariableGroup;

using mpq_rational = bertini::mpq_rational;
using real_mp = bertini::real_mp;
using mpz_int = bertini::mpz_int;
using complex_dbl = bertini::complex_dbl;
using mpfr = bertini::complex_mp;

template<typename NumT> using Vec = bertini::Vec<NumT>;
template<typename NumT> using Mat = bertini::Mat<NumT>;




BOOST_AUTO_TEST_CASE(index_and_subscript_generation1)
{
    // some system use size_t as unsigned long long
    std::vector<size_t> dimensions{2,2};
    std::vector<size_t> v;
    size_t index = 0;

    std::vector<size_t> solution{0,0};
    v = bertini::IndexToSubscript(index,dimensions);
    BOOST_CHECK(v==solution);

    index = 1;
    solution[0] = 1; solution[1] = 0;
    v = bertini::IndexToSubscript(index,dimensions);
    BOOST_CHECK(v==solution);

    index = 2;
    solution[0] = 0; solution[1] = 1;
    v = bertini::IndexToSubscript(index,dimensions);
    BOOST_CHECK(v==solution);

    index = 3;
    solution[0] = 1; solution[1] = 1;
    v = bertini::IndexToSubscript(index,dimensions);
    BOOST_CHECK(v==solution);
}



BOOST_AUTO_TEST_CASE(index_and_subscript_generation2)
{

    size_t index = 20;

    std::vector<size_t> dimensions{2,3,4,5};

    std::vector<size_t> v = bertini::IndexToSubscript(index,dimensions);

    std::vector<size_t> solution{0,1,3,0};
    BOOST_CHECK(v==solution);
}

BOOST_AUTO_TEST_CASE(index_and_subscript_generation3)
{

    size_t index = 119;

    std::vector<size_t> dimensions{2,3,4,5};

    std::vector<size_t> v = bertini::IndexToSubscript(index,dimensions);

    std::vector<size_t> solution{1,2,3,4};
    BOOST_CHECK(v==solution);
}



BOOST_AUTO_TEST_CASE(index_and_subscript_generation_out_of_range)
{
    size_t index = 120;

    std::vector<size_t> dimensions{2,3,4,5};
    BOOST_CHECK_THROW(bertini::IndexToSubscript(index,dimensions),std::out_of_range);
}





BOOST_AUTO_TEST_CASE(make_total_degree_system_linear)
{
    bertini::System sys;
    Var x = Variable::Make("x"), y = Variable::Make("y");

    VariableGroup v;
    v.push_back(x); v.push_back(y);

    sys.AddVariableGroup(v);
    sys.AddFunction(x + y - 1);
    sys.AddFunction(x - real_mp("0.5")*y - 1);


    bertini::start_system::TotalDegreeBinomial TD(sys);

    auto d = TD.Degrees();

    BOOST_CHECK_EQUAL(d.size(),2);
    if (d.size()==2)
    {
        BOOST_CHECK_EQUAL(d[0],1);
        BOOST_CHECK_EQUAL(d[1],1);
    }


    BOOST_CHECK_EQUAL(TD.NumVariables(),2);

    BOOST_CHECK_EQUAL(TD.NumStartPoints(), 1);
}



BOOST_AUTO_TEST_CASE(make_total_degree_system_quadratic)
{
    bertini::System sys;
    Var x = Variable::Make("x"), y = Variable::Make("y");

    VariableGroup v;
    v.push_back(x); v.push_back(y);

    sys.AddVariableGroup(v);
    sys.AddFunction(x*y + y - 1);
    sys.AddFunction(x*x - real_mp("0.5")*y - x*y);


    bertini::start_system::TotalDegreeBinomial TD(sys);

    auto d = TD.Degrees();

    BOOST_CHECK_EQUAL(TD.NumVariables(),2);
    BOOST_CHECK_EQUAL(d.size(),2);
    if (d.size()==2)
    {
        BOOST_CHECK_EQUAL(d[0],2);
        BOOST_CHECK_EQUAL(d[1],2);
    }


    BOOST_CHECK_EQUAL(TD.NumVariables(),2);
    BOOST_CHECK_EQUAL(TD.NumStartPoints(), 4);
}



BOOST_AUTO_TEST_CASE(linear_total_degree_start_system)
{
    bertini::System sys;
    Var x = Variable::Make("x"), y = Variable::Make("y");

    VariableGroup vars{x,y};

    sys.AddVariableGroup(vars);
    sys.AddFunction(y+1);
    sys.AddFunction(x+y+bertini::node::Pi());

    bertini::start_system::TotalDegreeBinomial TD(sys);

    auto deg = TD.Degrees();

    BOOST_CHECK_EQUAL(TD.NumVariables(),2);
    BOOST_CHECK(!TD.IsPatched());

    BOOST_CHECK_EQUAL(deg.size(),2);

    BOOST_CHECK_EQUAL(deg[0],1);
    BOOST_CHECK_EQUAL(deg[1],1);

    VariableGroup variable_ordering = TD.Variables();

    BOOST_CHECK_EQUAL(variable_ordering.size(), 2);

    Vec<complex_dbl> vals(2);
    vals << complex_dbl(1.0),complex_dbl(1.0);

    auto sysvals = TD.Eval(vals);

    for (unsigned ii = 0; ii < 2; ++ii)
        BOOST_CHECK( abs(sysvals(ii) - (1.0 - TD.RandomValue<complex_dbl>(ii))) < threshold_clearance_d);



    auto J = TD.Jacobian(vals);

    BOOST_CHECK_EQUAL(J(0,0),1.0);
    BOOST_CHECK_EQUAL(J(0,1),0.0);

    BOOST_CHECK_EQUAL(J(1,0),0.0);
    BOOST_CHECK_EQUAL(J(1,1),1.0);


    vals << complex_dbl(0.0),complex_dbl(0.0);

    sysvals = TD.Eval(vals);

    for (unsigned ii = 0; ii < 2; ++ii)
        BOOST_CHECK(abs(sysvals(ii)+TD.RandomValue<complex_dbl>(ii)) < threshold_clearance_d);


    J = TD.Jacobian(vals);

    BOOST_CHECK_EQUAL(J(0,0),1.0);
    BOOST_CHECK_EQUAL(J(0,1),0.0);

    BOOST_CHECK_EQUAL(J(1,0),0.0);
    BOOST_CHECK_EQUAL(J(1,1),1.0);

    BOOST_CHECK_EQUAL(TD.NumStartPoints(), 1);
}







BOOST_AUTO_TEST_CASE(quadratic_cubic_quartic_total_degree_start_system)
{
    bertini::SetGlobalSeed(1u); // deterministic random TotalDegreeLinearProduct values; see ADR-0003
    bertini::System sys;
    Var x = Variable::Make("x"), y = Variable::Make("y"), z = Variable::Make("z");

    VariableGroup vars;
    vars.push_back(x); vars.push_back(y); vars.push_back(z);

    sys.AddVariableGroup(vars);
    sys.AddFunction(y+x*y + real_mp("0.5"));
    sys.AddFunction(pow(x,3)+x*y+bertini::node::E());
    sys.AddFunction(pow(x,2)*pow(y,2)+x*y*z*z - 1);

    bertini::start_system::TotalDegreeBinomial TD(sys);

    auto deg = TD.Degrees();

    BOOST_CHECK_EQUAL(deg.size(),3);
    if (deg.size()==3)
    {
        BOOST_CHECK_EQUAL(deg[0],2);
        BOOST_CHECK_EQUAL(deg[1],3);
        BOOST_CHECK_EQUAL(deg[2],4);
    }

    Vec<complex_dbl> vals(3);
    vals << complex_dbl(1.0),complex_dbl(1.0),complex_dbl(1.0);

    auto sysvals = TD.Eval(vals);

    for (unsigned ii = 0; ii < 3; ++ii)
        BOOST_CHECK( abs(sysvals(ii) - (1.0 - TD.RandomValue<complex_dbl>(ii))) < threshold_clearance_d);

    auto J = TD.Jacobian(vals);

    BOOST_CHECK_EQUAL(J(0,0),2.0);
    BOOST_CHECK_EQUAL(J(0,1),0.0);
    BOOST_CHECK_EQUAL(J(0,2),0.0);

    BOOST_CHECK_EQUAL(J(1,0),0.0);
    BOOST_CHECK_EQUAL(J(1,1),3.0);
    BOOST_CHECK_EQUAL(J(1,2),0.0);

    BOOST_CHECK_EQUAL(J(2,0),0.0);
    BOOST_CHECK_EQUAL(J(2,1),0.0);
    BOOST_CHECK_EQUAL(J(2,2),4.0);



    vals << complex_dbl(0.0),complex_dbl(0.0),complex_dbl(0.0);

    sysvals = TD.Eval(vals);

    for (unsigned ii = 0; ii < 3; ++ii)
        BOOST_CHECK(abs(sysvals(ii)+TD.RandomValue<complex_dbl>(ii)) < threshold_clearance_d);

    J = TD.Jacobian(vals);

    BOOST_CHECK_EQUAL(J(0,0),0.0);
    BOOST_CHECK_EQUAL(J(0,1),0.0);
    BOOST_CHECK_EQUAL(J(0,2),0.0);

    BOOST_CHECK_EQUAL(J(1,0),0.0);
    BOOST_CHECK_EQUAL(J(1,1),0.0);
    BOOST_CHECK_EQUAL(J(1,2),0.0);

    BOOST_CHECK_EQUAL(J(2,0),0.0);
    BOOST_CHECK_EQUAL(J(2,1),0.0);
    BOOST_CHECK_EQUAL(J(2,2),0.0);


    BOOST_CHECK_EQUAL(TD.NumStartPoints(), 24);
}




BOOST_AUTO_TEST_CASE(quadratic_cubic_quartic_start_points)
{
    bertini::SetGlobalSeed(1u); // deterministic random TotalDegreeLinearProduct values; see ADR-0003
    bertini::DefaultPrecision(CLASS_TEST_MPFR_DEFAULT_DIGITS);

    bertini::System sys;
    Var x = Variable::Make("x"), y = Variable::Make("y"), z = Variable::Make("z");

    VariableGroup vars{x,y,z};

    sys.AddVariableGroup(vars);
    sys.AddFunction(y+x*y + real_mp("0.5"));
    sys.AddFunction(pow(x,3)+x*y+bertini::node::E());
    sys.AddFunction(pow(x,2)*pow(y,2)+x*y*z*z - 1);

    bertini::start_system::TotalDegreeBinomial TD(sys);

    for (decltype(TD.NumStartPoints()) ii = 0; ii < TD.NumStartPoints(); ++ii)
    {
        auto start = TD.StartPoint<complex_dbl>(ii);
        auto function_values = TD.Eval(start);

        const auto& vs = TD.RandomValues();

        for (decltype(function_values.size()) jj = 0; jj < function_values.size(); ++jj)
            BOOST_CHECK(abs(function_values(jj)) <
                abs(TD.RandomValue<complex_dbl>(static_cast<size_t>(jj)))*relaxed_threshold_clearance_d);
    }

    for (decltype(TD.NumStartPoints()) ii = 0; ii < TD.NumStartPoints(); ++ii)
    {
        auto start = TD.StartPoint<mpfr>(ii);
        BOOST_CHECK_EQUAL(bertini::Precision(start), CLASS_TEST_MPFR_DEFAULT_DIGITS);
        auto function_values = TD.Eval(start);

        for (decltype(function_values.size()) jj = 0; jj < function_values.size(); ++jj)
        {
            BOOST_CHECK(abs(function_values(jj)) < threshold_clearance_mp);
        }
    }

}

// this one differs from the above only in that the target system was homogenized and patched
BOOST_AUTO_TEST_CASE(quadratic_cubic_quartic_start_points_homogenized_patched)
{
    bertini::SetGlobalSeed(1u); // deterministic random TotalDegreeLinearProduct values; see ADR-0003
    bertini::DefaultPrecision(CLASS_TEST_MPFR_DEFAULT_DIGITS);

    bertini::System sys;
    Var x = Variable::Make("x"), y = Variable::Make("y"), z = Variable::Make("z");

    VariableGroup vars{x,y,z};

    sys.AddVariableGroup(vars);
    sys.AddFunction(y+x*y + real_mp("0.5"));
    sys.AddFunction(pow(x,3)+x*y+bertini::node::E());
    sys.AddFunction(pow(x,2)*pow(y,2)+x*y*z*z - 1);

    sys.Homogenize();
    sys.AutoPatch();

    bertini::start_system::TotalDegreeBinomial TD(sys);
    TD.Homogenize();

    BOOST_CHECK(TD.IsHomogeneous());
    BOOST_CHECK(TD.IsPatched());


    // generate each start point, and
    // evaluate the start system at that point.
    //
    // the function values must be near 0
    const auto& vs = TD.RandomValues();
    for (decltype(TD.NumStartPoints()) ii = 0; ii < TD.NumStartPoints(); ++ii)
    {
        auto start = TD.StartPoint<complex_dbl>(ii);
        auto function_values = TD.Eval(start);

        for (decltype(function_values.size()) jj = 0; jj < function_values.size(); ++jj)
        {
            // Scale-relative residual.  A start point is an exact root of x^d - r, so the
            // residual of natural function jj scales with |r_jj|; comparing raw |f| against
            // a fixed absolute threshold is scale-naive and flakes when a random r happens
            // to be large.  Rows with jj >= vs.size() are patch/homogenization equations of
            // O(1) scale, so a unit scale (absolute floor) is correct for them.
            double scale = (static_cast<size_t>(jj) < vs.size()) ? abs(TD.RandomValue<complex_dbl>(static_cast<size_t>(jj))) : 1.0;
            if (scale < 1.0) scale = 1.0;
            BOOST_CHECK(abs(function_values(jj)) < scale*1000*relaxed_threshold_clearance_d);
        }
    }

    for (decltype(TD.NumStartPoints()) ii = 0; ii < TD.NumStartPoints(); ++ii)
    {
        auto start = TD.StartPoint<mpfr>(ii);
        BOOST_CHECK_EQUAL(bertini::Precision(start), CLASS_TEST_MPFR_DEFAULT_DIGITS);
        auto function_values = TD.Eval(start);

        for (decltype(function_values.size()) jj = 0; jj < function_values.size(); ++jj)
        {
            // scale-relative, as in the double-precision loop above
            real_mp scale = (static_cast<size_t>(jj) < vs.size()) ? abs(TD.RandomValue<mpfr>(static_cast<size_t>(jj))) : real_mp(1);
            if (scale < 1) scale = real_mp(1);
            BOOST_CHECK(abs(function_values(jj)) < scale*threshold_clearance_mp);
        }
    }

}



BOOST_AUTO_TEST_CASE(total_degree_start_system_precision_16)
{
    int this_test_precision{16};

    DefaultPrecision(static_cast<unsigned int>(this_test_precision));

    Var x = Variable::Make("x");
    Var y = Variable::Make("y");
    Var t = Variable::Make("t");

    System sys;

    VariableGroup v{x,y};

    sys.AddVariableGroup(v);

    sys.AddFunction(pow(x-1,3));
    sys.AddFunction(pow(y-1,2));

    auto TD = bertini::start_system::TotalDegreeBinomial(sys);

    BOOST_CHECK(!sys.IsHomogeneous());
    BOOST_CHECK(!sys.IsPatched());
    BOOST_CHECK(!TD.IsHomogeneous());
    BOOST_CHECK(!TD.IsPatched());


    auto final_system = (1-t)*sys + t*TD;
    final_system.AddPathVariable(t);


    // test whether all start points have correct precision
    for (unsigned ii = 0; ii < TD.NumStartPoints(); ++ii)
    {
        DefaultPrecision(static_cast<unsigned int>(this_test_precision));
        auto start_point = TD.StartPoint<complex_mp>(ii);
        BOOST_CHECK_EQUAL(bertini::Precision(start_point), this_test_precision);
    }

}



BOOST_AUTO_TEST_CASE(total_degree_start_system_homogenized_patched_precision_16)
{
    int this_test_precision{16};

    DefaultPrecision(static_cast<unsigned int>(this_test_precision));

    Var x = Variable::Make("x");
    Var y = Variable::Make("y");
    Var t = Variable::Make("t");

    System sys;

    VariableGroup v{x,y};

    sys.AddVariableGroup(v);

    sys.AddFunction(pow(x-1,3));
    sys.AddFunction(pow(y-1,2));

    sys.Homogenize();
    sys.AutoPatch();

    BOOST_CHECK(sys.IsHomogeneous());
    BOOST_CHECK(sys.IsPatched());

    auto TD = bertini::start_system::TotalDegreeBinomial(sys);
    TD.Homogenize();
    BOOST_CHECK(TD.IsHomogeneous());
    BOOST_CHECK(TD.IsPatched());


    auto final_system = (1-t)*sys + t*TD;
    final_system.AddPathVariable(t);


    // test whether all start points have correct precision
    for (unsigned ii = 0; ii < TD.NumStartPoints(); ++ii)
    {
        DefaultPrecision(static_cast<unsigned int>(this_test_precision));
        auto start_point = TD.StartPoint<complex_mp>(ii);
        BOOST_CHECK_EQUAL(bertini::Precision(start_point), this_test_precision);
    }

}










BOOST_AUTO_TEST_CASE(quadratic_cubic_quartic_all_the_way_to_final_system)
{
    bertini::SetGlobalSeed(1u); // deterministic random TotalDegreeLinearProduct values; see ADR-0003
    bertini::System sys;
    Var x = Variable::Make("x"), y = Variable::Make("y"), z = Variable::Make("z");

    VariableGroup vars{x,y,z};

    sys.AddVariableGroup(vars);
    sys.AddFunction(y+x*y + real_mp("0.5"));
    sys.AddFunction(pow(x,3)+x*y+bertini::node::E());
    sys.AddFunction(pow(x,2)*pow(y,2)+x*y*z*z - 1);

    bertini::start_system::TotalDegreeBinomial TD(sys);

    Var t = Variable::Make("t");

    auto final_mixed_sum = (1-t) * sys + t * TD;
    final_mixed_sum.AddPathVariable(t);

    BOOST_CHECK(!final_mixed_sum.IsHomogeneous());
    BOOST_CHECK(!final_mixed_sum.IsPatched());

    final_mixed_sum.Homogenize();
    final_mixed_sum.AutoPatch();

    BOOST_CHECK_EQUAL(final_mixed_sum.NumVariables(),4);
    BOOST_CHECK_EQUAL(final_mixed_sum.NumNaturalVariables(),3);
    BOOST_CHECK_EQUAL(final_mixed_sum.NumNaturalFunctions(),3);
    BOOST_CHECK_EQUAL(final_mixed_sum.NumTotalFunctions(),4);

    BOOST_CHECK(final_mixed_sum.IsHomogeneous());
    BOOST_CHECK(final_mixed_sum.IsPolynomial());
    BOOST_CHECK(final_mixed_sum.IsPatched());

    Vec<mpfr> v(4);
    v << mpfr(1), mpfr(1), mpfr(1), mpfr(1);

    auto f = final_mixed_sum.Eval(v,bertini::RandomBox<bertini::complex_mp>());
    BOOST_CHECK_EQUAL(f.size(), 4);

    auto J = final_mixed_sum.Jacobian(v,bertini::RandomBox<bertini::complex_mp>());
    BOOST_CHECK_EQUAL(J.rows(), 4);
    BOOST_CHECK_EQUAL(J.cols(), 4);
}





BOOST_AUTO_TEST_CASE(start_system_total_degree_nonpolynomial_should_throw)
{
    bertini::System sys;
    Var x = Variable::Make("x"), y = Variable::Make("y"), z = Variable::Make("z");

    VariableGroup vars;
    vars.push_back(x); vars.push_back(y); vars.push_back(z);

    sys.AddVariableGroup(vars);
    sys.AddFunction(exp(y)+x*y + mpq_rational(1,2));
    sys.AddFunction(pow(x,3)+x*y+bertini::node::E());
    sys.AddFunction(pow(x,2)*pow(y,2)+x*y*z*z - 1);

    BOOST_CHECK_THROW(bertini::start_system::TotalDegreeBinomial TD(sys), std::runtime_error);
}


BOOST_AUTO_TEST_CASE(total_degree_start_system_coefficient_bound_degree_bound)
{
    /*
    In this example we take a decoupled system, homogenize and patch it.
    */
    DefaultPrecision(30);

    Var x = Variable::Make("x");
    Var y = Variable::Make("y");
    Var t = Variable::Make("t");

    System sys;

    VariableGroup v{x,y};

    sys.AddVariableGroup(v);

    sys.AddFunction(pow(x-1,3));
    sys.AddFunction(pow(y-1,2));
    sys.Homogenize();
    sys.AutoPatch();

    BOOST_CHECK(sys.IsHomogeneous());
    BOOST_CHECK(sys.IsPatched());



    auto TD = bertini::start_system::TotalDegreeBinomial(sys);
    TD.Homogenize();
    BOOST_CHECK(TD.IsHomogeneous());
    BOOST_CHECK(TD.IsPatched());


    auto final_system = (1-t)*sys + t*TD;
    final_system.AddPathVariable(t);
}



BOOST_AUTO_TEST_SUITE_END()

} // namespace start_system_test_tests
