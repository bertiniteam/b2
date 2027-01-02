//This file is part of Bertini 2.
//
//parameters_test.cpp is free software: you can redistribute it and/or modify
//it under the terms of the GNU General Public License as published by
//the Free Software Foundation, either version 3 of the License, or
//(at your option) any later version.
//
//parameters_test.cpp is distributed in the hope that it will be useful,
//but WITHOUT ANY WARRANTY; without even the implied warranty of
//MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
//GNU General Public License for more details.
//
//You should have received a copy of the GNU General Public License
//along with parameters_test.cpp.  If not, see <http://www.gnu.org/licenses/>.
//
// Copyright(C) Bertini2 Development Team
//
// See <http://www.gnu.org/licenses/> for a copy of the license,
// as well as COPYING.  Bertini2 is provided with permitted
// additional terms in the b2/licenses/ directory.

/**
\file Tests for parameters: a variable with the parameter role in a System, the values it is
given (Specialize, SetParameterValues), and the SLP's parameter inputs under them.
*/

#include <boost/test/unit_test.hpp>

#include "bertini2/system/system.hpp"
#include "bertini2/system/straight_line_program.hpp"
#include "bertini2/io/parsing/system_parsers.hpp"
#include "bertini2/io/classic_writer.hpp"
#include "bertini2/io/json_writer.hpp"

#include <sstream>
#include <boost/archive/text_oarchive.hpp>
#include <boost/archive/text_iarchive.hpp>

// This file's helpers and tests, in a namespace of their own so that test files can share a
// translation unit (unity batches, ADR-0106).
namespace parameters_test_tests {

using bertini::System;
using bertini::ParameterValues;
using bertini::ExactNumber;
using bertini::mpq_rational;
using bertini::node::Variable;
using bertini::VariableGroup;
using bertini::complex_dbl;
using bertini::complex_mp;
using bertini::real_mp;
using bertini::Vec;
using bertini::Mat;
using Var = std::shared_ptr<bertini::node::Variable>;
using Nd = std::shared_ptr<bertini::node::Node>;
using SLP = bertini::StraightLineProgram;


/// A family in two variables and two parameters, with the pieces a test needs to hold.
struct Family
{
    Var x = Variable::Make("x");
    Var y = Variable::Make("y");
    Var a = Variable::Make("a");
    Var b = Variable::Make("b");
    System system;

    /// The two functions, with whatever a and b are: the parameters, or numbers put in their place.
    static std::vector<Nd> Functions(Nd const& x, Nd const& y, Nd const& a, Nd const& b)
    {
        return { a*pow(x,2) + b*y - 3,
                 pow(a,2)*b*x*y + pow(y,3) - a };
    }

    Family()
    {
        system.AddVariableGroup(VariableGroup{x, y});
        system.AddParameters(VariableGroup{a, b});
        system.AddFunctions(Functions(x, y, a, b));
    }

    /// The system with numbers written where the parameters were: no parameters at all.
    System WithNumbersWrittenIn(complex_mp const& a_value, complex_mp const& b_value) const
    {
        System written;
        written.AddVariableGroup(VariableGroup{x, y});
        written.AddFunctions(Functions(x, y, bertini::node::Complex::Make(a_value), bertini::node::Complex::Make(b_value)));
        return written;
    }
};

/// A point in the two variables, with no coordinate a special number.
template<typename T>
Vec<T> APoint();

template<>
Vec<complex_dbl> APoint<complex_dbl>()
{
    Vec<complex_dbl> p(2);
    p << complex_dbl(0.71, -0.33), complex_dbl(-1.27, 0.58);
    return p;
}

template<>
Vec<complex_mp> APoint<complex_mp>()
{
    Vec<complex_mp> p(2);
    p << complex_mp("0.71", "-0.33"), complex_mp("-1.27", "0.58");
    return p;
}

/// The largest entry, in absolute value, of the difference of two vectors or matrices.
template<typename A, typename B>
double LargestDifference(A const& u, B const& v)
{
    double largest = 0;
    for (Eigen::Index ii = 0; ii < u.rows(); ++ii)
        for (Eigen::Index jj = 0; jj < u.cols(); ++jj)
            largest = std::max(largest, static_cast<double>(abs(u(ii,jj) - v(ii,jj))));
    return largest;
}

bool MessageNames(std::exception const& e, std::string const& what)
{
    return std::string(e.what()).find(what) != std::string::npos;
}


BOOST_AUTO_TEST_SUITE(system_parameters)


// ---- the role ----

BOOST_AUTO_TEST_CASE(a_system_reports_its_parameters_in_the_order_they_were_added)
{
    Family family;
    BOOST_CHECK_EQUAL(family.system.NumParameters(), 2u);
    BOOST_REQUIRE_EQUAL(family.system.Parameters().size(), 2u);
    BOOST_CHECK(family.system.Parameters()[0] == family.a);
    BOOST_CHECK(family.system.Parameters()[1] == family.b);
    BOOST_CHECK_EQUAL(family.system.NumVariables(), 2u);   // a parameter is not a variable of the system
}

BOOST_AUTO_TEST_CASE(a_variable_in_a_group_cannot_become_a_parameter)
{
    Family family;
    BOOST_CHECK_EXCEPTION(family.system.AddParameter(family.x), bertini::InvalidArgument,
                          [](std::exception const& e){ return MessageNames(e, "'x'") && MessageNames(e, "variable group"); });
    BOOST_CHECK_EQUAL(family.system.NumParameters(), 2u);
}

BOOST_AUTO_TEST_CASE(a_parameter_cannot_join_a_variable_group_or_become_the_path_variable)
{
    Family family;
    BOOST_CHECK_THROW(family.system.AddVariableGroup(VariableGroup{family.a}), bertini::InvalidArgument);
    BOOST_CHECK_THROW(family.system.AddHomVariableGroup(VariableGroup{family.a}), bertini::InvalidArgument);
    BOOST_CHECK_THROW(family.system.AddUngroupedVariable(family.b), bertini::InvalidArgument);
    BOOST_CHECK_THROW(family.system.AddPathVariable(family.b), bertini::InvalidArgument);
}

BOOST_AUTO_TEST_CASE(a_parameter_cannot_be_added_twice_and_a_refused_request_adds_nothing)
{
    Family family;
    Var c = Variable::Make("c");
    BOOST_CHECK_THROW(family.system.AddParameter(family.a), bertini::InvalidArgument);
    // c is fine, x is not: neither is added
    BOOST_CHECK_THROW(family.system.AddParameters(VariableGroup{c, family.x}), bertini::InvalidArgument);
    BOOST_CHECK_THROW(family.system.AddParameters(VariableGroup{c, c}), bertini::InvalidArgument);
    BOOST_CHECK_THROW(family.system.AddParameter(nullptr), bertini::InvalidArgument);
    BOOST_CHECK_EQUAL(family.system.NumParameters(), 2u);
}

BOOST_AUTO_TEST_CASE(the_path_variable_cannot_become_a_parameter)
{
    Family family;
    Var t = Variable::Make("t");
    family.system.AddPathVariable(t);
    BOOST_CHECK_EXCEPTION(family.system.AddParameter(t), bertini::InvalidArgument,
                          [](std::exception const& e){ return MessageNames(e, "path variable"); });
}


// ---- every variable has a role ----

BOOST_AUTO_TEST_CASE(a_function_that_mentions_a_variable_with_no_role_is_refused_by_name)
{
    Var x = Variable::Make("x");
    Var q = Variable::Make("q");
    System system;
    system.AddVariableGroup(VariableGroup{x});
    system.AddFunction(pow(x,2) - q);      // adding it is fine: things are added in any order

    auto names_q = [](std::exception const& e){ return MessageNames(e, "'q'") && MessageNames(e, "no role"); };
    BOOST_CHECK_EXCEPTION(system.Degrees(), bertini::InvalidOperation, names_q);
    BOOST_CHECK_EXCEPTION(system.IsPolynomial(), bertini::InvalidOperation, names_q);
    Vec<complex_dbl> point(1);
    point << complex_dbl(0.4, 0.9);
    BOOST_CHECK_EXCEPTION(system.Eval(point), bertini::InvalidOperation, names_q);

    // giving q a role afterwards makes the system whole
    system.AddParameter(q);
    BOOST_CHECK_NO_THROW(system.Degrees());
}

BOOST_AUTO_TEST_CASE(degrees_are_in_the_variables_and_a_parameter_counts_as_a_coefficient)
{
    Family family;
    // a*x^2 + b*y - 3 has degree 2, not 3; a^2*b*x*y + y^3 - a has degree 3, not 5
    auto const degrees = family.system.Degrees();
    BOOST_REQUIRE_EQUAL(degrees.size(), 2u);
    BOOST_CHECK_EQUAL(degrees[0], 2);
    BOOST_CHECK_EQUAL(degrees[1], 3);
    BOOST_CHECK(family.system.IsPolynomial());
}


// ---- values ----

BOOST_AUTO_TEST_CASE(a_system_whose_parameter_has_no_value_cannot_be_evaluated_and_says_which)
{
    Family family;
    BOOST_CHECK(!family.system.HasEveryParameterValue());
    BOOST_CHECK_EXCEPTION(family.system.Eval(APoint<complex_dbl>()), bertini::InvalidOperation,
                          [](std::exception const& e){ return MessageNames(e, "'a'") && MessageNames(e, "no value"); });

    // a value for a alone leaves b, and the message moves to b
    const bertini::ScopedDefaultPrecision precision_for_this_test(30);
    auto const partial = family.system.Specialize(ParameterValues{{family.a, complex_mp("0.37", "-1.21")}});
    BOOST_CHECK(!partial.HasEveryParameterValue());
    BOOST_CHECK(partial.HasParameterValue(family.a));
    BOOST_CHECK(!partial.HasParameterValue(family.b));
    BOOST_CHECK_EXCEPTION(partial.Eval(APoint<complex_dbl>()), bertini::InvalidOperation,
                          [](std::exception const& e){ return MessageNames(e, "'b'"); });
}

BOOST_AUTO_TEST_CASE(a_member_evaluates_as_the_system_with_the_numbers_written_in_double)
{
    const bertini::ScopedDefaultPrecision precision_for_this_test(30);
    Family family;
    const complex_mp a_value("0.37", "-1.21"), b_value("-2.6", "0.45");
    auto const member = family.system.Specialize(ParameterValues{{family.a, a_value}, {family.b, b_value}});
    auto const written = family.WithNumbersWrittenIn(a_value, b_value);
    BOOST_CHECK(member.HasEveryParameterValue());

    auto const point = APoint<complex_dbl>();
    BOOST_CHECK_SMALL(LargestDifference(member.Eval(point), written.Eval(point)), 1e-13);
    BOOST_CHECK_SMALL(LargestDifference(member.Jacobian(point), written.Jacobian(point)), 1e-13);
}

BOOST_AUTO_TEST_CASE(a_member_evaluates_as_the_system_with_the_numbers_written_in_multiprecision)
{
    const bertini::ScopedDefaultPrecision precision_for_this_test(40);
    Family family;
    const complex_mp a_value("0.37", "-1.21"), b_value("-2.6", "0.45");
    auto const member = family.system.Specialize(ParameterValues{{family.a, a_value}, {family.b, b_value}});
    auto const written = family.WithNumbersWrittenIn(a_value, b_value);

    auto const point = APoint<complex_mp>();
    BOOST_CHECK_SMALL(LargestDifference(member.Eval(point), written.Eval(point)), 1e-37);
    BOOST_CHECK_SMALL(LargestDifference(member.Jacobian(point), written.Jacobian(point)), 1e-37);
}

BOOST_AUTO_TEST_CASE(specializing_leaves_the_family_as_it_was_and_may_be_repeated)
{
    const bertini::ScopedDefaultPrecision precision_for_this_test(30);
    Family family;
    const complex_mp a_value("0.37", "-1.21"), b_value("-2.6", "0.45"), other_b("1.9", "0.08");
    auto const member = family.system.Specialize(ParameterValues{{family.a, a_value}, {family.b, b_value}});
    auto const sibling = member.Specialize(ParameterValues{{family.b, other_b}});

    BOOST_CHECK(!family.system.HasEveryParameterValue());          // the family took no value
    BOOST_CHECK(member.ParameterValue(family.b).IsIdenticalTo(ExactNumber(b_value)));       // the member kept its own
    BOOST_CHECK(sibling.ParameterValue(family.a).IsIdenticalTo(ExactNumber(a_value)));      // the sibling kept what it was not given anew
    BOOST_CHECK(sibling.ParameterValue(family.b).IsIdenticalTo(ExactNumber(other_b)));

    auto const point = APoint<complex_dbl>();
    BOOST_CHECK_SMALL(LargestDifference(sibling.Eval(point), family.WithNumbersWrittenIn(a_value, other_b).Eval(point)), 1e-13);
    BOOST_CHECK_SMALL(LargestDifference(member.Eval(point), family.WithNumbersWrittenIn(a_value, b_value).Eval(point)), 1e-13);
}

BOOST_AUTO_TEST_CASE(values_set_in_place_replace_the_old_ones_at_the_next_evaluation)
{
    const bertini::ScopedDefaultPrecision precision_for_this_test(30);
    Family family;
    const complex_mp a_value("0.37", "-1.21"), b_value("-2.6", "0.45"), other_a("-0.92", "0.61");
    auto member = family.system.Specialize(ParameterValues{{family.a, a_value}, {family.b, b_value}});
    auto const point = APoint<complex_dbl>();
    auto const before = member.Eval(point);

    Vec<complex_mp> all(2);
    all << other_a, b_value;
    member.SetParameterValues(all);                                 // every parameter, in order
    auto const after = member.Eval(point);                          // the same point: nothing may be stale

    BOOST_CHECK_SMALL(LargestDifference(before, family.WithNumbersWrittenIn(a_value, b_value).Eval(point)), 1e-13);
    BOOST_CHECK_SMALL(LargestDifference(after, family.WithNumbersWrittenIn(other_a, b_value).Eval(point)), 1e-13);
    BOOST_CHECK(LargestDifference(before, after) > 1e-3);
}

BOOST_AUTO_TEST_CASE(a_value_for_something_that_is_not_a_parameter_is_refused_and_nothing_is_taken)
{
    const bertini::ScopedDefaultPrecision precision_for_this_test(30);
    Family family;
    ParameterValues values{{family.a, complex_mp("0.37", "-1.21")}, {family.x, complex_mp("2.5", "0.1")}};
    BOOST_CHECK_EXCEPTION(family.system.Specialize(values), bertini::InvalidArgument,
                          [](std::exception const& e){ return MessageNames(e, "'x'") && MessageNames(e, "not a parameter"); });
    BOOST_CHECK_THROW(family.system.SetParameterValues(values), bertini::InvalidArgument);
    BOOST_CHECK(!family.system.HasParameterValue(family.a));
    Vec<complex_mp> too_few(1);
    too_few << complex_mp("0.37", "-1.21");
    BOOST_CHECK_THROW(family.system.SetParameterValues(too_few), bertini::InvalidArgument);
}

BOOST_AUTO_TEST_CASE(a_value_keeps_the_digits_it_was_given_through_a_change_of_precision)
{
    // b = 1/7 at 60 digits; the system is evaluated at 20 digits, then at 50.  A value rounded
    // in place at the first evaluation would be right to 20 digits only at the second.
    Family family;
    complex_mp one_seventh_60, a_value_60;
    {
        const bertini::ScopedDefaultPrecision sixty(60);
        one_seventh_60 = complex_mp(real_mp(1) / real_mp(7), real_mp(0));
        a_value_60 = complex_mp(real_mp(2) / real_mp(3), real_mp(-5) / real_mp(11));
    }
    auto const member = family.system.Specialize(ParameterValues{{family.a, a_value_60}, {family.b, one_seventh_60}});
    BOOST_CHECK_EQUAL(member.ParameterValue(family.b).float_value.precision(), 60u);

    {
        const bertini::ScopedDefaultPrecision twenty(20);
        member.Eval(APoint<complex_mp>());
    }
    const bertini::ScopedDefaultPrecision fifty(50);
    auto const point = APoint<complex_mp>();
    auto const values = member.Eval(point);

    // the first function by hand, at 50 digits: a x^2 + b y - 3
    const complex_mp a(real_mp(2) / real_mp(3), real_mp(-5) / real_mp(11)), b(real_mp(1) / real_mp(7), real_mp(0));
    const complex_mp expected = a*point(0)*point(0) + b*point(1) - complex_mp(3);
    BOOST_CHECK_EQUAL(bertini::Precision(values(0)), 50u);
    BOOST_CHECK_SMALL(static_cast<double>(abs(values(0) - expected)), 1e-46);
}


BOOST_AUTO_TEST_CASE(a_rational_value_is_exact_at_every_precision)
{
    // a = 2/3 - 5/11 i and b = 1/7, given as rationals with no precision at all, and evaluated
    // at 20 digits and then at 70: more digits than any number here was ever written with
    Family family;
    auto const member = family.system.Specialize(ParameterValues{
        {family.a, ExactNumber(mpq_rational(2, 3), mpq_rational(-5, 11))},
        {family.b, ExactNumber(mpq_rational(1, 7))}});
    BOOST_CHECK(member.ParameterValue(family.b).kind == ExactNumber::Kind::Rational);

    {
        const bertini::ScopedDefaultPrecision twenty(20);
        member.Eval(APoint<complex_mp>());
    }
    const bertini::ScopedDefaultPrecision seventy(70);
    auto const point = APoint<complex_mp>();
    auto const values = member.Eval(point);

    const complex_mp a(real_mp(2) / real_mp(3), real_mp(-5) / real_mp(11)), b(real_mp(1) / real_mp(7), real_mp(0));
    const complex_mp expected = a*point(0)*point(0) + b*point(1) - complex_mp(3);
    BOOST_CHECK_SMALL(static_cast<double>(abs(values(0) - expected)), 1e-66);
}

BOOST_AUTO_TEST_CASE(an_exact_number_says_what_it_holds_and_reads_back_as_the_same)
{
    const bertini::ScopedDefaultPrecision precision_for_this_test(30);
    Family family;
    auto const member = family.system.Specialize(ParameterValues{
        {family.a, ExactNumber(mpq_rational(2, 3), mpq_rational(-5, 11))},
        {family.b, ExactNumber(-7)}});
    BOOST_CHECK_EQUAL(member.ParameterValue(family.a).CanonicalText(), "rat 2/3 -5/11");
    BOOST_CHECK_EQUAL(member.ParameterValue(family.b).CanonicalText(), "int -7");

    auto const read_back = System::FromCanonicalEncoding(member.CanonicalEncodingText());
    BOOST_CHECK(read_back.ParameterValue(family.a).IsIdenticalTo(member.ParameterValue(family.a)));
    BOOST_CHECK(read_back.ParameterValue(family.b).IsIdenticalTo(member.ParameterValue(family.b)));
    BOOST_CHECK_EQUAL(read_back.ContentDigest().Hex(), member.ContentDigest().Hex());

    // a rational and the multiprecision number nearest it are different values, so different members
    auto const rounded = family.system.Specialize(ParameterValues{
        {family.a, ExactNumber(mpq_rational(2, 3), mpq_rational(-5, 11)).AtPrecision(30)},
        {family.b, ExactNumber(-7)}});
    BOOST_CHECK(rounded.ContentDigest().Hex() != member.ContentDigest().Hex());
    BOOST_CHECK_EQUAL(rounded.ParameterizedSystemDigest().Hex(), member.ParameterizedSystemDigest().Hex());
}

BOOST_AUTO_TEST_CASE(an_exact_number_is_read_from_a_number_node_and_makes_one)
{
    const bertini::ScopedDefaultPrecision precision_for_this_test(30);
    using namespace bertini::node;
    BOOST_CHECK_EQUAL(ExactNumber::FromNode(Integer::Make(12)).CanonicalText(), "int 12");
    BOOST_CHECK_EQUAL(ExactNumber::FromNode(Rational::Make(mpq_rational(3, 4), mpq_rational(0))).CanonicalText(), "rat 3/4 0");
    BOOST_CHECK(ExactNumber::FromNode(Complex::Make(complex_mp("0.37", "-1.21"))).kind == ExactNumber::Kind::Complex);
    BOOST_CHECK(ExactNumber::FromNode(Pi()).kind == ExactNumber::Kind::Pi);
    BOOST_CHECK(ExactNumber::FromNode(E()).kind == ExactNumber::Kind::E);

    // an expression is not a number
    auto const x = Variable::Make("x");
    BOOST_CHECK_THROW(ExactNumber::FromNode(x + 1), bertini::InvalidArgument);

    // and back: the node of a number holds that number
    ExactNumber const three_quarters(mpq_rational(3, 4));
    BOOST_CHECK(ExactNumber::FromNode(three_quarters.AsNode()).IsIdenticalTo(three_quarters));
}


// ---- the compiled program ----

BOOST_AUTO_TEST_CASE(two_sets_of_values_share_one_compiled_program)
{
    const bertini::ScopedDefaultPrecision precision_for_this_test(30);
    Family family;
    SLP first(family.system), second(family.system);
    BOOST_CHECK(first.Program() == second.Program());      // one interned program
    BOOST_CHECK_EQUAL(first.NumParameters(), 2u);
    BOOST_CHECK(!first.HasEveryParameterValue());

    first.SetParameterValues({complex_mp("0.37", "-1.21"), complex_mp("-2.6", "0.45")});
    second.SetParameterValues({complex_mp("-0.92", "0.61"), complex_mp("1.9", "0.08")});
    BOOST_CHECK(first.Program() == second.Program());      // the values are not the program's
    BOOST_CHECK(first.HasEveryParameterValue());

    auto const point = APoint<complex_dbl>();
    first.Eval(point);
    second.Eval(point);
    BOOST_CHECK(LargestDifference(first.GetFuncVals<complex_dbl>(), second.GetFuncVals<complex_dbl>()) > 1e-3);
    BOOST_CHECK_THROW(first.SetParameterValues({complex_mp("0.37", "-1.21")}), bertini::InvalidArgument);
}

BOOST_AUTO_TEST_CASE(a_program_without_parameter_values_does_not_evaluate)
{
    Family family;
    SLP program(family.system);
    BOOST_CHECK_THROW(program.Eval(APoint<complex_dbl>()), bertini::InvalidOperation);
}

BOOST_AUTO_TEST_CASE(what_depends_only_on_parameters_is_in_the_frozen_part_of_the_tape)
{
    const bertini::ScopedDefaultPrecision precision_for_this_test(30);
    Family family;
    SLP with_parameters(family.system);
    SLP with_numbers(family.WithNumbersWrittenIn(complex_mp("0.37", "-1.21"), complex_mp("-2.6", "0.45")));
    // a^2*b is computed from parameters alone, as it is from the numbers written in
    BOOST_CHECK(with_parameters.FirstLiveInstructionOffset() > 0);
    BOOST_CHECK(with_numbers.FirstLiveInstructionOffset() > 0);
}

BOOST_AUTO_TEST_CASE(setting_the_same_values_again_costs_no_evaluation_and_new_ones_cost_one)
{
    const bertini::ScopedDefaultPrecision precision_for_this_test(30);
    Family family;
    SLP program(family.system);
    const std::vector<ExactNumber> values{complex_mp("0.37", "-1.21"), complex_mp("-2.6", "0.45")};
    auto const point = APoint<complex_dbl>();

    program.SetParameterValues(values);
    program.Eval(point);
    auto const evaluations = program.NumEvaluations();

    program.SetParameterValues(values);                    // the same values
    program.Eval(point);
    BOOST_CHECK_EQUAL(program.NumEvaluations(), evaluations);

    program.SetParameterValues({complex_mp("0.37", "-1.21"), complex_mp("1.9", "0.08")});
    program.Eval(point);
    BOOST_CHECK_EQUAL(program.NumEvaluations(), evaluations + 1);
}


// ---- intervals ----

BOOST_AUTO_TEST_CASE(a_member_evaluated_over_a_box_encloses_its_value_at_the_point)
{
    const bertini::ScopedDefaultPrecision precision_for_this_test(40);
    Family family;
    auto const member = family.system.Specialize(ParameterValues{{family.a, complex_mp("0.37", "-1.21")},
                                                                 {family.b, complex_mp("-2.6", "0.45")}});
    auto const point = APoint<complex_mp>();
    auto const at_the_point = member.Eval(point);

    Vec<bertini::complex_iv_mp> box(2);
    box << bertini::complex_iv_mp(point(0)), bertini::complex_iv_mp(point(1));   // the point, as a box of no size
    auto const over_the_box = member.Eval(box);
    for (Eigen::Index ii = 0; ii < 2; ++ii)
        BOOST_CHECK(contains(over_the_box(ii), at_the_point(ii)));
}


// ---- identity ----

BOOST_AUTO_TEST_CASE(two_members_are_different_systems_of_one_parameterized_system)
{
    const bertini::ScopedDefaultPrecision precision_for_this_test(30);
    Family family;
    auto const first = family.system.Specialize(ParameterValues{{family.a, complex_mp("0.37", "-1.21")}, {family.b, complex_mp("-2.6", "0.45")}});
    auto const second = family.system.Specialize(ParameterValues{{family.a, complex_mp("0.37", "-1.21")}, {family.b, complex_mp("1.9", "0.08")}});

    BOOST_CHECK(first.ContentDigest().Hex() != second.ContentDigest().Hex());
    BOOST_CHECK(!first.IsSame(second));
    BOOST_CHECK_EQUAL(first.ParameterizedSystemDigest().Hex(), second.ParameterizedSystemDigest().Hex());
    // and that is the family's own identity, before any value was given
    BOOST_CHECK_EQUAL(first.ParameterizedSystemDigest().Hex(), family.system.ContentDigest().Hex());
    BOOST_CHECK_EQUAL(family.system.ParameterizedSystemDigest().Hex(), family.system.ContentDigest().Hex());
}

BOOST_AUTO_TEST_CASE(members_of_one_family_say_so_and_a_system_from_another_family_does_not)
{
    const bertini::ScopedDefaultPrecision precision_for_this_test(30);
    Family family;
    auto const member = family.system.Specialize(ParameterValues{{family.a, mpq_rational(3, 4)}, {family.b, mpq_rational(-5, 2)}});
    auto const sibling = member.Specialize(ParameterValues{{family.b, mpq_rational(7, 3)}});
    auto const partial = family.system.Specialize(ParameterValues{{family.a, mpq_rational(1, 9)}});

    BOOST_CHECK(member.IsSameFamily(sibling));
    BOOST_CHECK(sibling.IsSameFamily(member));
    BOOST_CHECK(member.IsSameFamily(family.system));
    BOOST_CHECK(family.system.IsSameFamily(partial));
    BOOST_CHECK(member.IsSameFamily(member));

    // the same functions with one more: another family
    System other(family.system);
    other.AddFunction(family.x - family.y*family.a);
    BOOST_CHECK(!member.IsSameFamily(other));

    // the numbers written in: no parameters at all, so not this family
    auto const written = family.WithNumbersWrittenIn(complex_mp("0.75", "0"), complex_mp("-2.5", "0"));
    BOOST_CHECK(!member.IsSameFamily(written));
    BOOST_CHECK(written.IsSameFamily(written));
}

BOOST_AUTO_TEST_CASE(a_system_without_parameters_has_one_digest)
{
    const bertini::ScopedDefaultPrecision precision_for_this_test(30);
    Family family;
    auto const written = family.WithNumbersWrittenIn(complex_mp("0.37", "-1.21"), complex_mp("-2.6", "0.45"));
    BOOST_CHECK_EQUAL(written.ParameterizedSystemDigest().Hex(), written.ContentDigest().Hex());
}

BOOST_AUTO_TEST_CASE(the_canonical_encoding_reads_back_as_the_same_member)
{
    const bertini::ScopedDefaultPrecision precision_for_this_test(30);
    Family family;
    auto const partial = family.system.Specialize(ParameterValues{{family.b, complex_mp("-2.6", "0.45")}});
    auto const member = partial.Specialize(ParameterValues{{family.a, complex_mp("0.37", "-1.21")}});

    for (System const* system : std::vector<System const*>{&family.system, &partial, &member})
    {
        auto const read_back = System::FromCanonicalEncoding(system->CanonicalEncodingText());
        BOOST_CHECK_EQUAL(read_back.ContentDigest().Hex(), system->ContentDigest().Hex());
        BOOST_CHECK_EQUAL(read_back.NumParameters(), 2u);
        BOOST_CHECK_EQUAL(read_back.HasEveryParameterValue(), system->HasEveryParameterValue());
    }

    auto const read_back = System::FromCanonicalEncoding(member.CanonicalEncodingText());
    auto const point = APoint<complex_dbl>();
    BOOST_CHECK_SMALL(LargestDifference(read_back.Eval(point), member.Eval(point)), 1e-15);
}

BOOST_AUTO_TEST_CASE(an_archived_member_comes_back_with_its_values)
{
    const bertini::ScopedDefaultPrecision precision_for_this_test(30);
    Family family;
    auto const member = family.system.Specialize(ParameterValues{{family.a, complex_mp("0.37", "-1.21")}, {family.b, complex_mp("-2.6", "0.45")}});

    std::stringstream archive_stream;
    {
        boost::archive::text_oarchive oa(archive_stream);
        oa << member;
    }
    System loaded;
    {
        boost::archive::text_iarchive ia(archive_stream);
        ia >> loaded;
    }
    BOOST_CHECK_EQUAL(loaded.ContentDigest().Hex(), member.ContentDigest().Hex());
    BOOST_CHECK(loaded.HasEveryParameterValue());
    auto const point = APoint<complex_dbl>();
    BOOST_CHECK_SMALL(LargestDifference(loaded.Eval(point), member.Eval(point)), 1e-15);
}

BOOST_AUTO_TEST_CASE(a_sealed_system_refuses_new_values_and_a_copy_of_it_takes_them)
{
    const bertini::ScopedDefaultPrecision precision_for_this_test(30);
    Family family;
    family.system.Seal();
    ParameterValues values{{family.a, complex_mp("0.37", "-1.21")}, {family.b, complex_mp("-2.6", "0.45")}};
    BOOST_CHECK_THROW(family.system.SetParameterValues(values), bertini::InvalidOperation);
    BOOST_CHECK_NO_THROW(family.system.Specialize(values));    // Specialize copies, and a copy is unsealed
}


// ---- combining systems ----

BOOST_AUTO_TEST_CASE(concatenating_carries_the_parameters_and_their_values)
{
    const bertini::ScopedDefaultPrecision precision_for_this_test(30);
    Family family;
    auto const member = family.system.Specialize(ParameterValues{{family.a, complex_mp("0.37", "-1.21")}, {family.b, complex_mp("-2.6", "0.45")}});

    Var c = Variable::Make("c");
    System other;
    other.AddVariableGroup(VariableGroup{family.x, family.y});
    other.AddParameter(c);
    other.AddFunction(c*family.x - family.y);
    other.SetParameterValues(ParameterValues{{c, complex_mp("0.5", "-0.3")}});

    auto const both = Concatenate(member, other);
    BOOST_CHECK_EQUAL(both.NumParameters(), 3u);
    BOOST_CHECK(both.HasEveryParameterValue());
    auto const point = APoint<complex_dbl>();
    auto const values = both.Eval(point);
    BOOST_REQUIRE_EQUAL(values.size(), 3);
    BOOST_CHECK_SMALL(LargestDifference(values.head(2), member.Eval(point)), 1e-15);
    BOOST_CHECK_SMALL(LargestDifference(values.tail(1), other.Eval(point)), 1e-15);
}

BOOST_AUTO_TEST_CASE(concatenating_refuses_one_parameter_given_two_values)
{
    const bertini::ScopedDefaultPrecision precision_for_this_test(30);
    Family family;
    auto const first = family.system.Specialize(ParameterValues{{family.a, complex_mp("0.37", "-1.21")}, {family.b, complex_mp("-2.6", "0.45")}});
    auto const second = family.system.Specialize(ParameterValues{{family.a, complex_mp("0.37", "-1.21")}, {family.b, complex_mp("1.9", "0.08")}});
    BOOST_CHECK_EXCEPTION(Concatenate(first, second), bertini::InvalidArgument,
                          [](std::exception const& e){ return MessageNames(e, "'b'") && MessageNames(e, "two different values"); });
    BOOST_CHECK_NO_THROW(Concatenate(first, first));
}


// ---- the classic parser ----

BOOST_AUTO_TEST_CASE(a_classic_parameter_with_no_defining_line_is_a_parameter_of_the_system)
{
    std::string const input = "variable_group x, y; parameter s; function f, g; f = x^2 + y^2 - 1; g = 2*y - s;";
    System system;
    BOOST_REQUIRE(bertini::parsing::classic::parse(input.begin(), input.end(), system));
    BOOST_REQUIRE_EQUAL(system.NumParameters(), 1u);
    BOOST_CHECK_EQUAL(system.Parameters()[0]->name(), "s");
    BOOST_CHECK(!system.HasEveryParameterValue());

    const bertini::ScopedDefaultPrecision precision_for_this_test(30);
    auto const member = system.Specialize(ParameterValues{{system.Parameters()[0], complex_mp("0.6", "0.25")}});
    auto const point = APoint<complex_dbl>();
    auto const values = member.Eval(point);
    BOOST_CHECK_SMALL(std::abs(values(1) - (2.0*point(1) - complex_dbl(0.6, 0.25))), 1e-14);
}

BOOST_AUTO_TEST_CASE(a_classic_parameter_with_a_defining_line_is_a_named_expression_not_a_parameter)
{
    std::string const input = "variable_group x; pathvariable t; parameter s; function f; s = 1 - t; f = x^2 - s;";
    System system;
    BOOST_REQUIRE(bertini::parsing::classic::parse(input.begin(), input.end(), system));
    BOOST_CHECK_EQUAL(system.NumParameters(), 0u);
    BOOST_CHECK(system.HasEveryParameterValue());

    Vec<complex_dbl> point(1);
    point << complex_dbl(0.8, -0.2);
    const complex_dbl time(0.3, 0.1);
    auto const values = system.Eval(point, time);
    BOOST_CHECK_SMALL(std::abs(values(0) - (point(0)*point(0) - (1.0 - time))), 1e-14);
}

BOOST_AUTO_TEST_CASE(a_family_written_as_classic_text_reads_back_as_the_same_family)
{
    Family family;
    auto const text = bertini::classic::SystemToClassic(family.system);
    BOOST_CHECK(text.find("parameter a, b;") != std::string::npos);

    System read_back;
    BOOST_REQUIRE(bertini::parsing::classic::parse(text.begin(), text.end(), read_back));
    BOOST_REQUIRE_EQUAL(read_back.NumParameters(), 2u);
    BOOST_CHECK(read_back.Parameters()[0] == family.a);     // variables are canonical by name
    BOOST_CHECK(read_back.Parameters()[1] == family.b);

    // the two are the same family: one member of each agrees at a point
    const bertini::ScopedDefaultPrecision precision_for_this_test(30);
    ParameterValues const values{{family.a, complex_mp("0.37", "-1.21")}, {family.b, complex_mp("-2.6", "0.45")}};
    auto const point = APoint<complex_dbl>();
    BOOST_CHECK_SMALL(LargestDifference(read_back.Specialize(values).Eval(point),
                                        family.system.Specialize(values).Eval(point)), 1e-13);
}

BOOST_AUTO_TEST_CASE(a_member_is_not_written_as_classic_text_which_has_no_place_for_a_value)
{
    const bertini::ScopedDefaultPrecision precision_for_this_test(30);
    Family family;
    auto const partial = family.system.Specialize(ParameterValues{{family.b, complex_mp("-2.6", "0.45")}});
    BOOST_CHECK_EXCEPTION(bertini::classic::SystemToClassic(partial), bertini::InvalidOperation,
                          [](std::exception const& e){ return MessageNames(e, "'b'") && MessageNames(e, "no place"); });
}

BOOST_AUTO_TEST_CASE(the_parts_view_lists_each_parameter_with_its_value_or_null)
{
    const bertini::ScopedDefaultPrecision precision_for_this_test(30);
    Family family;
    auto const partial = family.system.Specialize(ParameterValues{{family.b, complex_mp("-2.5", "0.75")}});
    auto const parts = bertini::io::SystemPartsJson(partial);
    BOOST_REQUIRE(parts.contains("parameters"));
    auto const& parameters = parts.at("parameters").as_object();
    BOOST_CHECK(parameters.at("a").is_null());
    BOOST_REQUIRE(parameters.at("b").is_array());
    BOOST_CHECK_EQUAL(std::string(parameters.at("b").as_array()[0].as_string().c_str()), "-2.5");
    BOOST_CHECK_EQUAL(std::string(parameters.at("b").as_array()[1].as_string().c_str()), "0.75");
}

BOOST_AUTO_TEST_CASE(implicit_parameter_is_no_longer_a_classic_keyword)
{
    std::string const input = "variable_group x; implicit_parameter s; function f; f = x - s;";
    System system;
    bool parsed = false;
    try { parsed = bertini::parsing::classic::parse(input.begin(), input.end(), system); }
    catch (std::exception const&) { parsed = false; }
    BOOST_CHECK(!parsed);
}

BOOST_AUTO_TEST_SUITE_END()

} // namespace parameters_test_tests
