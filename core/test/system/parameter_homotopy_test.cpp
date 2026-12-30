//This file is part of Bertini 2.
//
//parameter_homotopy_test.cpp is free software: you can redistribute it and/or modify
//it under the terms of the GNU General Public License as published by
//the Free Software Foundation, either version 3 of the License, or
//(at your option) any later version.
//
//parameter_homotopy_test.cpp is distributed in the hope that it will be useful,
//but WITHOUT ANY WARRANTY; without even the implied warranty of
//MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
//GNU General Public License for more details.
//
//You should have received a copy of the GNU General Public License
//along with parameter_homotopy_test.cpp.  If not, see <http://www.gnu.org/licenses/>.
//
// Copyright(C) Bertini2 Development Team
//
// See <http://www.gnu.org/licenses/> for a copy of the license,
// as well as COPYING.  Bertini2 is provided with permitted
// additional terms in the b2/licenses/ directory.

/**
\file parameter_homotopy_test.cpp

\brief The homotopy between two members of a family: what it is at each end and in between,
what is held and what moves, and what it refuses.
*/

#include <boost/test/unit_test.hpp>

#include "bertini2/system/system.hpp"
#include "bertini2/system/slice.hpp"
#include "bertini2/system/parameter_homotopy.hpp"

#include <sstream>
#include <boost/archive/text_oarchive.hpp>
#include <boost/archive/text_iarchive.hpp>


namespace parameter_homotopy_test_tests {

using bertini::System;
using bertini::Slice;
using bertini::Gamma;
using bertini::ParameterHomotopy;
using bertini::ParameterValues;
using bertini::ExactNumber;
using bertini::MakeParameterHomotopyAsGiven;
using bertini::MakeParameterHomotopyProjectivized;
using bertini::mpq_rational;
using bertini::node::Variable;
using bertini::VariableGroup;
using bertini::complex_dbl;
using bertini::complex_mp;
using bertini::real_mp;
using bertini::Vec;
using bertini::Mat;
using Var = std::shared_ptr<bertini::node::Variable>;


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

/// Whether two exact numbers are the same number: equal at 60 digits, which the rationals here are only when equal.
bool SameNumber(ExactNumber const& u, ExactNumber const& v)
{
    return u.AtPrecision(60) == v.AtPrecision(60);
}

bool MessageNames(std::exception const& e, std::string const& what)
{
    return std::string(e.what()).find(what) != std::string::npos;
}

/// A family in two parameter symbols, one of which enters nonlinearly.
struct WithSymbols
{
    Var x = Variable::Make("x");
    Var y = Variable::Make("y");
    Var a = Variable::Make("a");
    Var b = Variable::Make("b");
    System family;

    WithSymbols()
    {
        family.AddVariableGroup(VariableGroup{x, y});
        family.AddParameters(VariableGroup{a, b});
        family.AddFunction(pow(x,2) + a*y - pow(b,2));
        family.AddFunction(a*x*y + b - 1);
    }

    ParameterValues Start() const
    {
        return ParameterValues{{a, ExactNumber(mpq_rational(3, 7), mpq_rational(-2, 5))},
                               {b, ExactNumber(mpq_rational(-5, 4), mpq_rational(1, 3))}};
    }

    ParameterValues Target() const
    {
        return ParameterValues{{a, ExactNumber(mpq_rational(8, 9), mpq_rational(1, 6))},
                               {b, ExactNumber(mpq_rational(2, 11), mpq_rational(-7, 8))}};
    }

    static Vec<complex_mp> APoint()
    {
        Vec<complex_mp> p(2);
        p << complex_mp("0.71", "-0.33"), complex_mp("-1.27", "0.58");
        return p;
    }
};

/// A surface in three variables with a slice of two linear forms, named L.
struct Sliced
{
    Var x = Variable::Make("x");
    Var y = Variable::Make("y");
    Var z = Variable::Make("z");
    VariableGroup variables{x, y, z};
    System family;

    Sliced()
    {
        family.AddVariableGroup(variables);
        family.AddFunction(pow(x,2) + y*z - 2*x + 3);
        family.AddSlice(WitnessSlice(), "L");
    }

    Slice WitnessSlice() const
    {
        Mat<complex_mp> c(2, 4);
        c << complex_mp("0.31", "-0.74"), complex_mp("1.22", "0.18"), complex_mp("-0.67", "0.49"), complex_mp("0.53", "0.88"),
             complex_mp("-1.05", "0.27"), complex_mp("0.39", "-1.16"), complex_mp("0.81", "0.62"), complex_mp("-0.44", "-0.35");
        return Slice::FromCoefficients(variables, c);
    }

    Slice AnotherLinear() const
    {
        Mat<complex_mp> c(1, 4);
        c << complex_mp("-0.29", "1.41"), complex_mp("0.76", "0.33"), complex_mp("1.19", "0.57"), complex_mp("0.94", "-0.46");
        return Slice::FromCoefficients(variables, c);
    }

    /// The witness slice with its second linear form replaced.
    Slice AnotherSlice() const
    {
        return WitnessSlice().Head(1) & AnotherLinear();
    }

    /// A slice that differs from the witness slice in both forms.
    Slice FarSlice() const
    {
        Mat<complex_mp> c(2, 4);
        c << complex_mp("0.92", "0.15"), complex_mp("-0.48", "0.77"), complex_mp("0.26", "-1.03"), complex_mp("-0.61", "0.34"),
             complex_mp("0.17", "-0.89"), complex_mp("1.31", "0.42"), complex_mp("-0.73", "0.56"), complex_mp("0.68", "1.09");
        return Slice::FromCoefficients(variables, c);
    }

    static Vec<complex_mp> APoint()
    {
        Vec<complex_mp> p(3);
        p << complex_mp("0.71", "-0.33"), complex_mp("-1.27", "0.58"), complex_mp("0.46", "0.95");
        return p;
    }
};

/// A gamma off both axes.
ExactNumber AGamma()
{
    return ExactNumber(mpq_rational(3, 5), mpq_rational(4, 5));
}

/// The value at time t of a parameter that runs from `start` to `target`, with gamma or without.
complex_mp OnTheCurve(complex_mp const& start, complex_mp const& target, complex_mp const& t, complex_mp const* gamma)
{
    if (!gamma)
        return t*start + (complex_mp(1) - t)*target;
    return ((*gamma)*t*start + (complex_mp(1) - t)*target) / ((*gamma)*t + (complex_mp(1) - t));
}


BOOST_AUTO_TEST_SUITE(system_parameter_homotopy)

// ---- the start and target, and in between ----

BOOST_AUTO_TEST_CASE(with_no_gamma_the_homotopy_is_the_start_member_at_one_and_the_target_member_at_zero)
{
    const bertini::ScopedDefaultPrecision precision_for_this_test(40);
    WithSymbols with;
    auto const homotopy = MakeParameterHomotopyAsGiven(with.family, Gamma::None()).Specialize(with.Start(), with.Target());
    BOOST_CHECK(homotopy.HasStartAndTarget());
    BOOST_CHECK(homotopy.HasEveryValue());
    BOOST_CHECK(!homotopy.IsProjectivized());
    BOOST_CHECK(homotopy.ChosenGamma().IsNone());
    BOOST_CHECK(homotopy.AsSystem().HavePathVariable());

    auto const point = WithSymbols::APoint();
    auto const at_start = with.family.Specialize(with.Start());
    auto const at_target = with.family.Specialize(with.Target());
    BOOST_CHECK(LargestDifference(homotopy.AsSystem().Eval(point, complex_mp(1)), at_start.Eval(point)) < 1e-37);
    BOOST_CHECK(LargestDifference(homotopy.AsSystem().Jacobian(point, complex_mp(1)), at_start.Jacobian(point)) < 1e-37);
    BOOST_CHECK(LargestDifference(homotopy.AsSystem().Eval(point, complex_mp(0)), at_target.Eval(point)) < 1e-37);
    BOOST_CHECK(LargestDifference(homotopy.AsSystem().Jacobian(point, complex_mp(0)), at_target.Jacobian(point)) < 1e-37);
}

BOOST_AUTO_TEST_CASE(the_start_and_target_systems_are_the_homotopy_at_one_and_at_zero)
{
    const bertini::ScopedDefaultPrecision precision_for_this_test(40);
    WithSymbols with;
    for (bool with_gamma : {false, true})
    {
        auto const homotopy = MakeParameterHomotopyAsGiven(with.family, with_gamma ? Gamma::Value(AGamma()) : Gamma::None())
                                  .Specialize(with.Start(), with.Target());
        auto const point = WithSymbols::APoint();
        auto const start_system = homotopy.StartSystem();
        auto const target_system = homotopy.TargetSystem();
        BOOST_CHECK(!start_system.HavePathVariable());
        BOOST_CHECK(!target_system.HavePathVariable());
        BOOST_CHECK(LargestDifference(homotopy.AsSystem().Eval(point, complex_mp(1)), start_system.Eval(point)) < 1e-37);
        BOOST_CHECK(LargestDifference(homotopy.AsSystem().Eval(point, complex_mp(0)), target_system.Eval(point)) < 1e-37);
        BOOST_CHECK(LargestDifference(homotopy.AsSystem().Jacobian(point, complex_mp(0)), target_system.Jacobian(point)) < 1e-37);
    }
}


BOOST_AUTO_TEST_CASE(the_target_parameters_are_what_the_target_names_and_the_start_values_of_the_rest)
{
    WithSymbols with;
    ParameterValues only_b;
    only_b.Set(with.b, with.Target().ValueOf(with.b));
    auto const homotopy = MakeParameterHomotopyAsGiven(with.family, Gamma::None()).Specialize(with.Start(), only_b);

    BOOST_CHECK(SameNumber(homotopy.StartParameters().ValueOf(with.a), with.Start().ValueOf(with.a)));
    BOOST_CHECK(SameNumber(homotopy.StartParameters().ValueOf(with.b), with.Start().ValueOf(with.b)));
    BOOST_CHECK(SameNumber(homotopy.TargetParameters().ValueOf(with.a), with.Start().ValueOf(with.a)));   // held
    BOOST_CHECK(SameNumber(homotopy.TargetParameters().ValueOf(with.b), with.Target().ValueOf(with.b)));
    BOOST_CHECK(SameNumber(homotopy.TargetSystem().ParameterValue(with.a), with.Start().ValueOf(with.a)));
}


BOOST_AUTO_TEST_CASE(a_slice_named_by_a_row_is_whole_among_the_target_parameters)
{
    Sliced sliced;
    auto const L = sliced.family.SliceNamed("L");
    ParameterValues const start{{L, sliced.WitnessSlice()}};
    ParameterValues target;
    target.Set(L.Rows({1}), sliced.AnotherLinear());
    auto const homotopy = MakeParameterHomotopyAsGiven(sliced.family, Gamma::None()).Specialize(start, target);

    auto const& at_the_target = homotopy.TargetParameters().ValueOf(L);
    BOOST_CHECK_EQUAL(at_the_target.Dimension(), 2u);
    BOOST_CHECK(LargestDifference(at_the_target.Coefficients(), sliced.AnotherSlice().Coefficients()) == 0);
    BOOST_CHECK(LargestDifference(homotopy.StartParameters().ValueOf(L).Coefficients(), sliced.WitnessSlice().Coefficients()) == 0);
}


BOOST_AUTO_TEST_CASE(nothing_is_said_of_the_start_and_target_before_they_are_given)
{
    WithSymbols with;
    auto const built = MakeParameterHomotopyAsGiven(with.family, Gamma::None());
    BOOST_CHECK_THROW(built.StartParameters(), bertini::InvalidOperation);
    BOOST_CHECK_THROW(built.TargetParameters(), bertini::InvalidOperation);
    BOOST_CHECK_THROW(built.StartSystem(), bertini::InvalidOperation);
    BOOST_CHECK_THROW(built.TargetSystem(), bertini::InvalidOperation);
}


BOOST_AUTO_TEST_CASE(a_parameter_that_enters_nonlinearly_stays_in_the_family_along_the_path)
{
    // at every time the homotopy is a member of the family: the one whose parameters are on the
    // curve from their start values to their target values.  With gamma and without.
    const bertini::ScopedDefaultPrecision precision_for_this_test(40);
    WithSymbols with;
    auto const point = WithSymbols::APoint();
    complex_mp const gamma = AGamma().AtPrecision(40);

    for (bool with_gamma : {false, true})
    {
        auto const homotopy = MakeParameterHomotopyAsGiven(with.family, with_gamma ? Gamma::Value(AGamma()) : Gamma::None())
                                  .Specialize(with.Start(), with.Target());
        for (complex_mp const& t : {complex_mp("0.83"), complex_mp("0.37", "0.11"), complex_mp("0.06")})
        {
            ParameterValues here;
            for (auto const& symbol : {with.a, with.b})
                here.Set(symbol, ExactNumber(OnTheCurve(with.Start().ValueOf(symbol).AtPrecision(40),
                                                        with.Target().ValueOf(symbol).AtPrecision(40),
                                                        t, with_gamma ? &gamma : nullptr)));
            auto const member = with.family.Specialize(here);
            BOOST_CHECK(LargestDifference(homotopy.AsSystem().Eval(point, t), member.Eval(point)) < 1e-36);
            BOOST_CHECK(LargestDifference(homotopy.AsSystem().Jacobian(point, t), member.Jacobian(point)) < 1e-36);
        }
    }
}

BOOST_AUTO_TEST_CASE(a_moving_row_of_a_slice_is_gamma_times_the_start_at_one_and_the_target_at_zero)
{
    const bertini::ScopedDefaultPrecision precision_for_this_test(40);
    Sliced sliced;
    auto const L = sliced.family.SliceNamed("L");
    complex_mp const gamma = AGamma().AtPrecision(40);
    auto const homotopy = MakeParameterHomotopyAsGiven(sliced.family, Gamma::Value(AGamma()))
                              .Specialize(ParameterValues{{L, sliced.WitnessSlice()}}, ParameterValues{{L, sliced.FarSlice()}});

    auto const point = Sliced::APoint();
    auto const at_start = sliced.family.Specialize(ParameterValues{{L, sliced.WitnessSlice()}}).Eval(point);
    auto const at_target = sliced.family.Specialize(ParameterValues{{L, sliced.FarSlice()}}).Eval(point);
    auto const at_one = homotopy.AsSystem().Eval(point, complex_mp(1));
    auto const at_zero = homotopy.AsSystem().Eval(point, complex_mp(0));

    BOOST_CHECK(abs(at_one(0) - at_start(0)) < 1e-37);                 // the polynomial has no gamma
    for (Eigen::Index row : {1, 2})
        BOOST_CHECK(abs(at_one(row) - gamma*at_start(row)) < 1e-37);   // gamma times a row has the row's zeros
    BOOST_CHECK(LargestDifference(at_zero, at_target) < 1e-37);
}

BOOST_AUTO_TEST_CASE(the_time_derivative_is_the_limit_of_the_difference_quotient)
{
    const bertini::ScopedDefaultPrecision precision_for_this_test(60);
    complex_mp const t("0.41", "0.07");
    complex_mp const h("1e-25");

    {   // symbols, with gamma and without
        WithSymbols with;
        Vec<complex_mp> const point = WithSymbols::APoint();
        for (auto const& gamma : {Gamma::None(), Gamma::Value(AGamma())})
        {
            auto const homotopy = MakeParameterHomotopyAsGiven(with.family, gamma).Specialize(with.Start(), with.Target());
            Vec<complex_mp> const quotient = (homotopy.AsSystem().Eval(point, complex_mp(t + h))
                                              - homotopy.AsSystem().Eval(point, complex_mp(t - h))) / (complex_mp(2)*h);
            BOOST_CHECK(LargestDifference(homotopy.AsSystem().TimeDerivative(point, t), quotient) < 1e-30);
        }
    }
    {   // a slice, one row held and one moving, with gamma and without
        Sliced sliced;
        auto const L = sliced.family.SliceNamed("L");
        Vec<complex_mp> const point = Sliced::APoint();
        for (auto const& gamma : {Gamma::None(), Gamma::Value(AGamma())})
        {
            auto const homotopy = MakeParameterHomotopyAsGiven(sliced.family, gamma)
                                      .Specialize(ParameterValues{{L, sliced.WitnessSlice()}}, ParameterValues{{L, sliced.AnotherSlice()}});
            Vec<complex_mp> const quotient = (homotopy.AsSystem().Eval(point, complex_mp(t + h))
                                              - homotopy.AsSystem().Eval(point, complex_mp(t - h))) / (complex_mp(2)*h);
            auto const derivative = homotopy.AsSystem().TimeDerivative(point, t);
            BOOST_CHECK(LargestDifference(derivative, quotient) < 1e-30);
            BOOST_CHECK(abs(derivative(2)) > 0.1);       // the moving row does move
        }
    }
}


// ---- what is held, and what moves ----

BOOST_AUTO_TEST_CASE(a_row_that_is_the_same_at_both_ends_is_held_exactly)
{
    const bertini::ScopedDefaultPrecision precision_for_this_test(40);
    Sliced sliced;
    auto const L = sliced.family.SliceNamed("L");
    auto const homotopy = MakeParameterHomotopyAsGiven(sliced.family, Gamma::Value(AGamma()))
                              .Specialize(ParameterValues{{L, sliced.WitnessSlice()}}, ParameterValues{{L, sliced.AnotherSlice()}});

    auto const& moving = homotopy.MovingParameters();
    BOOST_CHECK(moving.symbols.empty());
    BOOST_REQUIRE_EQUAL(moving.rows_of_slices.size(), 1u);
    BOOST_CHECK(moving.rows_of_slices[0].first == L);
    BOOST_CHECK(moving.rows_of_slices[0].second == std::vector<unsigned>{1});

    std::ostringstream printed;
    printed << moving;
    BOOST_CHECK_EQUAL(printed.str(), "moving: row 1 of the slice 'L'");

    // the held row is the family's row, with no gamma, at every time, and its time derivative is zero
    auto const point = Sliced::APoint();
    auto const in_the_family = sliced.family.Eval(point);
    for (complex_mp const& t : {complex_mp(1), complex_mp("0.52", "-0.2"), complex_mp(0)})
    {
        auto const value = homotopy.AsSystem().Eval(point, t);
        BOOST_CHECK_EQUAL(abs(value(1) - in_the_family(1)), 0);
        BOOST_CHECK_EQUAL(abs(homotopy.AsSystem().TimeDerivative(point, t)(1)), 0);
        BOOST_CHECK_EQUAL(abs(homotopy.AsSystem().TimeDerivative(point, t)(0)), 0);    // and the polynomial's
    }
}

BOOST_AUTO_TEST_CASE(naming_a_row_and_stating_the_whole_slice_are_one_homotopy)
{
    const bertini::ScopedDefaultPrecision precision_for_this_test(40);
    Sliced sliced;
    auto const L = sliced.family.SliceNamed("L");
    auto const built = MakeParameterHomotopyAsGiven(sliced.family, Gamma::Value(AGamma()));
    ParameterValues const start{{L, sliced.WitnessSlice()}};

    auto const by_the_whole = built.Specialize(start, ParameterValues{{L, sliced.AnotherSlice()}});
    auto const by_the_row = built.Specialize(start, ParameterValues{{L.Rows({1}), sliced.AnotherLinear()}});

    BOOST_CHECK_EQUAL(by_the_row.AsSystem().ContentDigest().Hex(), by_the_whole.AsSystem().ContentDigest().Hex());
    auto const point = Sliced::APoint();
    complex_mp const t("0.52", "-0.2");
    BOOST_CHECK_EQUAL(LargestDifference(by_the_row.AsSystem().Eval(point, t), by_the_whole.AsSystem().Eval(point, t)), 0.);
    BOOST_CHECK(by_the_row.MovingParameters().rows_of_slices[0].second == std::vector<unsigned>{1});

    // a handle to rows says so, and is another handle than the whole
    BOOST_CHECK(L.Rows({1}).IsPart());
    BOOST_CHECK(!L.IsPart());
    BOOST_CHECK(L.Rows({1}) != L);
    BOOST_CHECK(L.Rows({1}).Whole() == L);
    BOOST_CHECK_EQUAL(L.Rows({1}).Dimension(), 1u);
    BOOST_CHECK_THROW(L.Rows({2}), bertini::InvalidArgument);
    BOOST_CHECK_THROW(L.Rows({}), bertini::InvalidArgument);
    BOOST_CHECK_THROW(L.Rows({1}).Rows({0}), bertini::InvalidOperation);
}

BOOST_AUTO_TEST_CASE(what_the_target_does_not_name_is_held_and_so_is_what_it_names_with_the_same_value)
{
    const bertini::ScopedDefaultPrecision precision_for_this_test(40);
    WithSymbols with;
    auto const built = MakeParameterHomotopyAsGiven(with.family, Gamma::None());
    auto const b_at_target = with.Target().ValueOf(with.b);

    // only b is named: a is held at its start value
    auto const one_named = built.Specialize(with.Start(), ParameterValues{{with.b, b_at_target}});
    BOOST_REQUIRE_EQUAL(one_named.MovingParameters().symbols.size(), 1u);
    BOOST_CHECK(one_named.MovingParameters().symbols[0] == with.b);

    // a is named with the value it has at the start: the same homotopy
    ParameterValues both;
    both.Set(with.a, with.Start().ValueOf(with.a)).Set(with.b, b_at_target);
    auto const both_named = built.Specialize(with.Start(), both);
    BOOST_REQUIRE_EQUAL(both_named.MovingParameters().symbols.size(), 1u);

    // "the same value" is the same number, however it is held: a rational and the multiprecision
    // number equal to it are one value
    ParameterValues dyadic_start, held_as_a_literal;
    dyadic_start.Set(with.a, ExactNumber(mpq_rational(3, 8), mpq_rational(-5, 16))).Set(with.b, with.Start().ValueOf(with.b));
    held_as_a_literal.Set(with.a, ExactNumber(complex_mp("0.375", "-0.3125"))).Set(with.b, b_at_target);
    BOOST_CHECK_EQUAL(built.Specialize(dyadic_start, held_as_a_literal).MovingParameters().symbols.size(), 1u);

    // and a value rounded to sixty digits is another number than the rational it was rounded from,
    // so it moves: nothing is decided by a tolerance
    ParameterValues rounded;
    rounded.Set(with.a, ExactNumber(with.Start().ValueOf(with.a).AtPrecision(60))).Set(with.b, b_at_target);
    BOOST_CHECK_EQUAL(built.Specialize(with.Start(), rounded).MovingParameters().symbols.size(), 2u);

    auto const point = WithSymbols::APoint();
    complex_mp const t("0.37", "0.11");
    ParameterValues here;
    here.Set(with.a, with.Start().ValueOf(with.a))
        .Set(with.b, ExactNumber(OnTheCurve(with.Start().ValueOf(with.b).AtPrecision(40), b_at_target.AtPrecision(40), t, nullptr)));
    auto const member = with.family.Specialize(here);
    BOOST_CHECK(LargestDifference(one_named.AsSystem().Eval(point, t), member.Eval(point)) < 1e-36);
    BOOST_CHECK(LargestDifference(both_named.AsSystem().Eval(point, t), member.Eval(point)) < 1e-36);
}

BOOST_AUTO_TEST_CASE(a_solve_in_which_nothing_moves_is_refused)
{
    const bertini::ScopedDefaultPrecision precision_for_this_test(40);
    WithSymbols with;
    auto built = MakeParameterHomotopyAsGiven(with.family, Gamma::None());
    auto nothing_moves = [](bertini::InvalidArgument const& e){ return MessageNames(e, "nothing moves"); };
    BOOST_CHECK_EXCEPTION(built.SetStartAndTarget(with.Start(), ParameterValues{}), bertini::InvalidArgument, nothing_moves);
    BOOST_CHECK_EXCEPTION(built.SetStartAndTarget(with.Start(), with.Start()), bertini::InvalidArgument, nothing_moves);
    BOOST_CHECK(!built.HasStartAndTarget());                      // a refused request leaves the homotopy as it was

    Sliced sliced;
    auto const L = sliced.family.SliceNamed("L");
    auto built_sliced = MakeParameterHomotopyAsGiven(sliced.family, Gamma::None());
    ParameterValues const start{{L, sliced.WitnessSlice()}};
    BOOST_CHECK_EXCEPTION(built_sliced.SetStartAndTarget(start, start), bertini::InvalidArgument, nothing_moves);
    BOOST_CHECK_EXCEPTION(built_sliced.SetStartAndTarget(start, ParameterValues{{L.Rows({0}), sliced.WitnessSlice().Head(1)}}),
                          bertini::InvalidArgument, nothing_moves);
}


// ---- gamma ----

BOOST_AUTO_TEST_CASE(gamma_one_is_no_gamma_and_another_gamma_is_another_homotopy)
{
    const bertini::ScopedDefaultPrecision precision_for_this_test(40);
    for (int which = 0; which < 2; ++which)
    {
        WithSymbols with;
        Sliced sliced;
        System const& family = which == 0 ? with.family : sliced.family;
        auto const none = MakeParameterHomotopyAsGiven(family, Gamma::None());
        auto const one = MakeParameterHomotopyAsGiven(family, Gamma::Value(ExactNumber(1)));
        auto const one_as_a_literal = MakeParameterHomotopyAsGiven(family, Gamma::Value(ExactNumber(complex_mp(1))));
        auto const stated = MakeParameterHomotopyAsGiven(family, Gamma::Value(AGamma()));
        auto const random = MakeParameterHomotopyAsGiven(family, Gamma::Random());

        BOOST_CHECK(one.ChosenGamma().IsNone());
        BOOST_CHECK_EQUAL(one.AsSystem().ParameterizedSystemDigest().Hex(), none.AsSystem().ParameterizedSystemDigest().Hex());
        BOOST_CHECK_EQUAL(one_as_a_literal.AsSystem().ParameterizedSystemDigest().Hex(), none.AsSystem().ParameterizedSystemDigest().Hex());
        BOOST_CHECK(stated.AsSystem().ParameterizedSystemDigest().Hex() != none.AsSystem().ParameterizedSystemDigest().Hex());
        // a stated gamma and a random one are one compiled homotopy: gamma is a value of it
        BOOST_CHECK_EQUAL(stated.AsSystem().ParameterizedSystemDigest().Hex(), random.AsSystem().ParameterizedSystemDigest().Hex());
    }
    BOOST_CHECK_THROW(Gamma::Value(ExactNumber(0)), bertini::InvalidArgument);
}

BOOST_AUTO_TEST_CASE(a_random_gamma_is_a_value_given_like_the_start_and_target)
{
    const bertini::ScopedDefaultPrecision precision_for_this_test(40);
    WithSymbols with;
    Sliced sliced;
    auto const point = WithSymbols::APoint();
    complex_mp const t("0.37", "0.11");

    auto drawn_later = MakeParameterHomotopyAsGiven(with.family, Gamma::Random());
    drawn_later.SetStartAndTarget(with.Start(), with.Target());
    BOOST_CHECK(drawn_later.HasStartAndTarget());
    BOOST_CHECK(!drawn_later.HasEveryValue());
    BOOST_CHECK_THROW(drawn_later.AsSystem().Eval(point, t), bertini::InvalidOperation);
    drawn_later.SetGamma(AGamma());
    BOOST_CHECK(drawn_later.HasEveryValue());

    auto const stated = MakeParameterHomotopyAsGiven(with.family, Gamma::Value(AGamma())).Specialize(with.Start(), with.Target());
    BOOST_CHECK_EQUAL(LargestDifference(drawn_later.AsSystem().Eval(point, t), stated.AsSystem().Eval(point, t)), 0.);
    BOOST_CHECK_EQUAL(drawn_later.AsSystem().ContentDigest().Hex(), stated.AsSystem().ContentDigest().Hex());

    // the same for a slice, whose block holds the gamma
    auto const L = sliced.family.SliceNamed("L");
    ParameterValues const start{{L, sliced.WitnessSlice()}};
    ParameterValues const target{{L, sliced.FarSlice()}};
    auto const sliced_random = MakeParameterHomotopyAsGiven(sliced.family, Gamma::Random());
    BOOST_CHECK_THROW(sliced_random.Specialize(start, target).AsSystem().Eval(Sliced::APoint(), t), bertini::InvalidOperation);
    auto const with_its_gamma = sliced_random.Specialize(start, target, AGamma());
    auto const sliced_stated = MakeParameterHomotopyAsGiven(sliced.family, Gamma::Value(AGamma())).Specialize(start, target);
    BOOST_CHECK_EQUAL(LargestDifference(with_its_gamma.AsSystem().Eval(Sliced::APoint(), t),
                                        sliced_stated.AsSystem().Eval(Sliced::APoint(), t)), 0.);

    // gamma is given only to a homotopy built to have one drawn
    auto fixed = MakeParameterHomotopyAsGiven(with.family, Gamma::None());
    BOOST_CHECK_THROW(fixed.SetGamma(AGamma()), bertini::InvalidOperation);
}

BOOST_AUTO_TEST_CASE(a_symbol_under_a_gamma_is_its_start_value_at_one_and_its_target_value_at_zero)
{
    // values of very different sizes, so a form that is only nearly the start value at t = 1 shows
    const bertini::ScopedDefaultPrecision precision_for_this_test(40);
    WithSymbols with;
    auto const point = WithSymbols::APoint();
    ParameterValues start, target;
    start.Set(with.a, ExactNumber(mpq_rational("3/70000000000000000000000000000000000000000000000000")))
         .Set(with.b, ExactNumber(mpq_rational(-5, 4), mpq_rational(1, 3)));
    target.Set(with.a, ExactNumber(mpq_rational(8, 9), mpq_rational(1, 6)))
          .Set(with.b, ExactNumber(mpq_rational(2, 11), mpq_rational(-7, 8)));

    auto const homotopy = MakeParameterHomotopyAsGiven(with.family, Gamma::Value(AGamma())).Specialize(start, target);
    auto const at_start = with.family.Specialize(start);
    auto const at_target = with.family.Specialize(target);
    BOOST_CHECK_EQUAL(LargestDifference(homotopy.AsSystem().Eval(point, complex_mp(1)), at_start.Eval(point)), 0.);
    BOOST_CHECK_EQUAL(LargestDifference(homotopy.AsSystem().Eval(point, complex_mp(0)), at_target.Eval(point)), 0.);
}

BOOST_AUTO_TEST_CASE(two_members_of_one_family_are_not_blended_as_whole_systems)
{
    // gamma*t*(start member) + (1-t)*(target member) would put the gamma on the outside, and it
    // cannot be built: a system has one value for a parameter, and the two members give two.  So
    // a gamma between two members of a family is on the symbols' path, in the parameter homotopy.
    const bertini::ScopedDefaultPrecision precision_for_this_test(40);
    WithSymbols with;
    auto const start_member = with.family.Specialize(with.Start());
    auto const target_member = with.family.Specialize(with.Target());
    BOOST_CHECK_EXCEPTION(bertini::MakeStraightLineHomotopy(target_member, start_member, Gamma::Value(AGamma())),
                          bertini::InvalidArgument,
                          [](bertini::InvalidArgument const& e){ return MessageNames(e, "two different values"); });
}

BOOST_AUTO_TEST_CASE(a_negative_real_gamma_is_refused_for_a_family_with_parameter_symbols)
{
    const bertini::ScopedDefaultPrecision precision_for_this_test(40);
    WithSymbols with;
    Sliced sliced;
    ExactNumber const negative(mpq_rational(-3, 2));
    auto names_the_axis = [](bertini::InvalidArgument const& e){ return MessageNames(e, "negative real"); };

    BOOST_CHECK_EXCEPTION(MakeParameterHomotopyAsGiven(with.family, Gamma::Value(negative)), bertini::InvalidArgument, names_the_axis);
    auto random = MakeParameterHomotopyAsGiven(with.family, Gamma::Random());
    BOOST_CHECK_EXCEPTION(random.SetGamma(negative), bertini::InvalidArgument, names_the_axis);
    BOOST_CHECK_THROW(random.SetGamma(ExactNumber(0)), bertini::InvalidArgument);

    // a slice's rows are blended and divide by nothing, so they take it
    BOOST_CHECK_NO_THROW(MakeParameterHomotopyAsGiven(sliced.family, Gamma::Value(negative)));
}


// ---- what is refused ----

BOOST_AUTO_TEST_CASE(the_start_states_every_parameter_and_the_target_only_parameters_of_the_family)
{
    const bertini::ScopedDefaultPrecision precision_for_this_test(40);
    WithSymbols with;
    auto built = MakeParameterHomotopyAsGiven(with.family, Gamma::None());
    BOOST_CHECK_EXCEPTION(built.SetStartAndTarget(ParameterValues{{with.a, ExactNumber(2)}}, with.Target()), bertini::InvalidArgument,
                          [](bertini::InvalidArgument const& e){ return MessageNames(e, "it has none for 'b'"); });
    BOOST_CHECK_EXCEPTION(built.SetStartAndTarget(with.Start(), ParameterValues{{with.x, ExactNumber(2)}}), bertini::InvalidArgument,
                          [](bertini::InvalidArgument const& e){ return MessageNames(e, "'x' is not a parameter of this family"); });
    BOOST_CHECK_THROW(built.MovingParameters(), bertini::InvalidOperation);
    BOOST_CHECK_THROW(built.AsSystem().Eval(WithSymbols::APoint(), complex_mp("0.5")), bertini::InvalidOperation);

    Sliced sliced;
    auto const L = sliced.family.SliceNamed("L");
    auto built_sliced = MakeParameterHomotopyAsGiven(sliced.family, Gamma::None());
    ParameterValues const start{{L, sliced.WitnessSlice()}};
    BOOST_CHECK_EXCEPTION(built_sliced.SetStartAndTarget(ParameterValues{}, ParameterValues{{L, sliced.FarSlice()}}), bertini::InvalidArgument,
                          [](bertini::InvalidArgument const& e){ return MessageNames(e, "it has none for the slice 'L'"); });
    BOOST_CHECK_EXCEPTION(built_sliced.SetStartAndTarget(ParameterValues{{L.Rows({0}), sliced.AnotherLinear()}}, ParameterValues{{L, sliced.FarSlice()}}),
                          bertini::InvalidArgument,
                          [](bertini::InvalidArgument const& e){ return MessageNames(e, "the start gives each slice whole"); });
    BOOST_CHECK_EXCEPTION(built_sliced.SetStartAndTarget(start, ParameterValues{{L, sliced.AnotherLinear()}}), bertini::InvalidArgument,
                          [](bertini::InvalidArgument const& e){ return MessageNames(e, "takes a slice of 2 linear forms, and the target gives one of 1"); });
    BOOST_CHECK_EXCEPTION(built_sliced.SetStartAndTarget(start, ParameterValues{{L.Rows({1}), sliced.FarSlice()}}), bertini::InvalidArgument,
                          [](bertini::InvalidArgument const& e){ return MessageNames(e, "names 1 rows"); });
    BOOST_CHECK_THROW(built_sliced.AsSystem().Eval(Sliced::APoint(), complex_mp("0.5")), bertini::InvalidOperation);

    // a slice of another system is not one of this family's
    System other;
    other.AddVariableGroup(sliced.variables);
    other.AddSlice(sliced.AnotherLinear(), "M");
    BOOST_CHECK_EXCEPTION(built_sliced.SetStartAndTarget(start, ParameterValues{{other.SliceNamed("M"), sliced.AnotherLinear()}}),
                          bertini::InvalidArgument,
                          [](bertini::InvalidArgument const& e){ return MessageNames(e, "the slice 'M' is not a slice of this family"); });
}

BOOST_AUTO_TEST_CASE(a_family_needs_parameters_that_its_functions_mention)
{
    const bertini::ScopedDefaultPrecision precision_for_this_test(40);
    Var x = Variable::Make("x"), y = Variable::Make("y"), unused = Variable::Make("unused"), a = Variable::Make("a");

    System no_parameters;
    no_parameters.AddVariableGroup(VariableGroup{x, y});
    no_parameters.AddFunction(pow(x,2) + y);
    BOOST_CHECK_EXCEPTION(MakeParameterHomotopyAsGiven(no_parameters, Gamma::None()), bertini::InvalidArgument,
                          [](bertini::InvalidArgument const& e){ return MessageNames(e, "no parameters and no slices"); });

    System one_unused;
    one_unused.AddVariableGroup(VariableGroup{x, y});
    one_unused.AddParameters(VariableGroup{a, unused});
    one_unused.AddFunction(pow(x,2) + a*y);
    BOOST_CHECK_EXCEPTION(MakeParameterHomotopyAsGiven(one_unused, Gamma::None()), bertini::InvalidArgument,
                          [](bertini::InvalidArgument const& e){ return MessageNames(e, "no function of this system mentions the parameter 'unused'"); });

    // a homotopy is not a family
    WithSymbols with;
    auto const homotopy = MakeParameterHomotopyAsGiven(with.family, Gamma::None());
    BOOST_CHECK_EXCEPTION(MakeParameterHomotopyAsGiven(homotopy.AsSystem(), Gamma::None()), bertini::InvalidArgument,
                          [](bertini::InvalidArgument const& e){ return MessageNames(e, "a homotopy already"); });
}


// ---- the family, its values, and copies ----

BOOST_AUTO_TEST_CASE(the_values_a_family_holds_play_no_part_and_the_family_is_left_as_it_was)
{
    const bertini::ScopedDefaultPrecision precision_for_this_test(40);
    WithSymbols with;
    auto const member = with.family.Specialize(with.Target());
    auto const from_the_family = MakeParameterHomotopyAsGiven(with.family, Gamma::None());
    auto const from_a_member = MakeParameterHomotopyAsGiven(member, Gamma::None());
    BOOST_CHECK_EQUAL(from_a_member.AsSystem().ParameterizedSystemDigest().Hex(),
                      from_the_family.AsSystem().ParameterizedSystemDigest().Hex());
    BOOST_CHECK(!from_a_member.HasStartAndTarget());
    BOOST_CHECK(from_a_member.Family().IsSameFamily(with.family));
    BOOST_CHECK_EQUAL(from_a_member.Family().ContentDigest().Hex(), member.ContentDigest().Hex());

    // a slice with no value yet has a homotopy too
    Sliced sliced;
    System no_value;
    no_value.AddVariableGroup(sliced.variables);
    no_value.AddFunction(pow(sliced.x,2) + sliced.y*sliced.z - 2*sliced.x + 3);
    no_value.AddSliceOfDimension(2, "L");
    auto const L = no_value.SliceNamed("L");
    auto const of_no_value = MakeParameterHomotopyAsGiven(no_value, Gamma::None())
                                 .Specialize(ParameterValues{{L, sliced.WitnessSlice()}}, ParameterValues{{L, sliced.FarSlice()}});
    auto const of_a_value = MakeParameterHomotopyAsGiven(sliced.family, Gamma::None())
                                .Specialize(ParameterValues{{L, sliced.WitnessSlice()}}, ParameterValues{{L, sliced.FarSlice()}});
    BOOST_CHECK_EQUAL(of_no_value.AsSystem().ContentDigest().Hex(), of_a_value.AsSystem().ContentDigest().Hex());
}

BOOST_AUTO_TEST_CASE(a_copy_has_its_own_start_and_target)
{
    // what a solver does: one homotopy, a copy for each thread, each given its own start and target
    const bertini::ScopedDefaultPrecision precision_for_this_test(40);
    Sliced sliced;
    auto const L = sliced.family.SliceNamed("L");
    ParameterValues const start{{L, sliced.WitnessSlice()}};
    auto original = MakeParameterHomotopyAsGiven(sliced.family, Gamma::None());
    original.SetStartAndTarget(start, ParameterValues{{L, sliced.AnotherSlice()}});

    ParameterHomotopy copy(original);
    copy.SetStartAndTarget(start, ParameterValues{{L, sliced.FarSlice()}});

    auto const point = Sliced::APoint();
    complex_mp const t("0.5");
    auto const expected = MakeParameterHomotopyAsGiven(sliced.family, Gamma::None()).Specialize(start, ParameterValues{{L, sliced.AnotherSlice()}});
    BOOST_CHECK_EQUAL(LargestDifference(original.AsSystem().Eval(point, t), expected.AsSystem().Eval(point, t)), 0.);
    BOOST_CHECK(LargestDifference(original.AsSystem().Eval(point, t), copy.AsSystem().Eval(point, t)) > 0.01);
    BOOST_CHECK(copy.MovingParameters().rows_of_slices[0].second == (std::vector<unsigned>{0, 1}));
    BOOST_CHECK(original.MovingParameters().rows_of_slices[0].second == std::vector<unsigned>{1});
}

BOOST_AUTO_TEST_CASE(symbols_and_a_slice_move_together)
{
    const bertini::ScopedDefaultPrecision precision_for_this_test(40);
    Sliced sliced;
    Var s = Variable::Make("s");
    System family;
    family.AddVariableGroup(sliced.variables);
    family.AddParameter(s);
    family.AddFunction(pow(sliced.x,2) + s*sliced.y*sliced.z - 2*sliced.x + pow(s,3));
    family.AddSlice(sliced.WitnessSlice(), "L");
    auto const L = family.SliceNamed("L");

    ParameterValues start, target;
    start.Set(s, ExactNumber(mpq_rational(5, 3), mpq_rational(1, 2))).Set(L, sliced.WitnessSlice());
    target.Set(s, ExactNumber(mpq_rational(-1, 4), mpq_rational(2, 3))).Set(L.Rows({0}), sliced.AnotherLinear());

    auto const homotopy = MakeParameterHomotopyAsGiven(family, Gamma::None()).Specialize(start, target);
    std::ostringstream printed;
    printed << homotopy.MovingParameters();
    BOOST_CHECK_EQUAL(printed.str(), "moving: s; row 0 of the slice 'L'");

    auto const point = Sliced::APoint();
    ParameterValues whole_target;
    whole_target.Set(s, target.ValueOf(s)).Set(L, sliced.AnotherLinear() & sliced.WitnessSlice().Tail(1));
    BOOST_CHECK(LargestDifference(homotopy.AsSystem().Eval(point, complex_mp(1)), family.Specialize(start).Eval(point)) < 1e-37);
    BOOST_CHECK(LargestDifference(homotopy.AsSystem().Eval(point, complex_mp(0)), family.Specialize(whole_target).Eval(point)) < 1e-37);
}


// ---- written down and read back ----

BOOST_AUTO_TEST_CASE(a_homotopy_is_read_back_from_its_encoding_and_from_an_archive)
{
    const bertini::ScopedDefaultPrecision precision_for_this_test(40);
    Sliced sliced;
    auto const L = sliced.family.SliceNamed("L");
    ParameterValues const start{{L, sliced.WitnessSlice()}};
    ParameterValues const target{{L, sliced.AnotherSlice()}};
    auto const point = Sliced::APoint();
    complex_mp const t("0.52", "-0.2");

    auto const with_a_start_and_target = MakeParameterHomotopyAsGiven(sliced.family, Gamma::Value(AGamma())).Specialize(start, target);
    auto const no_start_and_target_yet = MakeParameterHomotopyAsGiven(sliced.family, Gamma::Random());

    for (System const* homotopy : {&with_a_start_and_target.AsSystem(), &no_start_and_target_yet.AsSystem()})
    {
        auto const read_back = System::FromCanonicalEncoding(homotopy->CanonicalEncodingText());
        BOOST_CHECK_EQUAL(read_back.ContentDigest().Hex(), homotopy->ContentDigest().Hex());
        BOOST_CHECK_EQUAL(read_back.HasEveryParameterValue(), homotopy->HasEveryParameterValue());

        std::stringstream archive_stream;
        {
            boost::archive::text_oarchive oa(archive_stream);
            oa << *homotopy;
        }
        System loaded;
        {
            boost::archive::text_iarchive ia(archive_stream);
            ia >> loaded;
        }
        BOOST_CHECK_EQUAL(loaded.ContentDigest().Hex(), homotopy->ContentDigest().Hex());

        if (homotopy->HasEveryParameterValue())
        {
            BOOST_CHECK_EQUAL(LargestDifference(read_back.Eval(point, t), homotopy->Eval(point, t)), 0.);
            BOOST_CHECK_EQUAL(LargestDifference(loaded.Eval(point, t), homotopy->Eval(point, t)), 0.);
            BOOST_CHECK_EQUAL(LargestDifference(loaded.TimeDerivative(point, t), homotopy->TimeDerivative(point, t)), 0.);
        }
        else
            BOOST_CHECK_THROW(read_back.Eval(point, t), bertini::InvalidOperation);
    }

    // the two are one family of homotopies, and the one with a start and target is a member of it
    BOOST_CHECK(with_a_start_and_target.AsSystem().IsSameFamily(no_start_and_target_yet.AsSystem()));
    BOOST_CHECK(with_a_start_and_target.AsSystem().ContentDigest().Hex() != no_start_and_target_yet.AsSystem().ContentDigest().Hex());
}

BOOST_AUTO_TEST_CASE(a_printed_homotopy_says_which_rows_are_held_and_which_move)
{
    const bertini::ScopedDefaultPrecision precision_for_this_test(40);
    Sliced sliced;
    auto const L = sliced.family.SliceNamed("L");
    auto const built = MakeParameterHomotopyAsGiven(sliced.family, Gamma::Value(AGamma()));
    std::ostringstream before;
    before << built.AsSystem();
    BOOST_CHECK(before.str().find("c_start and c_target have no values yet") != std::string::npos);

    auto const with_a_start_and_target = built.Specialize(ParameterValues{{L, sliced.WitnessSlice()}}, ParameterValues{{L, sliced.AnotherSlice()}});
    std::ostringstream printed;
    printed << with_a_start_and_target.AsSystem();
    auto const text = printed.str();
    BOOST_CHECK(text.find("  f_1 = c.[x, y, z, 1]   (held)\n") != std::string::npos);
    BOOST_CHECK(text.find("  f_2 = (1-t)*c_target.[x, y, z, 1] + gamma*t*c_start.[x, y, z, 1]\n") != std::string::npos);
    BOOST_CHECK(text.find("    gamma = ") != std::string::npos);
}


// ---- projectivized, and as given ----

BOOST_AUTO_TEST_CASE(projectivized_the_homotopy_is_over_the_homogenized_family_with_a_patch)
{
    const bertini::ScopedDefaultPrecision precision_for_this_test(40);
    Sliced sliced;
    auto const L = sliced.family.SliceNamed("L");
    ParameterValues const start{{L, sliced.WitnessSlice()}};
    ParameterValues const target{{L, sliced.FarSlice()}};
    auto const homotopy = MakeParameterHomotopyProjectivized(sliced.family, Gamma::None()).Specialize(start, target);

    BOOST_CHECK(homotopy.IsProjectivized());
    BOOST_CHECK_EQUAL(homotopy.AsSystem().NumVariables(), 4u);
    BOOST_CHECK(homotopy.AsSystem().IsPatched());
    BOOST_CHECK(!sliced.family.IsHomogeneous());         // the family the caller holds is untouched
    BOOST_CHECK(homotopy.Family().NumVariables() == 3u);

    // its natural rows are those of the homogenized members, at each end
    Vec<complex_mp> point(4);
    point << complex_mp("0.62", "0.37"), complex_mp("0.71", "-0.33"), complex_mp("-1.27", "0.58"), complex_mp("0.46", "0.95");
    auto homogenized_start = sliced.family.Specialize(start);
    homogenized_start.Homogenize();
    auto homogenized_target = sliced.family.Specialize(target);
    homogenized_target.Homogenize();
    auto const at_one = homotopy.AsSystem().Eval(point, complex_mp(1));
    auto const at_zero = homotopy.AsSystem().Eval(point, complex_mp(0));
    BOOST_REQUIRE_EQUAL(at_one.size(), 4);               // three natural rows and the patch
    for (Eigen::Index row = 0; row < 3; ++row)
    {
        BOOST_CHECK(abs(at_one(row) - homogenized_start.Eval(point)(row)) < 1e-37);
        BOOST_CHECK(abs(at_zero(row) - homogenized_target.Eval(point)(row)) < 1e-37);
    }
}

BOOST_AUTO_TEST_CASE(a_family_that_cannot_be_projectivized_says_so_and_has_a_homotopy_as_given)
{
    const bertini::ScopedDefaultPrecision precision_for_this_test(40);
    Var x = Variable::Make("x"), y = Variable::Make("y"), a = Variable::Make("a");
    System not_polynomial;
    not_polynomial.AddVariableGroup(VariableGroup{x, y});
    not_polynomial.AddParameter(a);
    not_polynomial.AddFunction(exp(x) + a*y);
    not_polynomial.AddFunction(x*y - a);

    BOOST_CHECK_EXCEPTION(MakeParameterHomotopyProjectivized(not_polynomial, Gamma::None()), bertini::UnsuitableSystem,
                          [](bertini::UnsuitableSystem const& e){ return MessageNames(e, "cannot be projectivized")
                                                                     && MessageNames(e, "MakeParameterHomotopyAsGiven"); });
    auto const as_given = MakeParameterHomotopyAsGiven(not_polynomial, Gamma::None());
    BOOST_CHECK(!as_given.IsProjectivized());
    BOOST_CHECK_EQUAL(as_given.AsSystem().NumVariables(), 2u);
}

BOOST_AUTO_TEST_SUITE_END()

} // namespace parameter_homotopy_test_tests
