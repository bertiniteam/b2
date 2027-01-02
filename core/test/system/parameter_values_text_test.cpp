//This file is part of Bertini 2.
//
//parameter_values_text_test.cpp is free software: you can redistribute it and/or modify
//it under the terms of the GNU General Public License as published by
//the Free Software Foundation, either version 3 of the License, or
//(at your option) any later version.
//
//parameter_values_text_test.cpp is distributed in the hope that it will be useful,
//but WITHOUT ANY WARRANTY; without even the implied warranty of
//MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
//GNU General Public License for more details.
//
//You should have received a copy of the GNU General Public License
//along with parameter_values_text_test.cpp.  If not, see <http://www.gnu.org/licenses/>.
//
// Copyright(C) Bertini2 Development Team
//
// See <http://www.gnu.org/licenses/> for a copy of the license,
// as well as COPYING.  Bertini2 is provided with permitted
// additional terms in the b2/licenses/ directory.

/**
\file parameter_values_text_test.cpp

\brief The canonical text of parameter values (`b2valenc/1`): the same exactly when
HaveTheSameValues says the values are, read back to values that are the same, and pinned by a
golden fixture.
*/

#include <boost/test/unit_test.hpp>

#include "bertini2/system/system.hpp"
#include "bertini2/system/slice.hpp"
#include "bertini2/system/parameter_values.hpp"

#include <filesystem>
#include <fstream>
#include <map>
#include <string>
#include <utility>
#include <vector>


namespace parameter_values_text_test_tests {

using bertini::System;
using bertini::Slice;
using bertini::ParameterValues;
using bertini::ExactNumber;
using bertini::SliceValuedParameter;
using bertini::mpq_rational;
using bertini::mpz_int;
using bertini::node::Variable;
using bertini::VariableGroup;
using bertini::complex_mp;
using bertini::Mat;
using Var = std::shared_ptr<bertini::node::Variable>;


/// A family with three parameter symbols, a named slice of two linear forms and a slice of one
/// form with no name.
struct Family
{
    Var x = Variable::Make("x");
    Var y = Variable::Make("y");
    Var z = Variable::Make("z");
    Var a = Variable::Make("a");
    Var b = Variable::Make("b");
    Var c = Variable::Make("c");
    VariableGroup variables{x, y, z};
    System system;

    Family()
    {
        system.AddVariableGroup(variables);
        system.AddParameters(VariableGroup{a, b, c});
        system.AddFunction(a*pow(x,2) + b*y*z - c);
        system.AddSlice(SliceOfTwo("0.31", "-0.74"), "L");
        system.AddSlice(SliceOfOne("0.27"));
    }

    SliceValuedParameter L() const { return system.SliceNamed("L"); }
    SliceValuedParameter Unnamed() const { return system.Slices()[1]; }

    /// A slice of two linear forms whose first coefficient is the number given.
    Slice SliceOfTwo(std::string const& real, std::string const& imaginary) const
    {
        Mat<complex_mp> m(2, 4);
        m << complex_mp(real, imaginary), complex_mp("1.22", "0.18"), complex_mp("-0.67", "0.49"), complex_mp("0.53", "0.88"),
             complex_mp("-1.05", "0.27"), complex_mp("0.39", "-1.16"), complex_mp("0.81", "0.62"), complex_mp("-0.44", "-0.35");
        return Slice::FromCoefficients(variables, m);
    }

    /// A slice of one linear form whose first coefficient has the real part given.
    Slice SliceOfOne(std::string const& real) const
    {
        Mat<complex_mp> m(1, 4);
        m << complex_mp(real, "1.41"), complex_mp("0.76", "0.33"), complex_mp("1.19", "0.57"), complex_mp("0.94", "-0.46");
        return Slice::FromCoefficients(variables, m);
    }

    /// Values for every parameter, given in one order.
    ParameterValues InOneOrder() const
    {
        ParameterValues values;
        values.Set(a, ExactNumber(mpq_rational(3, 7), mpq_rational(-2, 5)))
              .Set(L(), SliceOfTwo("0.31", "-0.74"))
              .Set(b, ExactNumber(complex_mp("0.37", "-1.21")))
              .Set(Unnamed(), SliceOfOne("0.27"))
              .Set(c, ExactNumber(5));
        return values;
    }

    /// The same values, given in another order.
    ParameterValues InAnotherOrder() const
    {
        ParameterValues values;
        values.Set(Unnamed(), SliceOfOne("0.27"))
              .Set(c, ExactNumber(5))
              .Set(b, ExactNumber(complex_mp("0.37", "-1.21")))
              .Set(L(), SliceOfTwo("0.31", "-0.74"))
              .Set(a, ExactNumber(mpq_rational(3, 7), mpq_rational(-2, 5)));
        return values;
    }
};


/// Check the property the text is for: two sets of values have one text exactly when
/// HaveTheSameValues says they are the same, and then one digest.
void CheckTheTextAgreesWithHaveTheSameValues(ParameterValues const& u, ParameterValues const& v, bool are_the_same)
{
    BOOST_CHECK_EQUAL(bertini::HaveTheSameValues(u, v), are_the_same);
    BOOST_CHECK_EQUAL(u.CanonicalEncodingText() == v.CanonicalEncodingText(), are_the_same);
    BOOST_CHECK_EQUAL(u.ContentDigest() == v.ContentDigest(), are_the_same);
}


BOOST_AUTO_TEST_SUITE(parameter_values_text)


BOOST_AUTO_TEST_CASE(the_text_does_not_depend_on_the_order_the_values_were_given_in)
{
    const bertini::ScopedDefaultPrecision precision_for_this_test(30);
    Family family;
    auto const one = family.InOneOrder();
    auto const another = family.InAnotherOrder();
    BOOST_CHECK(one.Entries().front().first != another.Entries().front().first);
    CheckTheTextAgreesWithHaveTheSameValues(one, another, true);
    BOOST_CHECK_EQUAL(one.CanonicalEncodingText().rfind("b2valenc/1\n", 0), 0u);
}


BOOST_AUTO_TEST_CASE(a_number_held_in_another_way_with_the_same_value_has_the_same_text)
{
    Family family;
    complex_mp one_as_a_literal, a_half_at_twenty, a_half_at_sixty, a_tenth_at_twenty, a_tenth_at_sixty;
    {
        const bertini::ScopedDefaultPrecision twenty(20);
        one_as_a_literal = complex_mp("1", "0");
        a_half_at_twenty = complex_mp("0.5", "-0.25");
        a_tenth_at_twenty = complex_mp("0.1", "0");
    }
    {
        const bertini::ScopedDefaultPrecision sixty(60);
        a_half_at_sixty = complex_mp("0.5", "-0.25");
        a_tenth_at_sixty = complex_mp("0.1", "0");
    }
    auto with_a = [&family](ExactNumber const& value) { return ParameterValues{{family.a, value}}; };

    // an integer, the rational and the literal of its value
    CheckTheTextAgreesWithHaveTheSameValues(with_a(ExactNumber(1)), with_a(ExactNumber(mpq_rational(1), mpq_rational(0))), true);
    CheckTheTextAgreesWithHaveTheSameValues(with_a(ExactNumber(1)), with_a(ExactNumber(one_as_a_literal)), true);
    // a binary fraction at two precisions, and the rational of its value
    CheckTheTextAgreesWithHaveTheSameValues(with_a(ExactNumber(a_half_at_twenty)), with_a(ExactNumber(a_half_at_sixty)), true);
    CheckTheTextAgreesWithHaveTheSameValues(with_a(ExactNumber(a_half_at_sixty)),
                                            with_a(ExactNumber(mpq_rational(1, 2), mpq_rational(-1, 4))), true);
    // one tenth is no binary fraction: at two precisions it is two numbers, and neither is the rational
    CheckTheTextAgreesWithHaveTheSameValues(with_a(ExactNumber(a_tenth_at_twenty)), with_a(ExactNumber(a_tenth_at_sixty)), false);
    CheckTheTextAgreesWithHaveTheSameValues(with_a(ExactNumber(a_tenth_at_sixty)), with_a(ExactNumber(mpq_rational(1, 10))), false);
    // pi is pi, and not e
    CheckTheTextAgreesWithHaveTheSameValues(with_a(ExactNumber::Pi()), with_a(ExactNumber::Pi()), true);
    CheckTheTextAgreesWithHaveTheSameValues(with_a(ExactNumber::Pi()), with_a(ExactNumber::E()), false);
    // another value, another parameter, and one value more
    CheckTheTextAgreesWithHaveTheSameValues(with_a(ExactNumber(1)), with_a(ExactNumber(2)), false);
    CheckTheTextAgreesWithHaveTheSameValues(with_a(ExactNumber(1)), ParameterValues{{family.b, ExactNumber(1)}}, false);
    CheckTheTextAgreesWithHaveTheSameValues(with_a(ExactNumber(1)),
                                            ParameterValues{{family.a, ExactNumber(1)}, {family.b, ExactNumber(1)}}, false);
}


BOOST_AUTO_TEST_CASE(a_slice_is_the_same_when_its_coefficients_have_the_same_values)
{
    Family family;
    Slice at_twenty, at_sixty;
    {
        const bertini::ScopedDefaultPrecision twenty(20);
        at_twenty = family.SliceOfTwo("0.5", "-0.75");
    }
    {
        const bertini::ScopedDefaultPrecision sixty(60);
        at_sixty = family.SliceOfTwo("0.5", "-0.75");
    }
    // the first coefficient is a binary fraction, the others are not: rounded to twenty and to
    // sixty digits they are other numbers
    Slice twenty_with_sixty_in_the_rest = at_sixty;
    {
        Mat<complex_mp> m = at_sixty.Coefficients();
        m(0, 0) = at_twenty.Coefficients()(0, 0);
        twenty_with_sixty_in_the_rest = Slice::FromCoefficients(family.variables, m);
    }
    auto with_L = [&family](Slice const& slice) { return ParameterValues{{family.L(), slice}}; };

    CheckTheTextAgreesWithHaveTheSameValues(with_L(at_sixty), with_L(twenty_with_sixty_in_the_rest), true);
    CheckTheTextAgreesWithHaveTheSameValues(with_L(at_twenty), with_L(at_sixty), false);
    CheckTheTextAgreesWithHaveTheSameValues(with_L(at_sixty), with_L(family.SliceOfTwo("0.5", "-0.5")), false);

    // the same slice for another parameter, or for some rows of the same one
    CheckTheTextAgreesWithHaveTheSameValues(with_L(family.SliceOfOne("0.27")),
                                            ParameterValues{{family.Unnamed(), family.SliceOfOne("0.27")}}, false);
    CheckTheTextAgreesWithHaveTheSameValues(ParameterValues{{family.L().Rows({1}), family.SliceOfOne("0.27")}},
                                            ParameterValues{{family.L().Rows({0}), family.SliceOfOne("0.27")}}, false);
    CheckTheTextAgreesWithHaveTheSameValues(ParameterValues{{family.L().Rows({1}), family.SliceOfOne("0.27")}},
                                            ParameterValues{{family.L().Rows({1}), family.SliceOfOne("0.27")}}, true);

    // a homogeneous slice is another slice than the affine one with the same coefficients
    Slice const homogeneous = Slice::FromCoefficients(family.variables, at_sixty.Coefficients(), true);
    CheckTheTextAgreesWithHaveTheSameValues(with_L(at_sixty), with_L(homogeneous), false);
}


BOOST_AUTO_TEST_CASE(values_read_back_are_the_same_values)
{
    for (unsigned digits : {16u, 50u, 100u})
    {
        const bertini::ScopedDefaultPrecision precision_for_this_case(digits);
        Family family;
        for (auto const& values : {family.InOneOrder(), family.InAnotherOrder()})
        {
            auto const text = values.CanonicalEncodingText();
            auto const read_back = ParameterValues::FromCanonicalEncoding(text, family.system);
            BOOST_CHECK(bertini::HaveTheSameValues(read_back, values));
            BOOST_CHECK_EQUAL(read_back.CanonicalEncodingText(), text);
            BOOST_CHECK(read_back.Value(family.a).kind == ExactNumber::Kind::Rational);
            BOOST_CHECK(read_back.Value(family.c).kind == ExactNumber::Kind::Integer);
            // the parameters read back are the family's own
            BOOST_CHECK(read_back.HasValue(family.b));
            BOOST_CHECK(read_back.HasValue(family.L()));
            BOOST_CHECK(read_back.HasValue(family.Unnamed()));
        }

        // values that name some rows of a slice, as a target does
        ParameterValues target;
        target.Set(family.L().Rows({1}), family.SliceOfOne("0.61")).Set(family.b, ExactNumber(mpq_rational(-9, 4)));
        auto const read_back = ParameterValues::FromCanonicalEncoding(target.CanonicalEncodingText(), family.system);
        BOOST_CHECK(bertini::HaveTheSameValues(read_back, target));
    }
}


BOOST_AUTO_TEST_CASE(a_text_that_names_what_the_family_does_not_have_is_refused)
{
    Family family;
    System other;
    auto const w = Variable::Make("w");
    other.AddVariableGroup(VariableGroup{w});
    other.AddParameter(family.a);
    other.AddFunction(family.a * w - 1);
    BOOST_CHECK_THROW(ParameterValues::FromCanonicalEncoding(family.InOneOrder().CanonicalEncodingText(), other),
                      bertini::InvalidArgument);
    BOOST_CHECK_THROW(ParameterValues::FromCanonicalEncoding("b2valenc/9\nsymbols 0\nslices 0\n", family.system),
                      bertini::ParseError);
}


// ---- the golden fixture: the text and its digest cannot change unnoticed ----

BOOST_AUTO_TEST_CASE(golden_text_and_digests_match_the_committed_fixture)
{
    Family family;
    Mat<complex_mp> halves(1, 4);
    halves << complex_mp("0.5", "0"), complex_mp("-0.25", "1"), complex_mp("0", "0"), complex_mp("2", "-0.125");

    std::map<std::string, ParameterValues> recipes;
    recipes.emplace("integers_and_rationals",
                    ParameterValues{{family.a, ExactNumber(2)}, {family.b, ExactNumber(mpq_rational(-1, 3), mpq_rational(5, 7))}});
    recipes.emplace("pi_and_e", ParameterValues{{family.c, ExactNumber::Pi()}, {family.a, ExactNumber::E()}});
    recipes.emplace("binary_fractions_in_an_unnamed_slice", ParameterValues{{family.Unnamed(), Slice::FromCoefficients(family.variables, halves)}});
    {
        const bertini::ScopedDefaultPrecision forty(40);
        ParameterValues at_forty;
        at_forty.Set(family.b, ExactNumber(complex_mp("0.37", "-1.21")))
                .Set(family.L(), family.SliceOfTwo("0.31", "-0.74"))
                .Set(family.L().Rows({0}), family.SliceOfOne("0.27"));
        recipes.emplace("literals_and_slices_at_forty_digits", at_forty);
    }

    // one text in full, so a reader sees what the text is
    BOOST_CHECK_EQUAL(recipes.at("integers_and_rationals").CanonicalEncodingText(),
                      "b2valenc/1\n"
                      "symbols 2\n"
                      "1:a int 2\n"
                      "1:b rat -1/3 5/7\n"
                      "slices 0\n");

    auto const fixture_path =
        std::filesystem::path(__FILE__).parent_path() / ".." / "data" / "parameter_values_digest_fixture.txt";
    std::map<std::string, std::string> expected;
    {
        std::ifstream fixture(fixture_path);
        BOOST_REQUIRE_MESSAGE(fixture.good(), "golden fixture missing: " << fixture_path);
        std::string name, hex;
        while (fixture >> name >> hex)
            expected[name] = hex;
    }
    for (auto const& recipe : recipes)
    {
        auto const actual = recipe.second.ContentDigest().Hex();
        auto const found = expected.find(recipe.first);
        if (found == expected.end())
        {
            BOOST_ERROR("fixture is missing recipe '" << recipe.first << "'; its current digest is " << actual);
            continue;
        }
        BOOST_CHECK_MESSAGE(found->second == actual,
            "the canonical text of parameter values changed for '" << recipe.first << "': fixture "
            << found->second << ", now " << actual
            << " -- if intentional, bump b2valenc/<n> and the fixture in the same commit");
    }
}


BOOST_AUTO_TEST_SUITE_END()


// What a value computes depends on its value alone, not on the form that holds it: the canonical
// text writes a literal as its exact rational, and a value read back from that text must give the
// doubles and the multiprecision numbers the value gave.
BOOST_AUTO_TEST_SUITE(what_a_value_computes)

/// Values of every kind, with rationals and integers a double does not hold and literals at forty digits.
std::vector<ExactNumber> ValuesOfEveryKind()
{
    bertini::ScopedThreadPrecision const at_forty(40);
    return {
        ExactNumber(mpq_rational(1, 3), mpq_rational(-2, 7)),
        ExactNumber(mpq_rational(mpz_int("9007199254740993"), mpz_int(5))),
        ExactNumber(mpz_int("9007199254740993")),            // 2^53 + 1: no double holds it
        ExactNumber(mpz_int("123456789012345678901234567")),
        ExactNumber(7),
        ExactNumber(complex_mp("0.1234567890123456789012345678901234567891", "-2.718281828459045235360287471352662497757")),
        ExactNumber(complex_mp("1.0000000000000001110223024625156540423632", "0"))   // just above a tie in double
    };
}

/// The value as the canonical text of parameter values reads it back.
ExactNumber ReadBack(ExactNumber const& value)
{
    auto const a = Variable::Make("a");
    System family;
    family.AddVariableGroup(VariableGroup{Variable::Make("x")});
    family.AddParameter(a);
    family.AddFunction(a);
    ParameterValues values;
    values.Set(a, value);
    return ParameterValues::FromCanonicalEncoding(values.CanonicalEncodingText(), family).Value(a);
}

BOOST_AUTO_TEST_CASE(a_value_and_the_one_its_canonical_text_reads_back_compute_the_same)
{
    for (auto const& value : ValuesOfEveryKind())
    {
        auto const read_back = ReadBack(value);
        BOOST_TEST_CONTEXT(value.CanonicalText() << " read back as " << read_back.CanonicalText())
        {
            BOOST_CHECK(value.Produce<bertini::complex_dbl>() == read_back.Produce<bertini::complex_dbl>());
            BOOST_CHECK(value.ProduceReal<double>() == read_back.ProduceReal<double>());
            for (unsigned const digits : {16u, 30u, 50u, 100u})
            {
                bertini::ScopedThreadPrecision const at(digits);
                BOOST_CHECK(value.Produce<complex_mp>() == read_back.Produce<complex_mp>());
                BOOST_CHECK(value.ProduceReal<bertini::real_mp>() == read_back.ProduceReal<bertini::real_mp>());
            }
        }
    }
}

// The double of an exact rational or integer is the one nearest it, as a literal's is: GMP's own
// conversions truncate, and 2^53 + 1 and 1/3 are where truncating and rounding differ.
BOOST_AUTO_TEST_CASE(a_rational_and_an_integer_give_the_double_nearest_them)
{
    BOOST_CHECK_EQUAL(ExactNumber(mpz_int("9007199254740993")).ProduceReal<double>(), 9007199254740992.0);
    BOOST_CHECK_EQUAL(ExactNumber(mpz_int("9007199254740995")).ProduceReal<double>(), 9007199254740996.0);
    BOOST_CHECK_EQUAL(ExactNumber(mpq_rational(1, 3)).ProduceReal<double>(), 1.0 / 3.0);
    BOOST_CHECK_EQUAL(ExactNumber(mpq_rational(2, 3)).ProduceReal<double>(), 2.0 / 3.0);
    BOOST_CHECK_EQUAL(ExactNumber(mpq_rational(-2, 3)).ProduceReal<double>(), -2.0 / 3.0);
    BOOST_CHECK(ExactNumber(mpq_rational(1, 3), mpq_rational(-2, 3)).Produce<bertini::complex_dbl>()
                == bertini::complex_dbl(1.0 / 3.0, -2.0 / 3.0));
}

BOOST_AUTO_TEST_SUITE_END()

} // namespace parameter_values_text_test_tests
