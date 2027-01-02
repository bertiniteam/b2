//This file is part of Bertini 2.
//
//slice_parameters_test.cpp is free software: you can redistribute it and/or modify
//it under the terms of the GNU General Public License as published by
//the Free Software Foundation, either version 3 of the License, or
//(at your option) any later version.
//
//slice_parameters_test.cpp is distributed in the hope that it will be useful,
//but WITHOUT ANY WARRANTY; without even the implied warranty of
//MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
//GNU General Public License for more details.
//
//You should have received a copy of the GNU General Public License
//along with slice_parameters_test.cpp.  If not, see <http://www.gnu.org/licenses/>.
//
// Copyright(C) Bertini2 Development Team
//
// See <http://www.gnu.org/licenses/> for a copy of the license,
// as well as COPYING.  Bertini2 is provided with permitted
// additional terms in the b2/licenses/ directory.

/**
\file slice_parameters_test.cpp

\brief A block may have a name, and a slice may be a parameter of a System (ADR-0113).
*/

#include <boost/test/unit_test.hpp>

#include "bertini2/system/system.hpp"
#include "bertini2/system/slice.hpp"
#include "bertini2/system/slice_valued_parameter.hpp"
#include "bertini2/function_tree/canonical_encoding.hpp"

#include <sstream>
#include <boost/archive/text_oarchive.hpp>
#include <boost/archive/text_iarchive.hpp>


namespace slice_parameters_test_tests {

using bertini::System;
using bertini::Slice;
using bertini::SliceValuedParameter;
using bertini::ParameterValues;
using bertini::ExactNumber;
using bertini::node::Variable;
using bertini::VariableGroup;
using bertini::complex_dbl;
using bertini::complex_mp;
using bertini::real_mp;
using bertini::Vec;
using bertini::Mat;
using Var = std::shared_ptr<bertini::node::Variable>;
using Nd = std::shared_ptr<bertini::node::Node>;

// every block class says its kind at compile time
static_assert(bertini::blocks::LinearFormsBlock::kind == "linear-forms");
static_assert(bertini::blocks::PolynomialBlock::kind == "polynomial");
static_assert(bertini::blocks::ProductsOfLinearsBlock::kind == "products-of-linears");
static_assert(bertini::blocks::BlendBlock<System>::kind == "blend");
static_assert(bertini::blocks::RandomizationBlock<System>::kind == "randomization");


/// One linear form in three variables, with no coefficient a special number.
Slice WitnessSlice(VariableGroup const& variables)
{
    Mat<complex_mp> c(1, 4);
    c << complex_mp("0.83", "0.21"), complex_mp("-1.37", "0.64"), complex_mp("0.45", "-0.92"), complex_mp("-0.58", "1.13");
    return Slice::FromCoefficients(variables, c);
}

/// Another linear form in the same variables.
Slice AnotherSlice(VariableGroup const& variables)
{
    Mat<complex_mp> c(1, 4);
    c << complex_mp("-0.29", "1.41"), complex_mp("0.76", "0.33"), complex_mp("1.19", "0.57"), complex_mp("0.94", "-0.46");
    return Slice::FromCoefficients(variables, c);
}

/// Two linear forms in the same variables.
Slice TwoForms(VariableGroup const& variables)
{
    Mat<complex_mp> c(2, 4);
    c << complex_mp("0.31", "-0.74"), complex_mp("1.22", "0.18"), complex_mp("-0.67", "0.49"), complex_mp("0.53", "0.88"),
         complex_mp("-1.05", "0.27"), complex_mp("0.39", "-1.16"), complex_mp("0.81", "0.62"), complex_mp("-0.44", "-0.35");
    return Slice::FromCoefficients(variables, c);
}

/// A surface in three variables with a slice named L.
struct Sliced
{
    Var x = Variable::Make("x");
    Var y = Variable::Make("y");
    Var z = Variable::Make("z");
    VariableGroup variables{x, y, z};
    Slice witness_slice = WitnessSlice(variables);
    System system;

    Sliced()
    {
        AddTheSurface(system);
        system.AddSlice(witness_slice, "L");
    }

    /// The variables and the one function, without any slice.
    void AddTheSurface(System& s) const
    {
        s.AddVariableGroup(variables);
        s.AddFunction(pow(x,2) + y*z - 2*x + 3);
    }

    /// The surface with a slice that has no name.
    System BuiltWith(Slice const& slice) const
    {
        System built;
        AddTheSurface(built);
        built.AddSlice(slice);
        return built;
    }

    /// The surface with the same linear forms added as equations of the problem: not a slice.
    System WithLinearForms(Slice const& forms) const
    {
        System built;
        AddTheSurface(built);
        built.AddBlock(forms.AsLinearFormsBlock());
        return built;
    }
};

template<typename T>
Vec<T> APoint();

template<>
Vec<complex_dbl> APoint<complex_dbl>()
{
    Vec<complex_dbl> p(3);
    p << complex_dbl(0.71, -0.33), complex_dbl(-1.27, 0.58), complex_dbl(0.46, 0.95);
    return p;
}

template<>
Vec<complex_mp> APoint<complex_mp>()
{
    Vec<complex_mp> p(3);
    p << complex_mp("0.71", "-0.33"), complex_mp("-1.27", "0.58"), complex_mp("0.46", "0.95");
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


BOOST_AUTO_TEST_SUITE(system_slice_parameters)

// ---- names ----

BOOST_AUTO_TEST_CASE(a_slice_is_added_with_no_name_unless_given_one)
{
    const bertini::ScopedDefaultPrecision precision_for_this_test(30);
    Sliced sliced;
    System system;
    sliced.AddTheSurface(system);
    system.AddSlice(sliced.witness_slice);
    system.AddSlice(AnotherSlice(sliced.variables));          // a second one with no name: nothing to clash
    system.AddSlice(TwoForms(sliced.variables), "pencil");

    BOOST_CHECK(system.HasBlockNamed("pencil"));
    BOOST_CHECK(!system.HasBlockNamed("slice"));
    BOOST_CHECK(!system.HasBlockNamed(""));
    BOOST_CHECK_EQUAL(system.NumNaturalFunctions(), 5u);
    BOOST_CHECK_EQUAL(system.NumSlices(), 3u);
}

BOOST_AUTO_TEST_CASE(two_blocks_cannot_be_given_one_name)
{
    const bertini::ScopedDefaultPrecision precision_for_this_test(30);
    Sliced sliced;
    BOOST_CHECK_EXCEPTION(sliced.system.AddSlice(AnotherSlice(sliced.variables), "L"), bertini::InvalidArgument,
                          [](bertini::InvalidArgument const& e){ return MessageNames(e, "already has a block named 'L'"); });
    BOOST_CHECK_EQUAL(sliced.system.NumNaturalFunctions(), 2u);   // the refused slice was not added
}

BOOST_AUTO_TEST_CASE(a_block_and_a_variable_cannot_have_one_name)
{
    const bertini::ScopedDefaultPrecision precision_for_this_test(30);
    Sliced sliced;
    BOOST_CHECK_EXCEPTION(sliced.system.AddSlice(AnotherSlice(sliced.variables), "y"), bertini::InvalidArgument,
                          [](bertini::InvalidArgument const& e){ return MessageNames(e, "'y' is the name of a variable"); });
    BOOST_CHECK_EXCEPTION(sliced.system.AddParameter(Variable::Make("L")), bertini::InvalidArgument,
                          [](bertini::InvalidArgument const& e){ return MessageNames(e, "has a block named 'L'"); });
}

BOOST_AUTO_TEST_CASE(the_polynomial_block_has_no_name)
{
    System system;
    BOOST_CHECK_THROW(system.AddBlock(bertini::blocks::PolynomialBlock{}, "functions"), bertini::InvalidArgument);
    BOOST_CHECK_NO_THROW(system.AddBlock(bertini::blocks::PolynomialBlock{}, ""));
}

BOOST_AUTO_TEST_CASE(a_printed_system_says_a_blocks_name_and_that_it_is_a_slice)
{
    const bertini::ScopedDefaultPrecision precision_for_this_test(30);
    Sliced sliced;
    sliced.system.AddSlice(TwoForms(sliced.variables));
    sliced.system.AddBlock(AnotherSlice(sliced.variables).AsLinearFormsBlock(), "equations");
    std::ostringstream printed;
    printed << sliced.system;
    auto const text = printed.str();
    BOOST_CHECK(text.find("  L, a slice:\n") != std::string::npos);
    BOOST_CHECK(text.find("  a slice:\n") != std::string::npos);
    BOOST_CHECK(text.find("  equations, a linear-forms block:\n") != std::string::npos);

    // linear forms with no name, added as equations, print as they always did
    std::ostringstream plain;
    plain << sliced.WithLinearForms(sliced.witness_slice);
    BOOST_CHECK(plain.str().find("block") == std::string::npos);
    BOOST_CHECK(plain.str().find("slice") == std::string::npos);
}

BOOST_AUTO_TEST_CASE(systems_with_unnamed_slices_combine_and_a_name_they_share_is_refused)
{
    const bertini::ScopedDefaultPrecision precision_for_this_test(30);
    Sliced sliced;
    System first, second;
    sliced.AddTheSurface(first);
    first.AddSlice(sliced.witness_slice);
    second.AddVariableGroup(sliced.variables);
    second.AddSlice(AnotherSlice(sliced.variables));

    auto const both = Concatenate(first, second);
    BOOST_CHECK_EQUAL(both.NumNaturalFunctions(), 3u);

    System named_first, named_second;
    named_first.AddVariableGroup(sliced.variables);
    named_first.AddSlice(sliced.witness_slice, "L");
    named_second.AddVariableGroup(sliced.variables);
    named_second.AddSlice(AnotherSlice(sliced.variables), "L");
    BOOST_CHECK_EXCEPTION(Concatenate(named_first, named_second), bertini::InvalidArgument,
                          [](bertini::InvalidArgument const& e){ return MessageNames(e, "already has a block named 'L'"); });
}


// ---- every slice of a system is a parameter of it ----

BOOST_AUTO_TEST_CASE(a_system_hands_out_its_slices)
{
    const bertini::ScopedDefaultPrecision precision_for_this_test(30);
    Sliced sliced;
    BOOST_CHECK_EQUAL(sliced.system.NumSlices(), 1u);
    BOOST_CHECK(sliced.system.HasEveryParameterValue());          // the slice it was added with is its value

    auto const L = sliced.system.SliceNamed("L");
    BOOST_CHECK_EQUAL(L.Name(), "L");
    BOOST_CHECK_EQUAL(L.Dimension(), 1u);
    BOOST_CHECK(L.Variables() == sliced.variables);
    BOOST_CHECK(L == sliced.system.Slices()[0]);
    BOOST_CHECK_THROW(sliced.system.SliceNamed("M"), bertini::InvalidArgument);

    std::ostringstream printed;
    printed << L;
    BOOST_CHECK_EQUAL(printed.str(), "<slice-valued parameter L: 1 linear form in x, y, z>");

    auto const value = sliced.system.SliceValue(L);
    BOOST_CHECK_EQUAL(LargestDifference(value.Coefficients(), sliced.witness_slice.Coefficients()), 0.);
}

BOOST_AUTO_TEST_CASE(a_slice_needs_no_name_and_is_then_its_place_among_the_slices)
{
    const bertini::ScopedDefaultPrecision precision_for_this_test(30);
    Sliced sliced;
    System system;
    sliced.AddTheSurface(system);
    system.AddBlock(sliced.witness_slice.AsLinearFormsBlock());    // equations, not a slice: takes no place
    system.AddSlice(AnotherSlice(sliced.variables));
    system.AddSlice(TwoForms(sliced.variables));

    auto const parameters = system.Slices();
    BOOST_REQUIRE_EQUAL(parameters.size(), 2u);
    BOOST_CHECK(!parameters[0].HasName());
    BOOST_CHECK_EQUAL(parameters[0].Place(), 0u);
    BOOST_CHECK_EQUAL(parameters[1].Place(), 1u);
    BOOST_CHECK_EQUAL(parameters[1].Dimension(), 2u);
    BOOST_CHECK(parameters[0] != parameters[1]);

    auto const moved = system.Specialize(ParameterValues{{parameters[0], sliced.witness_slice}});
    BOOST_CHECK_EQUAL(LargestDifference(moved.SliceValue(parameters[0]).Coefficients(),
                                        sliced.witness_slice.Coefficients()), 0.);
    BOOST_CHECK_EQUAL(LargestDifference(moved.SliceValue(parameters[1]).Coefficients(),
                                        TwoForms(sliced.variables).Coefficients()), 0.);
}

BOOST_AUTO_TEST_CASE(a_member_evaluates_as_the_system_built_with_that_slice)
{
    const bertini::ScopedDefaultPrecision precision_for_this_test(30);
    Sliced sliced;
    auto const L = sliced.system.SliceNamed("L");
    auto const another = AnotherSlice(sliced.variables);
    auto const member = sliced.system.Specialize(ParameterValues{{L, another}});
    auto const built = sliced.BuiltWith(another);

    auto const point = APoint<complex_dbl>();
    BOOST_CHECK_EQUAL(LargestDifference(member.Eval(point), built.Eval(point)), 0.);
    BOOST_CHECK_EQUAL(LargestDifference(member.Jacobian(point), built.Jacobian(point)), 0.);

    auto const point_mp = APoint<complex_mp>();
    BOOST_CHECK_EQUAL(LargestDifference(member.Eval(point_mp), built.Eval(point_mp)), 0.);
    BOOST_CHECK_EQUAL(LargestDifference(member.Jacobian(point_mp), built.Jacobian(point_mp)), 0.);

    // the family it came from still has the slice it was added with
    BOOST_CHECK_EQUAL(LargestDifference(sliced.system.Eval(point), sliced.BuiltWith(sliced.witness_slice).Eval(point)), 0.);
}

BOOST_AUTO_TEST_CASE(a_slice_given_in_place_changes_the_next_evaluation_at_the_same_point)
{
    const bertini::ScopedDefaultPrecision precision_for_this_test(30);
    Sliced sliced;
    auto const L = sliced.system.SliceNamed("L");
    auto const another = AnotherSlice(sliced.variables);
    auto const point = APoint<complex_mp>();

    auto const before = sliced.system.Eval(point);
    sliced.system.SetParameterValues(ParameterValues{{L, another}});
    auto const after = sliced.system.Eval(point);
    BOOST_CHECK(LargestDifference(before, after) > 0.1);
    BOOST_CHECK_EQUAL(LargestDifference(after, sliced.BuiltWith(another).Eval(point)), 0.);
}

BOOST_AUTO_TEST_CASE(a_slice_given_at_a_higher_precision_is_evaluated_with_all_its_digits)
{
    const bertini::ScopedDefaultPrecision precision_for_this_test(30);
    Sliced sliced;
    auto const L = sliced.system.SliceNamed("L");
    auto const point_low = APoint<complex_mp>();
    sliced.system.Eval(point_low);                       // the block now works at 30 digits

    const bertini::ScopedDefaultPrecision higher(70);
    Mat<complex_mp> c(1, 4);
    c << complex_mp(1)/complex_mp(3), complex_mp(2)/complex_mp(7), complex_mp(-5)/complex_mp(11), complex_mp(4)/complex_mp(13);
    auto const fine = Slice::FromCoefficients(sliced.variables, c);
    sliced.system.SetParameterValues(ParameterValues{{L, fine}});

    auto const point = APoint<complex_mp>();             // at 70 digits
    auto const value = sliced.system.Eval(point)(1);
    complex_mp const expected = c(0,0)*point(0) + c(0,1)*point(1) + c(0,2)*point(2) + c(0,3);
    BOOST_CHECK(abs(value - expected) < real_mp("1e-67"));
}

BOOST_AUTO_TEST_CASE(a_member_of_a_homogenized_system_evaluates_as_the_one_built_with_that_slice)
{
    const bertini::ScopedDefaultPrecision precision_for_this_test(30);
    Sliced sliced;
    sliced.system.Homogenize();
    auto const L = sliced.system.SliceNamed("L");
    BOOST_CHECK(L.Variables() == sliced.variables);       // the user's variables, not the homogenizing one

    auto const another = AnotherSlice(sliced.variables);
    auto const member = sliced.system.Specialize(ParameterValues{{L, another}});
    auto built = sliced.BuiltWith(another);
    built.Homogenize();

    Vec<complex_mp> point(4);
    point << complex_mp("0.62", "0.37"), complex_mp("0.71", "-0.33"), complex_mp("-1.27", "0.58"), complex_mp("0.46", "0.95");
    BOOST_CHECK_EQUAL(LargestDifference(member.Eval(point), built.Eval(point)), 0.);
    BOOST_CHECK_EQUAL(LargestDifference(member.Jacobian(point), built.Jacobian(point)), 0.);

    // and the slice comes back as it was given, over the user's variables
    BOOST_CHECK_EQUAL(LargestDifference(member.SliceValue(L).Coefficients(), another.Coefficients()), 0.);
}

BOOST_AUTO_TEST_CASE(a_member_evaluates_over_intervals)
{
    const bertini::ScopedDefaultPrecision precision_for_this_test(40);
    Sliced sliced;
    auto const L = sliced.system.SliceNamed("L");
    auto const member = sliced.system.Specialize(ParameterValues{{L, AnotherSlice(sliced.variables)}});
    auto const point = APoint<complex_mp>();
    auto const at_the_point = member.Eval(point);

    Vec<bertini::complex_iv_mp> box(3);
    box << bertini::complex_iv_mp(point(0)), bertini::complex_iv_mp(point(1)), bertini::complex_iv_mp(point(2));
    auto const first = sliced.system.Eval(box);            // makes the family's interval copy
    auto const over_the_box = member.Eval(box);
    for (Eigen::Index ii = 0; ii < 2; ++ii)
        BOOST_CHECK(contains(over_the_box(ii), at_the_point(ii)));
    BOOST_CHECK(!contains(first(1), at_the_point(1)));     // the family's slice is another one
}


// ---- what is refused ----

BOOST_AUTO_TEST_CASE(a_slice_of_another_shape_or_of_other_variables_is_refused)
{
    const bertini::ScopedDefaultPrecision precision_for_this_test(30);
    Sliced sliced;
    auto const L = sliced.system.SliceNamed("L");

    BOOST_CHECK_EXCEPTION(sliced.system.Specialize(ParameterValues{{L, TwoForms(sliced.variables)}}), bertini::InvalidArgument,
                          [](bertini::InvalidArgument const& e){ return MessageNames(e, "takes a slice of 1 linear forms, and was given one of 2"); });

    VariableGroup const others{Variable::Make("u"), Variable::Make("v"), Variable::Make("w")};
    BOOST_CHECK_EXCEPTION(sliced.system.Specialize(ParameterValues{{L, WitnessSlice(others)}}), bertini::InvalidArgument,
                          [](bertini::InvalidArgument const& e){ return MessageNames(e, "given a slice of other variables"); });
}

BOOST_AUTO_TEST_CASE(linear_forms_added_as_equations_are_not_a_slice_and_take_no_value)
{
    const bertini::ScopedDefaultPrecision precision_for_this_test(30);
    Sliced sliced;
    System plain = sliced.WithLinearForms(sliced.witness_slice);
    BOOST_CHECK_EQUAL(plain.NumSlices(), 0u);
    BOOST_CHECK_EQUAL(plain.LinearFormsAsSlices().size(), 1u);     // their coefficients can still be read
    auto const L = sliced.system.SliceNamed("L");
    BOOST_CHECK_EXCEPTION(plain.Specialize(ParameterValues{{L, AnotherSlice(sliced.variables)}}), bertini::InvalidArgument,
                          [](bertini::InvalidArgument const& e){ return MessageNames(e, "the slice 'L' is not a slice of this system"); });
}

BOOST_AUTO_TEST_CASE(a_sealed_system_refuses_a_new_slice_and_a_copy_of_it_takes_one)
{
    const bertini::ScopedDefaultPrecision precision_for_this_test(30);
    Sliced sliced;
    auto const L = sliced.system.SliceNamed("L");
    sliced.system.Seal();
    ParameterValues const values{{L, AnotherSlice(sliced.variables)}};
    BOOST_CHECK_THROW(sliced.system.SetParameterValues(values), bertini::InvalidOperation);
    BOOST_CHECK_NO_THROW(sliced.system.Specialize(values));
}


// ---- identity ----

BOOST_AUTO_TEST_CASE(two_members_are_different_systems_of_one_family)
{
    const bertini::ScopedDefaultPrecision precision_for_this_test(30);
    Sliced sliced;
    auto const L = sliced.system.SliceNamed("L");
    auto const member = sliced.system.Specialize(ParameterValues{{L, AnotherSlice(sliced.variables)}});

    BOOST_CHECK(member.ContentDigest().Hex() != sliced.system.ContentDigest().Hex());
    BOOST_CHECK_EQUAL(member.ParameterizedSystemDigest().Hex(), sliced.system.ParameterizedSystemDigest().Hex());
    BOOST_CHECK(member.IsSameFamily(sliced.system));
    BOOST_CHECK(!member.IsSame(sliced.system));

    // a slice of another dimension is another family
    System wider;
    sliced.AddTheSurface(wider);
    wider.AddSlice(TwoForms(sliced.variables), "L");
    BOOST_CHECK(!wider.IsSameFamily(sliced.system));

    // and so are the same linear forms added as equations, and the same slice with another name or none
    BOOST_CHECK(!sliced.WithLinearForms(sliced.witness_slice).IsSameFamily(sliced.system));
    BOOST_CHECK(!sliced.BuiltWith(sliced.witness_slice).IsSameFamily(sliced.system));
    System renamed;
    sliced.AddTheSurface(renamed);
    renamed.AddSlice(sliced.witness_slice, "M");
    BOOST_CHECK(!renamed.IsSameFamily(sliced.system));
}

BOOST_AUTO_TEST_CASE(a_name_is_part_of_what_a_system_is)
{
    const bertini::ScopedDefaultPrecision precision_for_this_test(30);
    Sliced sliced;
    System unnamed = sliced.BuiltWith(sliced.witness_slice);
    System named;
    sliced.AddTheSurface(named);
    named.AddSlice(sliced.witness_slice, "pencil");
    BOOST_CHECK(unnamed.ContentDigest().Hex() != named.ContentDigest().Hex());
}

BOOST_AUTO_TEST_CASE(a_member_is_read_back_from_its_encoding)
{
    const bertini::ScopedDefaultPrecision precision_for_this_test(30);
    Sliced sliced;
    auto const L = sliced.system.SliceNamed("L");
    auto const member = sliced.system.Specialize(ParameterValues{{L, AnotherSlice(sliced.variables)}});

    auto const read_back = System::FromCanonicalEncoding(member.CanonicalEncodingText());
    BOOST_CHECK_EQUAL(read_back.ContentDigest().Hex(), member.ContentDigest().Hex());
    BOOST_CHECK_EQUAL(read_back.NumSlices(), 1u);
    BOOST_CHECK_EQUAL(read_back.Slices()[0].Name(), "L");
    auto const point = APoint<complex_dbl>();
    BOOST_CHECK_EQUAL(LargestDifference(read_back.Eval(point), member.Eval(point)), 0.);
}

BOOST_AUTO_TEST_CASE(an_archived_member_comes_back_with_its_slice_and_its_name)
{
    const bertini::ScopedDefaultPrecision precision_for_this_test(30);
    Sliced sliced;
    auto const L = sliced.system.SliceNamed("L");
    auto const member = sliced.system.Specialize(ParameterValues{{L, AnotherSlice(sliced.variables)}});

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
    BOOST_CHECK_EQUAL(loaded.SliceNamed("L").Dimension(), 1u);
    auto const point = APoint<complex_dbl>();
    BOOST_CHECK_EQUAL(LargestDifference(loaded.Eval(point), member.Eval(point)), 0.);
}

// ---- a slice with no value yet ----

BOOST_AUTO_TEST_CASE(a_slice_can_be_added_with_no_value_and_given_one_later)
{
    const bertini::ScopedDefaultPrecision precision_for_this_test(30);
    Sliced sliced;
    System family;
    sliced.AddTheSurface(family);
    family.AddSliceOfDimension(1, "L");

    BOOST_CHECK_EQUAL(family.NumSlices(), 1u);
    BOOST_CHECK_EQUAL(family.NumNaturalFunctions(), 2u);
    BOOST_CHECK(!family.HasEveryParameterValue());
    auto const L = family.SliceNamed("L");
    BOOST_CHECK_EQUAL(L.Dimension(), 1u);
    BOOST_CHECK(L.Variables() == sliced.variables);
    BOOST_CHECK(!family.HasSliceValue(L));

    auto const point = APoint<complex_dbl>();
    BOOST_CHECK_EXCEPTION(family.Eval(point), bertini::InvalidOperation,
                          [](bertini::InvalidOperation const& e){ return MessageNames(e, "the slice 'L' has no coefficients yet"); });
    BOOST_CHECK_THROW(family.Jacobian(point), bertini::InvalidOperation);
    BOOST_CHECK_EXCEPTION(family.SliceValue(L), bertini::InvalidOperation,
                          [](bertini::InvalidOperation const& e){ return MessageNames(e, "the slice 'L' has no value yet"); });

    auto const member = family.Specialize(ParameterValues{{L, sliced.witness_slice}});
    BOOST_CHECK(member.HasEveryParameterValue());
    BOOST_CHECK(member.HasSliceValue(L));
    BOOST_CHECK(!family.HasSliceValue(L));                        // the family still has none
    BOOST_CHECK_EQUAL(LargestDifference(member.Eval(point), sliced.system.Eval(point)), 0.);
    BOOST_CHECK_EQUAL(LargestDifference(member.Jacobian(point), sliced.system.Jacobian(point)), 0.);

    // it is the family of the system that was built with a slice from the start
    BOOST_CHECK(family.IsSameFamily(sliced.system));
    BOOST_CHECK_EQUAL(member.ContentDigest().Hex(), sliced.system.ContentDigest().Hex());
    BOOST_CHECK(family.ContentDigest().Hex() != member.ContentDigest().Hex());

    BOOST_CHECK_THROW(family.AddSliceOfDimension(0), bertini::InvalidArgument);
}

BOOST_AUTO_TEST_CASE(a_slice_with_no_value_is_homogenized_with_its_system_before_or_after)
{
    const bertini::ScopedDefaultPrecision precision_for_this_test(30);
    Sliced sliced;
    auto built = sliced.BuiltWith(sliced.witness_slice);
    built.Homogenize();
    Vec<complex_mp> point(4);
    point << complex_mp("0.62", "0.37"), complex_mp("0.71", "-0.33"), complex_mp("-1.27", "0.58"), complex_mp("0.46", "0.95");

    System added_first;
    sliced.AddTheSurface(added_first);
    added_first.AddSliceOfDimension(1);
    added_first.Homogenize();

    System homogenized_first;
    sliced.AddTheSurface(homogenized_first);
    homogenized_first.Homogenize();
    homogenized_first.AddSliceOfDimension(1);

    for (System const* family : {&added_first, &homogenized_first})
    {
        auto const the_slice = family->Slices()[0];
        BOOST_CHECK(the_slice.Variables() == sliced.variables);   // the user's variables
        auto const member = family->Specialize(ParameterValues{{the_slice, sliced.witness_slice}});
        BOOST_CHECK_EQUAL(LargestDifference(member.Eval(point), built.Eval(point)), 0.);
        BOOST_CHECK_EQUAL(LargestDifference(member.Jacobian(point), built.Jacobian(point)), 0.);
    }
}

BOOST_AUTO_TEST_CASE(a_homogenized_systems_functions_in_user_coordinates_follow_the_slice_it_has_now)
{
    const bertini::ScopedDefaultPrecision precision_for_this_test(30);
    Sliced sliced;
    sliced.system.Homogenize();
    auto const L = sliced.system.SliceNamed("L");
    auto const another = AnotherSlice(sliced.variables);
    auto const member = sliced.system.Specialize(ParameterValues{{L, another}});

    // the slice's row, in user coordinates, is the slice the member has now, not the one the
    // family had when it was homogenized
    auto const rows = member.NaturalFunctionsInUserCoordinates();
    auto const written_with_another = sliced.BuiltWith(another).NaturalFunctionsAsNodes();
    BOOST_REQUIRE_EQUAL(rows.size(), 2u);
    BOOST_CHECK_EQUAL(bertini::node::CanonicalEncoding(rows[0]), bertini::node::CanonicalEncoding(written_with_another[0]));
    BOOST_CHECK_EQUAL(bertini::node::CanonicalEncoding(rows[1]), bertini::node::CanonicalEncoding(written_with_another[1]));

    // so a family that began with another slice and was then homogenized is the same family,
    // and its member with this slice is the same system
    System began_with_another;
    sliced.AddTheSurface(began_with_another);
    began_with_another.AddSlice(another, "L");
    began_with_another.Homogenize();
    BOOST_CHECK(began_with_another.IsSameFamily(sliced.system));
    BOOST_CHECK_EQUAL(began_with_another.ContentDigest().Hex(), member.ContentDigest().Hex());

    // and a slice added after homogenizing has a known form in user coordinates as well
    System sliced_late;
    sliced.AddTheSurface(sliced_late);
    sliced_late.Homogenize();
    sliced_late.AddSlice(sliced.witness_slice, "L");
    BOOST_CHECK_NO_THROW(sliced_late.NaturalFunctionsInUserCoordinates());
    BOOST_CHECK_EQUAL(sliced_late.ContentDigest().Hex(), sliced.system.ContentDigest().Hex());

    // a slice with no value has no row to write yet
    System no_value;
    sliced.AddTheSurface(no_value);
    no_value.AddSliceOfDimension(1, "L");
    no_value.Homogenize();
    BOOST_CHECK_THROW(no_value.NaturalFunctionsInUserCoordinates(), bertini::InvalidOperation);
    BOOST_CHECK(no_value.IsSameFamily(sliced.system));
}

BOOST_AUTO_TEST_CASE(a_slice_with_no_value_comes_back_with_none_from_its_encoding_and_from_an_archive)
{
    const bertini::ScopedDefaultPrecision precision_for_this_test(30);
    Sliced sliced;
    System family;
    sliced.AddTheSurface(family);
    family.AddSliceOfDimension(2, "pencil");

    auto const read_back = System::FromCanonicalEncoding(family.CanonicalEncodingText());
    BOOST_CHECK_EQUAL(read_back.ContentDigest().Hex(), family.ContentDigest().Hex());
    BOOST_CHECK(!read_back.HasSliceValue(read_back.SliceNamed("pencil")));
    BOOST_CHECK_EQUAL(read_back.SliceNamed("pencil").Dimension(), 2u);

    std::stringstream archive_stream;
    {
        boost::archive::text_oarchive oa(archive_stream);
        oa << family;
    }
    System loaded;
    {
        boost::archive::text_iarchive ia(archive_stream);
        ia >> loaded;
    }
    BOOST_CHECK_EQUAL(loaded.ContentDigest().Hex(), family.ContentDigest().Hex());
    BOOST_CHECK(!loaded.HasEveryParameterValue());

    std::ostringstream printed;
    printed << family;
    BOOST_CHECK(printed.str().find("  pencil, a slice:\n") != std::string::npos);
    BOOST_CHECK(printed.str().find("c has no value yet") != std::string::npos);
}


// ---- slices from slices, and systems from systems ----

BOOST_AUTO_TEST_CASE(the_and_of_two_slices_is_the_forms_of_the_first_and_then_of_the_second)
{
    const bertini::ScopedDefaultPrecision precision_for_this_test(30);
    Sliced sliced;
    auto const one = sliced.witness_slice;
    auto const two = TwoForms(sliced.variables);

    auto const three = one & two;
    BOOST_CHECK_EQUAL(three.Dimension(), 3u);
    BOOST_CHECK_EQUAL(LargestDifference(three.Coefficients(), one.Concatenate(two).Coefficients()), 0.);
    BOOST_CHECK_EQUAL(LargestDifference(three.Head(1).Coefficients(), one.Coefficients()), 0.);
    BOOST_CHECK_EQUAL(LargestDifference(three.Tail(2).Coefficients(), two.Coefficients()), 0.);

    // replacing one form of a slice, at either end and in the middle, with no special case
    auto const another = AnotherSlice(sliced.variables);
    for (unsigned k = 0; k < 3; ++k)
    {
        auto const replaced = three.Head(k) & another & three.Tail(2 - k);
        BOOST_CHECK_EQUAL(replaced.Dimension(), 3u);
        for (unsigned row = 0; row < 3; ++row)
        {
            auto const& expected = (row == k) ? another.Coefficients().row(0) : three.Coefficients().row(row);
            BOOST_CHECK_EQUAL(LargestDifference(replaced.Coefficients().row(row), expected), 0.);
        }
    }
}

BOOST_AUTO_TEST_CASE(the_and_of_two_systems_is_their_concatenation)
{
    const bertini::ScopedDefaultPrecision precision_for_this_test(30);
    Sliced sliced;
    System first, second;
    sliced.AddTheSurface(first);
    second.AddVariableGroup(sliced.variables);
    second.AddSlice(sliced.witness_slice, "L");

    auto const both = first & second;
    BOOST_CHECK_EQUAL(both.ContentDigest().Hex(), Concatenate(first, second).ContentDigest().Hex());
    BOOST_CHECK_EQUAL(both.ContentDigest().Hex(), sliced.system.ContentDigest().Hex());
    BOOST_CHECK_EQUAL(both.NumSlices(), 1u);
}

BOOST_AUTO_TEST_CASE(a_translated_slice_has_the_same_directions_and_holds_the_moved_points)
{
    const bertini::ScopedDefaultPrecision precision_for_this_test(30);
    Sliced sliced;
    auto const two = TwoForms(sliced.variables);
    Vec<complex_mp> v(3);
    v << complex_mp("0.27", "-0.61"), complex_mp("-0.93", "0.14"), complex_mp("0.58", "0.36");

    auto const moved = two.Translated(v);
    BOOST_CHECK_EQUAL(LargestDifference(moved.Coefficients().leftCols(3), two.Coefficients().leftCols(3)), 0.);
    BOOST_CHECK(LargestDifference(moved.Coefficients().col(3), two.Coefficients().col(3)) > 0.1);

    // the value of the moved slice at x + v is the value of the slice at x
    auto const x = APoint<complex_mp>();
    Vec<complex_mp> const x_moved = x + v;
    BOOST_CHECK(LargestDifference(moved.Eval(x_moved), two.Eval(x)) < 1e-27);

    // the slice it came from is as it was
    BOOST_CHECK_EQUAL(LargestDifference(two.Coefficients(), TwoForms(sliced.variables).Coefficients()), 0.);

    Vec<complex_mp> too_short(2);
    too_short << complex_mp("0.27", "-0.61"), complex_mp("-0.93", "0.14");
    BOOST_CHECK_THROW(two.Translated(too_short), bertini::InvalidArgument);

    Mat<complex_mp> through_the_origin = two.Coefficients();
    through_the_origin.col(3).setZero();
    auto const homogeneous = Slice::FromCoefficients(sliced.variables, through_the_origin, /*homogeneous=*/true);
    BOOST_CHECK_THROW(homogeneous.Translated(v), bertini::InvalidOperation);
}


BOOST_AUTO_TEST_CASE(a_copy_keeps_the_name_and_the_parameter)
{
    const bertini::ScopedDefaultPrecision precision_for_this_test(30);
    Sliced sliced;
    System const copy(sliced.system);
    BOOST_CHECK(copy.HasBlockNamed("L"));
    BOOST_CHECK_EQUAL(copy.NumSlices(), 1u);
    BOOST_CHECK_EQUAL(copy.ContentDigest().Hex(), sliced.system.ContentDigest().Hex());
}

BOOST_AUTO_TEST_SUITE_END()

} // namespace slice_parameters_test_tests
