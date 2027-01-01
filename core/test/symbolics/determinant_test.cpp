//This file is part of Bertini 2.
//
//determinant_test.cpp is free software: you can redistribute it and/or modify
//it under the terms of the GNU General Public License as published by
//the Free Software Foundation, either version 3 of the License, or
//(at your option) any later version.
//
//determinant_test.cpp is distributed in the hope that it will be useful,
//but WITHOUT ANY WARRANTY; without even the implied warranty of
//MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
//GNU General Public License for more details.
//
//You should have received a copy of the GNU General Public License
//along with determinant_test.cpp.  If not, see <http://www.gnu.org/licenses/>.
//
// Copyright(C) Bertini2 Development Team
//
// See <http://www.gnu.org/licenses/> for a copy of the license,
// as well as COPYING.  Bertini2 is provided with permitted
// additional terms in the b2/licenses/ directory.

/**
\file Tests for determinants and minors of matrices of nodes (ADR-0131): their values, the
pattern of zeros, how much the memo shares, and that a submatrix's expansion depends on its own
entries alone, so hash consing shares sub-minors between matrices and expanders.
*/

#include <map>
#include <string>
#include <vector>

#include <Eigen/Dense>

#include "bertini2/function_tree.hpp"
#include "bertini2/function_tree/determinant.hpp"
#include <boost/test/unit_test.hpp>

#include "test/utility/eval_helper.hpp"

// This file's helpers and tests, in a namespace of their own so that test files can share a
// translation unit (unity batches, ADR-0106).
namespace determinant_test_tests {

using Nd = std::shared_ptr<bertini::node::Node>;
using bertini::NodeMatrix;
using bertini::node::Variable;
using bertini::node::Integer;
using bertini::node::Rational;
using bertini::node::MinorExpander;
using bertini::complex_dbl;
using bertini::test::EvalAt;

// An n x m matrix whose entry (i, j) is the variable a_i_j, and a point giving each a value.
struct VariableMatrix
{
    NodeMatrix matrix;
    std::map<std::string, complex_dbl> point;
    Eigen::MatrixXcd values;
};

VariableMatrix Variables(size_t n, size_t m, std::string const& stem = "a")
{
    VariableMatrix out;
    out.matrix.rows = n;
    out.matrix.cols = m;
    out.values.resize(static_cast<Eigen::Index>(n), static_cast<Eigen::Index>(m));
    for (size_t i = 0; i < n; ++i)
        for (size_t j = 0; j < m; ++j)
        {
            auto name = stem + "_" + std::to_string(i) + "_" + std::to_string(j);
            out.matrix.entries.push_back(Variable::Make(name));
            // values that make no minor vanish by accident
            complex_dbl value(1.0 + 0.37 * double(i) - 0.11 * double(j * j),
                              0.23 * double(j) - 0.41 * double(i * j) + 0.05);
            out.point[name] = value;
            out.values(static_cast<Eigen::Index>(i), static_cast<Eigen::Index>(j)) = value;
        }
    return out;
}

NodeMatrix Matrix(size_t n, size_t m, std::vector<Nd> entries)
{
    NodeMatrix out;
    out.rows = n;
    out.cols = m;
    out.entries = std::move(entries);
    return out;
}

Eigen::MatrixXcd Sub(Eigen::MatrixXcd const& a, std::vector<size_t> const& rows, std::vector<size_t> const& cols)
{
    Eigen::MatrixXcd out(static_cast<Eigen::Index>(rows.size()), static_cast<Eigen::Index>(cols.size()));
    for (size_t i = 0; i < rows.size(); ++i)
        for (size_t j = 0; j < cols.size(); ++j)
            out(static_cast<Eigen::Index>(i), static_cast<Eigen::Index>(j))
                = a(static_cast<Eigen::Index>(rows[i]), static_cast<Eigen::Index>(cols[j]));
    return out;
}

BOOST_AUTO_TEST_SUITE(determinants)

BOOST_AUTO_TEST_CASE(a_two_by_two_determinant_is_ad_minus_bc)
{
    auto a = Variable::Make("a"), b = Variable::Make("b"), c = Variable::Make("c"), d = Variable::Make("d");
    auto det = bertini::node::Determinant(Matrix(2, 2, {a, b, c, d}));
    std::map<std::string, complex_dbl> at{{"a", {2, 1}}, {"b", {3, -1}}, {"c", {0.5, 0}}, {"d", {-1, 4}}};
    auto expected = at["a"] * at["d"] - at["b"] * at["c"];
    BOOST_CHECK_SMALL(std::abs(EvalAt<complex_dbl>(det, at) - expected), 1e-14);
}

BOOST_AUTO_TEST_CASE(a_dense_determinant_evaluates_to_the_numeric_one)
{
    for (size_t k = 1; k <= 6; ++k)
    {
        auto m = Variables(k, k);
        auto det = bertini::node::Determinant(m.matrix);
        auto expected = m.values.determinant();
        BOOST_CHECK_SMALL(std::abs(EvalAt<complex_dbl>(det, m.point) - expected),
                          1e-12 * std::max(1.0, std::abs(expected)));
    }
}

BOOST_AUTO_TEST_CASE(a_dense_determinant_shares_its_minors)
{
    // Laplace expansion along the first row, each minor once: a dense k x k determinant uses the
    // 2^k - 1 minors on the last j rows and any j columns, and k 2^(k-1) - k products, where the
    // expanded polynomial has k! terms.  This pins the sharing.
    for (size_t k = 2; k <= 7; ++k)
    {
        auto m = Variables(k, k);
        MinorExpander expander(m.matrix);
        expander.Determinant();
        BOOST_CHECK_EQUAL(expander.MinorsBuilt(), (size_t(1) << k) - 1);
        BOOST_CHECK_EQUAL(expander.Products(), k * (size_t(1) << (k - 1)) - k);
    }
}

BOOST_AUTO_TEST_CASE(every_minor_evaluates_to_the_numeric_one)
{
    auto m = Variables(4, 5);
    MinorExpander expander(m.matrix);
    for (size_t size = 1; size <= 4; ++size)
    {
        auto minors = expander.MinorsOfSize(size);
        for (auto const& minor : minors)
        {
            auto expected = Sub(m.values, minor.rows, minor.cols).determinant();
            BOOST_CHECK_SMALL(std::abs(EvalAt<complex_dbl>(minor.minor, m.point) - expected),
                              1e-12 * std::max(1.0, std::abs(expected)));
        }
    }
}

BOOST_AUTO_TEST_CASE(minors_of_a_size_come_in_lexicographic_order)
{
    auto m = Variables(3, 4);
    auto minors = bertini::node::Minors(m.matrix, 2);
    BOOST_REQUIRE_EQUAL(minors.size(), 18u);   // C(3,2) C(4,2)
    BOOST_CHECK((minors.front().rows == std::vector<size_t>{0, 1}));
    BOOST_CHECK((minors.front().cols == std::vector<size_t>{0, 1}));
    BOOST_CHECK((minors[1].cols == std::vector<size_t>{0, 2}));
    BOOST_CHECK((minors[6].rows == std::vector<size_t>{0, 2}));
    BOOST_CHECK((minors.back().rows == std::vector<size_t>{1, 2}));
    BOOST_CHECK((minors.back().cols == std::vector<size_t>{2, 3}));

    BOOST_CHECK(bertini::node::Minors(m.matrix, 4).empty());
    auto empty = bertini::node::Minors(m.matrix, 0);
    BOOST_REQUIRE_EQUAL(empty.size(), 1u);
    BOOST_CHECK(empty[0].minor->IsLiteralOne());
}

BOOST_AUTO_TEST_CASE(a_triangular_determinant_is_the_product_of_the_diagonal)
{
    auto x = Variable::Make("x"), y = Variable::Make("y"), z = Variable::Make("z");
    auto zero = Integer::Make(0);
    MinorExpander expander(Matrix(3, 3, {x, y, z,
                                         zero, y, x,
                                         zero, zero, z}));
    auto det = expander.Determinant();
    std::map<std::string, complex_dbl> at{{"x", {2, 1}}, {"y", {3, -1}}, {"z", {0.5, 2}}};
    BOOST_CHECK_SMALL(std::abs(EvalAt<complex_dbl>(det, at) - at["x"] * at["y"] * at["z"]), 1e-14);
    // down the first column: one product at each size
    BOOST_CHECK_EQUAL(expander.Products(), 2u);
}

BOOST_AUTO_TEST_CASE(a_structurally_singular_matrix_has_the_literal_zero_determinant)
{
    auto x = Variable::Make("x"), y = Variable::Make("y"), z = Variable::Make("z");
    auto zero = Integer::Make(0);

    // a zero row: nothing is built below the top
    MinorExpander zero_row(Matrix(3, 3, {x, y, z,
                                         zero, zero, zero,
                                         z, x, y}));
    BOOST_CHECK(zero_row.Determinant()->IsLiteralZero());
    BOOST_CHECK_EQUAL(zero_row.Products(), 0u);

    // no zero row or column, but a 2 x 2 zero block in two rows: rank at most 2
    auto block = bertini::node::Determinant(Matrix(3, 3, {zero, zero, x,
                                                          zero, zero, y,
                                                          z, x, y}));
    BOOST_CHECK(block->IsLiteralZero());
}

BOOST_AUTO_TEST_CASE(a_minor_that_cancels_is_the_literal_zero_and_is_left_out)
{
    auto x = Variable::Make("x"), y = Variable::Make("y");
    auto m = Matrix(2, 3, {x, y, x,
                           x, y, y});
    // columns 0 and 1 are x*y - y*x
    MinorExpander expander(m);
    BOOST_CHECK(expander.Minor({0, 1}, {0, 1})->IsLiteralZero());
    auto minors = expander.MinorsOfSize(2);
    BOOST_CHECK_EQUAL(minors.size(), 2u);
    for (auto const& minor : minors)
        BOOST_CHECK(!(minor.cols == std::vector<size_t>{0, 1}));
}

BOOST_AUTO_TEST_CASE(a_negation_becomes_the_sign_of_its_term)
{
    // [[x, -y], [y, x]] is x*x + y*y: the negation on the entry and the cofactor's sign cancel in
    // the sum's flag, and no term is a product with a negation in it.
    auto x = Variable::Make("x"), y = Variable::Make("y");
    auto det = bertini::node::Determinant(Matrix(2, 2, {x, bertini::node::NegateOperator::Make(y),
                                                        y, x}));
    auto sum = std::dynamic_pointer_cast<bertini::node::SumOperator>(det);
    BOOST_REQUIRE(sum);
    for (size_t ii = 0; ii < sum->Operands().size(); ++ii)
    {
        BOOST_CHECK(sum->GetSigns()[ii]);
        auto const& term = sum->Operands()[ii];
        BOOST_CHECK(!std::dynamic_pointer_cast<bertini::node::NegateOperator>(term));
        if (auto product = std::dynamic_pointer_cast<bertini::node::MultOperator>(term))
            for (auto const& factor : product->Operands())
                BOOST_CHECK(!std::dynamic_pointer_cast<bertini::node::NegateOperator>(factor));
    }
}

BOOST_AUTO_TEST_CASE(exact_entries_give_an_exact_determinant)
{
    auto det = bertini::node::Determinant(Matrix(2, 2, {Rational::Make(1, 2, 0, 1), Rational::Make(1, 3, 0, 1),
                                                        Rational::Make(1, 5, 0, 1), Rational::Make(1, 7, 0, 1)}));
    // 1/14 - 1/15 = 1/210, folded exactly
    BOOST_CHECK(det->IsSame(*Rational::Make(1, 210, 0, 1)));
}

BOOST_AUTO_TEST_CASE(a_submatrix_is_the_same_node_wherever_it_sits)
{
    // The expansion of a submatrix depends on its own entries alone, so hash consing makes one
    // node of it whether it is a whole matrix, a corner of a bigger one, or reached by another
    // expander (ADR-0131).
    auto inner = Variables(3, 3, "b");
    auto det = bertini::node::Determinant(inner.matrix);

    // the same entries as the lower right corner of a 4 x 4 matrix
    auto x = Variable::Make("x");
    std::vector<Nd> entries;
    for (size_t j = 0; j < 4; ++j)
        entries.push_back(x + Integer::Make(int(j)));
    for (size_t i = 0; i < 3; ++i)
    {
        entries.push_back(x * Integer::Make(int(i + 2)));
        for (size_t j = 0; j < 3; ++j)
            entries.push_back(inner.matrix(i, j));
    }
    MinorExpander outer(Matrix(4, 4, entries));
    BOOST_CHECK_EQUAL(outer.Minor({1, 2, 3}, {1, 2, 3}).get(), det.get());
    // and the whole 4 x 4 determinant, expanded along its first row, reuses it
    outer.Determinant();
    BOOST_CHECK_EQUAL(outer.Minor({1, 2, 3}, {1, 2, 3}).get(), det.get());
}

BOOST_AUTO_TEST_CASE(appending_rows_keeps_every_minor_of_the_old_ones)
{
    // A deflation stage appends rows to a Jacobian.  The minors on the old rows are the nodes
    // they were, whichever expander builds them.
    auto m = Variables(3, 3);
    auto first = bertini::node::Minors(m.matrix, 2);

    auto grown = m.matrix;
    auto y = Variable::Make("y");
    for (size_t j = 0; j < 3; ++j)
        grown.entries.push_back(y * Integer::Make(int(j + 1)));
    grown.rows = 4;
    MinorExpander expander(grown);
    for (auto const& minor : first)
        BOOST_CHECK_EQUAL(expander.Minor(minor.rows, minor.cols).get(), minor.minor.get());
}

BOOST_AUTO_TEST_CASE(what_is_not_a_minor_is_refused)
{
    auto m = Variables(2, 3);
    MinorExpander expander(m.matrix);
    BOOST_CHECK_THROW(expander.Determinant(), bertini::InvalidArgument);
    BOOST_CHECK_THROW(expander.Minor({0, 1}, {0}), bertini::InvalidArgument);
    BOOST_CHECK_THROW(expander.Minor({1, 0}, {0, 1}), bertini::InvalidArgument);
    BOOST_CHECK_THROW(expander.Minor({0, 0}, {0, 1}), bertini::InvalidArgument);
    BOOST_CHECK_THROW(expander.Minor({0, 2}, {0, 1}), bertini::InvalidArgument);
    BOOST_CHECK_THROW(expander.Minor({0, 1}, {1, 3}), bertini::InvalidArgument);
    BOOST_CHECK(expander.Minor({}, {})->IsLiteralOne());

    auto short_of_entries = m.matrix;
    short_of_entries.entries.pop_back();
    BOOST_CHECK_THROW(MinorExpander{short_of_entries}, bertini::InvalidArgument);
    auto with_a_hole = m.matrix;
    with_a_hole.entries[4] = nullptr;
    BOOST_CHECK_THROW(MinorExpander{with_a_hole}, bertini::InvalidArgument);
}

BOOST_AUTO_TEST_SUITE_END()

} // namespace determinant_test_tests
