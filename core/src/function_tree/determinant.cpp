//This file is part of Bertini 2.
//
//b2/core/src/function_tree/determinant.cpp is free software: you can redistribute it and/or modify
//it under the terms of the GNU General Public License as published by
//the Free Software Foundation, either version 3 of the License, or
//(at your option) any later version.
//
//b2/core/src/function_tree/determinant.cpp is distributed in the hope that it will be useful,
//but WITHOUT ANY WARRANTY; without even the implied warranty of
//MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
//GNU General Public License for more details.
//
//You should have received a copy of the GNU General Public License
//along with b2/core/src/function_tree/determinant.cpp.  If not, see <http://www.gnu.org/licenses/>.
//
// Copyright(C) Bertini2 Development Team
//
// See <http://www.gnu.org/licenses/> for a copy of the license,
// as well as COPYING.  Bertini2 is provided with permitted
// additional terms in the b2/licenses/ directory.

// Determinants and minors of matrices of nodes, by Laplace expansion with a memo (ADR-0131).

#include "bertini2/function_tree/determinant.hpp"

#include <limits>
#include "bertini2/common/error.hpp"
#include <string>
#include <utility>

#include "bertini2/function_tree/operators/arithmetic.hpp"
#include "bertini2/function_tree/symbols/special_number.hpp"

namespace bertini {
namespace node {

namespace {

    // Is `indices` strictly increasing and below `bound`?
    bool IncreasingBelow(std::vector<size_t> const& indices, size_t bound)
    {
        for (size_t ii = 0; ii < indices.size(); ++ii)
        {
            if (indices[ii] >= bound)
                return false;
            if (ii > 0 && indices[ii] <= indices[ii-1])
                return false;
        }
        return true;
    }

    // Step `subset` (increasing, of {0, ..., n-1}) to the next subset of its size in
    // lexicographic order; false after the last one.
    bool NextSubset(std::vector<size_t>& subset, size_t n)
    {
        const size_t k = subset.size();
        for (size_t ii = k; ii-- > 0; )
        {
            if (subset[ii] < n - k + ii)
            {
                ++subset[ii];
                for (size_t jj = ii + 1; jj < k; ++jj)
                    subset[jj] = subset[jj-1] + 1;
                return true;
            }
        }
        return false;
    }

    // Strip the negations off a node, flipping `positive` once for each: a cofactor's sign rides
    // on the sum's flag, so -1 * M is the term M subtracted, not a product with a negation in it.
    // (A derivative writes the derivative of -z as the negation of 1.)
    std::shared_ptr<Node> WithoutNegation(std::shared_ptr<Node> n, bool& positive)
    {
        while (auto as_negation = std::dynamic_pointer_cast<NegateOperator>(n))
        {
            n = as_negation->Operand();
            positive = !positive;
        }
        return n;
    }

    std::vector<size_t> FirstSubset(size_t k)
    {
        std::vector<size_t> subset(k);
        for (size_t ii = 0; ii < k; ++ii)
            subset[ii] = ii;
        return subset;
    }

} // namespace


size_t MinorExpander::KeyHash::operator()(Key const& key) const
{
    size_t seed = key.size();
    for (auto v : key)
        seed ^= std::hash<std::uint32_t>{}(v) + 0x9e3779b97f4a7c15ULL + (seed << 6) + (seed >> 2);
    return seed;
}


MinorExpander::MinorExpander(NodeMatrix matrix) : matrix_(std::move(matrix))
{
    if (matrix_.entries.size() != matrix_.rows * matrix_.cols)
        throw InvalidArgument("MinorExpander: a " + std::to_string(matrix_.rows) + " x "
            + std::to_string(matrix_.cols) + " matrix needs " + std::to_string(matrix_.rows * matrix_.cols)
            + " entries, and was given " + std::to_string(matrix_.entries.size()));
    if (matrix_.rows > std::numeric_limits<std::uint32_t>::max()
        || matrix_.cols > std::numeric_limits<std::uint32_t>::max())
        throw InvalidArgument("MinorExpander: the matrix has too many rows or columns");
    zero_.resize(matrix_.entries.size());
    for (size_t ii = 0; ii < matrix_.entries.size(); ++ii)
    {
        if (!matrix_.entries[ii])
            throw InvalidArgument("MinorExpander: entry (" + std::to_string(ii / matrix_.cols)
                + ", " + std::to_string(ii % matrix_.cols) + ") of the matrix is not a node");
        zero_[ii] = matrix_.entries[ii]->IsLiteralZero();
    }
}


std::shared_ptr<Node> MinorExpander::Minor(std::vector<size_t> const& rows, std::vector<size_t> const& cols)
{
    if (rows.size() != cols.size())
        throw InvalidArgument("MinorExpander::Minor: a minor needs as many rows as columns (got "
            + std::to_string(rows.size()) + " rows, " + std::to_string(cols.size()) + " columns)");
    if (!IncreasingBelow(rows, matrix_.rows))
        throw InvalidArgument("MinorExpander::Minor: the rows must be increasing and below "
            + std::to_string(matrix_.rows));
    if (!IncreasingBelow(cols, matrix_.cols))
        throw InvalidArgument("MinorExpander::Minor: the columns must be increasing and below "
            + std::to_string(matrix_.cols));
    if (rows.empty())
        return One();

    Key key;
    key.reserve(2 * rows.size());
    for (auto r : rows)
        key.push_back(static_cast<std::uint32_t>(r));
    for (auto c : cols)
        key.push_back(static_cast<std::uint32_t>(c));
    return MinorOf(key);
}


std::shared_ptr<Node> MinorExpander::MinorOf(Key const& key)
{
    auto found = memo_.find(key);
    if (found != memo_.end())
        return found->second;

    ++minors_built_;
    const size_t k = key.size() / 2;
    auto row = [&](size_t i) { return static_cast<size_t>(key[i]); };
    auto col = [&](size_t j) { return static_cast<size_t>(key[k + j]); };
    auto is_zero = [&](size_t i, size_t j) { return bool(zero_[row(i) * matrix_.cols + col(j)]); };

    std::shared_ptr<Node> result;
    if (k == 1)
        result = matrix_(row(0), col(0));
    else
    {
        // The line to expand along: the row or column of THIS submatrix with the most literal
        // zeros, rows first on a tie, the first such.  It is chosen from the submatrix's own
        // entries alone, so a submatrix is expanded the same way wherever it is reached from,
        // and hash consing shares it between expansions (ADR-0131).  Do not choose it by the
        // indices in the whole matrix.
        size_t best_row = 0, best_row_zeros = 0, best_col = 0, best_col_zeros = 0;
        for (size_t i = 0; i < k; ++i)
        {
            size_t zeros = 0;
            for (size_t j = 0; j < k; ++j)
                zeros += is_zero(i, j);
            if (zeros > best_row_zeros || i == 0)
                best_row = i, best_row_zeros = zeros;
        }
        for (size_t j = 0; j < k; ++j)
        {
            size_t zeros = 0;
            for (size_t i = 0; i < k; ++i)
                zeros += is_zero(i, j);
            if (zeros > best_col_zeros || j == 0)
                best_col = j, best_col_zeros = zeros;
        }
        const bool along_row = best_row_zeros >= best_col_zeros;

        std::vector<std::pair<std::shared_ptr<Node>, bool>> terms;
        terms.reserve(k);
        Key sub(2 * (k - 1));
        for (size_t t = 0; t < k; ++t)
        {
            const size_t i = along_row ? best_row : t;
            const size_t j = along_row ? t : best_col;
            if (is_zero(i, j))
                continue;

            // the submatrix without row i and column j
            size_t w = 0;
            for (size_t ii = 0; ii < k; ++ii)
                if (ii != i)
                    sub[w++] = key[ii];
            for (size_t jj = 0; jj < k; ++jj)
                if (jj != j)
                    sub[w++] = key[k + jj];

            auto sub_minor = MinorOf(sub);
            if (sub_minor->IsLiteralZero())
                continue;
            ++products_;
            // the sign of the cofactor, and of any negation on the entry or the sub-minor, rides
            // on the sum's own flag, not on a negation node
            bool positive = (i + j) % 2 == 0;
            auto entry = WithoutNegation(matrix_(row(i), col(j)), positive);
            sub_minor = WithoutNegation(sub_minor, positive);
            terms.emplace_back(SimplifiedMult({{entry, true}, {sub_minor, true}}), positive);
        }
        result = terms.empty() ? Zero() : SimplifiedSum(terms);
    }

    memo_.emplace(key, result);
    return result;
}


std::shared_ptr<Node> MinorExpander::Determinant()
{
    if (matrix_.rows != matrix_.cols)
        throw InvalidArgument("Determinant: a determinant needs a square matrix (got "
            + std::to_string(matrix_.rows) + " x " + std::to_string(matrix_.cols) + ")");
    auto all = FirstSubset(matrix_.rows);
    return Minor(all, all);
}


std::vector<IndexedMinor> MinorExpander::MinorsOfSize(size_t size)
{
    std::vector<IndexedMinor> out;
    if (size > matrix_.rows || size > matrix_.cols)
        return out;
    auto rows = FirstSubset(size);
    do
    {
        auto cols = FirstSubset(size);
        do
        {
            auto minor = Minor(rows, cols);
            if (!minor->IsLiteralZero())
                out.push_back(IndexedMinor{rows, cols, minor});
        } while (NextSubset(cols, matrix_.cols));
    } while (NextSubset(rows, matrix_.rows));
    return out;
}


std::shared_ptr<Node> Determinant(NodeMatrix const& matrix)
{
    return MinorExpander(matrix).Determinant();
}


std::vector<IndexedMinor> Minors(NodeMatrix const& matrix, size_t size)
{
    return MinorExpander(matrix).MinorsOfSize(size);
}

} // namespace node
} // namespace bertini
