//This file is part of Bertini 2.
//
//b2/core/include/bertini2/function_tree/determinant.hpp is free software: you can redistribute it and/or modify
//it under the terms of the GNU General Public License as published by
//the Free Software Foundation, either version 3 of the License, or
//(at your option) any later version.
//
//b2/core/include/bertini2/function_tree/determinant.hpp is distributed in the hope that it will be useful,
//but WITHOUT ANY WARRANTY; without even the implied warranty of
//MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
//GNU General Public License for more details.
//
//You should have received a copy of the GNU General Public License
//along with b2/core/include/bertini2/function_tree/determinant.hpp.  If not, see <http://www.gnu.org/licenses/>.
//
// Copyright(C) Bertini2 Development Team
//
// See <http://www.gnu.org/licenses/> for a copy of the license,
// as well as COPYING.  Bertini2 is provided with permitted
// additional terms in the b2/licenses/ directory.

/**
\file include/bertini2/function_tree/determinant.hpp

\brief Determinants and minors of matrices of expression nodes, as expressions (ADR-0131).

Built from the node algebra, never by evaluating: every entry is used exactly, and evaluating
the result at any precision computes the determinant at that precision.  A minor is expanded
along the row or column of its submatrix with the most literal zeros, zero entries are skipped,
and each minor of a matrix is computed once however many expansions reach it.

How a submatrix is expanded depends on its own entries alone -- which of them are literal
zeros, and their order -- never on where it sits in a larger matrix or which minor asked for
it.  So hash consing makes one node of every sub-minor that two computations share: the
minors of one matrix, the minors of a matrix and of the same matrix with rows appended, or two
separate expanders' results.
*/

#ifndef BERTINI_FUNCTION_TREE_DETERMINANT_HPP
#define BERTINI_FUNCTION_TREE_DETERMINANT_HPP

#pragma once

#include <cstdint>
#include <memory>
#include <unordered_map>
#include <vector>

#include "bertini2/function_tree/node.hpp"
#include "bertini2/function_tree/node_matrix.hpp"

namespace bertini {
namespace node {

    /**
    \brief A minor of a matrix with the rows and columns it is taken on.
    */
    struct IndexedMinor
    {
        std::vector<size_t> rows;     ///< the rows of the submatrix, increasing
        std::vector<size_t> cols;     ///< the columns of the submatrix, increasing
        std::shared_ptr<Node> minor;  ///< the submatrix's determinant, as an expression
    };


    /**
    \brief The minors of one matrix of expression nodes, each computed once.

    Every minor it builds, at every size, is kept, so later minors of the same matrix reuse the
    ones already built: all the k x k minors of a matrix share their sub-minors, and the
    determinant shares them with the minors.  A minor that is identically zero by the matrix's
    pattern of literal zeros comes back as the literal zero, without building anything.

    Not thread-safe: one expander belongs to one thread.  Nodes are hash-consed, so what two
    expanders over overlapping matrices build is shared all the same; the expander's memo only
    saves building it again.
    */
    class MinorExpander
    {
    public:
        /**
        \brief An expander for the minors of a matrix.
        \param matrix The matrix; every entry must be a node.
        \throws std::invalid_argument if the entries do not fill rows x cols, or one is null.
        */
        explicit MinorExpander(NodeMatrix matrix);

        /// \brief The number of rows of the matrix.
        /// \return The number of rows.
        size_t Rows() const { return matrix_.rows; }

        /// \brief The number of columns of the matrix.
        /// \return The number of columns.
        size_t Cols() const { return matrix_.cols; }

        /**
        \brief The determinant of the submatrix on the given rows and columns.

        \param rows The rows, strictly increasing.
        \param cols The columns, strictly increasing, as many as the rows.
        \return The minor; the literal zero if it is zero by the pattern of zeros, and 1 for
        the empty submatrix.
        \throws std::invalid_argument if the indices are not increasing, are out of range, or
        the two lists differ in length.
        */
        std::shared_ptr<Node> Minor(std::vector<size_t> const& rows, std::vector<size_t> const& cols);

        /**
        \brief The determinant of the whole matrix.
        \return The determinant; the literal zero if it is zero by the pattern of zeros.
        \throws std::invalid_argument if the matrix is not square.
        */
        std::shared_ptr<Node> Determinant();

        /**
        \brief Every size x size minor that is not identically zero by the pattern of zeros.

        Row subsets in lexicographic order, and column subsets in lexicographic order within
        each.  A minor whose expansion cancels to the literal zero is left out too.

        \param size The size of the minors.  Larger than the matrix gives none; 0 gives the
        one empty minor, 1.
        \return The minors with their rows and columns.
        */
        std::vector<IndexedMinor> MinorsOfSize(size_t size);

        /// \brief How many entry-times-minor products the expansions have formed so far.
        /// \return The count.
        size_t Products() const { return products_; }

        /// \brief How many distinct minors, of every size, have been computed so far.
        /// \return The count.
        size_t MinorsBuilt() const { return minors_built_; }

    private:
        /// A submatrix: its rows, then its columns, as many of each.
        using Key = std::vector<std::uint32_t>;

        /// Hash of a submatrix's key.
        struct KeyHash
        {
            /// \brief The hash.
            /// \param key The key.
            /// \return Its hash.
            size_t operator()(Key const& key) const;
        };

        /// The minor on a valid key, from the memo or computed.
        std::shared_ptr<Node> MinorOf(Key const& key);

        NodeMatrix matrix_;            ///< the matrix
        std::vector<bool> zero_;       ///< whether each entry is a literal zero, row-major
        std::unordered_map<Key, std::shared_ptr<Node>, KeyHash> memo_;  ///< every minor built
        size_t products_ = 0;          ///< entry-times-minor products formed
        size_t minors_built_ = 0;      ///< distinct minors computed
    };


    /**
    \brief The determinant of a square matrix of expression nodes, as an expression.
    \param matrix The matrix.
    \return The determinant; the literal zero if it is zero by the pattern of zeros.
    \throws std::invalid_argument if the matrix is not square.
    */
    std::shared_ptr<Node> Determinant(NodeMatrix const& matrix);

    /**
    \brief Every size x size minor of a matrix of expression nodes that is not identically zero
    by its pattern of zeros, sharing their sub-minors (see MinorExpander::MinorsOfSize).
    \param matrix The matrix.
    \param size The size of the minors.
    \return The minors with their rows and columns.
    */
    std::vector<IndexedMinor> Minors(NodeMatrix const& matrix, size_t size);

} // namespace node
} // namespace bertini

#endif
