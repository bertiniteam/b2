//This file is part of Bertini 2.
//
//b2/core/include/bertini2/function_tree/node_matrix.hpp is free software: you can redistribute it and/or modify
//it under the terms of the GNU General Public License as published by
//the Free Software Foundation, either version 3 of the License, or
//(at your option) any later version.
//
//b2/core/include/bertini2/function_tree/node_matrix.hpp is distributed in the hope that it will be useful,
//but WITHOUT ANY WARRANTY; without even the implied warranty of
//MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
//GNU General Public License for more details.
//
//You should have received a copy of the GNU General Public License
//along with b2/core/include/bertini2/function_tree/node_matrix.hpp.  If not, see <http://www.gnu.org/licenses/>.
//
// Copyright(C) Bertini2 Development Team
//
// See <http://www.gnu.org/licenses/> for a copy of the license,
// as well as COPYING.  Bertini2 is provided with permitted
// additional terms in the b2/licenses/ directory.

/**
\file include/bertini2/function_tree/node_matrix.hpp

\brief A matrix of expression nodes: what a symbolic Jacobian returns and a determinant takes.
*/

#ifndef BERTINI_FUNCTION_TREE_NODE_MATRIX_HPP
#define BERTINI_FUNCTION_TREE_NODE_MATRIX_HPP

#pragma once

#include <memory>
#include <vector>

#include "bertini2/function_tree/node.hpp"

namespace bertini {

    /**
    \brief A matrix of expression-tree nodes, stored row-major.

    Unlike the numeric `Mat<T>`, this carries expressions themselves (one `Node` per entry): the
    symbolic Jacobian (`SymbolicJacobian`) returns one, and `node::Determinant` and
    `node::MinorExpander` take one.  `entries` has `rows*cols` elements in row-major order
    (`entries[i*cols + j]` is row i, column j).
    */
    struct NodeMatrix
    {
        std::vector<std::shared_ptr<node::Node>> entries; ///< row-major, length rows*cols
        size_t rows = 0; ///< the number of rows
        size_t cols = 0; ///< the number of columns

        /// \brief The entry in row i, column j.
        /// \param i The row.
        /// \param j The column.
        /// \return The entry.
        std::shared_ptr<node::Node> const& operator()(size_t i, size_t j) const
        {
            return entries[i*cols + j];
        }
    };

} // namespace bertini

#endif
