//This file is part of Bertini 2.
//
//python/determinant_export.cpp is free software: you can redistribute it and/or modify
//it under the terms of the GNU General Public License as published by
//the Free Software Foundation, either version 3 of the License, or
//(at your option) any later version.
//
//python/determinant_export.cpp is distributed in the hope that it will be useful,
//but WITHOUT ANY WARRANTY; without even the implied warranty of
//MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
//GNU General Public License for more details.
//
//You should have received a copy of the GNU General Public License
//along with python/determinant_export.cpp.  If not, see <http://www.gnu.org/licenses/>.
//
// Copyright(C) Bertini2 Development Team
//
// See <http://www.gnu.org/licenses/> for a copy of the license,
// as well as COPYING.  Bertini2 is provided with permitted
// additional terms in the b2/licenses/ directory.

//  python/determinant_export.cpp:  Determinants and minors of matrices of nodes (ADR-0131).

#include <string>
#include <vector>

#include <bertini2/function_tree/determinant.hpp>

#include "determinant_export.hpp"
#include "python_int.hpp"

namespace bertini{
    namespace python{

        using namespace boost::python;
        using Nodeptr = std::shared_ptr<node::Node>;

        namespace {

            // A 2-D matrix of nodes from Python: a sequence of rows (a list of lists, or a 2-D
            // numpy object array, as bertini.jacobian and System.symbolic_jacobian return).
            NodeMatrix NodeMatrixFromPython(object const& matrix)
            {
                NodeMatrix out;
                bool first = true;
                for (stl_input_iterator<object> row_it(matrix), end; row_it != end; ++row_it)
                {
                    object row = *row_it;
                    size_t count = 0;
                    for (stl_input_iterator<object> it(row), row_end; it != row_end; ++it, ++count)
                    {
                        extract<Nodeptr> as_node(*it);
                        if (!as_node.check())
                            throw InvalidArgument("a matrix of expressions needs a node in every entry; entry ("
                                + std::to_string(out.rows) + ", " + std::to_string(count) + ") is a "
                                + std::string(extract<std::string>((*it).attr("__class__").attr("__name__"))()));
                        out.entries.push_back(as_node());
                    }
                    if (first)
                        out.cols = count;
                    else if (count != out.cols)
                        throw InvalidArgument("a matrix of expressions needs rows of one length; row 0 has "
                            + std::to_string(out.cols) + " entries and row " + std::to_string(out.rows)
                            + " has " + std::to_string(count));
                    first = false;
                    ++out.rows;
                }
                return out;
            }

            std::vector<size_t> IndicesFromPython(object const& indices, char const* what)
            {
                std::vector<size_t> out;
                for (stl_input_iterator<object> it(indices), end; it != end; ++it)
                {
                    mpz_int value;
                    if (!IndexValue(*it, value) || value < 0)
                        throw InvalidArgument(std::string("MinorExpander.minor: the ") + what
                            + " must be non-negative integers");
                    out.push_back(static_cast<size_t>(value));
                }
                return out;
            }

            tuple TupleOf(std::vector<size_t> const& indices)
            {
                list out;
                for (auto i : indices)
                    out.append(i);
                return tuple(out);
            }

            list PythonMinors(std::vector<node::IndexedMinor> const& minors)
            {
                list out;
                for (auto const& m : minors)
                    out.append(boost::python::make_tuple(TupleOf(m.rows), TupleOf(m.cols), m.minor));
                return out;
            }

            std::shared_ptr<node::MinorExpander> MakeExpander(object const& matrix)
            {
                return std::make_shared<node::MinorExpander>(NodeMatrixFromPython(matrix));
            }

        } // namespace


        void ExportDeterminants()
        {
            class_<node::MinorExpander, std::shared_ptr<node::MinorExpander>, boost::noncopyable>("MinorExpander",
                "The minors of one matrix of expression nodes, each computed once (ADR-0131).\n\n"
                "Every minor it builds, at every size, is kept, so later minors of the same matrix reuse the "
                "ones already built.  A minor is expanded along the row or column of its submatrix with the most "
                "literal zeros, zero entries are skipped, and a minor that is zero by the pattern of zeros is the "
                "literal zero.  The matrix is a sequence of rows of nodes: a list of lists, or a 2-D numpy object "
                "array such as bertini.jacobian returns.",
                no_init)
                .def("__init__", make_constructor(&MakeExpander, default_call_policies(), (arg("matrix"))))
                .add_property("num_rows", &node::MinorExpander::Rows, "the number of rows of the matrix")
                .add_property("num_cols", &node::MinorExpander::Cols, "the number of columns of the matrix")
                .add_property("products", &node::MinorExpander::Products,
                    "how many entry-times-minor products the expansions have formed so far")
                .add_property("minors_built", &node::MinorExpander::MinorsBuilt,
                    "how many distinct minors, of every size, have been computed so far")
                .def("minor",
                    +[](node::MinorExpander& self, object const& rows, object const& cols) {
                        return self.Minor(IndicesFromPython(rows, "rows"), IndicesFromPython(cols, "columns"));
                    },
                    (arg("self"), arg("rows"), arg("cols")),
                    "The determinant of the submatrix on the given rows and columns, each strictly increasing and "
                    "as many of one as of the other; the literal zero when it is zero by the pattern of zeros, "
                    "and 1 for the empty submatrix.")
                .def("determinant", &node::MinorExpander::Determinant, (arg("self")),
                    "The determinant of the whole (square) matrix; the literal zero when it is zero by the "
                    "pattern of zeros.")
                .def("minors_of_size",
                    +[](node::MinorExpander& self, size_t size) { return PythonMinors(self.MinorsOfSize(size)); },
                    (arg("self"), arg("size")),
                    "Every size x size minor that is not identically zero, as a list of (rows, cols, minor), "
                    "row subsets in lexicographic order and column subsets in lexicographic order within each.  "
                    "A minor that is zero by the pattern of zeros, or whose expansion cancels to the literal "
                    "zero, is left out.")
                ;

            def("determinant",
                +[](object const& matrix) { return node::Determinant(NodeMatrixFromPython(matrix)); },
                (arg("matrix")),
                "The determinant of a square matrix of expression nodes, as an expression (see MinorExpander).");

            def("minors",
                +[](object const& matrix, size_t size) {
                    return PythonMinors(node::Minors(NodeMatrixFromPython(matrix), size));
                },
                (arg("matrix"), arg("size")),
                "Every size x size minor of a matrix of expression nodes that is not identically zero, as a list "
                "of (rows, cols, minor), sharing their sub-minors (see MinorExpander.minors_of_size).");
        }

    } // namespace python
} // namespace bertini
