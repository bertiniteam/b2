//This file is part of Bertini 2.
//
//python/matrix_to_numpy.hpp is free software: you can redistribute it and/or modify
//it under the terms of the GNU General Public License as published by
//the Free Software Foundation, either version 3 of the License, or
//(at your option) any later version.
//
//python/matrix_to_numpy.hpp is distributed in the hope that it will be useful,
//but WITHOUT ANY WARRANTY; without even the implied warranty of
//MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
//GNU General Public License for more details.
//
//You should have received a copy of the GNU General Public License
//along with python/matrix_to_numpy.hpp.  If not, see <http://www.gnu.org/licenses/>.
//
// Copyright(C) Bertini2 Development Team
//
// See <http://www.gnu.org/licenses/> for a copy of the license,
// as well as COPYING.  Bertini2 is provided with permitted
// additional terms in the b2/licenses/ directory.

//  python/matrix_to_numpy.hpp:  an Eigen matrix reaches Python as a 2-D numpy array, whatever its size.

#pragma once

#include "python_common.hpp"

#include <type_traits>

#include <eigenpy/eigenpy.hpp>

namespace bertini
{
    namespace python
    {

        // ---------------------------------------------------------------------------
        // Matrices go to numpy as 2-D arrays, always (#566, ADR-0104).
        //
        // eigenpy's Eigen-to-numpy converter hands numpy a 1-D array whenever a matrix has exactly
        // one row or exactly one column, so a Jacobian's shape would depend on the size of the
        // problem, and one function in n variables would look the same as n functions in one.
        // This converter is eigenpy's own (eigen_to_py_impl_matrix::convert, the same in eigenpy
        // 3.13 and 4.0) with that one branch removed: a type that is a matrix at compile time
        // becomes an array of shape (rows, cols), a vector one of shape (size,).  The allocation
        // and the copy into the array are eigenpy's, untouched.
        //
        // Where it is used:
        //   - the multiprecision and interval scalar types: b2 registers their converters itself
        //     (RegisterMatrixToNumpy), so every Mat<T> of these types reaches Python through it;
        //   - complex128 and float64: eigenpy registers those converters when it starts, and
        //     Boost.Python keeps the first registration, so each binding that returns such a
        //     matrix says so with return_value_policy<MatrixAsArray>().  Overwriting eigenpy's
        //     registry entry instead would change what every other eigenpy module in the process
        //     returns (a source build shares Boost.Python with them); do not.
        // ---------------------------------------------------------------------------

        /// Converts an Eigen matrix or vector to a numpy array that keeps its dimension: a matrix
        /// (compile-time) becomes an array of shape (rows, cols) whatever its size, a vector an
        /// array of shape (size,).  See ADR-0104.
        template <typename MatType>
        struct MatrixToNumpy
        {
            /// Copy `mat` into a new numpy array of `mat`'s dimension.
            static PyObject* convert(MatType const& mat)
            {
                auto const rows = static_cast<npy_intp>(mat.rows());
                auto const cols = static_cast<npy_intp>(mat.cols());
                PyArrayObject* array;
                if (MatType::IsVectorAtCompileTime)
                {
                    npy_intp shape[1] = {rows * cols};
                    array = eigenpy::NumpyAllocator<MatType>::allocate(mat, 1, shape);
                }
                else
                {
                    npy_intp shape[2] = {rows, cols};
                    array = eigenpy::NumpyAllocator<MatType>::allocate(mat, 2, shape);
                }
                // as eigenpy does it: make() hands back a reference the caller owns
                return eigenpy::NumpyType::make(array).ptr();
            }

            /// The Python type the conversion produces, for Boost.Python's signatures.
            static PyTypeObject const* get_pytype() { return eigenpy::getPyArrayType(); }
        };

        /// Register MatrixToNumpy as the to-Python converter of the dynamic matrix of `T`.  Call it
        /// before anything registers eigenpy's (eigenpy::exposeType<T> would, and Boost.Python
        /// keeps the first registration).
        template <typename T>
        void RegisterMatrixToNumpy()
        {
            using MatT = Eigen::Matrix<T, Eigen::Dynamic, Eigen::Dynamic>;
            boost::python::to_python_converter<MatT, MatrixToNumpy<MatT>, true>();
        }

        /// A Boost.Python result converter generator, for a binding that returns a complex128 or
        /// float64 matrix: `.def("name", f, return_value_policy<MatrixAsArray>())` returns a 2-D
        /// array whatever the matrix's size.  Types whose converter b2 registers need no policy.
        struct MatrixAsArray
        {
            /// The result converter for a function returning `R`.
            template <typename R>
            struct apply
            {
                /// Converts a returned matrix through MatrixToNumpy.
                struct type
                {
                    /// The plain matrix type returned.
                    using MatT = std::remove_cv_t<std::remove_reference_t<R>>;

                    /// Every matrix converts.
                    bool convertible() const { return true; }

                    /// Convert the returned matrix.
                    PyObject* operator()(MatT const& mat) const { return MatrixToNumpy<MatT>::convert(mat); }

                    /// The Python type the conversion produces, for Boost.Python's signatures.
                    PyTypeObject const* get_pytype() const { return eigenpy::getPyArrayType(); }
                };
            };
        };

    }
} // namespaces
