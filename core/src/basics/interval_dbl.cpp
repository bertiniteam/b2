//This file is part of Bertini 2.
//
//src/basics/interval_dbl.cpp is free software: you can redistribute it and/or modify
//it under the terms of the GNU General Public License as published by
//the Free Software Foundation, either version 3 of the License, or
//(at your option) any later version.
//
//src/basics/interval_dbl.cpp is distributed in the hope that it will be useful,
//but WITHOUT ANY WARRANTY; without even the implied warranty of
//MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
//GNU General Public License for more details.
//
//You should have received a copy of the GNU General Public License
//along with src/basics/interval_dbl.cpp.  If not, see <http://www.gnu.org/licenses/>.
//
// Copyright(C) Bertini2 Development Team
//
// See <http://www.gnu.org/licenses/> for a copy of the license,
// as well as COPYING.  Bertini2 is provided with permitted
// additional terms in the b2/licenses/ directory.

/**
 \file src/basics/interval_dbl.cpp

 \brief The floating-point approximate inverse of a matrix of complex doubles, compiled once (#635):
 interval_dbl.hpp reaches most of the library through system.hpp, and Eigen's LU with it.
 */

#include <Eigen/LU>

#include "bertini2/interval_dbl.hpp"

namespace bertini {

bool ApproximateInverse(Mat<complex_dbl> const& A, Mat<complex_dbl>& inverse, unsigned digits)
{
    (void)digits;
    if (A.rows() != A.cols())
        throw InvalidArgument("ApproximateInverse: the matrix is " + std::to_string(A.rows())
                                    + " by " + std::to_string(A.cols()) + ", not square.");
    const Eigen::Index n = A.rows();
    for (Eigen::Index ii = 0; ii < n; ++ii)
        for (Eigen::Index jj = 0; jj < n; ++jj)
            if (!std::isfinite(A(ii, jj).real()) || !std::isfinite(A(ii, jj).imag()))
                return false;
    if (n == 0)
    {
        inverse.resize(0, 0);
        return true;
    }
    Mat<complex_dbl> computed = Eigen::PartialPivLU<Mat<complex_dbl>>(A).inverse();
    for (Eigen::Index ii = 0; ii < n; ++ii)
        for (Eigen::Index jj = 0; jj < n; ++jj)
            if (!std::isfinite(computed(ii, jj).real()) || !std::isfinite(computed(ii, jj).imag()))
                return false;
    inverse.swap(computed);
    return true;
}

} // namespace bertini
