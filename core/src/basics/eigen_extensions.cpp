//This file is part of Bertini 2.
//
//src/basics/eigen_extensions.cpp is free software: you can redistribute it and/or modify
//it under the terms of the GNU General Public License as published by
//the Free Software Foundation, either version 3 of the License, or
//(at your option) any later version.
//
//src/basics/eigen_extensions.cpp is distributed in the hope that it will be useful,
//but WITHOUT ANY WARRANTY; without even the implied warranty of
//MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
//GNU General Public License for more details.
//
//You should have received a copy of the GNU General Public License
//along with src/basics/eigen_extensions.cpp.  If not, see <http://www.gnu.org/licenses/>.
//
// Copyright(C) Bertini2 Development Team
//
// See <http://www.gnu.org/licenses/> for a copy of the license,
// as well as COPYING.  Bertini2 is provided with permitted
// additional terms in the b2/licenses/ directory.

/**
 \file src/basics/eigen_extensions.cpp

 \brief The random orthonormal matrices, instantiated once for the types the library uses (#635).
 */

#include <Eigen/QR>

#include "bertini2/eigen_extensions.hpp"
#include "bertini2/random.hpp"

namespace bertini {

    template Mat<complex_dbl> RandomConjugateOrthonormalMatrix<complex_dbl>(unsigned int, unsigned int);
    template Mat<real_mp> RandomConjugateOrthonormalMatrix<real_mp>(unsigned int, unsigned int);
    template Mat<complex_mp> RandomConjugateOrthonormalMatrix<complex_mp>(unsigned int, unsigned int);

} // namespace bertini
