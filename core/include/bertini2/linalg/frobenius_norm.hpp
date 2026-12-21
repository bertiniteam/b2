//This file is part of Bertini 2.
//
//bertini2/linalg/frobenius_norm.hpp is free software: you can redistribute it and/or modify
//it under the terms of the GNU General Public License as published by
//the Free Software Foundation, either version 3 of the License, or
//(at your option) any later version.
//
//bertini2/linalg/frobenius_norm.hpp is distributed in the hope that it will be useful,
//but WITHOUT ANY WARRANTY; without even the implied warranty of
//MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
//GNU General Public License for more details.
//
//You should have received a copy of the GNU General Public License
//along with bertini2/linalg/frobenius_norm.hpp.  If not, see <http://www.gnu.org/licenses/>.
//
// silviana amethyst, university of wisconsin-eau claire

/**
 \file bertini2/linalg/frobenius_norm.hpp

 \brief The Frobenius norm of a matrix (the Euclidean norm of a vector), as a double, without
 allocating in multiple precision.

 The trackers take ||J|| of every Jacobian, on every Newton iteration and in the predictor, and the
 norms of a few vectors, and convert each to NumErrorT (double) at once.  Eigen's .norm() on
 complex_mp builds multiprecision temporaries for every entry: 8 allocations per entry, 215,169
 for a 164 x 164 Jacobian.  This class sums re^2 + im^2 with MPFR into preallocated scratch at the
 entries' own precision, takes the square root and rounds to double: the same quantity, to the
 last bits of the multiprecision sum (the summation order differs from Eigen's), and it allocates
 nothing once its scratch has the entries' precision.
*/

#ifndef BERTINI_LINALG_FROBENIUS_NORM_HPP
#define BERTINI_LINALG_FROBENIUS_NORM_HPP

#include "bertini2/eigen_extensions.hpp"

namespace bertini {
namespace linalg {

/**
 \class FrobeniusNorm

 \brief A reusable evaluator of the Frobenius norm (for a vector, the Euclidean norm), as a double.

 \tparam NumT The (complex) scalar type -- complex_dbl or complex_mp.  In double this is Eigen's
 .norm(); in multiple precision it sums squared magnitudes with MPFR on scratch it keeps.
*/
template<typename NumT>
class FrobeniusNorm
{
    using RealT = typename Eigen::NumTraits<NumT>::Real;
    static constexpr bool is_mp = !std::is_same<NumT, complex_dbl>::value;

public:
    /// \brief The Frobenius norm of M, rounded to double.
    /// \tparam Derived An Eigen matrix or vector type with stored entries (not an expression).
    /// \param M The matrix or vector.
    /// \return sqrt(sum over the entries of |m_ij|^2), as NumErrorT.
    template<typename Derived>
    NumErrorT operator()(Eigen::MatrixBase<Derived> const& M)
    {
        if constexpr (!is_mp)
            return NumErrorT(M.norm());
        else
        {
            if (M.size() == 0)
                return NumErrorT(0);
            const auto prec = Precision(M.coeff(0, 0));
            Precision(sum_, prec);
            Precision(square_, prec);
            mpfr_set_zero(sum_.backend().data(), 1);
            for (Eigen::Index j = 0; j < M.cols(); ++j)
                for (Eigen::Index i = 0; i < M.rows(); ++i)
                {
                    auto const& z = M.coeff(i, j).backend().data();
                    mpfr_sqr(square_.backend().data(), mpc_realref(z), MPFR_RNDN);
                    mpfr_add(sum_.backend().data(), sum_.backend().data(), square_.backend().data(), MPFR_RNDN);
                    mpfr_sqr(square_.backend().data(), mpc_imagref(z), MPFR_RNDN);
                    mpfr_add(sum_.backend().data(), sum_.backend().data(), square_.backend().data(), MPFR_RNDN);
                }
            mpfr_sqrt(sum_.backend().data(), sum_.backend().data(), MPFR_RNDN);
            return NumErrorT(mpfr_get_d(sum_.backend().data(), MPFR_RNDN));
        }
    }

private:
    RealT sum_;      ///< Running sum of squared magnitudes, then its square root.
    RealT square_;   ///< The square of one real or imaginary part.
};

} // namespace linalg
} // namespace bertini

#endif
