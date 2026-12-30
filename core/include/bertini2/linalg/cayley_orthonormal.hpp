//This file is part of Bertini 2.
//
//b2/core/include/bertini2/linalg/cayley_orthonormal.hpp is free software: you can redistribute it and/or modify
//it under the terms of the GNU General Public License as published by
//the Free Software Foundation, either version 3 of the License, or
//(at your option) any later version.
//
//b2/core/include/bertini2/linalg/cayley_orthonormal.hpp is distributed in the hope that it will be useful,
//but WITHOUT ANY WARRANTY; without even the implied warranty of
//MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
//GNU General Public License for more details.
//
//You should have received a copy of the GNU General Public License
//along with b2/core/include/bertini2/linalg/cayley_orthonormal.hpp.  If not, see <http://www.gnu.org/licenses/>.
//
// Copyright(C) Bertini2 Development Team
//
// See <http://www.gnu.org/licenses/> for a copy of the license,
// as well as COPYING.  Bertini2 is provided with permitted
// additional terms in the b2/licenses/ directory.

/**
\file bertini2/linalg/cayley_orthonormal.hpp

\brief A random orthogonal or unitary matrix with exact rational entries, by the Cayley transform (b2#670).

For a skew-symmetric real matrix A (A^T = -A), or a skew-Hermitian complex one (A^H = -A), the
matrix I + A is invertible and Q = (I + A)^{-1} (I - A) is orthogonal, or unitary.  With A's
entries rational, Q's are rational too (Gaussian rationals in the complex case), so Q is orthonormal
exactly, and can be rounded to any precision afterwards.  The entries of A are drawn from the
thread's pinned draw stream (b2rand/1, ADR-0044), so a seed reproduces Q.

A matrix made this way has no eigenvalue -1, so it is not drawn from the Haar measure; it is a
generic, perfectly conditioned matrix, which is what randomizing a system asks of one.  What it adds
to RandomConjugateOrthonormalMatrix, which factors a floating-point draw at one precision, is
exactness: it is orthonormal at every precision it is rounded to, and can be kept exact.
*/

#pragma once

#include "bertini2/mpfr_extensions.hpp"
#include "bertini2/mpfr_complex.hpp"
#include "bertini2/records/derive.hpp"
#include "bertini2/common/error.hpp"
#include "bertini2/eigen_extensions.hpp"

#include <vector>
#include <utility>

namespace bertini {
namespace linalg {

    /// \brief A Gaussian rational: a complex number whose two parts are exact rationals.
    struct GaussianRational
    {
        mpq_rational real; ///< The real part.
        mpq_rational imag; ///< The imaginary part.

        /// \brief Whether the number is zero.
        bool IsZero() const { return real == 0 && imag == 0; }
    };

    namespace detail_cayley {

        /// \brief The difference of two Gaussian rationals.
        /// \param a The minuend.
        /// \param b The subtrahend.
        /// \return a - b.
        inline GaussianRational Sub(GaussianRational const& a, GaussianRational const& b)
        {
            return {mpq_rational(a.real - b.real), mpq_rational(a.imag - b.imag)};
        }

        /// \brief The product of two Gaussian rationals.
        /// \param a One factor.
        /// \param b The other.
        /// \return a * b.
        inline GaussianRational Mul(GaussianRational const& a, GaussianRational const& b)
        {
            return {mpq_rational(a.real * b.real - a.imag * b.imag), mpq_rational(a.real * b.imag + a.imag * b.real)};
        }

        /// \brief The quotient of two Gaussian rationals.
        /// \param a The dividend.
        /// \param b The divisor, not zero.
        /// \return a / b.
        inline GaussianRational Div(GaussianRational const& a, GaussianRational const& b)
        {
            mpq_rational const d = b.real * b.real + b.imag * b.imag;
            return {mpq_rational((a.real * b.real + a.imag * b.imag) / d), mpq_rational((a.imag * b.real - a.real * b.imag) / d)};
        }

    } // namespace detail_cayley


    /**
    \brief The denominator of the entries of the random skew matrix: they are dyadic rationals k / 2^53
    with |k| <= 2^53, uniform on [-1, 1] at the resolution of a double.

    \return 2^53.
    */
    inline mpz_int CayleyEntryDenominator()
    {
        return mpz_int(1) << 53;
    }


    /**
    \brief A random n x n orthogonal (real) or unitary (complex) matrix with exact rational entries.

    Q = (I + A)^{-1} (I - A) for a random skew-symmetric (real) or skew-Hermitian (complex) A, solved
    exactly by Gauss-Jordan elimination over the rationals.  A's free entries are drawn from the
    thread's draw stream in this order: for each row i and each column j > i, the real part of
    A(i, j), then (complex only) its imaginary part; then (complex only) the imaginary part of each
    diagonal entry A(i, i), in order of i.  Each is IntSymmetric(2^53) / 2^53.

    \param n The size of the matrix.
    \param real Whether the matrix is real (orthogonal) or complex (unitary).
    \return The entries of Q, row by row: entry (i, j) at index i*n + j.  A real matrix's entries
            have imaginary part 0.

    The entries' numerators and denominators grow with n (their common denominator divides
    det(I + A)), so the exact matrix costs O(n^3) operations on numbers of O(n) words.
    */
    inline std::vector<GaussianRational> RandomCayleyOrthonormal(unsigned n, bool real)
    {
        using detail_cayley::Sub;
        using detail_cayley::Mul;
        using detail_cayley::Div;

        auto& stream = records::ThreadDrawStream();
        mpz_int const denominator = CayleyEntryDenominator();
        auto draw = [&]() { return mpq_rational(stream.IntSymmetric(denominator), denominator); };

        std::vector<GaussianRational> A(static_cast<size_t>(n) * n);
        auto at = [n](std::vector<GaussianRational>& M, unsigned i, unsigned j) -> GaussianRational& { return M[static_cast<size_t>(i) * n + j]; };

        for (unsigned i = 0; i < n; ++i)
            for (unsigned j = i + 1; j < n; ++j)
            {
                mpq_rational const re = draw();
                mpq_rational const im = real ? mpq_rational(0) : draw();
                at(A, i, j) = {re, im};
                at(A, j, i) = {mpq_rational(-re), im};          // -conj(a + ib) = -a + ib
            }
        if (!real)
            for (unsigned i = 0; i < n; ++i)
                at(A, i, i) = {mpq_rational(0), draw()};         // pure imaginary diagonal

        // the augmented system [I + A | I - A], reduced to [I | Q]
        std::vector<GaussianRational> L(A.size()), R(A.size());
        for (unsigned i = 0; i < n; ++i)
            for (unsigned j = 0; j < n; ++j)
            {
                GaussianRational const& a = at(A, i, j);
                mpq_rational const one(i == j ? 1 : 0);
                at(L, i, j) = {mpq_rational(one + a.real), a.imag};
                at(R, i, j) = {mpq_rational(one - a.real), mpq_rational(-a.imag)};
            }

        for (unsigned col = 0; col < n; ++col)
        {
            unsigned pivot = col;
            while (pivot < n && at(L, pivot, col).IsZero())
                ++pivot;
            if (pivot == n)                                     // I + A is invertible for skew A
                throw InternalError("RandomCayleyOrthonormal: I + A is singular, which a skew matrix cannot make it");
            if (pivot != col)
                for (unsigned j = 0; j < n; ++j)
                {
                    std::swap(at(L, pivot, j), at(L, col, j));
                    std::swap(at(R, pivot, j), at(R, col, j));
                }

            GaussianRational const p = at(L, col, col);
            for (unsigned j = 0; j < n; ++j)
            {
                at(L, col, j) = Div(at(L, col, j), p);
                at(R, col, j) = Div(at(R, col, j), p);
            }
            for (unsigned i = 0; i < n; ++i)
            {
                if (i == col || at(L, i, col).IsZero())
                    continue;
                GaussianRational const factor = at(L, i, col);
                for (unsigned j = 0; j < n; ++j)
                {
                    at(L, i, j) = Sub(at(L, i, j), Mul(factor, at(L, col, j)));
                    at(R, i, j) = Sub(at(R, i, j), Mul(factor, at(R, col, j)));
                }
            }
        }
        return R;
    }


    /**
    \brief An exact square matrix, as RandomCayleyOrthonormal gives one, rounded to the current
    default precision.

    \tparam T real_mp, which takes each entry's real part, or complex_mp.
    \param Q The entries, row by row.
    \param n The size of the matrix.
    \return The matrix, each entry the exact one correctly rounded.
    \see RandomCayleyOrthonormal
    */
    template <typename T>
    Mat<T> RoundCayleyOrthonormal(std::vector<GaussianRational> const& Q, unsigned n)
    {
        Mat<T> M(n, n);
        for (unsigned i = 0; i < n; ++i)
            for (unsigned j = 0; j < n; ++j)
            {
                auto const& q = Q[static_cast<size_t>(i) * n + j];
                if constexpr (std::is_same<T, real_mp>::value)
                    M(i, j) = real_mp(q.real);
                else
                    M(i, j) = T(real_mp(q.real), real_mp(q.imag));
            }
        return M;
    }

}} // namespaces
