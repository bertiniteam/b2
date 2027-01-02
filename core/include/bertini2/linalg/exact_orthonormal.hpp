//This file is part of Bertini 2.
//
//b2/core/include/bertini2/linalg/exact_orthonormal.hpp is free software: you can redistribute it and/or modify
//it under the terms of the GNU General Public License as published by
//the Free Software Foundation, either version 3 of the License, or
//(at your option) any later version.
//
//b2/core/include/bertini2/linalg/exact_orthonormal.hpp is distributed in the hope that it will be useful,
//but WITHOUT ANY WARRANTY; without even the implied warranty of
//MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
//GNU General Public License for more details.
//
//You should have received a copy of the GNU General Public License
//along with b2/core/include/bertini2/linalg/exact_orthonormal.hpp.  If not, see <http://www.gnu.org/licenses/>.
//
// Copyright(C) Bertini2 Development Team
//
// See <http://www.gnu.org/licenses/> for a copy of the license,
// as well as COPYING.  Bertini2 is provided with permitted
// additional terms in the b2/licenses/ directory.


/**
\file bertini2/linalg/exact_orthonormal.hpp

\brief A random matrix with orthonormal rows or columns and exact rational entries (b2#670, b2#519).

A Householder reflection H = I - 2 v v^H / (v^H v) [Hou58; Mez07, eqs. (7.20), (7.22)] is orthogonal
(unitary) for every nonzero v, and when v is rational (Gaussian rational) so are H's entries.  A
product of such reflections is then orthogonal (unitary) exactly, and can be rounded to any
precision afterwards, or kept exact.  Building a random orthogonal matrix as a product of
Householder transformations with random vectors is Stewart's method [Ste80, abstract].

The matrix is built at the shape asked for, never cut out of a square one (b2#401: a square of the
longer side made an 8 x 4908 request cost a 4908 x 4908 factorization): the k = min(rows, cols)
vectors kept are the first k rows of H_1 ... H_k, each then multiplied by a random sign (real) or
a random unit Gaussian rational (complex).  The sign or phase is there because reflections (as a
QR factorization) fix each vector only up to one [Mez07, sect. 5, eq. (5.12); sect. 7, eq. (7.21)],
and without it a vector never has the other sign: a 1 x 1 draw would always be -1.  That is
O(k^2 * max(rows, cols)) operations on numbers whose size grows with k.  The vectors are the rows
when rows <= cols, and the columns otherwise.

Every number is drawn from the thread's pinned draw stream (b2rand/1, ADR-0044), so a seed
reproduces the matrix.  It is not drawn from the Haar measure, as Stewart's and Mezzadri's are:
our vectors are uniform on a cube, not normal, and the sign or phase is drawn rather than read off
a triangular factor.  It is a generic, perfectly conditioned matrix, which is what randomizing a
system asks of one.

Sources (what was checked is said of each):
- [Hou58] Alston S. Householder, "Unitary Triangularization of a Nonsymmetric Matrix", Journal of
  the ACM 5(4):339-342, October 1958.  doi:10.1145/320941.320947.  The bibliographic record was
  checked through Crossref; the paper itself was not read.
- [Ste80] G. W. Stewart, "The Efficient Generation of Random Orthogonal Matrices with an
  Application to Condition Estimators", SIAM Journal on Numerical Analysis 17(3):403-409, June
  1980.  doi:10.1137/0717034.  The record and the abstract were checked through Crossref: "The
  random matrices are expressed as products of n - 1 Householder transformations, which can be
  computed in O(n^2) time."  The paper itself was not read.
- [Mez07] Francesco Mezzadri, "How to generate random matrices from the classical compact groups",
  Notices of the AMS 54 (2007) 592-604, arXiv:math-ph/0609050.  Read in its arXiv version 2;
  the journal reference is as arXiv gives it.  Sect. 5 (eq. (5.12): Q times the diagonal of
  r_jj / |r_jj| is Haar distributed) and sect. 7 (eqs. (7.20)-(7.22): the reflection, and the
  random signs of R's diagonal that it leaves).
*/

#pragma once

#include "bertini2/mpfr_extensions.hpp"
#include "bertini2/mpfr_complex.hpp"
#include "bertini2/records/derive.hpp"
#include "bertini2/eigen_extensions.hpp"

#include <algorithm>
#include <vector>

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


    /**
    \brief The bound of the entries of a reflection's vector: each is an integer uniform on
    [-2^53, 2^53].  A reflection does not change when its vector is scaled, so integers serve as
    well as rationals, and keep the arithmetic in integers.

    \return 2^53.
    */
    inline mpz_int ReflectionEntryBound()
    {
        return mpz_int(1) << 53;
    }


    /**
    \brief A random rows x cols matrix with exact rational entries, whose rows are orthonormal when
    rows <= cols and whose columns are orthonormal otherwise: orthogonal (real) or unitary (complex)
    when square.

    Draws, from the thread's draw stream, in this order: for each of the k = min(rows, cols)
    reflections, each entry of its vector v of length max(rows, cols), the real part and then
    (complex only) the imaginary part, each IntSymmetric(2^53) (a v of zeros is drawn again); then
    for each of the k vectors, its sign (real: Bits(1)) or its phase (complex: p and q, each
    IntSymmetric(2^26), drawn again when both are 0, giving the unit ((p^2 - q^2) + 2 p q i) /
    (p^2 + q^2)).

    Each vector is held as Gaussian integers over one integer denominator, so a reflection is
    integer multiplications and additions only: with n = v^H v, a row N / d becomes
    (n N - 2 (N . v) conj(v)) / (n d).  Each entry is reduced to lowest terms once, at the end.

    \param rows The number of rows.
    \param cols The number of columns.
    \param real Whether the matrix is real or complex.
    \return The entries, row by row: entry (i, j) at index i*cols + j.  A real matrix's entries
            have imaginary part 0.
    */
    inline std::vector<GaussianRational> RandomExactOrthonormal(unsigned rows, unsigned cols, bool real)
    {
        unsigned const k = std::min(rows, cols);
        unsigned const m = std::max(rows, cols);
        auto& stream = records::ThreadDrawStream();
        mpz_int const bound = ReflectionEntryBound();

        // k vectors of length m, the first k rows of the identity: numerators (re, im) and a denominator each
        std::vector<mpz_int> re(static_cast<size_t>(k) * m, mpz_int(0)), im(real ? 0 : static_cast<size_t>(k) * m, mpz_int(0));
        std::vector<mpz_int> denominator(k, mpz_int(1));
        for (unsigned i = 0; i < k; ++i)
            re[static_cast<size_t>(i) * m + i] = 1;

        std::vector<mpz_int> v_re(m), v_im(real ? 0 : m);
        mpz_int dot_re, dot_im, n, t;
        for (unsigned r = 0; r < k; ++r)
        {
            do
            {
                n = 0;
                for (unsigned j = 0; j < m; ++j)
                {
                    // the real part, then the imaginary part: separate statements (draw order is a contract)
                    v_re[j] = stream.IntSymmetric(bound);
                    n += v_re[j] * v_re[j];
                    if (!real)
                    {
                        v_im[j] = stream.IntSymmetric(bound);
                        n += v_im[j] * v_im[j];
                    }
                }
            } while (n == 0);

            // each row N / d becomes N H / d = (n N - 2 (N . v) conj(v)) / (n d)
            for (unsigned i = 0; i < k; ++i)
            {
                mpz_int* const row_re = &re[static_cast<size_t>(i) * m];
                mpz_int* const row_im = real ? nullptr : &im[static_cast<size_t>(i) * m];
                dot_re = 0;
                dot_im = 0;
                for (unsigned j = 0; j < m; ++j)
                {
                    if (real)
                        dot_re += row_re[j] * v_re[j];
                    else
                    {
                        dot_re += row_re[j] * v_re[j] - row_im[j] * v_im[j];
                        dot_im += row_re[j] * v_im[j] + row_im[j] * v_re[j];
                    }
                }
                dot_re *= 2;
                dot_im *= 2;
                for (unsigned j = 0; j < m; ++j)
                {
                    // (dot_re + i dot_im)(v_re - i v_im)
                    if (real)
                    {
                        t = dot_re * v_re[j];
                        row_re[j] *= n;
                        row_re[j] -= t;
                    }
                    else
                    {
                        t = dot_re * v_re[j] + dot_im * v_im[j];
                        row_re[j] *= n;
                        row_re[j] -= t;
                        t = dot_im * v_re[j] - dot_re * v_im[j];
                        row_im[j] *= n;
                        row_im[j] -= t;
                    }
                }
                denominator[i] *= n;
            }
        }

        // a random sign or phase for each vector
        mpz_int const phase_bound = mpz_int(1) << 26;
        for (unsigned i = 0; i < k; ++i)
        {
            mpz_int* const row_re = &re[static_cast<size_t>(i) * m];
            if (real)
            {
                if (stream.Bits(1) != 0)
                    for (unsigned j = 0; j < m; ++j)
                        row_re[j] = -row_re[j];
                continue;
            }
            mpz_int* const row_im = &im[static_cast<size_t>(i) * m];
            mpz_int p, q;
            do
            {
                p = stream.IntSymmetric(phase_bound);
                q = stream.IntSymmetric(phase_bound);
            } while (p == 0 && q == 0);
            mpz_int const u_re = p * p - q * q, u_im = 2 * p * q;
            for (unsigned j = 0; j < m; ++j)
            {
                mpz_int const a = row_re[j] * u_re - row_im[j] * u_im;
                mpz_int const b = row_re[j] * u_im + row_im[j] * u_re;
                row_re[j] = a;
                row_im[j] = b;
            }
            denominator[i] *= p * p + q * q;
        }

        // the entries in lowest terms; the vectors are the rows when rows <= cols, else the columns
        std::vector<GaussianRational> Q(static_cast<size_t>(rows) * cols);
        for (unsigned i = 0; i < k; ++i)
            for (unsigned j = 0; j < m; ++j)
            {
                size_t const from = static_cast<size_t>(i) * m + j;
                GaussianRational entry{mpq_rational(re[from], denominator[i]),
                                       real ? mpq_rational(0) : mpq_rational(im[from], denominator[i])};
                size_t const to = rows <= cols ? static_cast<size_t>(i) * cols + j : static_cast<size_t>(j) * cols + i;
                Q[to] = std::move(entry);
            }
        return Q;
    }


    /**
    \brief An exact matrix, as RandomExactOrthonormal gives one, rounded to the current default
    precision.

    \tparam T real_mp, which takes each entry's real part, or complex_mp.
    \param Q The entries, row by row.
    \param rows The number of rows.
    \param cols The number of columns.
    \return The matrix, each entry the exact one correctly rounded.
    \see RandomExactOrthonormal
    */
    template <typename T>
    Mat<T> RoundExactOrthonormal(std::vector<GaussianRational> const& Q, unsigned rows, unsigned cols)
    {
        Mat<T> M(rows, cols);
        for (unsigned i = 0; i < rows; ++i)
            for (unsigned j = 0; j < cols; ++j)
            {
                auto const& q = Q[static_cast<size_t>(i) * cols + j];
                if constexpr (std::is_same<T, real_mp>::value)
                    M(i, j) = real_mp(q.real);
                else
                    M(i, j) = T(real_mp(q.real), real_mp(q.imag));
            }
        return M;
    }

}} // namespaces
