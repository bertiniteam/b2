//This file is part of Bertini 2.
//
//bertini2/linalg/singular_values.hpp is free software: you can redistribute it and/or modify
//it under the terms of the GNU General Public License as published by
//the Free Software Foundation, either version 3 of the License, or
//(at your option) any later version.
//
//bertini2/linalg/singular_values.hpp is distributed in the hope that it will be useful,
//but WITHOUT ANY WARRANTY; without even the implied warranty of
//MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
//GNU General Public License for more details.
//
//You should have received a copy of the GNU General Public License
//along with bertini2/linalg/singular_values.hpp.  If not, see <http://www.gnu.org/licenses/>.
//
// silviana amethyst, university of wisconsin-eau claire

/**
 \file bertini2/linalg/singular_values.hpp

 \brief The singular values of a complex matrix, with a workspace that is kept across calls.

 In multiple precision, Eigen's generic JacobiSVD allocates a multiprecision temporary for nearly
 every scalar operation.  The singular values of the Jacobian at each endpoint of a zero-dimensional
 solve were taken with it: 8.4 ms per endpoint at 11 x 11 and 16 digits, about 5.9 million
 allocations at 30 x 30.

 This class computes them by one-sided (Hestenes) Jacobi rotations on a copy of the matrix: rotate
 pairs of columns until every pair is orthogonal to working precision; the singular values are then
 the columns' norms.  Every operation is an MPFR call on storage the class owns, so once the workspace
 has the matrix's size and precision a call allocates nothing (a test requires it).  One-sided Jacobi
 computes each singular value to within a small multiple of the unit roundoff times the largest, as
 two-sided Jacobi does, so the values agree with Eigen's to that accuracy, not bit for bit.

 In double, the class uses Eigen's JacobiSVD, which allocates nothing per scalar operation and uses
 Eigen's vectorized kernels.
*/

#ifndef BERTINI_LINALG_SINGULAR_VALUES_HPP
#define BERTINI_LINALG_SINGULAR_VALUES_HPP

#include "bertini2/eigen_extensions.hpp"

#include <Eigen/SVD>

#include <algorithm>
#include <numeric>
#include <vector>

namespace bertini {
namespace linalg {

/**
 \class SingularValues

 \brief The singular values of a complex matrix, largest first, in multiple precision by one-sided
 Jacobi rotations on a workspace kept across calls.

 \tparam NumT The complex scalar type: complex_mp here, complex_dbl in the specialization.

 A matrix with fewer rows than columns is handled through its conjugate transpose, which has the
 same singular values.  An m x n matrix has min(m, n) singular values.  Every entry of the matrix
 must have one precision, as the trackers' matrices do; the work is done at that precision.
*/
template<typename NumT>
class SingularValues
{
    using RealT = typename Eigen::NumTraits<NumT>::Real;

public:
    /// \brief The singular values of A, largest first, at A's precision.
    /// \param A The matrix.  Its entries must all have one precision.
    /// \return The min(rows, cols) singular values, held by this object until the next call.
    Vec<RealT> const& Compute(Mat<NumT> const& A)
    {
        const bool adjoint = A.rows() < A.cols();
        const unsigned rows = static_cast<unsigned>(adjoint ? A.cols() : A.rows());
        const unsigned cols = static_cast<unsigned>(adjoint ? A.rows() : A.cols());
        if (cols == 0)
        {
            sigma_.resize(0);
            return sigma_;
        }

        Prepare(rows, cols, mpfr_get_prec(mpc_realref(A(0, 0).backend().data())));

        // the working copy: A, or its conjugate transpose, so that it has at least as many rows as columns
        for (unsigned j = 0; j < cols; ++j)
            for (unsigned i = 0; i < rows; ++i)
            {
                if (adjoint)
                    mpc_conj(w_(i, j).backend().data(), A(j, i).backend().data(), MPC_RNDNN);
                else
                    mpc_set(w_(i, j).backend().data(), A(i, j).backend().data(), MPC_RNDNN);
            }

        Rotate();

        // the singular values are the columns' norms, largest first; order indices rather than
        // move multiprecision numbers around
        for (unsigned j = 0; j < cols; ++j)
            SquaredColumnNorm(norm2_[j], j);
        std::iota(order_.begin(), order_.end(), 0u);
        std::sort(order_.begin(), order_.end(), [this](unsigned a, unsigned b)
                  { return mpfr_greater_p(norm2_[a].backend().data(), norm2_[b].backend().data()) != 0; });
        for (unsigned k = 0; k < cols; ++k)
            mpfr_sqrt(sigma_(k).backend().data(), norm2_[order_[k]].backend().data(), MPFR_RNDN);
        return sigma_;
    }

    /// \brief The number of sweeps over all pairs of columns the last Compute took (the last one rotating none).
    /// \return The count.
    unsigned NumSweeps() const { return sweeps_; }

private:
    /// \brief Size the workspace for a rows x cols working copy and set every number in it to bits of
    /// precision; nothing is allocated when both are already so.
    /// \param rows The working copy's rows (at least cols).
    /// \param cols The working copy's columns.
    /// \param bits The precision, in bits.
    void Prepare(unsigned rows, unsigned cols, mpfr_prec_t bits)
    {
        if (rows != rows_ || cols != cols_)
        {
            rows_ = rows;
            cols_ = cols;
            w_.resize(rows, cols);
            norm2_.resize(cols);
            sigma_.resize(cols);
            order_.resize(cols);
            bits_ = 0;   // the new storage is at the thread's precision: set it below
        }
        if (bits != bits_)
        {
            bits_ = bits;
            for (unsigned j = 0; j < cols_; ++j)
                for (unsigned i = 0; i < rows_; ++i)
                    mpc_set_prec(w_(i, j).backend().data(), bits);
            for (auto & x : norm2_)
                mpfr_set_prec(x.backend().data(), bits);
            for (unsigned k = 0; k < cols_; ++k)
                mpfr_set_prec(sigma_(k).backend().data(), bits);
            for (RealT* x : {&alpha_, &beta_, &gamma_re_, &gamma_im_, &gamma_abs_, &zeta_, &t_, &c_, &s_,
                             &u_re_, &u_im_, &v_re_, &v_im_, &new_re_, &new_im_, &product_, &bound_, &tol2_})
                mpfr_set_prec(x->backend().data(), bits);
        }
        // a pair of columns is orthogonal enough when |gamma| <= tol sqrt(alpha beta), with
        // tol = sqrt(rows) times the unit roundoff 2^-bits (as LAPACK's zgesvj): tol^2 = rows 2^(-2 bits)
        mpfr_set_ui_2exp(tol2_.backend().data(), rows_, -2 * bits_, MPFR_RNDN);
    }

    /// \brief Sweep over all pairs of columns, rotating each pair that is not orthogonal enough, until a
    /// sweep rotates none (or a generous cap on sweeps is reached; Jacobi converges quadratically).
    void Rotate()
    {
        constexpr unsigned max_sweeps = 100;
        for (sweeps_ = 1; sweeps_ <= max_sweeps; ++sweeps_)
        {
            bool rotated = false;
            for (unsigned p = 0; p + 1 < cols_; ++p)
                for (unsigned q = p + 1; q < cols_; ++q)
                    rotated |= RotatePair(p, q);
            if (!rotated)
                return;
        }
        sweeps_ = max_sweeps;
    }

    /// \brief Make columns p and q orthogonal by a rotation, if they are not orthogonal enough already.
    ///
    /// With alpha = |w_p|^2, beta = |w_q|^2 and gamma = w_p^H w_q, scaling w_q by the unit u = conj(gamma)/|gamma|
    /// makes their inner product |gamma|, real, without changing any singular value (it multiplies the matrix
    /// on the right by a unitary diagonal).  Then the real rotation that diagonalizes [[alpha, |gamma|],
    /// [|gamma|, beta]] (Golub and Van Loan, the symmetric Schur decomposition of a 2x2 block) makes them
    /// orthogonal:  zeta = (beta - alpha) / (2 |gamma|), t = sign(zeta) / (|zeta| + sqrt(1 + zeta^2)),
    /// c = 1 / sqrt(1 + t^2), s = c t, and w_p <- c w_p - s u w_q, w_q <- s w_p + c u w_q.
    /// \param p The first column.
    /// \param q The second column, q > p.
    /// \return Whether a rotation was made.
    bool RotatePair(unsigned p, unsigned q)
    {
        auto* alpha = alpha_.backend().data();
        auto* beta = beta_.backend().data();
        auto* g_re = gamma_re_.backend().data();
        auto* g_im = gamma_im_.backend().data();
        auto* g_abs = gamma_abs_.backend().data();
        auto* prod = product_.backend().data();
        auto* bound = bound_.backend().data();

        SquaredColumnNorm(alpha_, p);
        SquaredColumnNorm(beta_, q);
        if (mpfr_zero_p(alpha) || mpfr_zero_p(beta))
            return false;

        // gamma = sum over i of conj(w_ip) w_iq
        mpfr_set_zero(g_re, 1);
        mpfr_set_zero(g_im, 1);
        for (unsigned i = 0; i < rows_; ++i)
        {
            auto* p_re = mpc_realref(w_(i, p).backend().data());
            auto* p_im = mpc_imagref(w_(i, p).backend().data());
            auto* q_re = mpc_realref(w_(i, q).backend().data());
            auto* q_im = mpc_imagref(w_(i, q).backend().data());
            mpfr_mul(prod, p_re, q_re, MPFR_RNDN);  mpfr_add(g_re, g_re, prod, MPFR_RNDN);
            mpfr_mul(prod, p_im, q_im, MPFR_RNDN);  mpfr_add(g_re, g_re, prod, MPFR_RNDN);
            mpfr_mul(prod, p_re, q_im, MPFR_RNDN);  mpfr_add(g_im, g_im, prod, MPFR_RNDN);
            mpfr_mul(prod, p_im, q_re, MPFR_RNDN);  mpfr_sub(g_im, g_im, prod, MPFR_RNDN);
        }

        // orthogonal enough: |gamma|^2 <= tol^2 alpha beta
        mpfr_sqr(g_abs, g_re, MPFR_RNDN);
        mpfr_sqr(prod, g_im, MPFR_RNDN);
        mpfr_add(g_abs, g_abs, prod, MPFR_RNDN);
        mpfr_mul(bound, tol2_.backend().data(), alpha, MPFR_RNDN);
        mpfr_mul(bound, bound, beta, MPFR_RNDN);
        if (mpfr_lessequal_p(g_abs, bound))
            return false;
        mpfr_sqrt(g_abs, g_abs, MPFR_RNDN);

        auto* zeta = zeta_.backend().data();
        auto* t = t_.backend().data();
        auto* c = c_.backend().data();
        auto* s = s_.backend().data();
        auto* u_re = u_re_.backend().data();
        auto* u_im = u_im_.backend().data();

        mpfr_sub(zeta, beta, alpha, MPFR_RNDN);
        mpfr_div(zeta, zeta, g_abs, MPFR_RNDN);
        mpfr_div_2ui(zeta, zeta, 1, MPFR_RNDN);
        if (mpfr_zero_p(zeta))
            mpfr_set_ui(t, 1, MPFR_RNDN);
        else
        {
            mpfr_sqr(prod, zeta, MPFR_RNDN);
            mpfr_add_ui(prod, prod, 1, MPFR_RNDN);
            mpfr_sqrt(prod, prod, MPFR_RNDN);
            mpfr_abs(t, zeta, MPFR_RNDN);
            mpfr_add(t, t, prod, MPFR_RNDN);
            mpfr_ui_div(t, 1, t, MPFR_RNDN);
            if (mpfr_sgn(zeta) < 0)
                mpfr_neg(t, t, MPFR_RNDN);
        }
        mpfr_sqr(c, t, MPFR_RNDN);
        mpfr_add_ui(c, c, 1, MPFR_RNDN);
        mpfr_rec_sqrt(c, c, MPFR_RNDN);
        mpfr_mul(s, c, t, MPFR_RNDN);
        mpfr_div(u_re, g_re, g_abs, MPFR_RNDN);
        mpfr_div(u_im, g_im, g_abs, MPFR_RNDN);
        mpfr_neg(u_im, u_im, MPFR_RNDN);

        auto* v_re = v_re_.backend().data();
        auto* v_im = v_im_.backend().data();
        auto* new_re = new_re_.backend().data();
        auto* new_im = new_im_.backend().data();
        for (unsigned i = 0; i < rows_; ++i)
        {
            auto* p_re = mpc_realref(w_(i, p).backend().data());
            auto* p_im = mpc_imagref(w_(i, p).backend().data());
            auto* q_re = mpc_realref(w_(i, q).backend().data());
            auto* q_im = mpc_imagref(w_(i, q).backend().data());

            // v = u w_iq
            mpfr_mul(v_re, u_re, q_re, MPFR_RNDN);  mpfr_mul(prod, u_im, q_im, MPFR_RNDN);  mpfr_sub(v_re, v_re, prod, MPFR_RNDN);
            mpfr_mul(v_im, u_re, q_im, MPFR_RNDN);  mpfr_mul(prod, u_im, q_re, MPFR_RNDN);  mpfr_add(v_im, v_im, prod, MPFR_RNDN);

            // new w_ip = c w_ip - s v, kept aside while w_ip is still needed
            mpfr_mul(new_re, c, p_re, MPFR_RNDN);  mpfr_mul(prod, s, v_re, MPFR_RNDN);  mpfr_sub(new_re, new_re, prod, MPFR_RNDN);
            mpfr_mul(new_im, c, p_im, MPFR_RNDN);  mpfr_mul(prod, s, v_im, MPFR_RNDN);  mpfr_sub(new_im, new_im, prod, MPFR_RNDN);

            // new w_iq = s w_ip + c v, written over w_iq, which v already holds
            mpfr_mul(q_re, s, p_re, MPFR_RNDN);  mpfr_mul(prod, c, v_re, MPFR_RNDN);  mpfr_add(q_re, q_re, prod, MPFR_RNDN);
            mpfr_mul(q_im, s, p_im, MPFR_RNDN);  mpfr_mul(prod, c, v_im, MPFR_RNDN);  mpfr_add(q_im, q_im, prod, MPFR_RNDN);

            mpfr_swap(p_re, new_re);
            mpfr_swap(p_im, new_im);
        }
        return true;
    }

    /// \brief out = the squared norm of column j of the working copy.
    /// \param[out] out Receives the sum of |w_ij|^2.
    /// \param j The column.
    void SquaredColumnNorm(RealT & out, unsigned j)
    {
        auto* o = out.backend().data();
        auto* prod = product_.backend().data();
        mpfr_set_zero(o, 1);
        for (unsigned i = 0; i < rows_; ++i)
        {
            mpfr_sqr(prod, mpc_realref(w_(i, j).backend().data()), MPFR_RNDN);  mpfr_add(o, o, prod, MPFR_RNDN);
            mpfr_sqr(prod, mpc_imagref(w_(i, j).backend().data()), MPFR_RNDN);  mpfr_add(o, o, prod, MPFR_RNDN);
        }
    }

    unsigned rows_ = 0;            ///< Rows of the working copy (at least cols_).
    unsigned cols_ = 0;            ///< Columns of the working copy: the number of singular values.
    mpfr_prec_t bits_ = 0;         ///< The precision of the workspace, in bits (0: not yet set).
    unsigned sweeps_ = 0;          ///< Sweeps the last Compute took.
    Mat<NumT> w_;                  ///< The working copy, rotated in place.
    std::vector<RealT> norm2_;     ///< Squared column norms after the rotations.
    std::vector<unsigned> order_;  ///< Column indices in decreasing order of norm.
    Vec<RealT> sigma_;             ///< The singular values, largest first.
    RealT alpha_;                  ///< Scratch: |w_p|^2.
    RealT beta_;                   ///< Scratch: |w_q|^2.
    RealT gamma_re_;               ///< Scratch: the real part of w_p^H w_q.
    RealT gamma_im_;               ///< Scratch: the imaginary part of w_p^H w_q.
    RealT gamma_abs_;              ///< Scratch: |w_p^H w_q| (first its square).
    RealT zeta_;                   ///< Scratch: (beta - alpha) / (2 |gamma|).
    RealT t_;                      ///< Scratch: the rotation's tangent.
    RealT c_;                      ///< Scratch: the rotation's cosine.
    RealT s_;                      ///< Scratch: the rotation's sine.
    RealT u_re_;                   ///< Scratch: the real part of the unit conj(gamma) / |gamma|.
    RealT u_im_;                   ///< Scratch: the imaginary part of that unit.
    RealT v_re_;                   ///< Scratch: the real part of u w_iq.
    RealT v_im_;                   ///< Scratch: the imaginary part of u w_iq.
    RealT new_re_;                 ///< Scratch: the real part of the new w_ip.
    RealT new_im_;                 ///< Scratch: the imaginary part of the new w_ip.
    RealT product_;                ///< Scratch: one real product.
    RealT bound_;                  ///< Scratch: tol^2 alpha beta.
    RealT tol2_;                   ///< The square of the orthogonality tolerance.
};


/**
 \brief Double precision: the same interface over Eigen's JacobiSVD, which in double allocates nothing
 per scalar operation and uses Eigen's vectorized kernels.
*/
template<>
class SingularValues<complex_dbl>
{
public:
    /// \brief The singular values of A, largest first.
    /// \param A The matrix.
    /// \return The min(rows, cols) singular values, held by this object until the next call.
    Vec<double> const& Compute(Mat<complex_dbl> const& A)
    {
        svd_.compute(A);
        sigma_ = svd_.singularValues();
        return sigma_;
    }

private:
    Eigen::JacobiSVD<Mat<complex_dbl>> svd_;  ///< Eigen's decomposition, kept across calls.
    Vec<double> sigma_;                       ///< The singular values, largest first.
};

} // namespace linalg
} // namespace bertini

#endif
