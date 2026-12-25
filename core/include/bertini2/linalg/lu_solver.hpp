//This file is part of Bertini 2.
//
//bertini2/linalg/lu_solver.hpp is free software: you can redistribute it and/or modify
//it under the terms of the GNU General Public License as published by
//the Free Software Foundation, either version 3 of the License, or
//(at your option) any later version.
//
//bertini2/linalg/lu_solver.hpp is distributed in the hope that it will be useful,
//but WITHOUT ANY WARRANTY; without even the implied warranty of
//MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
//GNU General Public License for more details.
//
//You should have received a copy of the GNU General Public License
//along with bertini2/linalg/lu_solver.hpp.  If not, see <http://www.gnu.org/licenses/>.
//
// silviana amethyst, university of wisconsin-eau claire

/**
 \file bertini2/linalg/lu_solver.hpp

 \brief A stateful partial-pivot LU solver that owns precision-adjustable temporary banks.

 Eigen's generic dense LU allocates one multiprecision temporary per elementary scalar
 operation -- O(N^3) heap allocations (mpc_init2 / mpc_clear, plus the per-alloc MPFR
 get_memory_functions fetch, the thread-local working-precision read, and the mimalloc
 ownership check) per factorization.  For runtime-precision mpc that allocation churn is
 a large fraction of the cost and it scales with N^3.

 This class factors in place on preallocated scratch, and in multiple precision a Factor and
 a Solve allocate nothing once the workspace exists (measured with a counting GMP allocator;
 a test requires it).  Eigen's makes O(N^3) allocations.  Three operations allocate inside
 MPC and are avoided: a product formed in place (2 per call), abs (12 per call, in the pivot
 search) and mpc_div (12 per call, for the pivots' reciprocals); so are the multiprecision
 temporaries of LUPartialPivotDecompositionSuccessful (about 16 per diagonal entry).  The only
 allocations left are when the size, the precision or the thread precision changes.  It owns its
 workspace across calls and exposes a Precision(n) setter so the owner (a Newton corrector /
 predictor) can move it up and down in precision the way the AMP tracker and endgames
 re-precision their scratch -- see NewtonCorrector::Precision(unsigned).

 The products in the inner loops are formed as `t_ = a * b`, never as `t_ = a; t_ *= b`.
 The second form has MPC multiply into one of its own operands, which it does through a
 temporary: two allocations per multiply-subtract, 3.2 million per factor+solve at N = 164,
 and 22% of a multiprecision tracking step on a 164-variable system.  The two forms give
 the same, correctly rounded product.  A test (LU_solver/factor_and_solve_allocate_nothing)
 fails if a factor+solve allocates at all.

 The reciprocal of a pivot is formed as conj(z) / |z|^2 by correctly rounded MPFR steps, and
 Solve multiplies by it instead of dividing.  The composite is not correctly rounded as
 mpc_div is, so results differ from a solver using mpc_div in the last few bits (measured:
 3.5e-19 at most, at 20 digits, over a 16-step track of a 164-variable system).
*/

#ifndef BERTINI_LINALG_LU_SOLVER_HPP
#define BERTINI_LINALG_LU_SOLVER_HPP

#include "bertini2/eigen_extensions.hpp"

namespace bertini {
namespace linalg {

/**
 \class PartialPivLU

 \brief Stateful partial-pivot LU factor/solve with preallocated, precision-adjustable banks.

 \tparam NumT The (complex) scalar type -- complex_dbl or complex_mp.

 Numerically this is the same right-looking Gaussian elimination with partial pivoting as
 Eigen's PartialPivLU (unit lower-triangular L, upper-triangular U, row pivoting), so
 solutions agree with Eigen to backward-stable accuracy.  The win is allocation behavior,
 not the arithmetic.
*/
template<typename NumT>
class PartialPivLU
{
    using RealT = typename Eigen::NumTraits<NumT>::Real;
    static constexpr bool is_mp = !std::is_same<NumT, complex_dbl>::value;

public:
    /// \brief (Re)size the workspace to hold n x n systems.  Call on a system-size change.
    /// \param n The matrix dimension.
    void ChangeSize(unsigned n)
    {
        n_ = n;
        lu_.resize(n, n);   // new mp elements come up at the thread default precision
        piv_.resize(n);
        nonzero_rows_.resize(n);
        y_.resize(n);
        rdiag_.resize(n);
        if (is_mp && precision_ != 0)   // re-establish a previously-set precision on the new storage
            ApplyPrecision();
    }

    /// \brief Set the working precision, rounding every temporary bank to it.
    /// \param prec The new working precision (digits).
    void Precision(unsigned prec)
    {
        precision_ = prec;
        if (is_mp)
            ApplyPrecision();
    }

    /// \brief Get the current working precision (digits).
    unsigned Precision() const { return precision_; }

    /// \brief Factor a copy of A with partial pivoting; A is preserved.  No allocation in multiple precision.
    /// \param A The square matrix to factor.
    /// \return Success unless the factored diagonal looks near-singular / ill-conditioned.
    MatrixSuccessCode Factor(Mat<NumT> const& A)
    {
        lu_ = A;                 // one copy into reusable workspace (A must survive)
        return FactorInPlace();
    }

    /// \brief Factor A destructively (no copy): on return A holds the L\\U factors.
    /// \param A The square matrix; overwritten with the factorization.
    /// \return Success unless the factored diagonal looks near-singular / ill-conditioned.
    MatrixSuccessCode FactorDestructive(Mat<NumT> & A)
    {
        lu_.swap(A);             // steal A's storage; A is left holding our old workspace
        auto code = FactorInPlace();
        return code;
    }

    /// \brief Solve A x = b using the stored factors.  Reuses scratch.
    /// \tparam OutDerived The output type -- a Vec or a writable block such as K.col(stage).
    /// \param b The right-hand side (must be materialized storage, distinct from x).
    /// \param[out] x_out The solution (sized n).  A temporary expression (e.g. .col()) is fine.
    template<typename OutDerived>
    void Solve(Vec<NumT> const& b, Eigen::MatrixBase<OutDerived> const& x_out) const
    {
        // Eigen idiom for a write-to output that may be a temporary Block (e.g. K.col(stage)).
        Eigen::MatrixBase<OutDerived>& x = const_cast<Eigen::MatrixBase<OutDerived>&>(x_out);

        // y_ = P b : copy then replay the row swaps recorded during factorization.
        y_ = b;
        for (unsigned k = 0; k < n_; ++k)
            if (piv_[k] != k)
                std::swap(y_[k], y_[piv_[k]]);

        // In multiple precision, when the right-hand side has the factors' precision (the trackers keep
        // one precision), substitute on the solver's own scratch; otherwise by the general path below,
        // whose Boost arithmetic takes each result to the larger precision of its operands.
        if constexpr (is_mp)
            if (n_ > 0 && AtFactorsPrecision(y_))
            {
                SubstituteInPlace();
                for (unsigned ii = 0; ii < n_; ++ii)
                    x(ii) = y_[ii];
                return;
            }

        // forward substitution: L y = P b, L unit lower-triangular (implicit unit diagonal).
        for (unsigned i = 1; i < n_; ++i)
            for (unsigned j = 0; j < i; ++j)
            {
                t_ = lu_(i, j) * y_[j];
                y_[i] -= t_;      // y_[i] -= lu_(i,j) * y_[j]
            }

        // back substitution: U x = y, U upper-triangular.
        for (unsigned ii = n_; ii-- > 0; )
        {
            for (unsigned j = ii + 1; j < n_; ++j)
            {
                t_ = lu_(ii, j) * x(j);
                y_[ii] -= t_;     // y_[ii] -= lu_(ii,j) * x(j)
            }
            if constexpr (is_mp)
                x(ii) = y_[ii] * rdiag_[ii];   // the pivot's stored reciprocal: mpc_div allocates
            else
            {
                x(ii) = y_[ii];
                x(ii) /= lu_(ii, ii);
            }
        }
    }

    /// \brief The factored matrix (L below the diagonal, U on and above), for the caller's
    /// LUPartialPivotDecompositionSuccessful()-style health check.
    Mat<NumT> const& Factors() const { return lu_; }

private:
    /// \brief Right-looking partial-pivot Gaussian elimination in place on lu_.
    MatrixSuccessCode FactorInPlace()
    {
        if constexpr (is_mp)
        {
            // Every entry of the matrix has one precision (the trackers keep their state at one
            // precision), so the elimination runs under Boost's assume_uniform_precision policy, which
            // does not read each operand's precision on every operation.  The health check runs after,
            // under the thread's own policy and precision, as before.
            if (n_ > 0)
            {
                ScopedUniformThreadPrecision uniform(bertini::Precision(lu_(0, 0)));
                Eliminate();
            }
        }
        else
            Eliminate();
        return CheckFactors();
    }

    /// \brief The elimination itself: partial pivoting, scaling, and the trailing update, on lu_.
    void Eliminate()
    {
        if constexpr (is_mp)
            if (n_ > 0)
                bertini::Precision(product_, bertini::Precision(lu_(0, 0)));
        for (unsigned k = 0; k < n_; ++k)
        {
            // partial pivot: pick the row p >= k with the largest |lu_(p,k)|.  In multiple precision
            // compare |lu_(p,k)|^2, which orders the candidates the same way: abs() allocates 12
            // times per call, the squared magnitude formed below allocates nothing.
            unsigned p = k;
            Magnitude(amax_, lu_(k, k));
            for (unsigned i = k + 1; i < n_; ++i)
            {
                Magnitude(acur_, lu_(i, k));
                if (acur_ > amax_) { amax_ = acur_; p = i; }
            }
            piv_[k] = p;
            if (p != k)
                lu_.row(k).swap(lu_.row(p));

            // scale the sub-column below the pivot by the reciprocal of the pivot -- one reciprocal
            // per column instead of one division per sub-row, then multiplies.  The reciprocal is kept
            // in rdiag_ for Solve.  Pin it to the pivot's own precision first: during AMP the working
            // precision changes, and a reciprocal left at a stale precision would contaminate the
            // factorization (and, through the solution, trip the endgame's uniform-precision checks).
            // An entry that is exactly zero stays zero, and is left out of the update below.
            Reciprocal(rdiag_[k], lu_(k, k));
            unsigned num_nonzero_rows = 0;
            for (unsigned i = k + 1; i < n_; ++i)
            {
                if (IsExactZero(lu_(i, k)))
                    continue;
                if constexpr (is_mp)
                {
                    t_ = lu_(i, k) * rdiag_[k];   // into t_, then swapped in: an in-place multiply
                    lu_(i, k).swap(t_);           // makes MPC allocate a temporary
                }
                else
                    lu_(i, k) *= rdiag_[k];      // l_ik = a_ik * (1 / a_kk)
                nonzero_rows_[num_nonzero_rows++] = i;
            }

            // rank-1 trailing-submatrix update.  In multiple precision each multiply-subtract is
            // MultiplySubtract, by MPFR on one reused real; in double it goes through t_.  A product
            // with an exact zero factor is exactly zero, so only the rows
            // with l_ik != 0 and the columns with u_kj != 0 change: Jacobians of homotopies are
            // mostly zeros, and the dense update spent most of its time subtracting them.
            for (unsigned j = k + 1; j < n_; ++j)
            {
                if (IsExactZero(lu_(k, j)))
                    continue;
                for (unsigned r = 0; r < num_nonzero_rows; ++r)
                {
                    const unsigned i = nonzero_rows_[r];
                    if constexpr (is_mp)
                        MultiplySubtract(lu_(i, j), lu_(i, k), lu_(k, j));
                    else
                    {
                        t_ = lu_(i, k) * lu_(k, j);
                        lu_(i, j) -= t_;   // lu_(i,j) -= lu_(i,k) * lu_(k,j)
                    }
                }
            }
        }
    }

    /// \brief The health check of LUPartialPivotDecompositionSuccessful, the same tests in the same
    /// order (each diagonal entry from the last up: IsSmallValue, then IsLargeChange against the one
    /// before it; then the first entry), but in multiple precision without allocating: that function
    /// builds multiprecision temporaries for its thresholds and squared magnitudes, about 16
    /// allocations per diagonal entry.  The thresholds, (epsilon * 100)^2 and dummy_precision^2, are
    /// recomputed only when the thread precision they depend on changes.
    /// \return SmallValue, LargeChange or Success, as LUPartialPivotDecompositionSuccessful would.
    MatrixSuccessCode CheckFactors()
    {
        if constexpr (!is_mp)
            return LUPartialPivotDecompositionSuccessful(lu_);
        else
        {
            const unsigned thread_prec = ThreadPrecision();
            if (thread_prec != check_precision_)
            {
                small2_ = Eigen::NumTraits<NumT>::epsilon() * 100;
                small2_ *= small2_;
                large2_ = Eigen::NumTraits<NumT>::dummy_precision();
                large2_ *= large2_;
                check_precision_ = thread_prec;
            }

            const auto n = static_cast<Eigen::Index>(n_);
            for (Eigen::Index ii = n - 1; ii > 0; --ii)
            {
                SquaredMagnitude(acur_, lu_(ii, ii));
                if (acur_ <= small2_)
                    return MatrixSuccessCode::SmallValue;
                SquaredMagnitude(amax_, lu_(ii - 1, ii - 1));
                mpfr_mul(amax_.backend().data(), amax_.backend().data(), large2_.backend().data(), MPFR_RNDN);
                if (amax_ >= acur_)
                    return MatrixSuccessCode::LargeChange;
            }
            SquaredMagnitude(acur_, lu_(0, 0));
            if (acur_ <= small2_)
                return MatrixSuccessCode::SmallValue;
            return MatrixSuccessCode::Success;
        }
    }

    /// \brief The magnitude used to choose pivots: |z| in double, |z|^2 in multiple precision.
    /// \param[out] out Receives the magnitude.
    /// \param z The entry.
    void Magnitude(RealT & out, NumT const& z)
    {
        if constexpr (is_mp)
            SquaredMagnitude(out, z);
        else
            out = abs(z);
    }

    /// \brief Whether both parts of z are zero, read from the sign and exponent without arithmetic.
    /// \param z The entry.
    /// \return true if z is exactly zero.
    static bool IsExactZero(NumT const& z)
    {
        if constexpr (is_mp)
            return mpfr_zero_p(mpc_realref(z.backend().data())) && mpfr_zero_p(mpc_imagref(z.backend().data()));
        else
            return z.real() == 0 && z.imag() == 0;
    }

    /// \brief Whether both parts of every entry of v, and of every stored pivot reciprocal, have the
    /// factors' precision, so that Solve can substitute by MPC on its scratch.
    /// \param v The permuted right-hand side.
    /// \return true if every precision is the factors'.
    bool AtFactorsPrecision(Vec<NumT> const& v) const
    {
        const mpfr_prec_t bits = mpfr_get_prec(mpc_realref(lu_(0, 0).backend().data()));
        auto at_bits = [bits](NumT const& z) {
            return mpfr_get_prec(mpc_realref(z.backend().data())) == bits
                && mpfr_get_prec(mpc_imagref(z.backend().data())) == bits;
        };
        for (unsigned i = 0; i < n_; ++i)
            if (!at_bits(v[i]) || !at_bits(rdiag_[i]))
                return false;
        return true;
    }

    /// \brief Forward and back substitution in multiple precision, in place on y_, which holds the
    /// permuted right-hand side and receives the solution.  Each step y_i -= l * y_j is the
    /// factorization's multiply-subtract, four MPFR products on scratch at the factors' precision, so
    /// the solve allocates nothing and does the same arithmetic as the elimination before it; like
    /// the elimination's, its results can differ from mpc_mul then mpc_sub in the last few bits, which
    /// a linear solve does not determine.  A step with an exactly zero entry of L or U is skipped, as
    /// in the factorization, since its product is zero: skipping differs from subtracting the zero
    /// product only where y holds an infinity or a NaN, which the product would carry, and where -0
    /// minus -0 would have given +0.
    void SubstituteInPlace() const
    {
        bertini::Precision(t_, bertini::Precision(lu_(0, 0)));
        mpc_ptr t = t_.backend().data();

        // L y = P b, L unit lower-triangular
        for (unsigned i = 1; i < n_; ++i)
        {
            mpc_ptr yi = y_[i].backend().data();
            for (unsigned j = 0; j < i; ++j)
            {
                if (IsExactZero(lu_(i, j)))
                    continue;
                MultiplySubtractOnScratch(yi, lu_(i, j).backend().data(), y_[j].backend().data(), mpc_realref(t));
            }
        }

        // U x = y, by the pivots' stored reciprocals
        for (unsigned ii = n_; ii-- > 0; )
        {
            mpc_ptr yi = y_[ii].backend().data();
            for (unsigned j = ii + 1; j < n_; ++j)
            {
                if (IsExactZero(lu_(ii, j)))
                    continue;
                MultiplySubtractOnScratch(yi, lu_(ii, j).backend().data(), y_[j].backend().data(), mpc_realref(t));
            }
            mpc_mul(t, yi, rdiag_[ii].backend().data(), MPC_RNDNN);
            mpc_swap(yi, t);
        }
    }

    /// \brief c -= a * b by four MPFR products into p and four additions or subtractions into the parts
    /// of c: the multiply-subtract of the elimination (MultiplySubtract) and of Solve.  Every operand
    /// and p have one precision.
    /// \param c The entry to update.
    /// \param a The first factor.
    /// \param b The second factor.
    /// \param p Scratch for one real product, at the operands' precision.
    static void MultiplySubtractOnScratch(mpc_ptr c, mpc_srcptr a, mpc_srcptr b, mpfr_ptr p)
    {
        mpfr_mul(p, mpc_realref(a), mpc_realref(b), MPFR_RNDN);  mpfr_sub(mpc_realref(c), mpc_realref(c), p, MPFR_RNDN);
        mpfr_mul(p, mpc_imagref(a), mpc_imagref(b), MPFR_RNDN);  mpfr_add(mpc_realref(c), mpc_realref(c), p, MPFR_RNDN);
        mpfr_mul(p, mpc_realref(a), mpc_imagref(b), MPFR_RNDN);  mpfr_sub(mpc_imagref(c), mpc_imagref(c), p, MPFR_RNDN);
        mpfr_mul(p, mpc_imagref(a), mpc_realref(b), MPFR_RNDN);  mpfr_sub(mpc_imagref(c), mpc_imagref(c), p, MPFR_RNDN);
    }

    /// \brief c -= a * b in multiple precision, by four MPFR products into product_ and four additions
    /// or subtractions into the parts of c.  Every operand and product_ have one precision, so MPFR
    /// takes its same-precision paths.  mpc_mul rounds each part of a * b once, from exact products;
    /// here each product and each sum is rounded, so the result can differ from mpc_mul then mpc_sub
    /// in the last few bits.
    /// \param[in,out] c The entry to update.
    /// \param a The first factor.
    /// \param b The second factor.
    void MultiplySubtract(NumT & c, NumT const& a, NumT const& b)
    {
        if constexpr (is_mp)
        {
            MultiplySubtractOnScratch(c.backend().data(), a.backend().data(), b.backend().data(), product_.backend().data());
        }
    }

    /// \brief out = |z|^2 = re^2 + im^2, by MPFR into preallocated storage (no allocation).
    /// \param[out] out Receives |z|^2, at out's own precision.
    /// \param z The entry.
    void SquaredMagnitude(RealT & out, NumT const& z)
    {
        if constexpr (is_mp)
        {
            mpfr_sqr(out.backend().data(), mpc_realref(z.backend().data()), MPFR_RNDN);
            mpfr_sqr(mag_scratch_.backend().data(), mpc_imagref(z.backend().data()), MPFR_RNDN);
            mpfr_add(out.backend().data(), out.backend().data(), mag_scratch_.backend().data(), MPFR_RNDN);
        }
    }

    /// \brief r = 1 / z.  In multiple precision as conj(z) / |z|^2 on preallocated storage, at z's
    /// precision: mpc_div allocates 12 times per call.  Each MPFR step is correctly rounded, the
    /// composite is not, so it can differ from mpc_div in the last few bits.
    /// \param[out] r Receives the reciprocal.
    /// \param z The pivot.
    void Reciprocal(NumT & r, NumT const& z)
    {
        if constexpr (is_mp)
        {
            const auto prec = bertini::Precision(z);
            bertini::Precision(r, prec);
            bertini::Precision(den_, prec);
            bertini::Precision(mag_scratch_, prec);
            SquaredMagnitude(den_, z);
            mpfr_div(mpc_realref(r.backend().data()), mpc_realref(z.backend().data()), den_.backend().data(), MPFR_RNDN);
            mpfr_div(mpc_imagref(r.backend().data()), mpc_imagref(z.backend().data()), den_.backend().data(), MPFR_RNDN);
            mpfr_neg(mpc_imagref(r.backend().data()), mpc_imagref(r.backend().data()), MPFR_RNDN);
        }
        else
        {
            r = 1;
            r /= z;
        }
    }

    /// \brief Set every mp bank to precision_ (called on resize / precision change).
    void ApplyPrecision()
    {
        if constexpr (is_mp)
        {
            bertini::Precision(lu_, precision_);
            bertini::Precision(y_, precision_);
            bertini::Precision(t_, precision_);
            bertini::Precision(rdiag_, precision_);   // re-pinned per pivot in FactorInPlace, but keep it valid
            bertini::Precision(amax_, precision_);
            bertini::Precision(acur_, precision_);
            bertini::Precision(den_, precision_);
            bertini::Precision(mag_scratch_, precision_);
            bertini::Precision(product_, precision_);   // re-pinned to the matrix's precision in Eliminate
        }
    }

    unsigned n_ = 0;                 ///< The current matrix dimension.
    unsigned precision_ = 0;         ///< The current working precision (digits).
    Mat<NumT> lu_;                   ///< Factored-matrix workspace (reused across calls).
    std::vector<unsigned> piv_;      ///< Row pivots: piv_[k] is the row swapped into position k.
    std::vector<unsigned> nonzero_rows_; ///< The rows below the pivot whose multiplier is not exactly zero, for one column.
    mutable Vec<NumT> y_;            ///< Solve scratch (permuted rhs / forward-sub result).
    mutable NumT t_;                 ///< Reused scalar scratch for multiply-subtract.
    Vec<NumT> rdiag_;                ///< Reciprocals of the pivots, from FactorInPlace, used by Solve.
    RealT amax_;                     ///< Reused scratch: running max magnitude in pivot search.
    RealT acur_;                     ///< Reused scratch: current magnitude in pivot search.
    RealT den_;                      ///< Reused scratch: |pivot|^2, the denominator of its reciprocal.
    RealT mag_scratch_;              ///< Reused scratch: the imaginary part squared, in a squared magnitude.
    RealT product_;                  ///< Reused scratch: one real product in a multiply-subtract, at the matrix's precision.
    RealT small2_;                   ///< (epsilon * 100)^2 at check_precision_: IsSmallValue's threshold, squared.
    RealT large2_;                   ///< dummy_precision^2 at check_precision_: IsLargeChange's factor, squared.
    unsigned check_precision_ = 0;   ///< The thread precision small2_ and large2_ were computed at (0: never).
};


/**
 \brief Double precision: the same interface over Eigen's blocked PartialPivLU.

 The primary template's elimination is a scalar triple loop.  That is the right shape in
 multiple precision, where every operation is an MPFR call and the point is to allocate
 nothing, but in hardware double it gives up the cache blocking and vectorization of Eigen's
 PartialPivLU: measured, the scalar loop was 1.8 to 7 times slower than Eigen's at N = 100 and
 N = 164, and a whole double-precision track of a 164-variable system took 1.78 s with it
 against 0.27 s with Eigen's (medians of seven interleaved runs; same steps, endpoints within
 5e-15).  So in double, Factor and Solve are Eigen's, with the same partial pivoting
 (largest magnitude in the column), the same factored-matrix layout for Factors(), and
 Eigen's workspace kept across calls.  The factorization rounds in a different order than the
 scalar loop, so double-precision results differ from before at the level of roundoff.
*/
template<>
class PartialPivLU<complex_dbl>
{
public:
    /// \brief (Re)size the workspace to hold n x n systems.  Call on a system-size change.
    /// \param n The matrix dimension.
    void ChangeSize(unsigned n)
    {
        lu_ = Eigen::PartialPivLU<Mat<complex_dbl>>(n);
    }

    /// \brief A double solver's precision cannot change: throw unless \p prec is DoublePrecision.
    /// Present so that callers can treat both scalar types alike.
    /// \param prec The requested precision.
    void Precision(unsigned prec) const { bertini::Precision(complex_dbl{}, prec); }

    /// \brief Get the working precision: DoublePrecision.
    unsigned Precision() const { return DoublePrecision(); }

    /// \brief Factor A with partial pivoting; A is preserved.
    /// \param A The square matrix to factor.
    /// \return Success unless the factored diagonal looks near-singular / ill-conditioned.
    MatrixSuccessCode Factor(Mat<complex_dbl> const& A)
    {
        lu_.compute(A);
        return LUPartialPivotDecompositionSuccessful(lu_.matrixLU());
    }

    /// \brief Factor A with partial pivoting.  In double A is left unchanged (the primary
    /// template's caller may not rely on A's contents afterward, so this is compatible).
    /// \param A The square matrix to factor.
    /// \return Success unless the factored diagonal looks near-singular / ill-conditioned.
    MatrixSuccessCode FactorDestructive(Mat<complex_dbl> & A)
    {
        return Factor(A);
    }

    /// \brief Solve A x = b using the stored factors.
    /// \tparam OutDerived The output type -- a Vec or a writable block such as K.col(stage).
    /// \param b The right-hand side.
    /// \param[out] x_out The solution (sized n).  A temporary expression (e.g. .col()) is fine.
    template<typename OutDerived>
    void Solve(Vec<complex_dbl> const& b, Eigen::MatrixBase<OutDerived> const& x_out) const
    {
        Eigen::MatrixBase<OutDerived>& x = const_cast<Eigen::MatrixBase<OutDerived>&>(x_out);
        x = lu_.solve(b);
    }

    /// \brief The factored matrix (L below the diagonal, U on and above), for the caller's
    /// LUPartialPivotDecompositionSuccessful()-style health check.
    Mat<complex_dbl> const& Factors() const { return lu_.matrixLU(); }

private:
    Eigen::PartialPivLU<Mat<complex_dbl>> lu_;   ///< Eigen's factorization, its storage reused across calls.
};

} // namespace linalg
} // namespace bertini

#endif
