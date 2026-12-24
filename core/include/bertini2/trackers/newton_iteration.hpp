//This file is part of Bertini 2.
//
//newton_iteration.hpp is free software: you can redistribute it and/or modify
//it under the terms of the GNU General Public License as published by
//the Free Software Foundation, either version 3 of the License, or
//(at your option) any later version.
//
//newton_iteration.hpp is distributed in the hope that it will be useful,
//but WITHOUT ANY WARRANTY; without even the implied warranty of
//MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
//GNU General Public License for more details.
//
//You should have received a copy of the GNU General Public License
//along with newton_iteration.hpp.  If not, see <http://www.gnu.org/licenses/>.
//
// Copyright(C) Bertini2 Development Team
//
// See <http://www.gnu.org/licenses/> for a copy of the license,
// as well as COPYING.  Bertini2 is provided with permitted
// additional terms in the b2/licenses/ directory.

/**
\file newton_iteration.hpp

\brief The one Newton iteration, shared by the trackers' corrector and by NewtonRefine.

There are two choices in it, and callers make both: how a step is computed, and when to stop.
Newton's step solves J s = F with an LU factorization (SquareNewtonStep).  Gauss-Newton's, for a
system with more functions than variables, is the least-squares solution of the same equation by a
column-pivoted QR factorization (LeastSquaresNewtonStep, #544); it is another step, not another
loop.
*/

#pragma once

#include <optional>

#include <Eigen/QR>

#include "bertini2/common/config.hpp"
#include "bertini2/linalg/lu_solver.hpp"
#include "bertini2/system/system.hpp"

namespace bertini {
namespace tracking {
namespace correct {

/**
\brief Iterate x <- x - step until the caller says to stop.

\param[in,out] x The point: the start on entry, the last iterate on return, whatever the outcome.
\param step Scratch for the step, sized for the system.
\param max_iterations Take at most this many steps.
\param compute_step `SuccessCode(Vec<ComplexT>& step, Vec<ComplexT> const& x)`: the step to
       SUBTRACT at x.  Anything but Success ends the iteration with that code.
\param after_step `std::optional<SuccessCode>(unsigned index, Vec<ComplexT> const& step,
       Vec<ComplexT> const& x)`, called after each update: a code ends the iteration with it.
\return What ended the iteration, or FailedToConverge after max_iterations steps.
*/
template <typename ComplexT, typename StepF, typename AfterF>
SuccessCode IterateNewton(Vec<ComplexT>& x, Vec<ComplexT>& step, unsigned max_iterations,
                          StepF&& compute_step, AfterF&& after_step)
{
    for (unsigned ii = 0; ii < max_iterations; ++ii)
    {
        SuccessCode const code = compute_step(step, x);
        if (code != SuccessCode::Success)
            return code;
        x -= step;
        if (std::optional<SuccessCode> const verdict = after_step(ii, step, x))
            return *verdict;
    }
    return SuccessCode::FailedToConverge;
}

/**
\brief Newton's step for a square system, at the point the system was last set to.

Solves J*step = f, NOT -f, which saves a negated temporary: the caller subtracts the step.

\param[out] step The step to subtract.
\param[out] f The functions' values.
\param[out] J The Jacobian (left as evaluated; the factorization is a copy).
\param lu The factorization's workspace, sized for the system.
\param S The system, its variables (and time) already set.
\return Success, or MatrixSolveFailure when the Jacobian could not be factored.
*/
template <typename ComplexT>
SuccessCode SquareNewtonStep(Vec<ComplexT>& step, Vec<ComplexT>& f, Mat<ComplexT>& J,
                             linalg::PartialPivLU<ComplexT>& lu, System const& S)
{
    S.EvalInPlace(f);
    S.JacobianInPlace(J);
    if (lu.Factor(J) != MatrixSuccessCode::Success)
        return SuccessCode::MatrixSolveFailure;
    lu.Solve(f, step);
    return SuccessCode::Success;
}

/**
\brief Gauss-Newton's step for a system with at least as many functions as variables, at the point
the system was last set to.

The step is the least-squares solution of J*step = f, computed from a column-pivoted Householder QR
factorization of J, never from the normal equations: forming J^H J squares the condition number,
and the points this is used at are ones whose conditioning is the thing being observed.  Like
SquareNewtonStep it solves for f, not -f, and the caller subtracts the step.

The step fails when the factorization cannot produce one at working precision: when a pivot of R
is at or below 100 times the unit roundoff times the largest, the margin the LU's own failure has
(linalg::PartialPivLU fails on a pivot at or below 100 epsilon).  That is the analogue of the LU's
failure, not an estimate of numerical rank, and it has no setting.  A margin is needed: two exactly
equal columns leave a pivot of a few roundoffs, not zero, and whether that falls under Eigen's own
cutoff (\c nonzeroPivots(), at one roundoff, where \c solve() would silently truncate) depended on
whether the compiler fused multiply-adds.  Whether J is singular at the limit is read from how the
steps decay (quadratically at a root where J has full column rank, linearly where it does not),
not from a cutoff on the pivots (ADR-0099).

\param[out] step The step to subtract.
\param[out] f The functions' values.
\param[out] J The Jacobian (left as evaluated; the factorization is a copy).
\param qr The factorization's workspace, sized for J.  Its threshold is set here.
\param S The system, its variables (and time) already set.
\return Success, or MatrixSolveFailure when the factorization has no full step to give.
*/
template <typename ComplexT>
SuccessCode LeastSquaresNewtonStep(Vec<ComplexT>& step, Vec<ComplexT>& f, Mat<ComplexT>& J,
                                   Eigen::ColPivHouseholderQR<Mat<ComplexT>>& qr, System const& S)
{
    using RealT = typename Eigen::NumTraits<ComplexT>::Real;
    S.EvalInPlace(f);
    S.JacobianInPlace(J);
    qr.setThreshold(RealT(100) * Eigen::NumTraits<RealT>::epsilon());   // the LU's margin, at the working precision
    qr.compute(J);
    // rank() counts the pivots above the threshold times the largest; nonzeroPivots() is where
    // solve() truncates.  The first implies the second, and both are checked, so solve() never
    // returns a truncated step.
    if (qr.rank() < J.cols() || qr.nonzeroPivots() < J.cols())
        return SuccessCode::MatrixSolveFailure;
    step = qr.solve(f);
    return SuccessCode::Success;
}

} // namespace correct
} // namespace tracking
} // namespace bertini
