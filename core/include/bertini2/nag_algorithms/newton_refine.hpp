//This file is part of Bertini 2.
//
//bertini2/nag_algorithms/newton_refine.hpp is free software: you can redistribute it and/or modify
//it under the terms of the GNU General Public License as published by
//the Free Software Foundation, either version 3 of the License, or
//(at your option) any later version.
//
//bertini2/nag_algorithms/newton_refine.hpp is distributed in the hope that it will be useful,
//but WITHOUT ANY WARRANTY; without even the implied warranty of
//MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
//GNU General Public License for more details.
//
//You should have received a copy of the GNU General Public License
//along with bertini2/nag_algorithms/newton_refine.hpp.  If not, see <http://www.gnu.org/licenses/>.
//
// silviana amethyst, university of wisconsin eau claire

/**
\file bertini2/nag_algorithms/newton_refine.hpp

\brief Standalone Newton refinement of a point against a System -- no tracker required.

The sharpening primitive: given a system and an approximate solution, iterate Newton's method until
consecutive approximations agree to a requested tolerance.  The system may be autonomous (no path
variable -- the ordinary case for deflated critical point systems) or carry a path variable with a
caller-supplied time.

The whole point of the standalone (versus the tracker's corrector, \c Tracker::NewtonCorrect) is refinement on
DEFLATED systems at singular points: deflation restores quadratic convergence exactly
where the tracker's own system cannot converge, and a deflated system is a plain
autonomous System that no tracker is configured around.

A deflated system is overdetermined by construction, and it is refined as it is (#544): with more
functions than variables each step is Gauss-Newton's, the least-squares solution of J s = F by a
column-pivoted QR factorization.  A square system takes Newton's steps by LU, exactly as before.
Nothing is randomized, so the outcome, and the rate of convergence read from it, are the system's
own and not a random combination's (ADR-0099).

The iteration itself is the trackers' (trackers/newton_iteration.hpp).  It runs at the precision
of the supplied point; lift the point before calling to sharpen beyond its current precision.
*/

#pragma once

#include <algorithm>
#include <cmath>
#include <limits>
#include <optional>
#include <sstream>
#include <stdexcept>
#include <type_traits>
#include <vector>

#include "bertini2/system/system.hpp"
#include "bertini2/common/error.hpp"
#include "bertini2/common/config.hpp"
#include "bertini2/linalg/lu_solver.hpp"
#include "bertini2/trackers/newton_iteration.hpp"

namespace bertini {
namespace algorithm {

/**
\brief The outcome of refining a point.

Shaped for any iteration that refines a point by steps, Gauss-Newton included (#544): nothing in
it says the system was square.

\tparam ComplexT the complex number type the refinement ran in.
*/
template <typename ComplexT>
struct NewtonRefineResult
{
    SuccessCode code = SuccessCode::NeverStarted;  ///< Success when a step came within the tolerance; FailedToConverge or MatrixSolveFailure otherwise.
    Vec<ComplexT> point;                 ///< The refined point (the last iterate, even on failure).
    NumErrorT achieved = -1;             ///< The size of the last step, but never less than the working precision can show; -1 when no step was taken.
    unsigned iterations = 0;             ///< How many steps were taken.
    std::vector<NumErrorT> step_norms;   ///< The size of every step, in order, as computed (0 when a step was exactly zero).  Their decay is the order of convergence.
    unsigned precision = 0;              ///< The digits every step was computed at.
    NumErrorT function_residual = -1;    ///< Infinity norm of the functions at `point`.  A small step says the iteration stopped moving, this says whether it stopped at a solution: a Gauss-Newton limit is a stationary point of the sum of squares, and need not be a root.
    bool least_squares = false;          ///< Whether the steps were Gauss-Newton's (the system had more functions than variables) rather than Newton's.
};

/**
\brief Newton-refine a point against a System, without a tracker: Newton's method when the system
is square, Gauss-Newton's when it has more functions than variables.

Takes full steps until one is no larger than \p tolerance, or \p max_iterations have been taken.
The precision is the point's, throughout.

The size of a step is measured as every accuracy in b2 is: as a difference in the user's
coordinates (dehomogenized, when the system is homogenized), relative to max(1, the size of the
point).  So a tolerance of 1e-20 asks for 20 correct digits.

With more functions than variables, each step is the least-squares solution of J s = F.  Patch
equations are rows like any other.  Rows are not rescaled: a least-squares step weights each row
by its size, so a caller whose rows differ by orders of magnitude (minors beside the original
functions, say) should scale them first.  Gauss-Newton converges quadratically to a root at which
the Jacobian has full column rank, linearly where it does not, and to a stationary point of the
sum of squares when there is no root: read \c function_residual before taking the point for a
solution, and the decay of \c step_norms for whether the Jacobian is singular there.  No rank is
estimated: a step fails (MatrixSolveFailure) only when its factorization finds a column dependent
on the others to working precision, as an LU fails on a pivot that small.

\tparam ComplexT the complex number type to iterate in.

\param S the system to refine against: \c NumTotalFunctions() (user functions plus patches) at
    least \c NumVariables().
\param start the approximate solution to refine.
\param tolerance stop when the size of a step is at or below this.
\param max_iterations refuse to iterate more than this many times.
\param time the path-variable value for non-autonomous systems; ignored otherwise.

\return a NewtonRefineResult carrying the refined point and how it was reached.

\throws UnsuitableSystem if the system has fewer functions than variables.
\throws InvalidArgument if the start point's length is not the number of variables.
*/
template <typename ComplexT>
NewtonRefineResult<ComplexT> NewtonRefine(System const& S,
                                          Vec<ComplexT> const& start,
                                          NumErrorT tolerance,
                                          unsigned max_iterations,
                                          ComplexT time = ComplexT(0))
{
    const auto n_funcs = S.NumTotalFunctions();
    const auto n_vars = S.NumVariables();
    if (n_funcs < n_vars)
    {
        std::stringstream ss;
        ss << "NewtonRefine needs at least as many functions as variables, but this system has "
           << n_funcs << " total functions (user functions plus patches) over "
           << n_vars << " variables: its solutions are not isolated points to refine to.";
        throw UnsuitableSystem(ss.str());
    }
    if (start.size() != static_cast<Eigen::Index>(n_vars))
    {
        std::stringstream ss;
        ss << "NewtonRefine: start point has " << start.size()
           << " coordinates but the system has " << n_vars << " variables.";
        throw InvalidArgument(ss.str());
    }
    bool const least_squares = n_funcs > n_vars;

    // The refinement works at the precision of the point, and leaves the caller's precision as it
    // found it.  (Nothing for double.)
    std::optional<scoped_thread_precision> working_precision;
    if constexpr (!std::is_same<ComplexT, complex_dbl>::value)
        if (start.size() > 0)
            working_precision.emplace(Precision(start(0)));

    NewtonRefineResult<ComplexT> result;
    result.point = start;
    result.precision = Precision(start);
    result.least_squares = least_squares;

    Vec<ComplexT> f(n_funcs);
    Mat<ComplexT> J(n_funcs, n_vars);
    Vec<ComplexT> step(n_vars);
    linalg::PartialPivLU<ComplexT> lu;
    Eigen::ColPivHouseholderQR<Mat<ComplexT>> qr;
    if (least_squares)
        qr = Eigen::ColPivHouseholderQR<Mat<ComplexT>>(n_funcs, n_vars);
    else
        lu.ChangeSize(static_cast<unsigned>(n_vars));   // the LU workspace is stateful:
                                                        // without this, Factor/Solve run
                                                        // over a 0-dimensional system

    auto const move_to = [&](Vec<ComplexT> const& x)
    {
        if (S.HavePathVariable())
            S.SetAndReset(x, time);
        else
            S.SetAndReset(x);
    };

    bool const projective = !S.HomogenizingVariables().empty();
    auto const size_of = [](auto const& v) { return static_cast<NumErrorT>(v.template lpNorm<Eigen::Infinity>()); };
    auto const step_size = [&](Vec<ComplexT> const& taken, Vec<ComplexT> const& x) -> NumErrorT
    {
        if (!projective)
            return size_of(taken) / std::max(NumErrorT(1), size_of(x));
        Vec<ComplexT> const before = S.DehomogenizePoint(Vec<ComplexT>(x + taken));
        Vec<ComplexT> const now = S.DehomogenizePoint(x);
        return size_of(Vec<ComplexT>(now - before)) / std::max(NumErrorT(1), size_of(now));
    };

    result.code = tracking::correct::IterateNewton(result.point, step, max_iterations,
        [&](Vec<ComplexT>& s, Vec<ComplexT> const& x)
        {
            move_to(x);
            if (least_squares)
                return tracking::correct::LeastSquaresNewtonStep(s, f, J, qr, S);
            return tracking::correct::SquareNewtonStep(s, f, J, lu, S);
        },
        [&](unsigned, Vec<ComplexT> const& s, Vec<ComplexT> const& x) -> std::optional<SuccessCode>
        {
            result.step_norms.push_back(step_size(s, x));
            if (result.step_norms.back() <= tolerance)
                return SuccessCode::Success;
            return std::nullopt;
        });

    result.iterations = static_cast<unsigned>(result.step_norms.size());
    if (result.iterations > 0)
    {
        // A step of exactly zero says the working precision has no further step to show, not that
        // the point is exact.
        NumErrorT const resolution = std::is_same<ComplexT, complex_dbl>::value
            ? std::numeric_limits<double>::epsilon()
            : std::pow(10.0, -static_cast<double>(result.precision));
        result.achieved = std::max(result.step_norms.back(), resolution);
    }

    move_to(result.point);
    S.EvalInPlace(f);
    result.function_residual = size_of(f);
    return result;
}

} // namespace algorithm
} // namespace bertini
