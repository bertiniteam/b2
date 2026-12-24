//This file is part of Bertini 2.
//
//bertini2/nag_algorithms/krawczyk.hpp is free software: you can redistribute it and/or modify
//it under the terms of the GNU General Public License as published by
//the Free Software Foundation, either version 3 of the License, or
//(at your option) any later version.
//
//bertini2/nag_algorithms/krawczyk.hpp is distributed in the hope that it will be useful,
//but WITHOUT ANY WARRANTY; without even the implied warranty of
//MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
//GNU General Public License for more details.
//
//You should have received a copy of the GNU General Public License
//along with bertini2/nag_algorithms/krawczyk.hpp.  If not, see <http://www.gnu.org/licenses/>.
//
// silviana amethyst, university of wisconsin eau claire

/**
\file bertini2/nag_algorithms/krawczyk.hpp

\brief The Krawczyk test: an interval certificate that a box holds exactly one root of a square system.

The reference is P. Breiding, K. Rose and S. Timme, "Certifying zeros of polynomial systems using
interval arithmetic", arXiv:2011.05000 \cite breiding2020certifying; the names and the numbered
statements below are that paper's.  The operator is Krawczyk's \cite krawczyk1969newton, and its
use as a test for existence and uniqueness is Moore's \cite moore1977test.

For a system \f$F:\mathbb{C}^n\to\mathbb{C}^n\f$, a box \f$X\f$ (a complex rectangle in each
coordinate), a point \f$c\in X\f$ and a matrix \f$Y\f$, the Krawczyk operator (Definition 3.3) is the box

\f[ K_{c,Y}(X) = c - Y\,\square F(c) + \bigl(1 - Y\,\square JF(X)\bigr)(X - c), \f]

where \f$\square F(c)\f$ encloses \f$F(c)\f$ and \f$\square JF(X)\f$ encloses the Jacobian at
every point of \f$X\f$, and every operation is an interval operation.  The statements used here:

- <b>Theorem 3.6.</b>  If \f$K_{c,Y}(X)\subseteq X\f$ and
  \f$\sqrt2\,\lVert 1 - Y\,\square JF(X)\rVert_\infty < 1\f$, then \f$F\f$ has exactly one zero in
  \f$X\f$.  The norm is the paper's Definition 3.2: the largest row sum of the largest moduli of
  the entries.  The theorem asks for an invertible \f$Y\f$, and the norm condition gives it: for
  every point matrix \f$B\f$ in \f$\square JF(X)\f$, \f$\lVert 1 - YB\rVert_\infty < 1\f$, so
  \f$YB\f$ is invertible, and so are \f$Y\f$ and \f$B\f$.  The Jacobian at the zero is such a
  \f$B\f$, so the zero is a regular one.
- <b>Lemma 6.1, part 2.</b>  For every \f$z\in X\f$, \f$z - Y F(z)\in K_{c,Y}(X)\f$.  A zero
  \f$z\f$ of \f$F\f$ in \f$X\f$ is therefore in \f$K_{c,Y}(X)\f$ too, and if the two boxes share
  no point, \f$X\f$ holds no zero.  This needs \f$c\in X\f$ and nothing of \f$Y\f$.
- <b>Proposition 3.10</b>, with the factor from its proof.  When the conditions of Theorem 3.6
  hold, the iteration \f$x\mapsto x - Y F(x)\f$ from any point of \f$X\f$ converges to the zero,
  the error shrinking by the factor \f$\sqrt2\,\lVert 1 - Y\,\square JF(X)\rVert_\infty\f$ each step.

What is rigorous: the enclosures of \f$F(c)\f$ and of the Jacobian over \f$X\f$, and every
operation after them.  What need not be: \f$c\f$ and \f$Y\f$.  Any point of the box and any
matrix are admissible, and a poor choice costs a certificate, never a wrong one; the customary
choice is the midpoint and an approximate inverse of the Jacobian there (Remark 3.5), computed in
ordinary point arithmetic.

<b>The system must be analytic on the box.</b>  Both statements are about a differentiable
\f$F\f$.  A polynomial is analytic everywhere.  A quotient, an exponential, a sine, a cosine and
a tangent are analytic wherever their enclosures are finite: at a pole the enclosure is not
finite, and the verdict is then Undecided.  A logarithm, a square root, a power whose exponent is
not written as an integer and the inverse trigonometric functions have branch cuts, where they
jump, and nothing in the enclosures reports a jump: over a box that crosses a cut the enclosure of
such a function is a finite box holding both sides, and the enclosure of its derivative is that of
the function continued across the cut (\f$1/x\f$ for the logarithm, which has no cut at all).
A test that used those enclosures would reason about the continuation while \f$F(c)\f$ is a
value on one branch: it would certify a root of \f$\log x = i(\pi + 0.001)\f$ in a box around
\f$-1\f$, where the principal logarithm has none.  So the interval evaluation watches for it:
each such operation looks at the enclosure of its operand over the box, and if that enclosure
reaches the function's cut (branch points included) the test stops, Undecided, with
\c undecided_due_to_branch_cut set (System::IntervalEvaluationMetBranchCut).  When no operand does,
every operand's range over the box stays clear of its cut and the system is analytic there.  An
operation on constants alone is never watched: a constant is one value.

<b>Precision.</b>  The whole test runs at one precision: the largest among the coordinates of the
box and of the center.  Raising the precision of an interval or of a point rounds nothing, so the
box and the center are the sets and the numbers they were.

The test is one evaluation.  Choosing, growing and shrinking boxes is the caller's work.

A certificate is about the system as it is stored.  For a system squared by randomization it
certifies a zero of \f$R\cdot F\f$, which need not be a zero of \f$F\f$; and an expression the
function tree simplified when it was built (\f$x^2/x\f$ is stored as \f$x\f$) is certified as
simplified.
*/

#pragma once

#include <algorithm>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <type_traits>
#include <utility>

#include "bertini2/interval_mp.hpp"
#include "bertini2/interval_dbl.hpp"
#include "bertini2/system/system.hpp"
#include "bertini2/common/config.hpp"
#include "bertini2/common/error.hpp"

namespace bertini {
namespace algorithm {

/**
\brief What one Krawczyk test proves about a box.
*/
enum class KrawczykVerdict
{
    UniqueRoot,  ///< Certified: the box holds exactly one root of the system, and it is a regular root (Theorem 3.6).
    NoRoot,      ///< Certified: the box holds no root of the system (Lemma 6.1, part 2).
    Undecided    ///< Nothing is proved.  The box may hold no root, one, or several.
};

/// \brief The type of a point of a box of \p IntervalT: what its midpoint is.
template <typename IntervalT>
using KrawczykPointT = typename std::decay<decltype(mid(std::declval<IntervalT const&>()))>::type;

/// \brief The real interval type that goes with \p IntervalT: what a modulus is.
template <typename IntervalT>
using KrawczykRealIntervalT = typename std::decay<decltype(abs(std::declval<IntervalT const&>()))>::type;

/// \brief The real point type that goes with \p IntervalT: what the upper bound of a modulus is.
template <typename IntervalT>
using KrawczykRealT = typename std::decay<decltype(upper(abs(std::declval<IntervalT const&>())))>::type;

/**
\brief The outcome of one Krawczyk test.

\tparam IntervalT the complex interval type the test ran in.
*/
template <typename IntervalT>
struct KrawczykResult
{
    /// What the test proves about the box.
    KrawczykVerdict verdict;

    /// The Krawczyk operator's box \f$K_{c,Y}(X)\f$.  Every root of the system in the box is in
    /// it.  Empty when the operator was not evaluated: the box or the center is not finite, or
    /// the Jacobian at the midpoint could not be inverted.
    Vec<IntervalT> image;

    /// An upper bound for \f$\sqrt2\,\lVert 1 - Y\,\square JF(X)\rVert_\infty\f$.  Below 1 it
    /// is the factor of Proposition 3.10.  Infinity when it was not computed or is not finite.
    KrawczykRealT<IntervalT> contraction_bound;

    /// MatrixSolveFailure when the Jacobian at the midpoint could not be inverted, Success
    /// otherwise.  Success says that nothing went wrong, not that the operator was evaluated:
    /// for a box or a center that is not finite it was not (see \c image).
    SuccessCode code;

    /// Whether the box meets a branch cut of the system: over the box, the enclosure of the
    /// operand of a logarithm, a square root, a power or an inverse trigonometric function
    /// reaches that function's cut, so the system is not known to be analytic on the box and
    /// neither statement of the test applies.  The verdict is then Undecided and the operator
    /// was not evaluated.  A smaller box, or one placed away from the cut, may not meet it.
    bool undecided_due_to_branch_cut;
};


namespace krawczyk_detail {

/// \brief Throw unless \p S is a system the test applies to: square, in as many variables as the
/// box has coordinates, and without a path variable.
/// \param S the system.
/// \param box_size the number of coordinates of the box.
inline void RequireCertifiableSystem(System const& S, Eigen::Index box_size)
{
    const auto n_funcs = S.NumTotalFunctions();
    const auto n_vars = S.NumVariables();
    if (n_vars == 0)
        throw UnsuitableSystem("Krawczyk: the system has no variables.");
    if (n_funcs != n_vars)
    {
        std::stringstream ss;
        ss << "Krawczyk requires a SQUARE system, but this one has "
           << n_funcs << " total functions (user functions plus patches) over "
           << n_vars << " variables.  Square an overdetermined system by "
           << "randomization (multiply by a generic full-rank matrix) first; the certificate "
           << "is then about the randomized system.";
        throw UnsuitableSystem(ss.str());
    }
    if (S.HavePathVariable())
        throw NotSupported("Krawczyk: the system has a path variable.  The test is for a system "
                                 "in its variables alone; certifying a homotopy at a fixed time is not supported.");
    if (box_size != static_cast<Eigen::Index>(n_vars))
    {
        std::stringstream ss;
        ss << "Krawczyk: the box has " << box_size << " coordinates but the system has "
           << n_vars << " variables.";
        throw InvalidArgument(ss.str());
    }
}

/// \brief Whether the interval family of \p IntervalT has operations with a branch cut at all.
///
/// The double intervals have none: no logarithm, root, general power or inverse trigonometric
/// function, so a system they evaluate is analytic wherever its enclosures are finite, and there
/// is no report of a cut to ask for.
template <typename IntervalT>
constexpr bool family_has_branch_cut_operations = !std::is_same<IntervalT, complex_iv_dbl>::value;

/// \brief Refuse a system the interval family of \p IntervalT cannot evaluate.
///
/// The double intervals do polynomial and rational arithmetic only.
/// \param S the system.
/// \throws UnsuitableSystem if \p IntervalT is the double interval type and \p S has an operation it lacks.
template <typename IntervalT>
void RequireEvaluableSystem(System const& S)
{
    if constexpr (std::is_same<IntervalT, complex_iv_dbl>::value)
    {
        if (S.HasTranscendentalOperation())
            throw UnsuitableSystem("Krawczyk: the system uses an exponential, a logarithm, a root, a trigonometric function "
                                     "or a power whose exponent is not an integer, which the double interval types do not have.  "
                                     "Test it over the multiprecision intervals (complex_iv_mp).");
    }
    else
        (void)S;
}

/// \brief Whether every coordinate of \p box is finite.
/// \param box the box.
template <typename IntervalT>
bool AllFinite(Vec<IntervalT> const& box)
{
    for (Eigen::Index ii = 0; ii < box.size(); ++ii)
        if (!is_finite(box(ii)))
            return false;
    return true;
}

/// \brief The largest precision among the entries of \p values.
/// \param values intervals or points, at least one.
template <typename NumT>
unsigned LargestPrecision(Vec<NumT> const& values)
{
    unsigned digits = Precision(values(0));
    for (Eigen::Index ii = 1; ii < values.size(); ++ii)
        digits = std::max(digits, Precision(values(ii)));
    return digits;
}

/// \brief A result that says nothing was proved and nothing was evaluated.
template <typename IntervalT>
KrawczykResult<IntervalT> NothingEvaluated()
{
    return {KrawczykVerdict::Undecided, Vec<IntervalT>(),
            std::numeric_limits<KrawczykRealT<IntervalT>>::infinity(), SuccessCode::Success, false};
}

/// \brief Whether the box meets a branch cut of the system, by evaluating the Jacobian over it.
///
/// For the way out of a test that never reaches its own evaluation over the box: a box whose
/// midpoint is a branch point has no Jacobian there to invert.
/// \param S the system.
/// \param box the box, finite, with as many coordinates as the system has variables.
/// \param digits the precision to evaluate at.
template <typename IntervalT>
bool MeetsBranchCut(System const& S, Vec<IntervalT> const& box, unsigned digits)
{
    if (!family_has_branch_cut_operations<IntervalT>)
        return false;
    if (!S.HasBranchCutOperation())
        return false;
    const Eigen::Index n = box.size();
    Vec<IntervalT> box_at_digits(n);
    for (Eigen::Index ii = 0; ii < n; ++ii)
    {
        box_at_digits(ii) = box(ii);
        Precision(box_at_digits(ii), digits);
    }
    Mat<IntervalT> J_over_box(n, n);
    S.template SetAndReset<IntervalT>(box_at_digits);
    S.JacobianInPlace(J_over_box);
    return S.IntervalEvaluationMetBranchCut();
}

/**
\brief The Krawczyk operator and the verdict read off it, for inputs already checked.

The caller has established: \p S is a system the test applies to; the sizes agree; the box and
the center are finite; the center is in the box.

\param S the system.
\param box the box \f$X\f$.
\param center the point \f$c\f$, in the box.
\param Y the matrix \f$Y\f$.
\return the verdict, the box \f$K_{c,Y}(X)\f$, and the contraction bound.
*/
template <typename IntervalT>
KrawczykResult<IntervalT> Evaluate(System const& S,
                                   Vec<IntervalT> const& box,
                                   Vec<KrawczykPointT<IntervalT>> const& center,
                                   Mat<KrawczykPointT<IntervalT>> const& Y)
{
    using RealIntervalT = KrawczykRealIntervalT<IntervalT>;
    using RealT = KrawczykRealT<IntervalT>;

    const Eigen::Index n = box.size();
    KrawczykResult<IntervalT> result = NothingEvaluated<IntervalT>();

    // One precision for the whole test: the largest among the box and the center.  The system
    // takes its precision from the first coordinate of what it is handed, so both are handed over
    // with every coordinate at that precision.  Setting an interval's precision rounds nothing.
    const unsigned digits = std::max(LargestPrecision(box), LargestPrecision(center));
    if constexpr (IsVariablePrecision<IntervalT>::value)
        SetThreadPrecision(digits);     // for every number made below; the entry point puts the caller's back

    Vec<IntervalT> box_at_digits(n);
    Vec<IntervalT> center_box(n);     // the center as a box that is one point
    for (Eigen::Index ii = 0; ii < n; ++ii)
    {
        box_at_digits(ii) = box(ii);
        Precision(box_at_digits(ii), digits);
        center_box(ii) = IntervalT(center(ii));
        Precision(center_box(ii), digits);
    }

    // The enclosure of F at the center is the rounding of that evaluation and nothing else.
    Vec<IntervalT> F_at_center(n);
    S.template SetAndReset<IntervalT>(center_box);
    S.EvalInPlace(F_at_center);

    Mat<IntervalT> J_over_box(n, n);
    S.template SetAndReset<IntervalT>(box_at_digits);
    S.JacobianInPlace(J_over_box);

    // Both statements of the test are about a system that is differentiable on the box.  That
    // evaluation applied every operation of the system to its operand's enclosure over the box,
    // and recorded whether an operation with a branch cut met its cut there.  If none did, the
    // system is analytic on the box wherever the enclosures are finite.  If one did, the
    // enclosures are still enclosures, of a function that may jump inside the box, and nothing
    // is concluded from them.  (The center is in the box, so its evaluation meets no cut the
    // box's does not.)
    if constexpr (family_has_branch_cut_operations<IntervalT>)
    {
        if (S.IntervalEvaluationMetBranchCut())
        {
            result.undecided_due_to_branch_cut = true;
            return result;
        }
    }

    // Y * JF(X) is the one step that costs n^3 interval operations, and it is handed to the
    // interval type's own matrix product, which encloses the product of every pair of point
    // matrices in its factors.  Y enters as a matrix of boxes that are one point each.
    Mat<IntervalT> Y_boxes(n, n);
    for (Eigen::Index ii = 0; ii < n; ++ii)
        for (Eigen::Index jj = 0; jj < n; ++jj)
            Y_boxes(ii, jj) = IntervalT(Y(ii, jj));
    const Mat<IntervalT> YJ = MatrixProduct(Y_boxes, J_over_box);

    // The rest is written out as loops, one interval operation after another, so that what is
    // computed can be read against the expression of Definition 3.3.
    IntervalT zero(0), one(1);
    Precision(zero, digits);
    Precision(one, digits);

    // 1 - Y * JF(X)
    Mat<IntervalT> one_minus_YJ(n, n);
    for (Eigen::Index ii = 0; ii < n; ++ii)
        for (Eigen::Index jj = 0; jj < n; ++jj)
            one_minus_YJ(ii, jj) = ((ii == jj) ? one : zero) - YJ(ii, jj);

    // K = c - Y * F(c) + (1 - Y * JF(X)) * (X - c)
    result.image.resize(n);
    for (Eigen::Index ii = 0; ii < n; ++ii)
    {
        IntervalT coordinate = center_box(ii);
        for (Eigen::Index kk = 0; kk < n; ++kk)
            coordinate -= IntervalT(Y(ii, kk)) * F_at_center(kk);
        for (Eigen::Index jj = 0; jj < n; ++jj)
            coordinate += one_minus_YJ(ii, jj) * (box_at_digits(jj) - center_box(jj));
        result.image(ii) = coordinate;
    }

    // sqrt(2) * ||1 - Y * JF(X)||_inf, from above.  Each modulus is enclosed, the sum along a row
    // and the product with sqrt(2) are interval operations, and what is kept is the upper end for
    // the row where that is largest.
    RealIntervalT two(2);
    Precision(two, digits);
    const RealIntervalT sqrt_two = sqrt(two);

    bool norm_is_finite = true;
    RealT largest_scaled_row_sum(0);
    for (Eigen::Index ii = 0; ii < n; ++ii)
    {
        RealIntervalT row_sum(0);
        Precision(row_sum, digits);
        for (Eigen::Index jj = 0; jj < n; ++jj)
            row_sum += abs(one_minus_YJ(ii, jj));
        if (!is_finite(row_sum))
        {
            norm_is_finite = false;
            break;
        }
        const RealT scaled_row_sum = upper(sqrt_two * row_sum);
        if (ii == 0 || scaled_row_sum > largest_scaled_row_sum)
            largest_scaled_row_sum = scaled_row_sum;
    }
    if (norm_is_finite)
        result.contraction_bound = largest_scaled_row_sum;

    if (!AllFinite(result.image))
        return result;

    bool image_in_box = true;
    bool image_misses_box = false;
    for (Eigen::Index ii = 0; ii < n; ++ii)
    {
        if (!contains(box(ii), result.image(ii)))
            image_in_box = false;
        if (!overlaps(box(ii), result.image(ii)))
            image_misses_box = true;
    }

    if (image_misses_box)
        result.verdict = KrawczykVerdict::NoRoot;
    else if (image_in_box && norm_is_finite && result.contraction_bound < RealT(1))
        result.verdict = KrawczykVerdict::UniqueRoot;

    return result;
}

} // namespace krawczyk_detail


/**
\brief The Krawczyk test of a box, with the center and the matrix supplied.

Evaluates \f$K_{c,Y}(X) = c - Y\,\square F(c) + (1 - Y\,\square JF(X))(X - c)\f$ in interval
arithmetic and reads the verdict off it: UniqueRoot when \f$K_{c,Y}(X)\subseteq X\f$ and
\f$\sqrt2\,\lVert 1 - Y\,\square JF(X)\rVert_\infty < 1\f$; NoRoot when \f$K_{c,Y}(X)\f$ and
\f$X\f$ share no point; Undecided otherwise, and whenever anything is not finite.

The test runs at the largest precision among the coordinates of the box and of the center.  The
entries of \p center and \p Y are used as the exact numbers they hold.

\tparam IntervalT the complex interval type of the box (\c complex_iv_mp).

\param S the system.  Square, without a path variable, and one that evaluates over intervals.
\param box the box \f$X\f$, one complex interval per variable.
\param center the point \f$c\f$.  Must lie in the box.
\param Y the matrix \f$Y\f$, as many rows and columns as there are variables.  Any matrix is
    admissible; an approximate inverse of the Jacobian at the center is the one that certifies.

\return the verdict, the box \f$K_{c,Y}(X)\f$, and the contraction bound.  When the box or the
    center is not finite the verdict is Undecided and nothing is evaluated; that is decided
    before the center is looked for in the box.  When the box meets a branch cut of the system
    the verdict is Undecided and \c undecided_due_to_branch_cut is set.

\throws UnsuitableSystem if the system is not square or has no variables; NotSupported if it has a path variable;
    InvalidArgument if a size does not match, or if the box and the center are finite and the center is not in the
    box; NotSupported if the system does not evaluate over intervals.
*/
template <typename IntervalT>
KrawczykResult<IntervalT> Krawczyk(System const& S,
                                   Vec<IntervalT> const& box,
                                   Vec<KrawczykPointT<IntervalT>> const& center,
                                   Mat<KrawczykPointT<IntervalT>> const& Y)
{
    // A test of a box is a question, and leaves the thread's precision as it found it.  The test
    // works at the precision of the box, and sets the thread's precision to it below.
    const scoped_thread_precision restore_precision_on_exit(ThreadPrecision());

    krawczyk_detail::RequireCertifiableSystem(S, box.size());
    krawczyk_detail::RequireEvaluableSystem<IntervalT>(S);
    const Eigen::Index n = box.size();
    if (center.size() != n)
    {
        std::stringstream ss;
        ss << "Krawczyk: the center has " << center.size() << " coordinates but the box has " << n << ".";
        throw InvalidArgument(ss.str());
    }
    if (Y.rows() != n || Y.cols() != n)
    {
        std::stringstream ss;
        ss << "Krawczyk: the matrix Y is " << Y.rows() << " by " << Y.cols()
           << " but the system has " << n << " variables; it must be " << n << " by " << n << ".";
        throw InvalidArgument(ss.str());
    }

    // A box or a center that is not finite proves nothing, and containment questions about it
    // have no useful answer.
    if (!krawczyk_detail::AllFinite(box))
        return krawczyk_detail::NothingEvaluated<IntervalT>();
    for (Eigen::Index ii = 0; ii < n; ++ii)
        if (!is_finite(IntervalT(center(ii))))
            return krawczyk_detail::NothingEvaluated<IntervalT>();

    for (Eigen::Index ii = 0; ii < n; ++ii)
        if (!contains(box(ii), center(ii)))
        {
            std::stringstream ss;
            ss << "Krawczyk: the center is not in the box (coordinate " << ii
               << ").  The test's statements hold only for a center in the box.";
            throw InvalidArgument(ss.str());
        }

    return krawczyk_detail::Evaluate(S, box, center, Y);
}


/**
\brief The Krawczyk test of a box, with the customary center and matrix.

The center is the midpoint of the box, exactly.  The matrix is the inverse of the Jacobian at
the midpoint, computed in floating point arithmetic at the precision of the box (Remark 3.5;
ApproximateInverse).  Neither needs to be exact for the verdict to be rigorous.

\tparam IntervalT the complex interval type of the box (\c complex_iv_mp).

\param S the system.  Square, without a path variable, and one that evaluates over intervals.
\param box the box, one complex interval per variable.

\return the verdict, the box \f$K_{c,Y}(X)\f$, and the contraction bound.  When the Jacobian at
    the midpoint cannot be inverted the verdict is Undecided and the code is MatrixSolveFailure.
    When the box is not finite the verdict is Undecided and nothing is evaluated.  When the box
    meets a branch cut of the system the verdict is Undecided and \c undecided_due_to_branch_cut is set.

\throws UnsuitableSystem if the system is not square or has no variables; NotSupported if it has a path variable;
    InvalidArgument if the box has the wrong number of coordinates; NotSupported if the system does not evaluate over
    intervals.
*/
template <typename IntervalT>
KrawczykResult<IntervalT> Krawczyk(System const& S, Vec<IntervalT> const& box)
{
    using PointT = KrawczykPointT<IntervalT>;

    // A test of a box is a question, and leaves the thread's precision as it found it.  The test
    // works at the precision of the box, and sets the thread's precision to it below.
    const scoped_thread_precision restore_precision_on_exit(ThreadPrecision());

    krawczyk_detail::RequireCertifiableSystem(S, box.size());
    krawczyk_detail::RequireEvaluableSystem<IntervalT>(S);
    const Eigen::Index n = box.size();

    if (!krawczyk_detail::AllFinite(box))
        return krawczyk_detail::NothingEvaluated<IntervalT>();

    const unsigned digits = krawczyk_detail::LargestPrecision(box);
    if constexpr (IsVariablePrecision<IntervalT>::value)
        SetThreadPrecision(digits);

    // The exact midpoint is the center, and it is in the box.  The point the Jacobian is inverted
    // at is the midpoint at the working precision: the system takes its precision from the point,
    // and Y need not be exact.
    Vec<PointT> center(n), working_center(n);
    for (Eigen::Index ii = 0; ii < n; ++ii)
    {
        center(ii) = mid(box(ii));
        working_center(ii) = center(ii);
        Precision(working_center(ii), digits);
    }

    Mat<PointT> J_at_center(n, n);
    S.template SetAndReset<PointT>(working_center);
    S.JacobianInPlace(J_at_center);

    // The point type's own approximate inverse, found by the type of the matrix.
    Mat<PointT> Y;
    if (!ApproximateInverse(J_at_center, Y, digits))
    {
        KrawczykResult<IntervalT> result = krawczyk_detail::NothingEvaluated<IntervalT>();
        result.code = SuccessCode::MatrixSolveFailure;
        result.undecided_due_to_branch_cut = krawczyk_detail::MeetsBranchCut(S, box, digits);
        return result;
    }

    return krawczyk_detail::Evaluate(S, box, center, Y);
}


/**
\brief The Krawczyk test of a multiprecision box, carried out in double interval arithmetic.

The box is rounded outward to a box \f$X'\f$ of double intervals, which contains it, and the test
of \f$X'\f$ is run over the double intervals (`complex_iv_dbl`), with the customary center and
matrix.  What that proves about the box \f$X\f$ that was handed in:

- <b>NoRoot</b> for \f$X'\f$ is NoRoot for \f$X\f$, a part of it.
- <b>UniqueRoot</b> for \f$X'\f$ says \f$X'\f$ holds exactly one root, and that root is in the
  image \f$K(X')\f$.  If the image, enclosed in multiprecision, lies in \f$X\f$, the root is in
  \f$X\f$, and \f$X\f$ holds no other because \f$X'\f$ does not: UniqueRoot for \f$X\f$.  If the image
  does not lie in \f$X\f$ the root may be in \f$X'\f$ outside \f$X\f$, and the verdict is Undecided.
- Anything else is Undecided.

Nothing here needs a double box to be exactly the multiprecision one.  A verdict of Undecided
says only that double precision did not decide: the multiprecision test of the same box may.

\param S the system.  Square, without a path variable.
\param box the box \f$X\f$, one multiprecision complex interval per variable.
\return the verdict about \p box; the image \f$K(X')\f$ enclosed in multiprecision intervals at the
    largest precision among the coordinates of \p box, which holds every root of \p box; and the
    contraction bound of the double test.  Undecided, with nothing evaluated, when the box is not
    finite, when a coordinate is too large for a double, and when the system has an operation the
    double intervals lack (System::HasTranscendentalOperation).  \c undecided_due_to_branch_cut is
    never set.
\throws UnsuitableSystem if the system is not square or has no variables; NotSupported if it has a path variable;
    InvalidArgument if the box has the wrong number of coordinates.
*/
inline KrawczykResult<complex_iv_mp> KrawczykInDouble(System const& S, Vec<complex_iv_mp> const& box)
{
    const scoped_thread_precision restore_precision_on_exit(ThreadPrecision());

    krawczyk_detail::RequireCertifiableSystem(S, box.size());
    KrawczykResult<complex_iv_mp> result = krawczyk_detail::NothingEvaluated<complex_iv_mp>();
    const Eigen::Index n = box.size();
    if (!krawczyk_detail::AllFinite(box) || S.HasTranscendentalOperation())
        return result;

    const unsigned digits = krawczyk_detail::LargestPrecision(box);
    SetThreadPrecision(digits);

    Vec<complex_iv_dbl> box_in_double(n);
    for (Eigen::Index ii = 0; ii < n; ++ii)
        box_in_double(ii) = complex_iv_dbl(box(ii));        // outward: contains box(ii)
    if (!krawczyk_detail::AllFinite(box_in_double))
        return result;

    const KrawczykResult<complex_iv_dbl> in_double = Krawczyk(S, box_in_double);

    result.code = in_double.code;
    result.contraction_bound = real_mp(in_double.contraction_bound);
    result.image.resize(in_double.image.size());
    for (Eigen::Index ii = 0; ii < in_double.image.size(); ++ii)
        result.image(ii) = EncloseInMultiprecision(in_double.image(ii), digits);    // contains the double image

    if (in_double.verdict == KrawczykVerdict::NoRoot)
        result.verdict = KrawczykVerdict::NoRoot;
    else if (in_double.verdict == KrawczykVerdict::UniqueRoot)
    {
        bool image_in_box = true;
        for (Eigen::Index ii = 0; ii < n; ++ii)
            if (!contains(box(ii), result.image(ii)))
                image_in_box = false;
        if (image_in_box)
            result.verdict = KrawczykVerdict::UniqueRoot;
    }
    return result;
}

} // namespace algorithm
} // namespace bertini
