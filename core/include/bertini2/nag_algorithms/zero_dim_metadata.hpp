//This file is part of Bertini 2.
//
//zero_dim_metadata.hpp is free software: you can redistribute it and/or modify
//it under the terms of the GNU General Public License as published by
//the Free Software Foundation, either version 3 of the License, or
//(at your option) any later version.
//
//zero_dim_metadata.hpp is distributed in the hope that it will be useful,
//but WITHOUT ANY WARRANTY; without even the implied warranty of
//MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
//GNU General Public License for more details.
//
//You should have received a copy of the GNU General Public License
//along with zero_dim_metadata.hpp.  If not, see <http://www.gnu.org/licenses/>.
//
// Copyright(C) 2015 - 2026 by Bertini2 Development Team
//
// See <http://www.gnu.org/licenses/> for a copy of the license,
// as well as COPYING.  Bertini2 is provided with permitted
// additional terms in the b2/licenses/ directory.

/**
\file zero_dim_metadata.hpp

\brief What is known of one path of a zero-dimensional solve, one struct for each stage that
computes it.

A zero-dimensional solve does five things to a path, in this order, and each writes a struct of
its own:

1. it tracks the path from its start to the endgame boundary (TrackMetaData);
2. it compares the tracks with each other at the boundary (MidpathMetaData);
3. it runs an endgame from the boundary to the target (EndgameMetaData);
4. it judges the endgame's endpoint against thresholds (EndpointMetaData);
5. it finds the solutions among the endpoints of every path (SolutionMetaData).

ZeroDimMetaData is those five for one path.  A plain track, which is a tracker run and nothing
more, has a TrackMetaData alone.  A path is not a solution: what a path computed by itself, and
what its endpoint says about itself, is in the first, third and fourth structs, and what could
only be said by looking at the other paths is in the second and fifth.
*/

#pragma once

#include <cmath>
#include <deque>
#include <limits>
#include <optional>
#include <ostream>
#include <string>

#include "bertini2/eigen_extensions.hpp"
#include "bertini2/num_traits.hpp"
#include "bertini2/common/config.hpp"
#include "bertini2/nag_algorithms/common/config.hpp"

namespace bertini {
namespace algorithm {

/**
\brief A real number of a path's metadata that was not computed: NaN.

A value that was not computed is NaN, never 0 or a negative number, so that no comparison with a
tolerance passes for it: `residual < tolerance` is false for NaN and true for 0.

\tparam RealT The real number type of the field.
\return A quiet NaN.
*/
template<typename RealT>
RealT NotComputed()
{
    return std::numeric_limits<RealT>::quiet_NaN();
}

/**
\brief Whether two values of a real field of a path's metadata are the same: equal, or both not
computed.  NaN is not equal to itself, so `==` alone would call two paths that computed nothing different.

\param a One value.
\param b The other.
\return Whether they are the same.
*/
template<typename RealT>
bool IsSameValueOrBothNotComputed(RealT const& a, RealT const& b)
{
    using std::isnan;
    return a == b || (isnan(a) && isnan(b));
}

/**
\brief What one run of a tracker did: a plain track, or the track of a zero-dimensional solve's
path from its start to the endgame boundary.

Everything here is about this one run.  The step counts, the precision facts and the time are the
run's own, not a path's totals.
*/
template<typename ComplexT>
struct TrackMetaData
{
    using RealT = typename NumTraits<ComplexT>::Real;  ///< The real number type.

    SuccessCode success_code = SuccessCode::NeverStarted;  ///< How the run ended.

    unsigned num_successful_steps = 0;  ///< Predictor-corrector steps that succeeded in this run.
    unsigned num_failed_steps = 0;      ///< Predictor-corrector steps that failed and were retried smaller in this run.

    bool precision_changed = false;                       ///< Whether the working precision changed during this run.
    ComplexT time_of_first_prec_increase;                 ///< The time of the first increase in precision during this run.
    decltype(DefaultPrecision()) max_precision_used = 0;  ///< The highest precision (digits) used in this run, for every kind of tracker; a fixed-precision tracker reports its one precision.

    /// The precision the tracker was using when the run ended.  Carried explicitly, and not read off
    /// the endpoint: an adaptive tracker's endpoint is always stored in multiprecision, so a run that
    /// stayed in double has an endpoint whose own precision no longer says what was in use.  An
    /// endgame that continues from this run resumes at this precision.
    unsigned final_precision = DoublePrecision();
    RealT last_used_stepsize = NotComputed<RealT>();  ///< The last step size the run used.  An endgame that continues from this run begins with it.  NaN for a run never started.

    ComplexT latest_time_used;  ///< The latest time the run reached: its end time when it succeeded, the tracker's time when it stopped otherwise.
    /// Where the tracker was when it gave up: the last point reached, in the tracker's internal
    /// coordinates, for a run that did NOT succeed, whether it failed, was stopped or ran out of
    /// budget.  Read with latest_time_used, which holds the matching time.  Empty for a successful
    /// run, whose endpoint is the point, and for a run never started.
    Vec<ComplexT> latest_path_point;

    double time_seconds = 0.0;  ///< Wall-clock time of this run, seconds.  Not an identity field (excluded from operator==).
    /// The wall-clock budget this run was under, seconds; 0 = none.  In a zero-dimensional solve the
    /// budget is the whole path's, so the endgame that follows shares it.  Kept with the run so a
    /// later one can tell whether it is asking more patience of an abandoned path than the run that
    /// abandoned it.
    double wall_clock_limit_seconds = 0;

    /// \brief Equality comparison over the identity fields (time_seconds is excluded).
    bool operator==(TrackMetaData<ComplexT> const& other) const
    {
        return success_code == other.success_code
            && num_successful_steps == other.num_successful_steps
            && num_failed_steps == other.num_failed_steps
            && precision_changed == other.precision_changed
            && time_of_first_prec_increase == other.time_of_first_prec_increase
            && max_precision_used == other.max_precision_used
            && final_precision == other.final_precision
            && IsSameValueOrBothNotComputed(last_used_stepsize, other.last_used_stepsize)
            && latest_time_used == other.latest_time_used
            && wall_clock_limit_seconds == other.wall_clock_limit_seconds
            && latest_path_point.size() == other.latest_path_point.size()
            && (latest_path_point.size() == 0
                || (latest_path_point.array() == other.latest_path_point.array()).all());
    }
};

/// \brief Stream insertion: write the fields one per line.
template<typename NumT>
std::ostream& operator<<(std::ostream& out, TrackMetaData<NumT> const& meta)
{
    out << "success_code = " << meta.success_code << std::endl;
    out << "num_successful_steps = " << meta.num_successful_steps << std::endl;
    out << "num_failed_steps = " << meta.num_failed_steps << std::endl;
    out << "precision_changed = " << meta.precision_changed << std::endl;
    out << "time_of_first_prec_increase = " << meta.time_of_first_prec_increase << std::endl;
    out << "max_precision_used = " << meta.max_precision_used << std::endl;
    out << "final_precision = " << meta.final_precision << std::endl;
    out << "last_used_stepsize = " << meta.last_used_stepsize << std::endl;
    out << "latest_time_used = " << meta.latest_time_used << std::endl;
    out << "latest_path_point = " << meta.latest_path_point.transpose() << std::endl;
    out << "time_seconds = " << meta.time_seconds << std::endl;
    out << "wall_clock_limit_seconds = " << meta.wall_clock_limit_seconds << std::endl;
    return out;
}


/**
\brief What the midpath check found about one track to the endgame boundary.

Two distinct paths at the same point at the endgame boundary is a probability-0 event: it means a
path crossed onto another, not a benign coincidence.  The solve compares the tracks of one segment
at the boundary, tracks the ones it finds together again with tighter settings, and compares again.
This is what that came to for one track.

\see MidpathCheckReport, which says the same for the whole solve.
*/
struct MidpathMetaData
{
    bool crossing_detected = false;        ///< Whether some check found this track at the same point as another.
    unsigned num_times_tracked_again = 0;  ///< How many times the path was tracked again because of it.
    /// Whether the last check still found this track at the same point as another.  The path's
    /// success codes may still read Success, but the library has already warned that its endpoint
    /// may be wrong; a consumer that builds on the endpoint checks this, not just the codes (b2#365).
    bool crossing_unresolved = false;

    /// \brief Equality comparison (compares all fields).
    bool operator==(MidpathMetaData const& other) const
    {
        return crossing_detected == other.crossing_detected
            && num_times_tracked_again == other.num_times_tracked_again
            && crossing_unresolved == other.crossing_unresolved;
    }
};

/// \brief Stream insertion: write the fields one per line.
inline
std::ostream& operator<<(std::ostream& out, MidpathMetaData const& meta)
{
    out << "crossing_detected = " << meta.crossing_detected << std::endl;
    out << "num_times_tracked_again = " << meta.num_times_tracked_again << std::endl;
    out << "crossing_unresolved = " << meta.crossing_unresolved << std::endl;
    return out;
}


/**
\brief What one run of an endgame computed, from the endgame boundary to the target time, and what
was measured at its endpoint.

One of these for a path, whatever the endgame did inside: a Cauchy endgame's every circle and its
whole descent in time are this one run, and the step counts here are totals over every call it made
of the tracker.
*/
template<typename ComplexT>
struct EndgameMetaData
{
    SuccessCode success_code = SuccessCode::NeverStarted;  ///< How the endgame ended.

    /// Spectral-norm condition number of the target system's Jacobian at the endpoint, in the
    /// solver's internal coordinates (the quantity `condition_number_threshold` is specified
    /// against).  For a patched system it is measured on the conjugate patch at the endpoint, so no
    /// patch enters it: max(s_1, 1) / min(s_n, 1), s = `singular_values_internal_coords` (b2#645, ADR-0110).
    /// NaN for an endpoint whose endgame did not succeed, where it is not computed.
    NumErrorT condition_number_internal_coords = NotComputed<NumErrorT>();
    /// Spectral-norm condition number of the user's functions' Jacobian with respect to the user's
    /// own variables, at the user's point (System::JacobianInUserCoordinates): the first of
    /// `singular_values_user_coords` over the last (b2#653).  It says how distorted that Jacobian is
    /// -- how many digits a linear solve with it loses -- not how near the root is to singular: a
    /// Jacobian that shrinks evenly reads well conditioned, and one equation in one variable always
    /// reads 1.  Whether a solution is singular is not decided from it.  NaN for an endpoint at
    /// infinity, where the user's coordinates do not exist, and for one whose endgame did not succeed.
    NumErrorT condition_number_user_coords = NotComputed<NumErrorT>();
    /// The singular values of System::JacobianInUserCoordinates at the endpoint, largest first, at
    /// the endpoint's own precision (b2#653): the raw material for any measure in the user's
    /// coordinates -- the last alone bounds the error of the point you receive per unit of residual,
    /// in your units.  Empty for an endpoint at infinity and for one whose endgame did not succeed.
    Vec<NumErrorT> singular_values_user_coords;
    /// The singular values of the target system's functions' Jacobian (homogenized, without the
    /// patch's rows) at the endpoint's unit representative, largest first, at the endpoint's own
    /// precision: one per function, and independent of the patch (b2#645).  An unpatched system's are
    /// those of its whole Jacobian at the endpoint.  `condition_number_internal_coords` is made from them.  Published
    /// raw so a caller can read a numerical rank at a tolerance of ITS choosing: no single tolerance
    /// is right for every endpoint, and a rank verdict baked in here would misjudge someone's regular
    /// root (b2#409).  Empty when the endgame did not succeed.
    Vec<NumErrorT> singular_values_internal_coords;

    NumErrorT newton_residual = NotComputed<NumErrorT>();    ///< The latest Newton residual.  NaN when the endgame did not succeed, where it is not computed.
    NumErrorT function_residual = NotComputed<NumErrorT>();  ///< The latest function residual.  NaN when the endgame did not succeed, where it is not computed.

    // Two accuracy estimates, and each says in its NAME which coordinates it is in (ADR-0069).
    // Both are the distance between the endgame's last two approximations of the root.  The
    // internal one does not grow with the scale of the solution.  The user one is the absolute
    // error in the units of the caller's own variables; divided by max(1, size of the solution)
    // it is what the endgame's convergence test compares against final_tolerance (ADR-0084).  There is deliberately no field named plain
    // `accuracy_estimate`: a reader takes that to be in their own coordinates, and it was not.
    NumErrorT accuracy_estimate_internal_coords = NotComputed<NumErrorT>();  ///< Distance between the endgame's last two approximations, in the solver's internal coordinates (homogenized, on the patch).  It does not grow with the scale of the solution, and it is not the accuracy of the point you receive.  NaN when the endgame did not succeed, where it is not computed.
    NumErrorT accuracy_estimate_user_coords = NotComputed<NumErrorT>();      ///< Distance between the endgame's last two approximations after each is dehomogenized: the absolute error in the units of the user's variables.  For a finite solution, at most final_tolerance * max(1, size of the solution).  NaN when the endgame did not succeed, where it is not computed.

    /// The cycle number the endgame estimated at the endpoint, at least 1; empty when the endgame
    /// did not succeed, so that it estimated none (b2#536), and for the endgame that is off.
    std::optional<unsigned> cycle_number;

    // Honest precision/accuracy of the computed endpoint, as DIGIT COUNTS.  precision_digits is the
    // working precision the endgame actually finished in (DoublePrecision() ~16 for a path that stayed in
    // the adaptive-numeric-type endgame's hardware-double fast lane; the mpfr precision for one that
    // escalated).  accuracy_digits is how many of those digits are trustworthy, from the convergence
    // agreement in the user's coordinates: floor(-log10(the endgame's ConvergenceError())), clamped to
    // [0, precision_digits].  Read together:
    // "computed in precision_digits digits, good to accuracy_digits of them."
    unsigned precision_digits = 0;  ///< Working precision (digits) the endgame finished this endpoint in; 0, which no precision is, when the endgame did not succeed.
    unsigned accuracy_digits = 0;   ///< Trustworthy digit count, from the convergence agreement.  Also 0 when the endgame did not succeed: precision_digits tells the two apart.

    /// The endgame's last samples of the path on its way to the target, oldest first, for every path
    /// that reached the endgame, converged or not.  Each is at the precision it was computed in, in
    /// the solver's internal coordinates.  They are the approach itself -- the Cauchy endgame's are
    /// the points where its circles start, not the circles -- and cannot be recomputed from the endpoint.
    SampCont<ComplexT> samples;
    TimeCont<ComplexT> sample_times;  ///< The time of each of samples.

    ComplexT latest_time_used;  ///< The latest time the endgame reached: its end time when it succeeded, the tracker's time when it stopped otherwise.
    /// Where the tracker was when the endgame gave up, in the tracker's internal coordinates; empty
    /// for an endgame that succeeded and for one never begun.  On a Cauchy endgame the point may lie
    /// on a sample circle and not on the real segment to the target.
    Vec<ComplexT> latest_path_point;

    unsigned num_successful_steps = 0;  ///< Predictor-corrector steps that succeeded, over every tracker call the endgame made.
    unsigned num_failed_steps = 0;      ///< Predictor-corrector steps that failed and were retried smaller, over every tracker call the endgame made.

    bool precision_changed = false;                       ///< Whether the working precision changed during the endgame.
    ComplexT time_of_first_prec_increase;                 ///< The time of the first increase in precision during the endgame.
    decltype(DefaultPrecision()) max_precision_used = 0;  ///< The highest precision (digits) used during the endgame.

    double time_seconds = 0.0;  ///< Wall-clock time of the endgame, seconds.  Not an identity field (excluded from operator==).

    /// \brief Equality comparison over the identity fields (time_seconds is excluded).
    bool operator==(EndgameMetaData<ComplexT> const& other) const
    {
        return success_code == other.success_code
            && IsSameValueOrBothNotComputed(condition_number_internal_coords, other.condition_number_internal_coords)
            && IsSameValueOrBothNotComputed(condition_number_user_coords, other.condition_number_user_coords)
            && IsSameValueOrBothNotComputed(newton_residual, other.newton_residual)
            && IsSameValueOrBothNotComputed(function_residual, other.function_residual)
            && IsSameValueOrBothNotComputed(accuracy_estimate_internal_coords, other.accuracy_estimate_internal_coords)
            && IsSameValueOrBothNotComputed(accuracy_estimate_user_coords, other.accuracy_estimate_user_coords)
            && cycle_number == other.cycle_number
            && precision_digits == other.precision_digits
            && accuracy_digits == other.accuracy_digits
            && latest_time_used == other.latest_time_used
            && num_successful_steps == other.num_successful_steps
            && num_failed_steps == other.num_failed_steps
            && precision_changed == other.precision_changed
            && time_of_first_prec_increase == other.time_of_first_prec_increase
            && max_precision_used == other.max_precision_used
            && singular_values_internal_coords.size() == other.singular_values_internal_coords.size()
            && (singular_values_internal_coords.size() == 0
                || (singular_values_internal_coords.array() == other.singular_values_internal_coords.array()).all())
            && singular_values_user_coords.size() == other.singular_values_user_coords.size()
            && (singular_values_user_coords.size() == 0
                || (singular_values_user_coords.array() == other.singular_values_user_coords.array()).all())
            && samples == other.samples
            && sample_times == other.sample_times
            && latest_path_point.size() == other.latest_path_point.size()
            && (latest_path_point.size() == 0
                || (latest_path_point.array() == other.latest_path_point.array()).all());
    }
};

/// \brief Stream insertion: write the fields one per line.
template<typename NumT>
std::ostream& operator<<(std::ostream& out, EndgameMetaData<NumT> const& meta)
{
    out << "success_code = " << meta.success_code << std::endl;
    out << "condition_number_internal_coords = " << meta.condition_number_internal_coords << std::endl;
    out << "singular_values_internal_coords = " << meta.singular_values_internal_coords.transpose() << std::endl;
    out << "condition_number_user_coords = " << meta.condition_number_user_coords << std::endl;
    out << "singular_values_user_coords = " << meta.singular_values_user_coords.transpose() << std::endl;
    out << "newton_residual = " << meta.newton_residual << std::endl;
    out << "function_residual = " << meta.function_residual << std::endl;
    out << "accuracy_estimate_internal_coords = " << meta.accuracy_estimate_internal_coords << std::endl;
    out << "accuracy_estimate_user_coords = " << meta.accuracy_estimate_user_coords << std::endl;
    out << "cycle_number = ";
    if (meta.cycle_number)
        out << *meta.cycle_number;
    else
        out << "none";
    out << std::endl;
    out << "precision_digits = " << meta.precision_digits << std::endl;
    out << "accuracy_digits = " << meta.accuracy_digits << std::endl;
    for (std::size_t ii = 0; ii < meta.samples.size(); ++ii)
        out << "sample at " << meta.sample_times[ii] << " = " << meta.samples[ii].transpose() << std::endl;
    out << "latest_time_used = " << meta.latest_time_used << std::endl;
    out << "latest_path_point = " << meta.latest_path_point.transpose() << std::endl;
    out << "num_successful_steps = " << meta.num_successful_steps << std::endl;
    out << "num_failed_steps = " << meta.num_failed_steps << std::endl;
    out << "precision_changed = " << meta.precision_changed << std::endl;
    out << "time_of_first_prec_increase = " << meta.time_of_first_prec_increase << std::endl;
    out << "max_precision_used = " << meta.max_precision_used << std::endl;
    out << "time_seconds = " << meta.time_seconds << std::endl;
    return out;
}


/**
\brief What one path's endpoint says about itself, judged against thresholds.

Every fact here is decided from this path's endpoint alone and needs no other path, so a path run
by itself can carry them.  PostProcessEndpoint judges whether the endpoint is finite and real; only
ZeroDimSolver can say whether it is a nonsolution, since only it has the system as it was before it
was squared up, and it says so after the postprocessing.

\see PostProcessEndpoint
*/
struct EndpointMetaData
{
    bool is_finite = false;  ///< Whether the endpoint is finite (not at infinity).
    bool is_real = false;    ///< Whether the (dehomogenized) endpoint is real.
    /// Whether this finite, successful endpoint is NOT a solution of the actual target system: an
    /// extraneous root of the randomized square system that ZeroDimSolver makes of an
    /// over-determined one, which satisfies the random combinations but not the original equations.
    /// Orthogonal to is_finite (a nonsolution is finite).  Load-bearing for the regeneration
    /// cascade, which must find and discard nonsolutions.
    bool is_nonsolution = false;

    /// \brief Equality comparison (compares all fields).
    bool operator==(EndpointMetaData const& other) const
    {
        return is_finite == other.is_finite
            && is_real == other.is_real
            && is_nonsolution == other.is_nonsolution;
    }
};

/// \brief Stream insertion: write the fields one per line.
inline
std::ostream& operator<<(std::ostream& out, EndpointMetaData const& meta)
{
    out << "is_finite = " << meta.is_finite << std::endl;
    out << "is_real = " << meta.is_real << std::endl;
    out << "is_nonsolution = " << meta.is_nonsolution << std::endl;
    return out;
}


/**
\brief What grouping the endpoints of every path found about the solution a path ended at.

A solution is a distinct point; one or more paths end at it.  None of this is a fact about one
path: the multiplicity is the number of paths with the same target whose endpoints are the same
point, and which of them stands for the solution, and whether the solution is singular, can be said
only once they have been grouped.

\see PostProcessEndpointsIntoSolutions
*/
struct SolutionMetaData
{
    int multiplicity = 1;  ///< How many paths of this path's segment ended at this solution.
    /// Whether this path is the one that stands for its solution: of the paths that ended there,
    /// the one whose endpoint is given as the solution's point.  Exactly one of them is.
    bool is_solution_representative = true;
    bool is_singular = false;  ///< Whether the solution is singular: multiple, or ill-conditioned.

    /// \brief Equality comparison (compares all fields).
    bool operator==(SolutionMetaData const& other) const
    {
        return multiplicity == other.multiplicity
            && is_solution_representative == other.is_solution_representative
            && is_singular == other.is_singular;
    }
};

/// \brief Stream insertion: write the fields one per line.
inline
std::ostream& operator<<(std::ostream& out, SolutionMetaData const& meta)
{
    out << "multiplicity = " << meta.multiplicity << std::endl;
    out << "is_solution_representative = " << meta.is_solution_representative << std::endl;
    out << "is_singular = " << meta.is_singular << std::endl;
    return out;
}


/**
\brief One path of a zero-dimensional solve, stage by stage in the order the stages happen.

The totals over the two tracking stages are functions, so that no number is stored twice.
*/
template<typename ComplexT>
struct ZeroDimMetaData
{
    using SolnIndT = typename SolnCont<ComplexT>::size_type;  ///< Index type for paths.

    /// The path's index: the position of its start point.  There is no separate solution number:
    /// every result is stored at its path's index however the results arrive (b2#543).  A solve
    /// gives every path its index when it begins; metadata no solve made holds the largest value of
    /// the type, which no path has.
    SolnIndT path_index = std::numeric_limits<SolnIndT>::max();

    TrackMetaData<ComplexT>   pre_endgame;  ///< The track from the start to the endgame boundary.
    MidpathMetaData           midpath;      ///< What the midpath check found about that track.
    EndgameMetaData<ComplexT> endgame;      ///< The endgame, from the boundary to the target.
    EndpointMetaData          endpoint;     ///< What the endgame's endpoint says about itself.
    SolutionMetaData          solution;     ///< What was found about the solution the path ended at.

    double time_seconds = 0.0;  ///< Wall-clock time for the whole path, seconds.  Not an identity field (excluded from operator==).
    std::string error_message;  ///< The message of the numerical error that ended this path; empty unless a success code is NumericalError.

    /// \brief Predictor-corrector steps that succeeded on this path, before the endgame and during it.
    unsigned NumSuccessfulSteps() const { return pre_endgame.num_successful_steps + endgame.num_successful_steps; }

    /// \brief Predictor-corrector steps that failed and were retried smaller on this path, before the endgame and during it.
    unsigned NumFailedSteps() const { return pre_endgame.num_failed_steps + endgame.num_failed_steps; }

    /// \brief Whether the working precision changed anywhere on the path.
    bool PrecisionChanged() const { return pre_endgame.precision_changed || endgame.precision_changed; }

    /// \brief The time of the first increase in precision on the path; meaningful when PrecisionChanged().
    ComplexT const& TimeOfFirstPrecIncrease() const
    {
        return pre_endgame.precision_changed ? pre_endgame.time_of_first_prec_increase : endgame.time_of_first_prec_increase;
    }

    /// \brief The highest precision (digits) used anywhere on the path.
    decltype(DefaultPrecision()) MaxPrecisionUsed() const
    {
        return pre_endgame.max_precision_used > endgame.max_precision_used ? pre_endgame.max_precision_used : endgame.max_precision_used;
    }

    /// \brief The latest time the path reached: the endgame's once the track to the endgame boundary
    /// succeeded, that track's otherwise.
    ComplexT const& LatestTimeUsed() const
    {
        return pre_endgame.success_code == SuccessCode::Success ? endgame.latest_time_used : pre_endgame.latest_time_used;
    }

    /// \brief Where the tracker was when the path was given up, in the tracker's internal
    /// coordinates: the endgame's once the track to the endgame boundary succeeded, that track's
    /// otherwise.  Empty for a path that succeeded and for one never started.
    Vec<ComplexT> const& LatestPathPoint() const
    {
        return pre_endgame.success_code == SuccessCode::Success ? endgame.latest_path_point : pre_endgame.latest_path_point;
    }

    /// \brief Equality comparison over the identity fields (the times in seconds are excluded).
    bool operator==(ZeroDimMetaData<ComplexT> const& other) const
    {
        return path_index == other.path_index
            && pre_endgame == other.pre_endgame
            && midpath == other.midpath
            && endgame == other.endgame
            && endpoint == other.endpoint
            && solution == other.solution
            && error_message == other.error_message;
    }
};

/// \brief Stream insertion: write each stage's fields, one per line, under the stage's name.
// this is for interoperability with vectors of these in the Python bindings, for better or for worse.
template<typename NumT>
std::ostream& operator<<(std::ostream& out, ZeroDimMetaData<NumT> const& meta)
{
    out << "path_index = " << meta.path_index << std::endl;
    out << "time_seconds = " << meta.time_seconds << std::endl;
    out << "error_message = " << meta.error_message << std::endl;
    out << "pre_endgame:" << std::endl << meta.pre_endgame;
    out << "midpath:" << std::endl << meta.midpath;
    out << "endgame:" << std::endl << meta.endgame;
    out << "endpoint:" << std::endl << meta.endpoint;
    out << "solution:" << std::endl << meta.solution;
    return out;
}

} // namespace algorithm
} // namespace bertini
