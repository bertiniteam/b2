//This file is part of Bertini 2.
//
//bertini2/parallel/path_result.hpp is free software: you can redistribute it and/or modify
//it under the terms of the GNU General Public License as published by
//the Free Software Foundation, either version 3 of the License, or
//(at your option) any later version.
//
//bertini2/parallel/path_result.hpp is distributed in the hope that it will be useful,
//but WITHOUT ANY WARRANTY; without even the implied warranty of
//MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
//GNU General Public License for more details.
//
//You should have received a copy of the GNU General Public License
//along with bertini2/parallel/path_result.hpp.  If not, see <http://www.gnu.org/licenses/>.
//
// Copyright(C) Bertini2 Development Team

/**
\file bertini2/parallel/path_result.hpp

\brief Result struct used in the manager-worker MPI protocol for ZeroDim.

In the unified speculative-full-path model a worker executes one WHOLE path (pre-endgame +
endgame), so the protocol is a single task/result pair:
  task   = SolnIndT path index
  result = FullPathResult<ComplexT>  (boundary data + final solution + endgame metadata)

FullPathResult carries Boost.Serialization support so Boost.MPI can transmit it via the existing
serialization for Eigen vectors and arbitrary-precision types.
*/

#pragma once

#include <deque>
#include <cstdint>
#include <cstring>
#include <limits>
#include <optional>
#include <string>

#include "bertini2/num_traits.hpp"
#include "bertini2/eigen_extensions.hpp"   // defines Vec<T> and sets up Eigen serialization plugin
#include "bertini2/mpfr_extensions.hpp"    // Boost.Serialization for real_mp, mpc_complex
#include "bertini2/common/config.hpp"      // SuccessCode (needs Vec<T> and <deque> first)

#include <boost/serialization/deque.hpp>
#include <boost/serialization/string.hpp>
#include <boost/serialization/vector.hpp>

namespace bertini {
namespace parallel {

constexpr int TAG_WORK_ITEM = 1;  ///< MPI message tag: manager -> worker work item.
constexpr int TAG_RESULT    = 2;  ///< MPI message tag: worker -> manager result.
constexpr int TAG_CAPACITY  = 3;  ///< MPI message tag: worker -> manager, max tasks in flight on that rank.



/**
\brief Work item for the speculative-full-path model: a path index plus its start point.

Rank 0 computes start points authoritatively and ships them to workers, so a worker never derives
its own (that, with authoritative pi, is what keeps start points -- and hence whole tracks --
identical across serial and distributed runs).
*/
template<typename ComplexT>
struct StartPointTask
{
    using SolnIndT = std::size_t;  ///< The path-index type.

    SolnIndT      path_index = std::numeric_limits<SolnIndT>::max();  ///< The path index (max value marks a sentinel).
    Vec<ComplexT> start_point;  ///< The authoritative start point for this path.

    /// \brief Query whether this is the sentinel "no more work" task.
    bool is_sentinel() const
    {
        return path_index == std::numeric_limits<SolnIndT>::max();
    }

    /// \brief Make the sentinel "no more work" task.
    static StartPointTask sentinel()
    {
        return StartPointTask{};  // default path_index == max
    }

    /// \cond PATH_RESULT_SERIALIZATION
    template<class Archive>
    void serialize(Archive& ar, unsigned const)
    {
        ar & path_index;
        ar & start_point;
    }
    /// \endcond
};


/**
\brief Result of executing one WHOLE path: start -> endgame boundary -> target.

The single result type for the speculative-full-path model.  A worker carries a path through both
the pre-endgame tracking and the endgame, so this bundles the boundary data (needed for the manager's
midpath/crossing check) together with the final solution and all endgame metadata.  The work item
that produces it is a StartPointTask (path index + rank 0's start point).

Its fields are those of a path record (records/solver_recording.hpp): where a path has a number for
each stage and the record keeps one for the whole path, the field holds the whole path's.  The
stages' own numbers, which the manager needs for its metadata to equal the worker's, follow them;
a record does not keep them.
*/
template<typename ComplexT>
struct FullPathResult
{
    using SolnIndT = std::size_t;  ///< The path-index type.
    using RealT    = typename NumTraits<ComplexT>::Real;  ///< The real companion of the complex type.

    SolnIndT      path_index             = 0;  ///< The index of the path this result is for.

    // boundary (pre-endgame) data
    SuccessCode   pre_endgame_success_code    = SuccessCode::NeverStarted;  ///< Outcome of pre-endgame tracking to the boundary.
    Vec<ComplexT> boundary_point;  ///< The space point at the endgame boundary.
    RealT         boundary_stepsize      = RealT(0);  ///< The step size at the endgame boundary.
    unsigned      boundary_precision     = DoublePrecision();  ///< The precision at the endgame boundary.

    // endgame data
    SuccessCode   endgame_success_code        = SuccessCode::NeverStarted;  ///< Outcome of the endgame.
    Vec<ComplexT> solution;  ///< The solution point (final endpoint of the path).
    double        function_residual              = 0;  ///< Residual of the system at the final solution.
    double        condition_number_internal_coords               = 0;  ///< Spectral condition number at the final solution, in the solver's internal coordinates, on the conjugate patch.
    double        condition_number_user_coords   = std::numeric_limits<double>::quiet_NaN();  ///< Spectral condition number at the final solution in the user's coordinates; NaN when not computed.
    Vec<double>   singular_values_user_coords;  ///< Singular values of the Jacobian in the user's coordinates at the final solution, largest first; empty when not computed.
    Vec<double>   singular_values_internal_coords;  ///< Singular values of the target functions' Jacobian at the final solution's unit representative, largest first (the spectrum behind condition_number_internal_coords).
    double        newton_residual                = 0;  ///< Final Newton residual.
    ComplexT      latest_time_used;  ///< The latest time the path reached: the endgame's once the track to the boundary succeeded, that track's otherwise.
    double        accuracy_estimate_internal_coords = 0;  ///< Estimated accuracy in the solver's internal coordinates (homogenized, on the patch).
    double        accuracy_estimate_user_coords  = 0;  ///< Estimated accuracy in the user's coordinates.
    std::optional<unsigned> cycle_number;  ///< The cycle number the endgame estimated at the endpoint; empty when the endgame did not succeed.
    unsigned      precision_digits             = 0;   ///< Digits the endgame finished in (= solution point's precision).
    unsigned      accuracy_digits              = 0;   ///< Trustworthy digit count, from the convergence agreement.

    // precision metadata (spans the whole path)
    bool          precision_changed              = false;  ///< Whether precision changed during the path.
    ComplexT      time_of_first_prec_increase;  ///< The time of the first precision increase (if any).
    unsigned      max_precision_used             = 0;  ///< The highest precision used over the whole path.

    // wall-clock time to execute the whole path (pre-endgame + endgame), in seconds
    double        path_time_seconds              = 0;  ///< Wall-clock seconds to execute the whole path.

    // where the path got to (the stamp every path carries; the point only when it did not succeed)
    unsigned      num_successful_steps           = 0;  ///< Successful predictor-corrector steps over the whole path.
    unsigned      num_failed_steps               = 0;  ///< Failed predictor-corrector steps over the whole path.
    Vec<ComplexT> latest_path_point;  ///< The last point the tracker reached on a path that did not succeed; empty otherwise.
    SampCont<ComplexT> endgame_samples;       ///< The endgame's last samples of the approach, oldest first; empty when the path never reached the endgame.
    TimeCont<ComplexT> endgame_sample_times;  ///< The time of each of endgame_samples.
    double        wall_clock_limit_seconds       = 0;  ///< The per-path wall-clock budget in force when the path ran, seconds; 0 = none.

    // the endgame-boundary crossing verdict.  Unlike everything above it, this is not known when
    // the path finishes -- whether a path crossed another is only decidable once every path has
    // reached the boundary -- so the manager writes it afterwards and the path is reported again.
    bool          crossing_unresolved            = false;  ///< Whether a crossing involving this path was detected at the endgame boundary and never resolved, so its endpoint cannot be vouched for.

    std::string   error_message;  ///< The message of the numerical error that ended this path; empty unless a success code is NumericalError.

    // The stages' own numbers, beside the whole path's above, which a record keeps in their place.
    unsigned      pre_endgame_num_successful_steps    = 0;  ///< Successful predictor-corrector steps of the track to the endgame boundary.
    unsigned      pre_endgame_num_failed_steps        = 0;  ///< Failed predictor-corrector steps of the track to the endgame boundary.
    bool          pre_endgame_precision_changed       = false;  ///< Whether precision increased during the track to the endgame boundary.
    ComplexT      pre_endgame_time_of_first_prec_increase;  ///< The time of the first precision increase of the track to the endgame boundary.
    unsigned      pre_endgame_max_precision_used      = 0;  ///< The highest precision used by the track to the endgame boundary.
    ComplexT      pre_endgame_latest_time_used;  ///< The latest time the track to the endgame boundary reached.
    Vec<ComplexT> pre_endgame_latest_path_point;  ///< Where the track to the endgame boundary stopped, when it did not succeed; empty otherwise.
    double        pre_endgame_time_seconds            = 0;  ///< Wall-clock seconds of the track to the endgame boundary.
    unsigned      endgame_num_successful_steps        = 0;  ///< Successful predictor-corrector steps over every tracker call the endgame made.
    unsigned      endgame_num_failed_steps            = 0;  ///< Failed predictor-corrector steps over every tracker call the endgame made.
    bool          endgame_precision_changed           = false;  ///< Whether precision increased during the endgame.
    ComplexT      endgame_time_of_first_prec_increase;  ///< The time of the first precision increase of the endgame.
    unsigned      endgame_max_precision_used          = 0;  ///< The highest precision used during the endgame.
    ComplexT      endgame_latest_time_used;  ///< The latest time the endgame reached.
    Vec<ComplexT> endgame_latest_path_point;  ///< Where the endgame stopped, when it did not succeed; empty otherwise.
    double        endgame_time_seconds                = 0;  ///< Wall-clock seconds of the endgame.

    /// \cond PATH_RESULT_SERIALIZATION
    template<class Archive>
    void serialize(Archive& ar, unsigned const)
    {
        ar & path_index;
        ar & pre_endgame_success_code;
        ar & boundary_point;
        ar & boundary_stepsize;
        ar & boundary_precision;
        ar & endgame_success_code;
        ar & solution;
        ar & function_residual;
        ar & condition_number_internal_coords;
        {
            // as its bit pattern: a text archive writes NaN, this field's "not computed", and
            // cannot read it back
            std::uint64_t bits = 0;
            std::memcpy(&bits, &condition_number_user_coords, sizeof bits);
            ar & bits;
            std::memcpy(&condition_number_user_coords, &bits, sizeof bits);
        }
        ar & singular_values_internal_coords;
        ar & singular_values_user_coords;
        ar & newton_residual;
        ar & latest_time_used;
        ar & accuracy_estimate_internal_coords;
        ar & accuracy_estimate_user_coords;
        {
            // an optional travels as whether it holds a value, then the value
            bool has_cycle_number = cycle_number.has_value();
            unsigned cycle_number_value = cycle_number.value_or(0);
            ar & has_cycle_number;
            ar & cycle_number_value;
            if (Archive::is_loading::value)
                cycle_number = has_cycle_number ? std::optional<unsigned>(cycle_number_value)
                                                : std::nullopt;
        }
        ar & precision_digits;
        ar & accuracy_digits;
        ar & precision_changed;
        ar & time_of_first_prec_increase;
        ar & max_precision_used;
        ar & path_time_seconds;
        ar & num_successful_steps;
        ar & num_failed_steps;
        ar & latest_path_point;
        ar & endgame_samples;
        ar & endgame_sample_times;
        ar & wall_clock_limit_seconds;
        ar & crossing_unresolved;
        ar & error_message;
        ar & pre_endgame_num_successful_steps;
        ar & pre_endgame_num_failed_steps;
        ar & pre_endgame_precision_changed;
        ar & pre_endgame_time_of_first_prec_increase;
        ar & pre_endgame_max_precision_used;
        ar & pre_endgame_latest_time_used;
        ar & pre_endgame_latest_path_point;
        ar & pre_endgame_time_seconds;
        ar & endgame_num_successful_steps;
        ar & endgame_num_failed_steps;
        ar & endgame_precision_changed;
        ar & endgame_time_of_first_prec_increase;
        ar & endgame_max_precision_used;
        ar & endgame_latest_time_used;
        ar & endgame_latest_path_point;
        ar & endgame_time_seconds;
    }
    /// \endcond
};

/**
\brief What a worker rank sends back for one task: the result, or why there is none.

A task has no result when an error that is not numerical stopped the rank's work (ADR-0092).
\tparam ResultT The result type.
*/
template<typename ResultT>
struct TaskOutcome
{
    bool        has_result = false;    ///< Whether `result` holds the task's result.
    ResultT     result;                ///< The result, when there is one.
    std::size_t error_path_index = 0;  ///< The path the rank's error happened on, when there is no result.
    std::string error;                 ///< The rank's error message, when there is no result.

    /// \cond PATH_RESULT_SERIALIZATION
    template<class Archive>
    void serialize(Archive& ar, unsigned const)
    {
        ar & has_result;
        ar & result;
        ar & error_path_index;
        ar & error;
    }
    /// \endcond
};

namespace detail {

// Sentinel detection and factory for the work-item type.  The work item is a StartPointTask whose
// max path_index marks "no more work".  (The plain-size_t overloads remain for any other caller.)

/// \brief Query whether a plain index value is the sentinel.
inline bool is_sentinel(std::size_t v)
{
    return v == std::numeric_limits<std::size_t>::max();
}

/// \brief Make the sentinel index value.
inline std::size_t make_sentinel(std::size_t)
{
    return std::numeric_limits<std::size_t>::max();
}

/// \brief Query whether a work-item task is the sentinel.
template<typename ComplexT>
bool is_sentinel(StartPointTask<ComplexT> const& t)
{
    return t.is_sentinel();
}

/// \brief Make the sentinel work-item task.
template<typename ComplexT>
StartPointTask<ComplexT> make_sentinel(StartPointTask<ComplexT> const&)
{
    return StartPointTask<ComplexT>::sentinel();
}

} // namespace detail

} // namespace parallel
} // namespace bertini
