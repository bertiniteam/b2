//This file is part of Bertini 2.
//
//test/utility/recalled_equals_computed.hpp is free software: you can redistribute it and/or modify
//it under the terms of the GNU General Public License as published by
//the Free Software Foundation, either version 3 of the License, or
//(at your option) any later version.
//
//test/utility/recalled_equals_computed.hpp is distributed in the hope that it will be useful,
//but WITHOUT ANY WARRANTY; without even the implied warranty of
//MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
//GNU General Public License for more details.
//
//You should have received a copy of the GNU General Public License
//along with test/utility/recalled_equals_computed.hpp.  If not, see <http://www.gnu.org/licenses/>.
//
// Copyright(C) 2027 by Bertini2 Development Team
//
// See <http://www.gnu.org/licenses/> for a copy of the license,
// as well as COPYING.  Bertini2 is provided with permitted
// additional terms in the b2/licenses/ directory.

/**
\file recalled_equals_computed.hpp

\brief Check that two results of a zero-dimensional solve are the same bit for bit: every field of
every path's metadata, every endpoint, every point at the endgame boundary, the midpath report, and
the grouping into solutions with the thresholds it used, which a recall reads from the answers.

A result recalled from a record must equal the result that was computed (principle 10 of the record
format).  The metadata's own `operator==` leaves out the times in seconds, which are not invariants
of a computation; here they are compared too, because a recall reads the recorded text of the
computed value, and gives back that value.  A double is compared by its bits (so NaN equals NaN,
and 0 differs from -0), and a multiprecision number by its value and its precision in bits.
*/

#pragma once

#include <cmath>
#include <cstdint>
#include <cstring>
#include <sstream>
#include <string>
#include <vector>

#include <boost/test/unit_test.hpp>

#include "bertini2/nag_algorithms/zero_dim_solve.hpp"

namespace bertini { namespace test {

/// \brief Whether two doubles have the same bits.
inline bool IsSameBitForBit(double a, double b)
{
    std::uint64_t bits_a = 0, bits_b = 0;
    std::memcpy(&bits_a, &a, sizeof a);
    std::memcpy(&bits_b, &b, sizeof b);
    return bits_a == bits_b;
}

/// \brief Whether two complex doubles have the same bits.
inline bool IsSameBitForBit(complex_dbl const& a, complex_dbl const& b)
{
    return IsSameBitForBit(a.real(), b.real()) && IsSameBitForBit(a.imag(), b.imag());
}

/// \brief Whether two multiprecision reals (as MPFR holds them) have the same precision and value, NaN equal to NaN.
inline bool IsSameBitForBit(mpfr_srcptr a, mpfr_srcptr b)
{
    if (mpfr_get_prec(a) != mpfr_get_prec(b))
        return false;
    if (mpfr_nan_p(a) || mpfr_nan_p(b))
        return mpfr_nan_p(a) && mpfr_nan_p(b);
    return mpfr_equal_p(a, b) && mpfr_signbit(a) == mpfr_signbit(b);
}

/// \brief Whether two multiprecision reals have the same precision and value.
inline bool IsSameBitForBit(real_mp const& a, real_mp const& b)
{
    return IsSameBitForBit(a.backend().data(), b.backend().data());
}

/// \brief Whether two multiprecision complex numbers have the same precision and value, part by part.
inline bool IsSameBitForBit(complex_mp const& a, complex_mp const& b)
{
    return IsSameBitForBit(mpc_realref(a.backend().data()), mpc_realref(b.backend().data()))
        && IsSameBitForBit(mpc_imagref(a.backend().data()), mpc_imagref(b.backend().data()));
}

/// \brief Whether two vectors have the same size and the same entries bit for bit.
template <typename T>
bool IsSameBitForBit(Vec<T> const& a, Vec<T> const& b)
{
    if (a.size() != b.size())
        return false;
    for (Eigen::Index ii = 0; ii < a.size(); ++ii)
        if (!IsSameBitForBit(a(ii), b(ii)))
            return false;
    return true;
}

/// \brief Whether two sequences (of points or of times) have the same length and the same entries bit for bit.
template <typename T>
bool IsSameBitForBit(std::deque<T> const& a, std::deque<T> const& b)
{
    if (a.size() != b.size())
        return false;
    for (std::size_t ii = 0; ii < a.size(); ++ii)
        if (!IsSameBitForBit(a[ii], b[ii]))
            return false;
    return true;
}

/// \brief Whether two optional cycle numbers are the same.
inline bool IsSameBitForBit(std::optional<unsigned> const& a, std::optional<unsigned> const& b) { return a == b; }

/// \brief Whether two flags, counts or texts are the same.
template <typename T, typename = std::enable_if_t<std::is_integral<T>::value || std::is_enum<T>::value>>
bool IsSameBitForBit(T a, T b) { return a == b; }

/// \brief Whether two texts are the same.
inline bool IsSameBitForBit(std::string const& a, std::string const& b) { return a == b; }

/**
\brief Check one field of two structs, naming it when it differs.

\param where What the two structs are, for the message.
\param field The field's name.
\param a The field of the first.
\param b The field of the second.
*/
template <typename T>
void CheckFieldIsSame(std::string const& where, char const* field, T const& a, T const& b)
{
    BOOST_CHECK_MESSAGE(IsSameBitForBit(a, b), where << ": " << field << " differs");
}

/// \brief Check two tracks' metadata in every field, the time in seconds included.
template <typename ComplexT>
void CheckSameInEveryField(std::string const& where, algorithm::TrackMetaData<ComplexT> const& a, algorithm::TrackMetaData<ComplexT> const& b)
{
    CheckFieldIsSame(where, "pre_endgame.success_code", a.success_code, b.success_code);
    CheckFieldIsSame(where, "pre_endgame.num_successful_steps", a.num_successful_steps, b.num_successful_steps);
    CheckFieldIsSame(where, "pre_endgame.num_failed_steps", a.num_failed_steps, b.num_failed_steps);
    CheckFieldIsSame(where, "pre_endgame.precision_changed", a.precision_changed, b.precision_changed);
    CheckFieldIsSame(where, "pre_endgame.time_of_first_prec_increase", a.time_of_first_prec_increase, b.time_of_first_prec_increase);
    CheckFieldIsSame(where, "pre_endgame.max_precision_used", a.max_precision_used, b.max_precision_used);
    CheckFieldIsSame(where, "pre_endgame.final_precision", a.final_precision, b.final_precision);
    CheckFieldIsSame(where, "pre_endgame.last_used_stepsize", a.last_used_stepsize, b.last_used_stepsize);
    CheckFieldIsSame(where, "pre_endgame.latest_time_used", a.latest_time_used, b.latest_time_used);
    CheckFieldIsSame(where, "pre_endgame.latest_path_point", a.latest_path_point, b.latest_path_point);
    CheckFieldIsSame(where, "pre_endgame.time_seconds", a.time_seconds, b.time_seconds);
    CheckFieldIsSame(where, "pre_endgame.wall_clock_limit_seconds", a.wall_clock_limit_seconds, b.wall_clock_limit_seconds);
}

/// \brief Check two endgames' metadata in every field, the time in seconds included.
template <typename ComplexT>
void CheckSameInEveryField(std::string const& where, algorithm::EndgameMetaData<ComplexT> const& a, algorithm::EndgameMetaData<ComplexT> const& b)
{
    CheckFieldIsSame(where, "endgame.success_code", a.success_code, b.success_code);
    CheckFieldIsSame(where, "endgame.condition_number_internal_coords", a.condition_number_internal_coords, b.condition_number_internal_coords);
    CheckFieldIsSame(where, "endgame.condition_number_user_coords", a.condition_number_user_coords, b.condition_number_user_coords);
    CheckFieldIsSame(where, "endgame.singular_values_user_coords", a.singular_values_user_coords, b.singular_values_user_coords);
    CheckFieldIsSame(where, "endgame.singular_values_internal_coords", a.singular_values_internal_coords, b.singular_values_internal_coords);
    CheckFieldIsSame(where, "endgame.newton_residual", a.newton_residual, b.newton_residual);
    CheckFieldIsSame(where, "endgame.function_residual", a.function_residual, b.function_residual);
    CheckFieldIsSame(where, "endgame.accuracy_estimate_internal_coords", a.accuracy_estimate_internal_coords, b.accuracy_estimate_internal_coords);
    CheckFieldIsSame(where, "endgame.accuracy_estimate_user_coords", a.accuracy_estimate_user_coords, b.accuracy_estimate_user_coords);
    CheckFieldIsSame(where, "endgame.cycle_number", a.cycle_number, b.cycle_number);
    CheckFieldIsSame(where, "endgame.precision_digits", a.precision_digits, b.precision_digits);
    CheckFieldIsSame(where, "endgame.accuracy_digits", a.accuracy_digits, b.accuracy_digits);
    CheckFieldIsSame(where, "endgame.samples", a.samples, b.samples);
    CheckFieldIsSame(where, "endgame.sample_times", a.sample_times, b.sample_times);
    CheckFieldIsSame(where, "endgame.latest_time_used", a.latest_time_used, b.latest_time_used);
    CheckFieldIsSame(where, "endgame.latest_path_point", a.latest_path_point, b.latest_path_point);
    CheckFieldIsSame(where, "endgame.num_successful_steps", a.num_successful_steps, b.num_successful_steps);
    CheckFieldIsSame(where, "endgame.num_failed_steps", a.num_failed_steps, b.num_failed_steps);
    CheckFieldIsSame(where, "endgame.precision_changed", a.precision_changed, b.precision_changed);
    CheckFieldIsSame(where, "endgame.time_of_first_prec_increase", a.time_of_first_prec_increase, b.time_of_first_prec_increase);
    CheckFieldIsSame(where, "endgame.max_precision_used", a.max_precision_used, b.max_precision_used);
    CheckFieldIsSame(where, "endgame.time_seconds", a.time_seconds, b.time_seconds);
}

/// \brief Check two paths' metadata in every field of every stage, the times in seconds included.
template <typename ComplexT>
void CheckSameInEveryField(std::string const& where, algorithm::ZeroDimMetaData<ComplexT> const& a, algorithm::ZeroDimMetaData<ComplexT> const& b)
{
    CheckFieldIsSame(where, "path_index", a.path_index, b.path_index);
    CheckFieldIsSame(where, "time_seconds", a.time_seconds, b.time_seconds);
    CheckFieldIsSame(where, "error_message", a.error_message, b.error_message);
    CheckSameInEveryField(where, a.pre_endgame, b.pre_endgame);
    CheckFieldIsSame(where, "midpath.crossing_detected", a.midpath.crossing_detected, b.midpath.crossing_detected);
    CheckFieldIsSame(where, "midpath.num_times_tracked_again", a.midpath.num_times_tracked_again, b.midpath.num_times_tracked_again);
    CheckFieldIsSame(where, "midpath.crossing_unresolved", a.midpath.crossing_unresolved, b.midpath.crossing_unresolved);
    CheckSameInEveryField(where, a.endgame, b.endgame);
    CheckFieldIsSame(where, "endpoint.is_finite", a.endpoint.is_finite, b.endpoint.is_finite);
    CheckFieldIsSame(where, "endpoint.is_real", a.endpoint.is_real, b.endpoint.is_real);
    CheckFieldIsSame(where, "endpoint.is_nonsolution", a.endpoint.is_nonsolution, b.endpoint.is_nonsolution);
    CheckFieldIsSame(where, "solution.multiplicity", a.solution.multiplicity, b.solution.multiplicity);
    CheckFieldIsSame(where, "solution.is_solution_representative", a.solution.is_solution_representative, b.solution.is_solution_representative);
    CheckFieldIsSame(where, "solution.is_singular", a.solution.is_singular, b.solution.is_singular);
}

/**
\brief Check that a recalled result equals the computed one bit for bit: every field of every path's
metadata, every endpoint, every point at the endgame boundary, the midpath report, each solution's
paths and representative, and the thresholds the solutions were found with.

\param computed The result of the solve that computed the paths.
\param recalled The result of the solve that recalled them.
*/
template <typename ComplexT>
void CheckRecalledEqualsComputed(algorithm::ZeroDimResult<ComplexT> const& computed, algorithm::ZeroDimResult<ComplexT> const& recalled)
{
    BOOST_REQUIRE_EQUAL(computed.PathMetadata().size(), recalled.PathMetadata().size());
    for (std::size_t ii = 0; ii < computed.PathMetadata().size(); ++ii)
    {
        std::ostringstream where;
        where << "path " << ii;
        CheckSameInEveryField(where.str(), computed.PathMetadata()[ii], recalled.PathMetadata()[ii]);
        CheckFieldIsSame(where.str(), "endpoint in the solver's coordinates",
                         computed.SolutionsInternalCoords()[ii], recalled.SolutionsInternalCoords()[ii]);
        CheckFieldIsSame(where.str(), "point at the endgame boundary",
                         computed.EndgameBoundaryPoints()[ii], recalled.EndgameBoundaryPoints()[ii]);
    }
    auto const& a = computed.MidpathReport();
    auto const& b = recalled.MidpathReport();
    CheckFieldIsSame("midpath report", "passed", a.passed, b.passed);
    CheckFieldIsSame("midpath report", "num_crossings_detected", a.num_crossings_detected, b.num_crossings_detected);
    CheckFieldIsSame("midpath report", "num_resolve_attempts", a.num_resolve_attempts, b.num_resolve_attempts);
    BOOST_CHECK_MESSAGE(a.crossed_path_indices == b.crossed_path_indices, "midpath report: crossed_path_indices differs");

    // what a recall reads from the answers: the grouping into solutions, and the thresholds it used
    auto const solutions_computed = computed.Solutions();
    auto const solutions_recalled = recalled.Solutions();
    BOOST_REQUIRE_EQUAL(solutions_computed.size(), solutions_recalled.size());
    for (std::size_t kk = 0; kk < solutions_computed.size(); ++kk)
    {
        std::ostringstream where;
        where << "solution " << kk;
        auto const& s = solutions_computed[kk];
        auto const& t = solutions_recalled[kk];
        CheckFieldIsSame(where.str(), "representative path", s.RepresentativePath().Index(), t.RepresentativePath().Index());
        std::vector<std::size_t> paths_s, paths_t;
        for (auto const& path : s.Paths())
            paths_s.push_back(path.Index());
        for (auto const& path : t.Paths())
            paths_t.push_back(path.Index());
        BOOST_CHECK_MESSAGE(paths_s == paths_t, where.str() << ": its paths differ");
        CheckFieldIsSame(where.str(), "point", s.Point(), t.Point());
    }
    CheckFieldIsSame("thresholds", "same_point_tolerance", computed.SamePointTolerance(), recalled.SamePointTolerance());
    auto const& thresholds_computed = computed.PostProcessingThresholds();
    auto const& thresholds_recalled = recalled.PostProcessingThresholds();
    CheckFieldIsSame("thresholds", "same_point_tolerance_multiplier", thresholds_computed.same_point_tolerance_multiplier,
                     thresholds_recalled.same_point_tolerance_multiplier);
    CheckFieldIsSame("thresholds", "condition_number_threshold", thresholds_computed.condition_number_threshold,
                     thresholds_recalled.condition_number_threshold);
}

}} // namespace bertini::test
