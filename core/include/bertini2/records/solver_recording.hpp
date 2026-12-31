//This file is part of Bertini 2.
//
//solver_recording.hpp is free software: you can redistribute it and/or modify
//it under the terms of the GNU General Public License as published by
//the Free Software Foundation, either version 3 of the License, or
//(at your option) any later version.
//
//solver_recording.hpp is distributed in the hope that it will be useful,
//but WITHOUT ANY WARRANTY; without even the implied warranty of
//MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
//GNU General Public License for more details.
//
//You should have received a copy of the GNU General Public License
//along with solver_recording.hpp.  If not, see <http://www.gnu.org/licenses/>.
//
// Copyright(C) Bertini2 Development Team
//
// See <http://www.gnu.org/licenses/> for a copy of the license,
// as well as COPYING.  Bertini2 is provided with permitted
// additional terms in the b2/licenses/ directory.

/**
\file solver_recording.hpp

\brief FullPathResult <-> track-record serialization (b2rec/1; the arc's rung 4).

The whole-path result (parallel/path_result.hpp) is the manager-side unit of completed
work in every topology (serial / threaded / MPI): StoreFullPathResult is the single
installation point.  So a track record IS a serialized FullPathResult, and recall is
decoding one and replaying it through the same installer -- recalled solver state is
identical to computed state BY CONSTRUCTION.

Scalar encodings are exact and human-readable: doubles as %.17g decimal (round-trips
bit-exactly per IEEE-754), multiprecision values as full-precision decimal strings plus
their precision.  Points are the treasure -- they stay readable.
*/

#pragma once

#include <cstdio>
#include <cstdlib>
#include <string>
#include <type_traits>
#include <vector>

#include <boost/json.hpp>

#include "bertini2/num_traits.hpp"
#include "bertini2/parallel/path_result.hpp"

namespace bertini {
namespace records {

/// \brief A double as full-round-trip decimal text (%.17g: bit-exact per IEEE-754).
inline std::string ExactDoubleText(double v)
{
    char buffer[32];
    std::snprintf(buffer, sizeof(buffer), "%.17g", v);
    return buffer;
}

/// \brief Parse a double written by ExactDoubleText (bit-exact round trip).
inline double DoubleFromText(std::string const& s)
{
    return std::strtod(s.c_str(), nullptr);
}

/// \brief Encode one real scalar as text: doubles via %.17g; real_mp at full stored precision.
inline std::string EncodeRealScalar(double v) { return ExactDoubleText(v); }
/// \brief Encode one multiprecision real scalar as full-precision decimal text.
inline std::string EncodeRealScalar(real_mp const& v) { return v.str(0, std::ios::scientific); }

/// \brief Encode one complex value as ["re", "im", precision] (precision in digits).
inline boost::json::array EncodeComplexScalar(complex_dbl const& z)
{
    return {ExactDoubleText(z.real()), ExactDoubleText(z.imag()),
            static_cast<std::int64_t>(DoublePrecision())};
}
/// \brief Encode one multiprecision complex value as ["re", "im", precision].
inline boost::json::array EncodeComplexScalar(complex_mp const& z)
{
    return {z.real().str(0, std::ios::scientific), z.imag().str(0, std::ios::scientific),
            static_cast<std::int64_t>(z.precision())};
}

/// \brief Decode a complex value written by EncodeComplexScalar, at its recorded precision.
template <typename ComplexT>
ComplexT DecodeComplexScalar(boost::json::array const& triple);

/// \brief Decode a double-precision complex value.
template <>
inline complex_dbl DecodeComplexScalar<complex_dbl>(boost::json::array const& triple)
{
    return complex_dbl(DoubleFromText(std::string(triple.at(0).as_string())),
                       DoubleFromText(std::string(triple.at(1).as_string())));
}

/// \brief Decode a multiprecision complex value at its recorded precision.
template <>
inline complex_mp DecodeComplexScalar<complex_mp>(boost::json::array const& triple)
{
    auto const digits = static_cast<unsigned>(triple.at(2).as_int64());
    complex_mp z(real_mp(std::string(triple.at(0).as_string()), digits),
                 real_mp(std::string(triple.at(1).as_string()), digits));
    z.precision(digits);
    return z;
}

/// \brief Encode a point (vector of complex coordinates) as an array of scalar triples.
template <typename ComplexT>
boost::json::array EncodePoint(Vec<ComplexT> const& point)
{
    boost::json::array out;
    for (Eigen::Index ii = 0; ii < point.size(); ++ii)
        out.push_back(EncodeComplexScalar(point(ii)));
    return out;
}

/// \brief Decode a point written by EncodePoint.
template <typename ComplexT>
Vec<ComplexT> DecodePoint(boost::json::array const& coords)
{
    Vec<ComplexT> out(static_cast<Eigen::Index>(coords.size()));
    for (std::size_t ii = 0; ii < coords.size(); ++ii)
        out(static_cast<Eigen::Index>(ii)) = DecodeComplexScalar<ComplexT>(coords[ii].as_array());
    return out;
}

/// \brief Encode a list of points, each as EncodePoint does.
template <typename ComplexT>
boost::json::array EncodePoints(SampCont<ComplexT> const& points)
{
    boost::json::array out;
    for (auto const& p : points)
        out.push_back(EncodePoint(p));
    return out;
}

/// \brief Decode a list of points written by EncodePoints.
template <typename ComplexT>
SampCont<ComplexT> DecodePoints(boost::json::array const& points)
{
    SampCont<ComplexT> out;
    for (auto const& p : points)
        out.push_back(DecodePoint<ComplexT>(p.as_array()));
    return out;
}

/// \brief Encode a list of times, each as EncodeComplexScalar does.
template <typename ComplexT>
boost::json::array EncodeTimes(TimeCont<ComplexT> const& times)
{
    boost::json::array out;
    for (auto const& t : times)
        out.push_back(EncodeComplexScalar(t));
    return out;
}

/// \brief Decode a list of times written by EncodeTimes.
template <typename ComplexT>
TimeCont<ComplexT> DecodeTimes(boost::json::array const& times)
{
    TimeCont<ComplexT> out;
    for (auto const& t : times)
        out.push_back(DecodeComplexScalar<ComplexT>(t.as_array()));
    return out;
}

/**
\brief A run's start points as the text of a `start_points` definition.

`{"number_type": "double"|"multiple", "points": [[[re, im, digits], ...], ...]}`, the points in
path-index order and the coordinates the solver's own (homogenized where it homogenizes).
Exact: DecodePoint gives back the same numbers, each at its own precision.

\param points The start points.
\return The JSON document, one point per line.
*/
template <typename ComplexT>
std::string StartPointsAsJson(std::vector<Vec<ComplexT>> const& points)
{
    std::string out = std::string("{\"number_type\": \"")
        + (std::is_same<ComplexT, complex_dbl>::value ? "double" : "multiple") + "\", \"points\": [";
    for (std::size_t ii = 0; ii < points.size(); ++ii)
    {
        out += ii == 0 ? "\n" : ",\n";
        out += boost::json::serialize(EncodePoint(points[ii]));
    }
    return out + "\n]}\n";
}

/**
\brief The fixed canonical name of a tracker/endgame SuccessCode, for the records.

Integer enum values could renumber across versions; the NAME is the durable,
read-without-bertini rendering, recorded beside the integer in every track record.

\param code The success code to name.
\return Its fixed string name (never the numeric value).
*/
inline std::string CanonicalName(SuccessCode code)
{
    switch (code)
    {
        case SuccessCode::NeverStarted: return "NeverStarted";
        case SuccessCode::Success: return "Success";
        case SuccessCode::HigherPrecisionNecessary: return "HigherPrecisionNecessary";
        case SuccessCode::ReduceStepSize: return "ReduceStepSize";
        case SuccessCode::GoingToInfinity: return "GoingToInfinity";
        case SuccessCode::FailedToConverge: return "FailedToConverge";
        case SuccessCode::MatrixSolveFailure: return "MatrixSolveFailure";
        case SuccessCode::MatrixSolveFailureFirstPartOfPrediction: return "MatrixSolveFailureFirstPartOfPrediction";
        case SuccessCode::MaxNumStepsTaken: return "MaxNumStepsTaken";
        case SuccessCode::MaxPrecisionReached: return "MaxPrecisionReached";
        case SuccessCode::MinStepSizeReached: return "MinStepSizeReached";
        case SuccessCode::Failure: return "Failure";
        case SuccessCode::SingularStartPoint: return "SingularStartPoint";
        case SuccessCode::ExternallyTerminated: return "ExternallyTerminated";
        case SuccessCode::MinTrackTimeReached: return "MinTrackTimeReached";
        case SuccessCode::SecurityMaxNormReached: return "SecurityMaxNormReached";
        case SuccessCode::CycleNumTooHigh: return "CycleNumTooHigh";
        case SuccessCode::FailedToSelectPrecisionAndStepsize: return "FailedToSelectPrecisionAndStepsize";
        case SuccessCode::WallClockLimitReached: return "WallClockLimitReached";
        case SuccessCode::NumericalError: return "NumericalError";
        case SuccessCode::NotSelected: return "NotSelected";
    }
    return "UnknownSuccessCode";
}

/**
\brief The coarse outcome of a path, from its endgame verdict: "success", "diverged"
(the path went to infinity -- a clean GoingToInfinity verdict, or the security check
TRUNCATING it near infinity), or "failed" (the tracker gave up).

A diverged path is an ANSWER, not a failure: the solver classified it, deliberately.
Audits of a run should see success / diverged / failed as three distinct populations
(the same bucketing SummarizeSolve uses).

\param code The endgame success code of the path.
\return The coarse status string.
*/
inline std::string CoarsePathStatus(SuccessCode code)
{
    if (code == SuccessCode::Success)
        return "success";
    if (code == SuccessCode::GoingToInfinity || code == SuccessCode::SecurityMaxNormReached)
        return "diverged";
    return "failed";
}

/**
\brief Serialize one whole-path result as a b2rec/1 track record body.

Field names mirror parallel::FullPathResult.  SuccessCodes are recorded as integers
(their values are part of the b2rec contract) AND by canonical name (the durable,
read-without-bertini rendering).  The caller adds "kind"/"run"/"index"/"status"/"start".
*/
template <typename ComplexT>
boost::json::object EncodeFullPathResult(parallel::FullPathResult<ComplexT> const& r)
{
    boost::json::object out;
    out["pre_endgame_success_code"] = static_cast<std::int64_t>(r.pre_endgame_success_code);
    out["pre_endgame_success_code_name"] = CanonicalName(r.pre_endgame_success_code);
    out["boundary_point"] = EncodePoint(r.boundary_point);
    out["boundary_stepsize"] = EncodeRealScalar(r.boundary_stepsize);
    out["boundary_precision"] = static_cast<std::int64_t>(r.boundary_precision);
    out["endgame_success_code"] = static_cast<std::int64_t>(r.endgame_success_code);
    out["endgame_success_code_name"] = CanonicalName(r.endgame_success_code);
    out["endpoint"] = EncodePoint(r.solution);
    out["function_residual"] = ExactDoubleText(r.function_residual);
    out["condition_number_internal_coords"] = ExactDoubleText(r.condition_number_internal_coords);
    out["condition_number_user_coords"] = ExactDoubleText(r.condition_number_user_coords);
    {
        boost::json::array sv;
        for (Eigen::Index i = 0; i < r.singular_values_user_coords.size(); ++i)
            sv.push_back(boost::json::value(ExactDoubleText(r.singular_values_user_coords(i))));
        out["singular_values_user_coords"] = std::move(sv);
    }
    {
        boost::json::array sv;
        for (Eigen::Index i = 0; i < r.singular_values_internal_coords.size(); ++i)
            sv.push_back(boost::json::value(ExactDoubleText(r.singular_values_internal_coords(i))));
        out["singular_values_internal_coords"] = std::move(sv);
    }
    out["newton_residual"] = ExactDoubleText(r.newton_residual);
    out["final_time_used"] = EncodeComplexScalar(r.latest_time_used);
    out["accuracy_estimate_internal_coords"] = ExactDoubleText(r.accuracy_estimate_internal_coords);
    out["accuracy_estimate_user_coords"] = ExactDoubleText(r.accuracy_estimate_user_coords);
    if (r.cycle_number)
        out["cycle_number"] = static_cast<std::int64_t>(*r.cycle_number);
    else
        out["cycle_number"] = nullptr;
    out["precision_digits"] = static_cast<std::int64_t>(r.precision_digits);
    out["accuracy_digits"] = static_cast<std::int64_t>(r.accuracy_digits);
    out["precision_changed"] = r.precision_changed;
    out["time_of_first_prec_increase"] = EncodeComplexScalar(r.time_of_first_prec_increase);
    out["max_precision_used"] = static_cast<std::int64_t>(r.max_precision_used);
    out["path_time_seconds"] = ExactDoubleText(r.path_time_seconds);
    // where the path got to: the step tally always, the point only when the path did not
    // succeed (a successful path's point is `endpoint`)
    out["num_successful_steps"] = static_cast<std::int64_t>(r.num_successful_steps);
    out["num_failed_steps"] = static_cast<std::int64_t>(r.num_failed_steps);
    if (r.latest_path_point.size() > 0)
        out["latest_path_point"] = EncodePoint(r.latest_path_point);
    // the approach to the endpoint, for a path that reached the endgame
    if (!r.endgame_samples.empty())
    {
        out["endgame_samples"] = EncodePoints(r.endgame_samples);
        out["endgame_sample_times"] = EncodeTimes(r.endgame_sample_times);
    }
    // the wall-clock budget the path ran under, when there was one: what a later run compares
    // its own patience against before reusing an abandonment
    if (r.wall_clock_limit_seconds > 0)
        out["wall_clock_limit_seconds"] = ExactDoubleText(r.wall_clock_limit_seconds);
    // the crossing verdict, written only when the library could NOT vouch for the endpoint.
    // Absent means clean -- which is also what every record written before this field existed
    // meant, since a store from then has no way to say otherwise.
    if (r.crossing_unresolved)
        out["crossing_unresolved"] = true;
    // what went wrong, on a path that ended as NumericalError
    if (!r.error_message.empty())
        out["error_message"] = r.error_message;
    return out;
}

/// \brief Reconstruct a whole-path result from a track record (the recall half).
template <typename ComplexT>
parallel::FullPathResult<ComplexT> DecodeFullPathResult(boost::json::object const& rec,
                                                        std::size_t path_index)
{
    using RealT = typename parallel::FullPathResult<ComplexT>::RealT;
    parallel::FullPathResult<ComplexT> r;
    r.path_index = path_index;
    r.pre_endgame_success_code =
        static_cast<SuccessCode>(rec.at("pre_endgame_success_code").as_int64());
    r.boundary_point = DecodePoint<ComplexT>(rec.at("boundary_point").as_array());
    if constexpr (std::is_same<RealT, double>::value)
        r.boundary_stepsize = DoubleFromText(std::string(rec.at("boundary_stepsize").as_string()));
    else
        r.boundary_stepsize = RealT(std::string(rec.at("boundary_stepsize").as_string()));
    r.boundary_precision = static_cast<unsigned>(rec.at("boundary_precision").as_int64());
    r.endgame_success_code = static_cast<SuccessCode>(rec.at("endgame_success_code").as_int64());
    r.solution = DecodePoint<ComplexT>(rec.at("endpoint").as_array());
    r.function_residual = DoubleFromText(std::string(rec.at("function_residual").as_string()));
    // the internal measures were recorded under the bare keys `condition_number` and
    // `singular_values` until they were named for their coordinates (ADR-0110); a record written
    // before reads under the keys it was written with (and holds what was measured then, on the
    // random patch)
    r.condition_number_internal_coords = DoubleFromText(std::string(
        (rec.if_contains("condition_number_internal_coords")
            ? rec.at("condition_number_internal_coords")
            : rec.at("condition_number")).as_string()));
    // records written before it was measured lack it: not computed
    if (auto const* c = rec.if_contains("condition_number_user_coords"))
        r.condition_number_user_coords = DoubleFromText(std::string(c->as_string()));
    if (auto const* sv = rec.if_contains("singular_values_user_coords"))
    {
        auto const& arr = sv->as_array();
        r.singular_values_user_coords.resize(static_cast<Eigen::Index>(arr.size()));
        for (std::size_t i = 0; i < arr.size(); ++i)
            r.singular_values_user_coords(static_cast<Eigen::Index>(i)) = DoubleFromText(std::string(arr[i].as_string()));
    }
    // records written before the spectrum was archived simply lack it
    auto const* sv = rec.if_contains("singular_values_internal_coords");
    if (!sv)
        sv = rec.if_contains("singular_values");
    if (sv)
    {
        auto const& arr = sv->as_array();
        r.singular_values_internal_coords.resize(static_cast<Eigen::Index>(arr.size()));
        for (std::size_t i = 0; i < arr.size(); ++i)
            r.singular_values_internal_coords(static_cast<Eigen::Index>(i)) = DoubleFromText(std::string(arr[i].as_string()));
    }
    r.newton_residual = DoubleFromText(std::string(rec.at("newton_residual").as_string()));
    r.latest_time_used = DecodeComplexScalar<ComplexT>(rec.at("final_time_used").as_array());
    // the internal estimate was recorded under the bare key `accuracy_estimate` until the
    // field was named for its coordinates (ADR-0069); a record written before that reads the
    // same, under the key it was written with
    r.accuracy_estimate_internal_coords = DoubleFromText(std::string(
        (rec.if_contains("accuracy_estimate_internal_coords")
            ? rec.at("accuracy_estimate_internal_coords")
            : rec.at("accuracy_estimate")).as_string()));
    r.accuracy_estimate_user_coords =
        DoubleFromText(std::string(rec.at("accuracy_estimate_user_coords").as_string()));
    // Records before 5.0 kept the cycle number under `cycle_num`, and wrote 0 for a path whose
    // endgame estimated none (b2#536).  A cycle number is at least 1, so that 0 reads as none.
    if (auto const* c = rec.if_contains("cycle_number"))
        r.cycle_number = c->is_null() ? std::nullopt
                                      : std::optional<unsigned>(static_cast<unsigned>(c->as_int64()));
    else
    {
        auto const old = static_cast<unsigned>(rec.at("cycle_num").as_int64());
        r.cycle_number = old == 0 ? std::nullopt : std::optional<unsigned>(old);
    }
    r.precision_digits = static_cast<unsigned>(rec.at("precision_digits").as_int64());
    r.accuracy_digits = static_cast<unsigned>(rec.at("accuracy_digits").as_int64());
    r.precision_changed = rec.at("precision_changed").as_bool();
    r.time_of_first_prec_increase =
        DecodeComplexScalar<ComplexT>(rec.at("time_of_first_prec_increase").as_array());
    r.max_precision_used = static_cast<unsigned>(rec.at("max_precision_used").as_int64());
    r.path_time_seconds = DoubleFromText(std::string(rec.at("path_time_seconds").as_string()));
    // records written before paths were stamped with where they got to simply lack these
    if (auto const* v = rec.if_contains("num_successful_steps"))
        r.num_successful_steps = static_cast<unsigned>(v->as_int64());
    if (auto const* v = rec.if_contains("num_failed_steps"))
        r.num_failed_steps = static_cast<unsigned>(v->as_int64());
    if (auto const* v = rec.if_contains("latest_path_point"))
        r.latest_path_point = DecodePoint<ComplexT>(v->as_array());
    if (auto const* v = rec.if_contains("endgame_samples"))
    {
        r.endgame_samples = DecodePoints<ComplexT>(v->as_array());
        r.endgame_sample_times = DecodeTimes<ComplexT>(rec.at("endgame_sample_times").as_array());
    }
    if (auto const* v = rec.if_contains("wall_clock_limit_seconds"))
        r.wall_clock_limit_seconds = DoubleFromText(std::string(v->as_string()));
    if (auto const* v = rec.if_contains("crossing_unresolved"))
        r.crossing_unresolved = v->as_bool();
    if (auto const* v = rec.if_contains("error_message"))
        r.error_message = std::string(v->as_string());

    // A record keeps the whole path's step counts, precision facts, latest time and latest point,
    // not each stage's.  A recalled path's are given to the stage the path ended in: the track to
    // the endgame boundary, for a path whose track did not succeed, and the endgame otherwise.  So
    // the whole path's numbers read back as they were recorded, and a recalled path's stages say
    // no more than the record does.
    if (r.pre_endgame_success_code == SuccessCode::Success)
    {
        r.endgame_num_successful_steps = r.num_successful_steps;
        r.endgame_num_failed_steps = r.num_failed_steps;
        r.endgame_precision_changed = r.precision_changed;
        r.endgame_time_of_first_prec_increase = r.time_of_first_prec_increase;
        r.endgame_max_precision_used = r.max_precision_used;
        r.endgame_latest_time_used = r.latest_time_used;
        r.endgame_latest_path_point = r.latest_path_point;
    }
    else
    {
        r.pre_endgame_num_successful_steps = r.num_successful_steps;
        r.pre_endgame_num_failed_steps = r.num_failed_steps;
        r.pre_endgame_precision_changed = r.precision_changed;
        r.pre_endgame_time_of_first_prec_increase = r.time_of_first_prec_increase;
        r.pre_endgame_max_precision_used = r.max_precision_used;
        r.pre_endgame_latest_time_used = r.latest_time_used;
        r.pre_endgame_latest_path_point = r.latest_path_point;
        // The whole path's time of the first increase is the endgame's when the track's precision
        // did not change; the endgame did not run, but a time is read only beside a change of
        // precision, and with the recorded one here it reads back exactly as it was written.
        r.endgame_time_of_first_prec_increase = r.time_of_first_prec_increase;
    }
    return r;
}

} // namespace records
} // namespace bertini
