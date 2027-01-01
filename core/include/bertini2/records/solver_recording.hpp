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

\brief The exact encodings of numbers, points and success codes that the records use (b2rec/2).

Scalar encodings are exact and human-readable: doubles as %.17g decimal (round-trips
bit-exactly per IEEE-754), multiprecision values as full-precision decimal strings plus
their precision.  Points are the treasure -- they stay readable.  A path's row is made from
these by records/path_metadata_json.hpp.
*/

#pragma once

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <deque>
#include <limits>
#include <string>
#include <type_traits>
#include <vector>

#include <boost/json.hpp>

#include "bertini2/num_traits.hpp"
#include "bertini2/eigen_extensions.hpp"
#include "bertini2/common/config.hpp"   // SuccessCode (needs Vec<T> and <deque> first)

namespace bertini {
namespace records {

/// \brief The text a NaN is written as in a record, whatever its sign and payload: a value that was not computed.
constexpr char NotANumberText[] = "nan";
/// \brief The text positive infinity is written as in a record.
constexpr char InfinityText[] = "inf";
/// \brief The text negative infinity is written as in a record.
constexpr char NegativeInfinityText[] = "-inf";

/**
\brief A double as full-round-trip decimal text (%.17g: bit-exact per IEEE-754), the same on every
platform.  A NaN is written as `nan` (NotANumberText) and an infinity as `inf` or `-inf`, in words
of the records' own, since what the C library prints for them differs between platforms (`-nan`,
`nan(ind)`).  A negative zero is `-0`.
\param v The double.
\return The text.
*/
inline std::string ExactDoubleText(double v)
{
    if (std::isnan(v))
        return NotANumberText;
    if (std::isinf(v))
        return v > 0 ? InfinityText : NegativeInfinityText;
    char buffer[32];
    std::snprintf(buffer, sizeof(buffer), "%.17g", v);
    return buffer;
}

/**
\brief Parse a double written by ExactDoubleText: the same bits for a finite number, negative zero
included; exactly `std::numeric_limits<double>::quiet_NaN()` for `nan`; an infinity with its sign for
`inf` and `-inf`.
\param s The text.
\return The double.
*/
inline double DoubleFromText(std::string const& s)
{
    if (s == NotANumberText)
        return std::numeric_limits<double>::quiet_NaN();
    if (s == InfinityText)
        return std::numeric_limits<double>::infinity();
    if (s == NegativeInfinityText)
        return -std::numeric_limits<double>::infinity();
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
read-without-bertini rendering, recorded beside the integer in every path row.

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

} // namespace records
} // namespace bertini
