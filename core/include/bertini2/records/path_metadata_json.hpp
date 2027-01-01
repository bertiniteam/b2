//This file is part of Bertini 2.
//
//path_metadata_json.hpp is free software: you can redistribute it and/or modify
//it under the terms of the GNU General Public License as published by
//the Free Software Foundation, either version 3 of the License, or
//(at your option) any later version.
//
//path_metadata_json.hpp is distributed in the hope that it will be useful,
//but WITHOUT ANY WARRANTY; without even the implied warranty of
//MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
//GNU General Public License for more details.
//
//You should have received a copy of the GNU General Public License
//along with path_metadata_json.hpp.  If not, see <http://www.gnu.org/licenses/>.
//
// Copyright(C) Bertini2 Development Team
//
// See <http://www.gnu.org/licenses/> for a copy of the license,
// as well as COPYING.  Bertini2 is provided with permitted
// additional terms in the b2/licenses/ directory.

/**
\file path_metadata_json.hpp

\brief A path's metadata as exact JSON, and back (bertiniteam/b2#521), and a path's row in the
records (`b2rec/2`).

Every field of algorithm::ZeroDimMetaData is written, stage by stage: the path's own fields at the
top, and each stage's under its name, `pre_endgame`, `midpath`, `endgame`, `endpoint` and `solution`.  The
scalar encodings are those of the records (solver_recording.hpp): a double as its exact
decimal, a multiprecision value as full-precision decimal with its precision, a success code by its
fixed name and its number.  Reading the text back gives metadata equal to the written one in every field, the
times in seconds included, so a program that keeps solutions between runs keeps what b2 knew about
them.  The text names its format, `b2meta/2`, and its numeric type, and a reader refuses any other;
`b2meta/1`, the format of the metadata before it was split by stage, is not read.

A path's row in a run's paths file is made by the same encoder: the stages the path computed by
itself, the track to the endgame boundary and the endgame, with each field named by its stage and
its name (`pre_endgame.num_successful_steps`), beside the path's index, its coarse status, the
point at the endgame boundary and the endpoint in the solver's coordinates.  The paths file's
first line names the fields (PathRowFields), and each row is the values alone, in that order
(EncodePathRow); DecodePathRow reads one back.
*/

#pragma once

#include <stdexcept>
#include <string>
#include <type_traits>

#include <boost/json.hpp>

#include "bertini2/nag_algorithms/zero_dim_metadata.hpp"
#include "bertini2/common/error.hpp"
#include "bertini2/records/solver_recording.hpp"

namespace bertini {
namespace records {

/// \brief The format a path's metadata is written in; a new encoding is a new version.
constexpr char ZeroDimMetaDataFormat[] = "b2meta/2";

/**
\brief The success code a CanonicalName names.
\param name The name CanonicalName gave.
\return The code.
\throws std::invalid_argument if no code has that name.
*/
inline SuccessCode SuccessCodeFromName(std::string const& name)
{
    for (auto code : {SuccessCode::NeverStarted, SuccessCode::Success,
                      SuccessCode::HigherPrecisionNecessary, SuccessCode::ReduceStepSize,
                      SuccessCode::GoingToInfinity, SuccessCode::FailedToConverge,
                      SuccessCode::MatrixSolveFailure,
                      SuccessCode::MatrixSolveFailureFirstPartOfPrediction,
                      SuccessCode::MaxNumStepsTaken, SuccessCode::MaxPrecisionReached,
                      SuccessCode::MinStepSizeReached, SuccessCode::Failure,
                      SuccessCode::SingularStartPoint, SuccessCode::ExternallyTerminated,
                      SuccessCode::MinTrackTimeReached, SuccessCode::SecurityMaxNormReached,
                      SuccessCode::CycleNumTooHigh, SuccessCode::FailedToSelectPrecisionAndStepsize,
                      SuccessCode::WallClockLimitReached, SuccessCode::NumericalError,
                      SuccessCode::NotSelected})
        if (CanonicalName(code) == name)
            return code;
    throw ParseError("no success code is named \"" + name + "\"");
}

/// \brief The name of a solution's numeric type in its metadata's text.
/// \return "double" or "multiprecision".
template <typename ComplexT>
inline std::string NumericTypeName();

/// \brief The double-precision name.
template <>
inline std::string NumericTypeName<complex_dbl>() { return "double"; }

/// \brief The multiprecision name.
template <>
inline std::string NumericTypeName<complex_mp>() { return "multiprecision"; }

/// \brief A real number with its precision, as ["value", precision], the way EncodeComplexScalar writes a complex one.
/// \param v The number.
/// \return The pair.
inline boost::json::array EncodeRealWithPrecision(double v)
{
    return {ExactDoubleText(v), static_cast<std::int64_t>(DoublePrecision())};
}

/// \brief A multiprecision real number with its precision, as ["value", precision].
/// \param v The number.
/// \return The pair.
inline boost::json::array EncodeRealWithPrecision(real_mp const& v)
{
    return {v.str(0, std::ios::scientific), static_cast<std::int64_t>(v.precision())};
}

/// \brief The real number an EncodeRealWithPrecision pair holds, at its recorded precision.
/// \param pair The pair.
/// \return The number.
template <typename RealT>
RealT DecodeRealWithPrecision(boost::json::array const& pair)
{
    if constexpr (std::is_same<RealT, double>::value)
        return DoubleFromText(std::string(pair.at(0).as_string()));
    else
    {
        auto const digits = static_cast<unsigned>(pair.at(1).as_int64());
        RealT v(std::string(pair.at(0).as_string()), digits);
        v.precision(digits);
        return v;
    }
}

/// \brief Doubles as an array of their exact decimals.
/// \param values The doubles.
/// \return The array.
inline boost::json::array EncodeDoubles(Vec<double> const& values)
{
    boost::json::array out;
    for (Eigen::Index ii = 0; ii < values.size(); ++ii)
        out.push_back(boost::json::value(ExactDoubleText(values(ii))));
    return out;
}

/// \brief The doubles an EncodeDoubles array holds.
/// \param encoded The array.
/// \return The doubles.
inline Vec<double> DecodeDoubles(boost::json::array const& encoded)
{
    Vec<double> out(static_cast<Eigen::Index>(encoded.size()));
    for (std::size_t ii = 0; ii < encoded.size(); ++ii)
        out(static_cast<Eigen::Index>(ii)) = DoubleFromText(std::string(encoded[ii].as_string()));
    return out;
}

/**
\brief The fields of one object of a b2meta text, read by name, each refused with a message that
names the object when it is missing.
*/
class MetaDataFields
{
public:
    /**
    \brief Read the fields of \p object.
    \param object The object.
    \param where What the object is, for a message: "path metadata", or the stage's name.
    */
    MetaDataFields(boost::json::object const& object, std::string where) : object_(object), where_(std::move(where)) {}

    /// \brief The field with this name, of any kind.
    /// \throws ParseError if there is none.
    boost::json::value const& Field(char const* name) const
    {
        auto const* v = object_.if_contains(name);
        if (!v)
            throw ParseError(std::string(ZeroDimMetaDataFormat) + " " + where_ + " lacks the field " + name);
        return *v;
    }

    /// \brief The field with this name, a whole number.
    std::uint64_t Number(char const* name) const { return Field(name).template to_number<std::uint64_t>(); }

    /// \brief The field with this name, text.
    std::string Text(char const* name) const { return std::string(Field(name).as_string()); }

    /// \brief The field with this name, a double written as its exact decimal.
    double Real(char const* name) const { return DoubleFromText(Text(name)); }

    /// \brief The field with this name, true or false.
    bool Flag(char const* name) const { return Field(name).as_bool(); }

    /// \brief The field with this name, a success code by its name.
    SuccessCode Code(char const* name) const { return SuccessCodeFromName(Text(name)); }

    /// \brief The field with this name, an object.
    boost::json::object const& Object(char const* name) const { return Field(name).as_object(); }

    /// \brief The field with this name, an array.
    boost::json::array const& Array(char const* name) const { return Field(name).as_array(); }

private:
    boost::json::object const& object_;  ///< The object read.
    std::string where_;                  ///< What the object is, for a message.
};

/**
\brief A track's metadata as a JSON object: every field, exactly.
\param m The metadata.
\return The object.
*/
template <typename ComplexT>
boost::json::object EncodeTrackMetaData(algorithm::TrackMetaData<ComplexT> const& m)
{
    boost::json::object out;
    out["success_code"] = CanonicalName(m.success_code);
    out["success_code_number"] = static_cast<std::int64_t>(m.success_code);
    out["num_successful_steps"] = static_cast<std::uint64_t>(m.num_successful_steps);
    out["num_failed_steps"] = static_cast<std::uint64_t>(m.num_failed_steps);
    out["precision_changed"] = m.precision_changed;
    out["time_of_first_prec_increase"] = EncodeComplexScalar(m.time_of_first_prec_increase);
    out["max_precision_used"] = static_cast<std::uint64_t>(m.max_precision_used);
    out["final_precision"] = static_cast<std::uint64_t>(m.final_precision);
    out["last_used_stepsize"] = EncodeRealWithPrecision(m.last_used_stepsize);
    out["latest_time_used"] = EncodeComplexScalar(m.latest_time_used);
    out["latest_path_point"] = EncodePoint(m.latest_path_point);
    out["time_seconds"] = ExactDoubleText(m.time_seconds);
    out["wall_clock_limit_seconds"] = ExactDoubleText(m.wall_clock_limit_seconds);
    return out;
}

/**
\brief The track's metadata an EncodeTrackMetaData object describes.
\param encoded The object.
\return The metadata.
\throws ParseError if a field is missing.
*/
template <typename ComplexT>
algorithm::TrackMetaData<ComplexT> DecodeTrackMetaData(boost::json::object const& encoded)
{
    using RealT = typename algorithm::TrackMetaData<ComplexT>::RealT;
    MetaDataFields const fields(encoded, "pre_endgame");
    algorithm::TrackMetaData<ComplexT> m;
    m.success_code = fields.Code("success_code");
    m.num_successful_steps = static_cast<unsigned>(fields.Number("num_successful_steps"));
    m.num_failed_steps = static_cast<unsigned>(fields.Number("num_failed_steps"));
    m.precision_changed = fields.Flag("precision_changed");
    m.time_of_first_prec_increase = DecodeComplexScalar<ComplexT>(fields.Array("time_of_first_prec_increase"));
    m.max_precision_used = static_cast<decltype(m.max_precision_used)>(fields.Number("max_precision_used"));
    m.final_precision = static_cast<unsigned>(fields.Number("final_precision"));
    m.last_used_stepsize = DecodeRealWithPrecision<RealT>(fields.Array("last_used_stepsize"));
    m.latest_time_used = DecodeComplexScalar<ComplexT>(fields.Array("latest_time_used"));
    m.latest_path_point = DecodePoint<ComplexT>(fields.Array("latest_path_point"));
    m.time_seconds = fields.Real("time_seconds");
    m.wall_clock_limit_seconds = fields.Real("wall_clock_limit_seconds");
    return m;
}

/**
\brief What the midpath check found about a track, as a JSON object.
\param m The metadata.
\return The object.
*/
inline boost::json::object EncodeMidpathMetaData(algorithm::MidpathMetaData const& m)
{
    boost::json::object out;
    out["crossing_detected"] = m.crossing_detected;
    out["num_times_tracked_again"] = static_cast<std::uint64_t>(m.num_times_tracked_again);
    out["crossing_unresolved"] = m.crossing_unresolved;
    return out;
}

/**
\brief The midpath metadata an EncodeMidpathMetaData object describes.
\param encoded The object.
\return The metadata.
\throws ParseError if a field is missing.
*/
inline algorithm::MidpathMetaData DecodeMidpathMetaData(boost::json::object const& encoded)
{
    MetaDataFields const fields(encoded, "midpath");
    algorithm::MidpathMetaData m;
    m.crossing_detected = fields.Flag("crossing_detected");
    m.num_times_tracked_again = static_cast<unsigned>(fields.Number("num_times_tracked_again"));
    m.crossing_unresolved = fields.Flag("crossing_unresolved");
    return m;
}

/**
\brief An endgame's metadata as a JSON object: every field, exactly.
\param m The metadata.
\return The object.
*/
template <typename ComplexT>
boost::json::object EncodeEndgameMetaData(algorithm::EndgameMetaData<ComplexT> const& m)
{
    boost::json::object out;
    out["success_code"] = CanonicalName(m.success_code);
    out["success_code_number"] = static_cast<std::int64_t>(m.success_code);
    out["condition_number_internal_coords"] = ExactDoubleText(m.condition_number_internal_coords);
    out["condition_number_user_coords"] = ExactDoubleText(m.condition_number_user_coords);
    out["singular_values_user_coords"] = EncodeDoubles(m.singular_values_user_coords);
    out["singular_values_internal_coords"] = EncodeDoubles(m.singular_values_internal_coords);
    out["newton_residual"] = ExactDoubleText(m.newton_residual);
    out["function_residual"] = ExactDoubleText(m.function_residual);
    out["accuracy_estimate_internal_coords"] = ExactDoubleText(m.accuracy_estimate_internal_coords);
    out["accuracy_estimate_user_coords"] = ExactDoubleText(m.accuracy_estimate_user_coords);
    if (m.cycle_number)
        out["cycle_number"] = static_cast<std::uint64_t>(*m.cycle_number);
    else
        out["cycle_number"] = nullptr;
    out["precision_digits"] = static_cast<std::uint64_t>(m.precision_digits);
    out["accuracy_digits"] = static_cast<std::uint64_t>(m.accuracy_digits);
    out["samples"] = EncodePoints(m.samples);
    out["sample_times"] = EncodeTimes(m.sample_times);
    out["latest_time_used"] = EncodeComplexScalar(m.latest_time_used);
    out["latest_path_point"] = EncodePoint(m.latest_path_point);
    out["num_successful_steps"] = static_cast<std::uint64_t>(m.num_successful_steps);
    out["num_failed_steps"] = static_cast<std::uint64_t>(m.num_failed_steps);
    out["precision_changed"] = m.precision_changed;
    out["time_of_first_prec_increase"] = EncodeComplexScalar(m.time_of_first_prec_increase);
    out["max_precision_used"] = static_cast<std::uint64_t>(m.max_precision_used);
    out["time_seconds"] = ExactDoubleText(m.time_seconds);
    return out;
}

/**
\brief The endgame's metadata an EncodeEndgameMetaData object describes.
\param encoded The object.
\return The metadata.
\throws ParseError if a field is missing.
*/
template <typename ComplexT>
algorithm::EndgameMetaData<ComplexT> DecodeEndgameMetaData(boost::json::object const& encoded)
{
    MetaDataFields const fields(encoded, "endgame");
    algorithm::EndgameMetaData<ComplexT> m;
    m.success_code = fields.Code("success_code");
    m.condition_number_internal_coords = fields.Real("condition_number_internal_coords");
    m.condition_number_user_coords = fields.Real("condition_number_user_coords");
    m.singular_values_user_coords = DecodeDoubles(fields.Array("singular_values_user_coords"));
    m.singular_values_internal_coords = DecodeDoubles(fields.Array("singular_values_internal_coords"));
    m.newton_residual = fields.Real("newton_residual");
    m.function_residual = fields.Real("function_residual");
    m.accuracy_estimate_internal_coords = fields.Real("accuracy_estimate_internal_coords");
    m.accuracy_estimate_user_coords = fields.Real("accuracy_estimate_user_coords");
    if (fields.Field("cycle_number").is_null())
        m.cycle_number = std::nullopt;
    else
        m.cycle_number = static_cast<unsigned>(fields.Number("cycle_number"));
    m.precision_digits = static_cast<unsigned>(fields.Number("precision_digits"));
    m.accuracy_digits = static_cast<unsigned>(fields.Number("accuracy_digits"));
    m.samples = DecodePoints<ComplexT>(fields.Array("samples"));
    m.sample_times = DecodeTimes<ComplexT>(fields.Array("sample_times"));
    m.latest_time_used = DecodeComplexScalar<ComplexT>(fields.Array("latest_time_used"));
    m.latest_path_point = DecodePoint<ComplexT>(fields.Array("latest_path_point"));
    m.num_successful_steps = static_cast<unsigned>(fields.Number("num_successful_steps"));
    m.num_failed_steps = static_cast<unsigned>(fields.Number("num_failed_steps"));
    m.precision_changed = fields.Flag("precision_changed");
    m.time_of_first_prec_increase = DecodeComplexScalar<ComplexT>(fields.Array("time_of_first_prec_increase"));
    m.max_precision_used = static_cast<decltype(m.max_precision_used)>(fields.Number("max_precision_used"));
    m.time_seconds = fields.Real("time_seconds");
    return m;
}

/**
\brief What a path's endpoint says about itself, as a JSON object.
\param m The metadata.
\return The object.
*/
inline boost::json::object EncodeEndpointMetaData(algorithm::EndpointMetaData const& m)
{
    boost::json::object out;
    out["is_finite"] = m.is_finite;
    out["is_real"] = m.is_real;
    out["is_nonsolution"] = m.is_nonsolution;
    return out;
}

/**
\brief The endpoint metadata an EncodeEndpointMetaData object describes.
\param encoded The object.
\return The metadata.
\throws ParseError if a field is missing.
*/
inline algorithm::EndpointMetaData DecodeEndpointMetaData(boost::json::object const& encoded)
{
    MetaDataFields const fields(encoded, "endpoint");
    algorithm::EndpointMetaData m;
    m.is_finite = fields.Flag("is_finite");
    m.is_real = fields.Flag("is_real");
    m.is_nonsolution = fields.Flag("is_nonsolution");
    return m;
}

/**
\brief What grouping the endpoints found about the solution a path ended at, as a JSON object.
\param m The metadata.
\return The object.
*/
inline boost::json::object EncodeSolutionMetaData(algorithm::SolutionMetaData const& m)
{
    boost::json::object out;
    out["multiplicity"] = static_cast<std::int64_t>(m.multiplicity);
    out["is_solution_representative"] = m.is_solution_representative;
    out["is_singular"] = m.is_singular;
    return out;
}

/**
\brief The solution metadata an EncodeSolutionMetaData object describes.
\param encoded The object.
\return The metadata.
\throws ParseError if a field is missing.
*/
inline algorithm::SolutionMetaData DecodeSolutionMetaData(boost::json::object const& encoded)
{
    MetaDataFields const fields(encoded, "solution");
    algorithm::SolutionMetaData m;
    m.multiplicity = static_cast<int>(fields.Field("multiplicity").template to_number<std::int64_t>());
    m.is_solution_representative = fields.Flag("is_solution_representative");
    m.is_singular = fields.Flag("is_singular");
    return m;
}

/**
\brief A path's metadata as a JSON object: every field, exactly, stage by stage.
\param m The metadata.
\return The object, beginning with its format and numeric type.
*/
template <typename ComplexT>
boost::json::object EncodeZeroDimMetaData(algorithm::ZeroDimMetaData<ComplexT> const& m)
{
    boost::json::object out;
    out["format"] = ZeroDimMetaDataFormat;
    out["numeric_type"] = NumericTypeName<ComplexT>();
    out["path_index"] = static_cast<std::uint64_t>(m.path_index);
    out["time_seconds"] = ExactDoubleText(m.time_seconds);
    out["error_message"] = m.error_message;
    out["pre_endgame"] = EncodeTrackMetaData(m.pre_endgame);
    out["midpath"] = EncodeMidpathMetaData(m.midpath);
    out["endgame"] = EncodeEndgameMetaData(m.endgame);
    out["endpoint"] = EncodeEndpointMetaData(m.endpoint);
    out["solution"] = EncodeSolutionMetaData(m.solution);
    return out;
}

/**
\brief The metadata an EncodeZeroDimMetaData object describes.
\param encoded The object, as EncodeZeroDimMetaData wrote it.
\return The metadata, equal to the encoded one in every field.
\throws std::invalid_argument if the object is of another format or numeric type, or lacks a
field or holds one of the wrong kind.
*/
template <typename ComplexT>
algorithm::ZeroDimMetaData<ComplexT> DecodeZeroDimMetaData(boost::json::object const& encoded)
{
    auto const* format = encoded.if_contains("format");
    if (!format || !format->is_string() || format->as_string() != ZeroDimMetaDataFormat)
        throw ParseError(std::string("not a ") + ZeroDimMetaDataFormat
                                    + " path metadata object");
    auto const* numeric = encoded.if_contains("numeric_type");
    if (!numeric || !numeric->is_string() || numeric->as_string() != NumericTypeName<ComplexT>())
        throw ParseError(std::string("path metadata of another numeric type; this "
                                                "reader reads ") + NumericTypeName<ComplexT>());

    MetaDataFields const fields(encoded, "path metadata");
    algorithm::ZeroDimMetaData<ComplexT> m;
    try
    {
        m.path_index = fields.Number("path_index");
        m.time_seconds = fields.Real("time_seconds");
        m.error_message = fields.Text("error_message");
        m.pre_endgame = DecodeTrackMetaData<ComplexT>(fields.Object("pre_endgame"));
        m.midpath = DecodeMidpathMetaData(fields.Object("midpath"));
        m.endgame = DecodeEndgameMetaData<ComplexT>(fields.Object("endgame"));
        m.endpoint = DecodeEndpointMetaData(fields.Object("endpoint"));
        m.solution = DecodeSolutionMetaData(fields.Object("solution"));
    }
    catch (ParseError const&)
    {
        throw;
    }
    catch (std::exception const& e)
    {
        // boost::json's accessors throw system_error for a value of the wrong kind
        throw ParseError(std::string(ZeroDimMetaDataFormat)
                                    + " path metadata has a field of the wrong kind: " + e.what());
    }
    return m;
}

/**
\brief A path's metadata as JSON text.
\param m The metadata.
\return The text of EncodeZeroDimMetaData's object.
*/
template <typename ComplexT>
std::string ZeroDimMetaDataToJson(algorithm::ZeroDimMetaData<ComplexT> const& m)
{
    return boost::json::serialize(EncodeZeroDimMetaData(m));
}

/**
\brief The metadata a ZeroDimMetaDataToJson text describes.
\param text The text.
\return The metadata.
\throws std::invalid_argument if the text is not JSON, or is not such metadata (see
DecodeZeroDimMetaData).
*/
template <typename ComplexT>
algorithm::ZeroDimMetaData<ComplexT> ZeroDimMetaDataFromJson(std::string const& text)
{
    boost::system::error_code error;
    auto const value = boost::json::parse(text, error);
    if (error || !value.is_object())
        throw ParseError(std::string("not a ") + ZeroDimMetaDataFormat
                                    + " path metadata text: not a JSON object");
    return DecodeZeroDimMetaData<ComplexT>(value.as_object());
}

/**
\brief What one path's row in a run's paths file holds, read back.

The stages the path computed by itself are in `metadata`: its index, its time, its error message,
`pre_endgame` and `endgame`.  The stages that need the other paths (`midpath`, `solution`) and the
one a postprocessor judges (`endpoint`) are as a default-constructed ZeroDimMetaData has them: a
recalled path gets them as a computed one does.
*/
template <typename ComplexT>
struct RecordedPath
{
    algorithm::ZeroDimMetaData<ComplexT> metadata;  ///< The path's metadata: every field the row holds, and the others as made.
    Vec<ComplexT> boundary_point;                   ///< The point at the endgame boundary.
    Vec<ComplexT> endpoint;                         ///< The endpoint, in the solver's coordinates; empty when the path has none.
};

/// \brief The stages a path's row holds, by the names the whole path's metadata gives them.
constexpr char const* kStagesInAPathRow[] = {"pre_endgame", "endgame"};

/**
\brief A path's row as a JSON object: each field under its name, in the order of the row.

The path's own fields and its stages' come from EncodeZeroDimMetaData, so the row and the
metadata's text are written by one encoder; a stage's field is named `<stage>.<field>`.

\param m The path's metadata.
\param boundary_point The point at the endgame boundary.
\param endpoint The endpoint, in the solver's coordinates.
\return The object.
*/
template <typename ComplexT>
boost::json::object PathRowAsObject(algorithm::ZeroDimMetaData<ComplexT> const& m,
                                    Vec<ComplexT> const& boundary_point, Vec<ComplexT> const& endpoint)
{
    auto const whole = EncodeZeroDimMetaData(m);
    boost::json::object out;
    out["path_index"] = whole.at("path_index");
    out["status"] = CoarsePathStatus(m.endgame.success_code);
    out["boundary_point"] = EncodePoint(boundary_point);
    out["endpoint"] = EncodePoint(endpoint);
    out["time_seconds"] = whole.at("time_seconds");
    out["error_message"] = whole.at("error_message");
    for (auto const* stage : kStagesInAPathRow)
        for (auto const& field : whole.at(stage).as_object())
            out[std::string(stage) + "." + std::string(field.key())] = field.value();
    return out;
}

/**
\brief The names of the fields of a path's row, in order: what a run's paths file says on its first
line.

\return The names.
*/
template <typename ComplexT>
boost::json::array PathRowFields()
{
    boost::json::array names;
    for (auto const& field : PathRowAsObject(algorithm::ZeroDimMetaData<ComplexT>{}, Vec<ComplexT>{}, Vec<ComplexT>{}))
        names.emplace_back(field.key());
    return names;
}

/**
\brief One path's row: the values of the fields PathRowFields names, in that order.

\param m The path's metadata.  Its `midpath`, `endpoint` and `solution` are not written.
\param boundary_point The point at the endgame boundary.
\param endpoint The endpoint, in the solver's coordinates.
\return The row.
*/
template <typename ComplexT>
boost::json::array EncodePathRow(algorithm::ZeroDimMetaData<ComplexT> const& m,
                                 Vec<ComplexT> const& boundary_point, Vec<ComplexT> const& endpoint)
{
    boost::json::array row;
    for (auto const& field : PathRowAsObject(m, boundary_point, endpoint))
        row.push_back(field.value());
    return row;
}

/**
\brief What a path's row holds, read back exactly.

\param row The row, each value under the name its paths file gives it (RecordsDirectory::PathRows).
\return The path, equal in every field the row holds to the one that was written.
\throws ParseError if a field is missing or holds a value of the wrong kind.
*/
template <typename ComplexT>
RecordedPath<ComplexT> DecodePathRow(boost::json::object const& row)
{
    MetaDataFields const fields(row, "path row");
    boost::json::object whole;
    whole["format"] = ZeroDimMetaDataFormat;
    whole["numeric_type"] = NumericTypeName<ComplexT>();
    whole["path_index"] = fields.Field("path_index");
    whole["time_seconds"] = fields.Field("time_seconds");
    whole["error_message"] = fields.Field("error_message");
    for (auto const* stage : kStagesInAPathRow)
    {
        auto const prefix = std::string(stage) + ".";
        boost::json::object of_the_stage;
        for (auto const& field : row)
            if (field.key().starts_with(prefix))
                of_the_stage[field.key().substr(prefix.size())] = field.value();
        whole[stage] = std::move(of_the_stage);
    }
    whole["midpath"] = EncodeMidpathMetaData(algorithm::MidpathMetaData{});
    whole["endpoint"] = EncodeEndpointMetaData(algorithm::EndpointMetaData{});
    whole["solution"] = EncodeSolutionMetaData(algorithm::SolutionMetaData{});

    RecordedPath<ComplexT> path;
    path.metadata = DecodeZeroDimMetaData<ComplexT>(whole);
    try
    {
        path.boundary_point = DecodePoint<ComplexT>(fields.Array("boundary_point"));
        path.endpoint = DecodePoint<ComplexT>(fields.Array("endpoint"));
    }
    catch (ParseError const&)
    {
        throw;
    }
    catch (std::exception const& e)
    {
        throw ParseError(std::string("a path row has a point of the wrong kind: ") + e.what());
    }
    return path;
}

/**
\brief One stage of a path's metadata from JSON text: the object the stage has in the text of the
whole path's metadata, as the stage's own encoder (EncodeTrackMetaData, EncodeMidpathMetaData,
EncodeEndgameMetaData, EncodeEndpointMetaData, EncodeSolutionMetaData) writes it.

A stage's text carries no format or numeric type of its own: it is read back by the reader of the
same stage and numeric type that wrote it, as when a stage held alone is copied or pickled.

\param text The text.
\param stage The stage's name in the whole path's metadata (`pre_endgame`, `midpath`, `endgame`,
`endpoint`, `solution`), for the message of an error.
\param decode The stage's decoder: DecodeTrackMetaData<ComplexT>, DecodeMidpathMetaData,
DecodeEndgameMetaData<ComplexT>, DecodeEndpointMetaData or DecodeSolutionMetaData.
\return The stage's metadata.
\throws ParseError if the text is not a JSON object, or the object lacks a field or holds one of the
wrong kind.
*/
template <typename DecodeT>
auto StageMetaDataFromJson(std::string const& text, std::string const& stage, DecodeT decode)
{
    boost::system::error_code error;
    auto const value = boost::json::parse(text, error);
    if (error || !value.is_object())
        throw ParseError("not the " + stage + " stage of " + ZeroDimMetaDataFormat
                         + " path metadata: not a JSON object");
    try
    {
        return decode(value.as_object());
    }
    catch (ParseError const&)
    {
        throw;
    }
    catch (std::exception const& e)
    {
        // boost::json's accessors throw system_error for a value of the wrong kind
        throw ParseError("the " + stage + " stage of " + ZeroDimMetaDataFormat
                         + " path metadata has a field of the wrong kind: " + e.what());
    }
}

} // namespace records
} // namespace bertini
