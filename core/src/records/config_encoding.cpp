//This file is part of Bertini 2.
//
//config_encoding.cpp is free software: you can redistribute it and/or modify
//it under the terms of the GNU General Public License as published by
//the Free Software Foundation, either version 3 of the License, or
//(at your option) any later version.
//
//config_encoding.cpp is distributed in the hope that it will be useful,
//but WITHOUT ANY WARRANTY; without even the implied warranty of
//MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
//GNU General Public License for more details.
//
//You should have received a copy of the GNU General Public License
//along with config_encoding.cpp.  If not, see <http://www.gnu.org/licenses/>.
//
// Copyright(C) Bertini2 Development Team
//
// See <http://www.gnu.org/licenses/> for a copy of the license,
// as well as COPYING.  Bertini2 is provided with permitted
// additional terms in the b2/licenses/ directory.

/**
\file config_encoding.cpp

\brief The canonical config encoders (ADR-0043).  Every emitted byte is part of the
persistent digest contract: changes are digest-breaking and require a `b2cfgenc`
version bump plus a golden-fixture update in the same commit.
*/

#include "bertini2/records/config_encoding.hpp"
#include "bertini2/common/error.hpp"

#include <algorithm>
#include <charconv>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <sstream>
#include <stdexcept>

#include <boost/json.hpp>

namespace bertini {
namespace records {

namespace {

    // A double as its exact IEEE-754 bit pattern: d64:<16 lowercase hex, big-endian>.
    // Bit patterns are the only encoding of a double that is single-valued everywhere;
    // decimal and %a-style hexfloat renderings vary by implementation.
    std::string ExactDouble(double v)
    {
        static_assert(sizeof(double) == sizeof(std::uint64_t), "IEEE-754 binary64 expected");
        std::uint64_t bits = 0;
        std::memcpy(&bits, &v, sizeof(bits));
        static constexpr char digits[] = "0123456789abcdef";
        std::string out = "d64:";
        for (int shift = 60; shift >= 0; shift -= 4)
            out.push_back(digits[(bits >> shift) & 0xf]);
        return out;
    }

    // An adaptive-precision bound: its number as ExactDouble writes it, or the word `auto`.
    std::string ExactBound(tracking::AdaptivePrecisionBound const& bound)
    {
        return bound.IsAuto() ? std::string("auto") : ExactDouble(bound.StatedValue());
    }

    std::string ExactRational(mpq_rational const& q)
    {
        return q.str();
    }

    // A name as a netstring (matches the node encoder's convention, ADR-0042).
    std::string Netstring(std::string const& s)
    {
        std::ostringstream out;
        out << s.size() << ':' << s;
        return out.str();
    }

} // unnamed namespace


std::string CanonicalName(tracking::Predictor p)
{
    using tracking::Predictor;
    switch (p)
    {
        case Predictor::Constant: return "Constant";
        case Predictor::Euler: return "Euler";
        case Predictor::Heun: return "Heun";
        case Predictor::RK4: return "RK4";
        case Predictor::HeunEuler: return "HeunEuler";
        case Predictor::RKNorsett34: return "RKNorsett34";
        case Predictor::RKF45: return "RKF45";
        case Predictor::RKCashKarp45: return "RKCashKarp45";
        case Predictor::RKDormandPrince56: return "RKDormandPrince56";
        case Predictor::RKVerner67: return "RKVerner67";
    }
    throw InternalError("unencodable Predictor");
}

std::string CanonicalName(algorithm::classic::AlgoChoice a)
{
    using algorithm::classic::AlgoChoice;
    switch (a)
    {
        case AlgoChoice::EvalFunctions: return "EvalFunctions";
        case AlgoChoice::EvalFunctionJacobian: return "EvalFunctionJacobian";
        case AlgoChoice::NewtonIteration: return "NewtonIteration";
        case AlgoChoice::NewtonIterationCondNum: return "NewtonIterationCondNum";
        case AlgoChoice::ZeroDim: return "ZeroDim";
        case AlgoChoice::NID: return "NID";
        case AlgoChoice::SampleComponent: return "SampleComponent";
        case AlgoChoice::MembershipTest: return "MembershipTest";
        case AlgoChoice::ExtractWitnessSet: return "ExtractWitnessSet";
        case AlgoChoice::WitnessSetProjection: return "WitnessSetProjection";
        case AlgoChoice::IsosingularStab: return "IsosingularStab";
    }
    throw InternalError("unencodable AlgoChoice");
}

std::string CanonicalName(algorithm::Endgame e)
{
    using algorithm::Endgame;
    switch (e)
    {
        case Endgame::PowerSeries: return "PowerSeries";
        case Endgame::Cauchy: return "Cauchy";
        case Endgame::None: return "None";
    }
    throw InternalError("unencodable Endgame");
}


namespace {

    // The stepping settings under a name: `Stepping` for a path's own, `SteppingDuringEndgame` for
    // what replaces them at the endgame boundary.  One list of fields for both.
    std::string EncodeStepping(tracking::SteppingConfig const& c, char const* name);
    // The Newton settings under a name, likewise.
    std::string EncodeNewton(tracking::NewtonConfig const& c, char const* name);

} // unnamed namespace

std::string CanonicalEncoding(tracking::SteppingConfig const& c)
{
    return EncodeStepping(c, "Stepping");
}

std::string CanonicalEncoding(tracking::NewtonConfig const& c)
{
    return EncodeNewton(c, "Newton");
}

namespace {

std::string EncodeStepping(tracking::SteppingConfig const& c, char const* name)
{
    std::ostringstream out;
    out << "(cfg " << name
        << " initial_step_size=" << ExactRational(c.initial_step_size)
        << " max_step_size=" << ExactRational(c.max_step_size)
        << " min_step_size=" << ExactDouble(c.min_step_size)
        << " step_size_success_factor=" << ExactRational(c.step_size_success_factor)
        << " step_size_fail_factor=" << ExactRational(c.step_size_fail_factor)
        << " consecutive_successful_steps_before_stepsize_increase="
            << c.consecutive_successful_steps_before_stepsize_increase
        << " min_num_steps=" << c.min_num_steps
        << " max_num_steps=" << c.max_num_steps
        << " frequency_of_CN_estimation=" << c.frequency_of_CN_estimation
        << ")";
    return out.str();
}

std::string EncodeNewton(tracking::NewtonConfig const& c, char const* name)
{
    std::ostringstream out;
    out << "(cfg " << name
        << " max_num_newton_iterations=" << c.max_num_newton_iterations
        << " min_num_newton_iterations=" << c.min_num_newton_iterations
        << ")";
    return out.str();
}

} // unnamed namespace

std::string CanonicalEncoding(tracking::FixedPrecisionConfig const& c)
{
    std::ostringstream out;
    out << "(cfg FixedPrecision precision=" << c.precision << ")";
    return out.str();
}

std::string CanonicalEncoding(tracking::AdaptiveMultiplePrecisionConfig const& c)
{
    std::ostringstream out;
    out << "(cfg AdaptiveMultiplePrecision"
        // Three of the field names below are deliberately NOT the member names: `epsilon`, `Phi`
        // and `Psi`.  This text is a digest preimage, not presentation.  Every config ever
        // recorded was digested with these spellings, and changing them would change the keyspace
        // hash, forcing a b2cfgenc version bump and making every existing record a new ask rather
        // than a recall.  The members were renamed because a Greek letter told a caller nothing;
        // the preimage keeps the old spellings for exactly as long as this encoding version does.
        // A bound the caller chose is in the identity as its number.  One left auto is in it as
        // the word, never as the number worked out for a solve: that number depends on the
        // homotopy's values and on the seed, which are in the ask beside the config.
        << " coefficient_bound=" << ExactBound(c.coefficient_bound)
        << " degree_bound=" << ExactBound(c.degree_bound)
        << " epsilon=" << ExactBound(c.linear_solve_error_bound)
        << " Phi=" << ExactBound(c.jacobian_eval_error_bound)
        << " Psi=" << ExactBound(c.function_eval_error_bound)
        << " safety_digits_1=" << c.safety_digits_1
        << " safety_digits_2=" << c.safety_digits_2
        << " maximum_precision=" << c.maximum_precision
        << " max_num_precision_decreases=" << c.max_num_precision_decreases
        << ")";
    return out.str();
}

std::string CanonicalEncoding(tracking::Predictor p)
{
    return "(cfg Predictor choice=" + CanonicalName(p) + ")";
}

std::string CanonicalEncoding(tracking::TrackerConfig const& c)
{
    // max_path_wall_clock_duration deliberately excluded: a budget says how long to wait for an
    // answer and not what the answer is, so it must not affect any identity (ADR-0060).
    std::ostringstream out;
    out << "(cfg Tracker"
        << " predictor=" << CanonicalName(c.predictor)
        << " tracking_tolerance=" << ExactDouble(c.tracking_tolerance)
        << " path_truncation_threshold=" << ExactDouble(c.path_truncation_threshold)
        << ")";
    return out.str();
}


std::string CanonicalPathTruncation(NumErrorT threshold)
{
    return "(cfg PathTruncation path_truncation_threshold=" + ExactDouble(threshold) + ")";
}

std::string CanonicalEncoding(endgame::SecurityConfig const& c)
{
    std::ostringstream out;
    out << "(cfg Security"
        << " level=" << c.level
        << " max_norm=" << ExactDouble(c.max_norm)
        << ")";
    return out.str();
}

std::string CanonicalEncoding(endgame::EndgameConfig const& c)
{
    std::ostringstream out;
    out << "(cfg Endgame"
        << " sample_point_refinement_factor=" << ExactDouble(c.sample_point_refinement_factor)
        << " num_sample_points=" << c.num_sample_points
        << " min_track_time=" << ExactDouble(c.min_track_time)
        << " sample_factor=" << ExactRational(c.sample_factor)
        << " max_num_refinements=" << c.max_num_refinements
        << " final_tolerance=" << ExactDouble(c.final_tolerance)
        << " refine_when_increasing_precision=" << (c.refine_when_increasing_precision ? 1 : 0)
        // appended when the operating-zone test became shared by every flavor (b2#402); the
        // order is extended by appending and never by reordering
        << " min_for_c_over_k_stabilization=" << ExactDouble(c.min_for_c_over_k_stabilization)
        << " num_needed_for_stabilization=" << c.num_needed_for_stabilization
        << " cycle_cutoff_time=" << ExactDouble(c.cycle_cutoff_time)
        << ")";
    return out.str();
}

std::string CanonicalEncoding(endgame::PowerSeriesConfig const& c)
{
    std::ostringstream out;
    out << "(cfg PowerSeries"
        << " max_cycle_number=" << c.max_cycle_number
        << " cycle_number_amplification=" << c.cycle_number_amplification
        << " routine_max_cycle_number=" << c.routine_max_cycle_number
        << " cycle_number_fit_factor=" << ExactDouble(c.cycle_number_fit_factor)
        << " max_rounds_past_max_cycle_number=" << c.max_rounds_past_max_cycle_number
        << ")";
    return out.str();
}

std::string CanonicalEncoding(endgame::CauchyConfig const& c)
{
    std::ostringstream out;
    out << "(cfg Cauchy"
        << " ratio_cutoff_time=" << ExactDouble(c.ratio_cutoff_time)
        // min_for_c_over_k_stabilization and num_needed_for_stabilization moved to the
        // Endgame encoding with the test itself (b2#402)
        << " max_cauchy_ratio=" << ExactDouble(c.max_cauchy_ratio)
        << " fail_safe_maximum_cycle_number=" << c.fail_safe_maximum_cycle_number
        << " num_consecutive_same_cycle_number=" << c.num_consecutive_same_cycle_number
        << ")";
    return out.str();
}

std::string CanonicalEncoding(endgame::TrackBackConfig const& c)
{
    std::ostringstream out;
    out << "(cfg TrackBack"
        << " min_cycle=" << c.min_cycle
        << " junk_removal_test=" << (c.junk_removal_test ? 1 : 0)
        << " max_depth_LDT=" << c.max_depth_LDT
        << ")";
    return out.str();
}


std::string CanonicalEncoding(algorithm::TolerancesConfig const& c)
{
    std::ostringstream out;
    out << "(cfg Tolerances"
        << " newton_before_endgame=" << ExactDouble(c.newton_before_endgame)
        << " newton_during_endgame=" << ExactDouble(c.newton_during_endgame)
        << ")";
    return out.str();
}

std::string CanonicalEncoding(algorithm::MidpathConfig const& c)
{
    std::ostringstream out;
    out << "(cfg MidPath same_point_tolerance=" << ExactDouble(c.same_point_tolerance) << ")";
    return out.str();
}

std::string CanonicalEncoding(algorithm::AutoRetrackConfig const& c)
{
    std::ostringstream out;
    out << "(cfg AutoRetrack midpath_decrease_tolerance_factor="
        << ExactDouble(c.midpath_decrease_tolerance_factor) << ")";
    return out.str();
}

std::string CanonicalEncoding(algorithm::SharpeningConfig const& c)
{
    std::ostringstream out;
    out << "(cfg Sharpening"
        << " sharpendigits=" << c.sharpendigits
        << " function_residual_tolerance=" << ExactDouble(c.function_residual_tolerance)
        << " ratio_tolerance=" << ExactDouble(c.ratio_tolerance)
        << ")";
    return out.str();
}

std::string CanonicalEncoding(algorithm::RegenerationConfig const& c)
{
    std::ostringstream out;
    out << "(cfg Regeneration"
        << " remove_infinite_endpoints=" << (c.remove_infinite_endpoints ? 1 : 0)
        << " higher_dimension_check=" << (c.higher_dimension_check ? 1 : 0)
        << " start_level=" << c.start_level
        << " slice_newton_before_endgame=" << ExactDouble(c.slice_newton_before_endgame)
        << " slice_newton_during_endgame=" << ExactDouble(c.slice_newton_during_endgame)
        << " slice_final_tolerance=" << ExactDouble(c.slice_final_tolerance)
        << ")";
    return out.str();
}

std::string CanonicalEncoding(algorithm::PostProcessingConfig const& c)
{
    std::ostringstream out;
    out << "(cfg PostProcessing"
        << " real_threshold=" << ExactDouble(c.real_threshold)
        << " endpoint_finite_threshold=" << ExactDouble(c.endpoint_finite_threshold)
        << " same_point_tolerance_multiplier=" << ExactDouble(c.same_point_tolerance_multiplier)
        << " condition_number_threshold=" << ExactDouble(c.condition_number_threshold)
        << ")";
    return out.str();
}

std::string CanonicalEncoding(algorithm::ZeroDimConfig const& c)
{
    // num_threads and the whole-solve wall-clock budget (max_solve_wall_clock_duration)
    // deliberately excluded: transient (they change only whether/how long the work runs, not what
    // is computed), so they must not affect the config's identity.  See the field comments in
    // ZeroDimConfig and ADR-0060.  (RecordsConfig, which holds the recall policy, has no encoding
    // at all for the same reason.)
    std::ostringstream out;
    out << "(cfg ZeroDim"
        << " initial_precision=" << c.initial_precision
        << " max_num_crossed_path_resolve_attempts=" << c.max_num_crossed_path_resolve_attempts
        << " endgame=" << CanonicalName(c.endgame)
        << " start_time=" << ExactRational(c.start_time)
        << " endgame_boundary=" << ExactRational(c.endgame_boundary)
        << " target_time=" << ExactRational(c.target_time)
        << " path_variable_name=" << Netstring(c.path_variable_name)
        << ")";
    return out.str();
}

std::string CanonicalEncoding(algorithm::MetaConfig const& c)
{
    return "(cfg Meta tracktype=" + CanonicalName(c.tracktype) + ")";
}

namespace {

    // The canonical text's exact scalar encodings, decoded for the derived JSON view:
    // d64 bit patterns become shortest round-trip decimals (a reader sees 1e-05, not
    // "d64:3ee4f8b588e368f1"; the shortest form parses back to the identical double),
    // netstrings shed their length prefix, and plain integers become JSON numbers.
    // The DIGEST contract stays on the canonical text; this only affects presentation.
    std::string ValueAsJsonToken(std::string const& v)
    {
        if (v.rfind("d64:", 0) == 0 && v.size() == 20)
        {
            std::uint64_t bits = 0;
            bool ok = true;
            for (std::size_t i = 4; i < v.size(); ++i)
            {
                auto const c = v[i];
                bits <<= 4;
                if (c >= '0' && c <= '9') bits |= static_cast<std::uint64_t>(c - '0');
                else if (c >= 'a' && c <= 'f') bits |= static_cast<std::uint64_t>(c - 'a' + 10);
                else { ok = false; break; }
            }
            if (ok)
            {
                double d = 0;
                std::memcpy(&d, &bits, sizeof(d));
                if (std::isfinite(d))
                {
                    char buffer[32];
                    auto const res = std::to_chars(buffer, buffer + sizeof(buffer), d);
                    return std::string(buffer, res.ptr);   // shortest round-trip decimal
                }
            }
        }
        if (auto const colon = v.find(':'); colon != std::string::npos)
        {
            // netstring "N:payload" -> the payload, JSON-escaped
            bool numeric_prefix = colon > 0;
            for (std::size_t i = 0; i < colon && numeric_prefix; ++i)
                numeric_prefix = (v[i] >= '0' && v[i] <= '9');
            if (numeric_prefix
                && std::stoull(v.substr(0, colon)) == v.size() - colon - 1)
                return boost::json::serialize(boost::json::value(v.substr(colon + 1)));
        }
        if (!v.empty() && v.find_first_not_of("-0123456789") == std::string::npos
            && v.find('-', 1) == std::string::npos && v.size() <= 18)
            return v;   // a plain integer: emit as a JSON number
        return boost::json::serialize(boost::json::value(v));   // exact string (e.g. "1/10")
    }

    // One line "(cfg Name k=v k=v ...)" as the JSON member `"Name": {"k": v, ...}`, each of its
    // own lines beginning with `indent`.
    void AppendConfigLineAsJsonMember(std::ostream& out, std::string const& line, bool is_first,
                                      std::string const& indent)
    {
        std::string const body = line.substr(5, line.size() - 6);   // drop "(cfg " and ")"
        auto const name_end = body.find(' ');
        std::string const name = body.substr(0, name_end);
        out << (is_first ? "" : ",") << "\n" << indent << "\"" << name << "\": {";
        bool first_field = true;
        if (name_end != std::string::npos)
        {
            std::istringstream fields(body.substr(name_end + 1));
            for (std::string field; std::getline(fields, field, ' '); )
            {
                auto const eq = field.find('=');
                if (eq == std::string::npos)
                    continue;
                out << (first_field ? "" : ",") << "\n" << indent << " \"" << field.substr(0, eq)
                    << "\": " << ValueAsJsonToken(field.substr(eq + 1));
                first_field = false;
            }
        }
        out << "\n" << indent << "}";
    }

    bool IsConfigLine(std::string const& line)
    {
        return line.rfind("(cfg ", 0) == 0;
    }

} // unnamed namespace

std::string ConfigTextAsJson(std::string const& canonical_text, std::string const& digest_hex)
{
    std::ostringstream out;
    out << "{\n \"schema\": \"" << ConfigEncodingVersion << "\",\n"
        << " \"digest\": \"" << digest_hex << "\",\n"
        << " \"configs\": {";
    bool first_config = true;
    std::istringstream lines(canonical_text);
    for (std::string line; std::getline(lines, line); )
    {
        if (!IsConfigLine(line))
            continue;
        AppendConfigLineAsJsonMember(out, line, first_config, "  ");
        first_config = false;
    }
    out << "\n }\n}\n";
    return out.str();
}


std::string CanonicalEncoding(algorithm::SettingsDuringEndgame const& c)
{
    // The first line says which members are given.  A stepping or Newton config that is given
    // follows on a line of its own, under a name of its own, so that every line of a settings
    // text is one config with plain fields, which is what the JSON view reads.
    std::ostringstream out;
    out << "(cfg SettingsDuringEndgame"
        << " stepping=" << (c.stepping ? "given" : "as_before")
        << " newton=" << (c.newton ? "given" : "as_before")
        << " predictor=" << (c.predictor ? CanonicalName(*c.predictor) : std::string("as_before"))
        << ")";
    if (c.stepping)
        out << "\n" << EncodeStepping(*c.stepping, "SteppingDuringEndgame");
    if (c.newton)
        out << "\n" << EncodeNewton(*c.newton, "NewtonDuringEndgame");
    return out.str();
}

std::string CanonicalSettingsPerPathText(algorithm::SettingsPerPath const& settings_per_path)
{
    std::ostringstream text;
    text << ConfigEncodingVersion << "\n";
    for (auto const& some : settings_per_path)
    {
        if (some.paths.empty())
            continue;   // settings for no path decide nothing
        auto paths = some.paths;
        std::sort(paths.begin(), paths.end());
        paths.erase(std::unique(paths.begin(), paths.end()), paths.end());
        text << "(paths";
        for (auto const path : paths)
            text << ' ' << path;
        text << ")\n";

        if (some.stepping)
            text << CanonicalEncoding(*some.stepping) << "\n";
        if (some.newton)
            text << CanonicalEncoding(*some.newton) << "\n";
        // of the tracker's config, what a solver's settings text carries: the tracking tolerance
        // is working state, and the wall-clock budget is in no identity
        if (some.tracker)
            text << CanonicalEncoding(some.tracker->predictor) << "\n"
                 << CanonicalPathTruncation(some.tracker->path_truncation_threshold) << "\n";
        if (some.tolerances)
            text << CanonicalEncoding(*some.tolerances) << "\n";
        if (some.during_endgame)
            text << CanonicalEncoding(*some.during_endgame) << "\n";
        if (some.endgame)
            text << "(cfg EndgameChoice choice=" << CanonicalName(*some.endgame) << ")\n";
        if (some.endgame_config)
            text << CanonicalEncoding(*some.endgame_config) << "\n";
        if (some.security)
            text << CanonicalEncoding(*some.security) << "\n";
        if (some.power_series)
            text << CanonicalEncoding(*some.power_series) << "\n";
        if (some.cauchy)
            text << CanonicalEncoding(*some.cauchy) << "\n";
    }
    return text.str();
}

std::string SettingsPerPathTextAsJson(std::string const& canonical_text, std::string const& digest_hex)
{
    std::ostringstream out;
    out << "{\n \"schema\": \"" << ConfigEncodingVersion << "\",\n"
        << " \"digest\": \"" << digest_hex << "\",\n"
        << " \"settings_per_path\": [";
    bool first_entry = true, first_config = true, in_an_entry = false;
    std::istringstream lines(canonical_text);
    for (std::string line; std::getline(lines, line); )
    {
        if (line.rfind("(paths", 0) == 0)
        {
            if (in_an_entry)
                out << "\n   }\n  }";
            // "(paths 0 5 17)": the indices, as JSON numbers
            std::string indices = line.substr(6, line.size() - 7);   // drop "(paths" and ")"
            if (!indices.empty() && indices.front() == ' ')
                indices.erase(0, 1);
            for (auto& character : indices)
                if (character == ' ')
                    character = ',';
            out << (first_entry ? "" : ",") << "\n  {\n   \"paths\": [" << indices << "],\n   \"configs\": {";
            first_entry = false;
            first_config = true;
            in_an_entry = true;
        }
        else if (in_an_entry && IsConfigLine(line))
        {
            AppendConfigLineAsJsonMember(out, line, first_config, "    ");
            first_config = false;
        }
    }
    if (in_an_entry)
        out << "\n   }\n  }";
    out << "\n ]\n}\n";
    return out.str();
}

} // namespace records
} // namespace bertini
