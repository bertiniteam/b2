//This file is part of Bertini 2.
//
//Bertini 2 is free software: you can redistribute it and/or modify
//it under the terms of the GNU General Public License as published by
//the Free Software Foundation, either version 3 of the License, or
//(at your option) any later version.
//
//Bertini 2 is distributed in the hope that it will be useful,
//but WITHOUT ANY WARRANTY; without even the implied warranty of
//MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
//GNU General Public License for more details.
//
//You should have received a copy of the GNU General Public License
//along with Bertini 2. If not, see <http://www.gnu.org/licenses/>.
//
// Copyright(C) 2015 - 2026 by Bertini2 developers
//
// See <http://www.gnu.org/licenses/> for a copy of the license,
// as well as COPYING.  Bertini2 is provided with permitted
// additional terms in the b2/licenses/ directory.

/**
\file classic_settings.hpp

\brief The settings of a classic (Bertini 1) `CONFIG` section: their names, how a config is
written as them, and the names a `CONFIG` section uses.

Each config struct a classic `CONFIG` section can set has one table of its classic names,
`ClassicNames<Config>`.  Three things read it, so that they cannot disagree:

- the classic settings parsers (`io/parsing/settings_parsers/`), which read a `CONFIG` section
  into the config structs;
- the writers here (`WriteClassic`), their inverse, which write a config as classic settings;
- `ClassicSettingsIn`, which reads which settings a `CONFIG` section sets, and refuses a name that
  no table has (#680), since every parser passes over text it does not know.

A config with a parser and no table does not compile into `KnownClassicSettingNames`, and a test
writes every config with values changed from its defaults and reads them back (#613).

This header has no Boost.Spirit in it, so headers that many files include may include it.
*/

#pragma once

#include "bertini2/trackers/config.hpp"
#include "bertini2/endgames/config.hpp"
#include "bertini2/nag_algorithms/common/config.hpp"
#include "bertini2/detail/typelist.hpp"
#include "bertini2/common/error.hpp"

#include <algorithm>
#include <array>
#include <cctype>
#include <cmath>
#include <cstdlib>
#include <iomanip>
#include <ostream>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace bertini {
namespace classic {

/**
\brief The classic names of the settings of one config struct.

Each specialization names every setting a classic `CONFIG` section can give that config, one
`static constexpr char const*` member per setting, and lists them all in `all`.  The names are
lowercase; a `CONFIG` section's names are read without regard to case.
*/
template<typename ConfigT>
struct ClassicNames;

/// \brief The precision mode of tracking.
template<> struct ClassicNames<tracking::PrecisionType>
{
    static constexpr char const* precision_type = "mptype";  ///< 0 double, 1 fixed multiple, 2 adaptive.
    static constexpr std::array<char const*, 1> all{{precision_type}};  ///< Every name above.
};

/// \brief The predictor, which the CLI also reads alone, to choose a tracker.
template<> struct ClassicNames<tracking::Predictor>
{
    static constexpr char const* predictor = "odepredictor";  ///< \see PredictorToClassic.
    static constexpr std::array<char const*, 1> all{{predictor}};  ///< Every name above.
};

/// \brief A tracker's own settings.
template<> struct ClassicNames<tracking::TrackerConfig>
{
    static constexpr char const* predictor = ClassicNames<tracking::Predictor>::predictor;  ///< TrackerConfig::predictor.
    static constexpr char const* path_truncation_threshold = "pathtruncationthreshold";  ///< TrackerConfig::path_truncation_threshold.
    static constexpr std::array<char const*, 2> all{{predictor, path_truncation_threshold}};  ///< Every name above.
};

/// \brief Step sizes and step counts.
template<> struct ClassicNames<tracking::SteppingConfig>
{
    static constexpr char const* max_step_size = "maxstepsize";  ///< SteppingConfig::max_step_size.
    static constexpr char const* step_size_success_factor = "stepsuccessfactor";  ///< SteppingConfig::step_size_success_factor.
    static constexpr char const* step_size_fail_factor = "stepfailfactor";  ///< SteppingConfig::step_size_fail_factor.
    static constexpr char const* steps_for_increase = "stepsforincrease";  ///< SteppingConfig::consecutive_successful_steps_before_stepsize_increase.
    static constexpr char const* max_num_steps = "maxnumbersteps";  ///< SteppingConfig::max_num_steps.
    static constexpr std::array<char const*, 5> all{{max_step_size, step_size_success_factor,
        step_size_fail_factor, steps_for_increase, max_num_steps}};  ///< Every name above.
};

/// \brief Newton's method.
template<> struct ClassicNames<tracking::NewtonConfig>
{
    static constexpr char const* max_num_newton_iterations = "maxnewtonits";  ///< NewtonConfig::max_num_newton_iterations.
    static constexpr std::array<char const*, 1> all{{max_num_newton_iterations}};  ///< Every name above.
};

/// \brief Fixed precision.
///
/// Bertini 1's `precision` is in bits, and b2's FixedPrecisionConfig::precision in decimal digits;
/// \see DigitsForBits, BitsForDigits.  It sets the precision of a fixed-multiple-precision solve.
template<> struct ClassicNames<tracking::FixedPrecisionConfig>
{
    static constexpr char const* precision = "precision";  ///< FixedPrecisionConfig::precision, in bits.
    static constexpr std::array<char const*, 1> all{{precision}};  ///< Every name above.
};

/// \brief Adaptive precision.
///
/// The coefficient and degree bounds are a system's, not a solver's: a solver's are of its
/// homotopy, and a classic file's are of its system.  So a solver's settings are written without
/// them (`WriteClassic` leaves them out), and a whole file writes them from its system
/// (`WriteSystemBounds`).
template<> struct ClassicNames<tracking::AdaptiveMultiplePrecisionConfig>
{
    static constexpr char const* coefficient_bound = "coefficientbound";  ///< ::coefficient_bound.
    static constexpr char const* degree_bound = "degreebound";  ///< ::degree_bound.
    static constexpr char const* linear_solve_error_bound = "epsilon";  ///< ::linear_solve_error_bound.
    static constexpr char const* jacobian_eval_error_bound = "phi";  ///< ::jacobian_eval_error_bound.
    static constexpr char const* function_eval_error_bound = "psi";  ///< ::function_eval_error_bound.
    static constexpr char const* safety_digits_1 = "ampsafetydigits1";  ///< ::safety_digits_1.
    static constexpr char const* safety_digits_2 = "ampsafetydigits2";  ///< ::safety_digits_2.
    static constexpr char const* maximum_precision = "ampmaxprec";  ///< ::maximum_precision.
    static constexpr char const* max_num_precision_decreases = "maxnumprecdecreases";  ///< ::max_num_precision_decreases.
    static constexpr std::array<char const*, 9> all{{coefficient_bound, degree_bound,
        linear_solve_error_bound, jacobian_eval_error_bound, function_eval_error_bound,
        safety_digits_1, safety_digits_2, maximum_precision, max_num_precision_decreases}};  ///< Every name above.
};

/// \brief The endgame's divergence check.
template<> struct ClassicNames<endgame::SecurityConfig>
{
    static constexpr char const* level = "securitylevel";  ///< SecurityConfig::level.
    static constexpr char const* max_norm = "securitymaxnorm";  ///< SecurityConfig::max_norm.
    static constexpr std::array<char const*, 2> all{{level, max_norm}};  ///< Every name above.
};

/// \brief Settings every endgame has.
template<> struct ClassicNames<endgame::EndgameConfig>
{
    static constexpr char const* sample_factor = "samplefactor";  ///< EndgameConfig::sample_factor.
    static constexpr char const* num_sample_points = "numsamplepoints";  ///< EndgameConfig::num_sample_points.
    static constexpr char const* min_track_time = "nbhdradius";  ///< EndgameConfig::min_track_time.
    static constexpr char const* final_tolerance = "finaltol";  ///< EndgameConfig::final_tolerance.
    static constexpr char const* cycle_cutoff_time = "cycletimecutoff";  ///< EndgameConfig::cycle_cutoff_time.
    static constexpr std::array<char const*, 5> all{{sample_factor, num_sample_points,
        min_track_time, final_tolerance, cycle_cutoff_time}};  ///< Every name above.
};

/// \brief The power-series endgame.
template<> struct ClassicNames<endgame::PowerSeriesConfig>
{
    static constexpr char const* max_cycle_number = "maxcyclenum";  ///< PowerSeriesConfig::max_cycle_number.
    static constexpr std::array<char const*, 1> all{{max_cycle_number}};  ///< Every name above.
};

/// \brief The Cauchy endgame.
template<> struct ClassicNames<endgame::CauchyConfig>
{
    static constexpr char const* ratio_cutoff_time = "ratiotimecutoff";  ///< CauchyConfig::ratio_cutoff_time.
    static constexpr std::array<char const*, 1> all{{ratio_cutoff_time}};  ///< Every name above.
};

/// \brief The track-back endgame, which Bertini 2 does not have yet.
template<> struct ClassicNames<endgame::TrackBackConfig>
{
    static constexpr char const* min_cycle = "mincycletrackback";  ///< TrackBackConfig::min_cycle.
    static constexpr char const* junk_removal_test = "junkremovaltrackback";  ///< TrackBackConfig::junk_removal_test.
    static constexpr char const* max_depth_LDT = "maxldtdepth";  ///< TrackBackConfig::max_depth_LDT.
    static constexpr std::array<char const*, 3> all{{min_cycle, junk_removal_test, max_depth_LDT}};  ///< Every name above.
};

/// \brief A solve's Newton tolerances.
template<> struct ClassicNames<algorithm::TolerancesConfig>
{
    static constexpr char const* newton_before_endgame = "tracktolbeforeeg";  ///< TolerancesConfig::newton_before_endgame.
    static constexpr char const* newton_during_endgame = "tracktolduringeg";  ///< TolerancesConfig::newton_during_endgame.
    static constexpr std::array<char const*, 2> all{{newton_before_endgame, newton_during_endgame}};  ///< Every name above.
};

/// \brief A zero-dimensional solve.
template<> struct ClassicNames<algorithm::ZeroDimConfig>
{
    static constexpr char const* initial_precision = "initialprec";  ///< ZeroDimConfig::initial_precision.
    static constexpr char const* max_num_crossed_path_resolve_attempts = "maxcrossedpathresolves";  ///< ZeroDimConfig::max_num_crossed_path_resolve_attempts.
    static constexpr char const* start_time = "starttime";  ///< ZeroDimConfig::start_time.
    static constexpr char const* endgame_boundary = "endgamebdry";  ///< ZeroDimConfig::endgame_boundary.
    static constexpr char const* target_time = "targettime";  ///< ZeroDimConfig::target_time.
    static constexpr char const* path_variable_name = "pathvarname";  ///< ZeroDimConfig::path_variable_name.
    static constexpr char const* endgame = "endgamenum";  ///< ZeroDimConfig::endgame, as the number ClassicEndgameNumbers gives it.
    static constexpr std::array<char const*, 7> all{{initial_precision,
        max_num_crossed_path_resolve_attempts, start_time, endgame_boundary, target_time,
        path_variable_name, endgame}};  ///< Every name above.
};

/// \brief An endgame and the number `endgamenum` gives it.
struct ClassicEndgameNumber
{
    algorithm::Endgame endgame;  ///< The endgame.
    int number;                  ///< Its value of `endgamenum`.
};

/// \brief The values of `endgamenum`, read by the settings grammar and written by WriteClassic:
/// Bertini 1's 1 (power series) and 2 (Cauchy), and b2's own 0, the endgame off.
inline constexpr std::array<ClassicEndgameNumber, 3> ClassicEndgameNumbers{{
    {algorithm::Endgame::PowerSeries, 1},
    {algorithm::Endgame::Cauchy, 2},
    {algorithm::Endgame::None, 0}}};

/// \brief The midpath check.
template<> struct ClassicNames<algorithm::MidpathConfig>
{
    static constexpr char const* same_point_tolerance = "midpathtol";  ///< MidpathConfig::same_point_tolerance.
    static constexpr std::array<char const*, 1> all{{same_point_tolerance}};  ///< Every name above.
};

/// \brief Recording has no classic settings.
template<> struct ClassicNames<algorithm::RecordsConfig>
{
    static constexpr std::array<char const*, 0> all{};  ///< None.
};

/// \brief What replaces the tracker's settings at the endgame boundary has no classic settings.
template<> struct ClassicNames<algorithm::SettingsDuringEndgame>
{
    static constexpr std::array<char const*, 0> all{};  ///< None.
};

/// \brief Tracking a crossed path again.
template<> struct ClassicNames<algorithm::AutoRetrackConfig>
{
    static constexpr char const* midpath_decrease_tolerance_factor = "retracktolfactor";  ///< AutoRetrackConfig::midpath_decrease_tolerance_factor.
    static constexpr std::array<char const*, 1> all{{midpath_decrease_tolerance_factor}};  ///< Every name above.
};

/// \brief Sharpening, which a zero-dimensional solve does not do yet.
template<> struct ClassicNames<algorithm::SharpeningConfig>
{
    static constexpr char const* sharpendigits = "sharpendigits";  ///< SharpeningConfig::sharpendigits.
    static constexpr char const* function_residual_tolerance = "functiontolerance";  ///< SharpeningConfig::function_residual_tolerance.
    static constexpr char const* ratio_tolerance = "ratiotolerance";  ///< SharpeningConfig::ratio_tolerance.
    static constexpr std::array<char const*, 3> all{{sharpendigits, function_residual_tolerance,
        ratio_tolerance}};  ///< Every name above.
};

/// \brief Regeneration, which Bertini 2 does not do yet.
template<> struct ClassicNames<algorithm::RegenerationConfig>
{
    static constexpr char const* remove_infinite_endpoints = "regenremoveinf";  ///< RegenerationConfig::remove_infinite_endpoints.
    static constexpr char const* slice_newton_before_endgame = "slicetolbeforeeg";  ///< RegenerationConfig::slice_newton_before_endgame.
    static constexpr char const* slice_newton_during_endgame = "slicetolduringeg";  ///< RegenerationConfig::slice_newton_during_endgame.
    static constexpr char const* slice_final_tolerance = "slicefinaltol";  ///< RegenerationConfig::slice_final_tolerance.
    static constexpr char const* higher_dimension_check = "regenhigherdimtest";  ///< RegenerationConfig::higher_dimension_check.
    static constexpr char const* start_level = "regenstartlevel";  ///< RegenerationConfig::start_level.
    static constexpr std::array<char const*, 6> all{{remove_infinite_endpoints,
        slice_newton_before_endgame, slice_newton_during_endgame, slice_final_tolerance,
        higher_dimension_check, start_level}};  ///< Every name above.
};

/// \brief Sorting the endpoints of a solve.
template<> struct ClassicNames<algorithm::PostProcessingConfig>
{
    static constexpr char const* real_threshold = "imagthreshold";  ///< PostProcessingConfig::real_threshold.
    static constexpr char const* endpoint_finite_threshold = "endpointfinitethreshold";  ///< PostProcessingConfig::endpoint_finite_threshold.
    static constexpr char const* same_point_tolerance_multiplier = "endpointsamethreshold";  ///< PostProcessingConfig::same_point_tolerance_multiplier.
    static constexpr char const* condition_number_threshold = "condnumthreshold";  ///< PostProcessingConfig::condition_number_threshold.
    static constexpr std::array<char const*, 4> all{{real_threshold, endpoint_finite_threshold,
        same_point_tolerance_multiplier, condition_number_threshold}};  ///< Every name above.
};

/// \brief Which algorithm a classic file asks for.
template<> struct ClassicNames<algorithm::classic::AlgoChoice>
{
    static constexpr char const* tracktype = "tracktype";  ///< The AlgoChoice, as its number.
    static constexpr std::array<char const*, 1> all{{tracktype}};  ///< Every name above.
};

/// \brief The seed of a classic run.
template<> struct ClassicNames<algorithm::RandomConfig>
{
    static constexpr char const* random_seed = "randomseed";  ///< RandomConfig::random_seed.
    static constexpr std::array<char const*, 1> all{{random_seed}};  ///< Every name above.
};


/**
\brief Every type a classic `CONFIG` section can set, each with a `ClassicNames` table.

The command-line program's configs (`blackbox::config::Configs::All`) and the tracker's own
`TrackerConfig`; a test holds the two lists together.
*/
using ClassicSettingTypes = detail::TypeList<
    tracking::PrecisionType, tracking::Predictor, tracking::TrackerConfig,
    tracking::SteppingConfig, tracking::NewtonConfig, tracking::FixedPrecisionConfig,
    tracking::AdaptiveMultiplePrecisionConfig,
    endgame::SecurityConfig, endgame::EndgameConfig, endgame::PowerSeriesConfig,
    endgame::CauchyConfig, endgame::TrackBackConfig,
    algorithm::TolerancesConfig, algorithm::ZeroDimConfig, algorithm::MidpathConfig,
    algorithm::RecordsConfig, algorithm::SettingsDuringEndgame,
    algorithm::AutoRetrackConfig, algorithm::SharpeningConfig,
    algorithm::RegenerationConfig, algorithm::PostProcessingConfig,
    algorithm::classic::AlgoChoice, algorithm::RandomConfig>;

/// \cond
namespace detail_names {
    template<typename... Ts>
    std::set<std::string> Names(bertini::detail::TypeList<Ts...>)
    {
        std::set<std::string> names;
        (names.insert(ClassicNames<Ts>::all.begin(), ClassicNames<Ts>::all.end()), ...);
        return names;
    }
}
/// \endcond

/// \brief Every name a classic `CONFIG` section may use, lowercase.
inline std::set<std::string> const& KnownClassicSettingNames()
{
    static std::set<std::string> const names = detail_names::Names(ClassicSettingTypes{});
    return names;
}


// ------------------------------------------------------------------ the names a section uses

/// \brief One setting of a classic `CONFIG` section: `name: value;`.
struct ClassicSetting
{
    std::string name;   ///< The name, lowercase.
    std::string value;  ///< The text of the value, trimmed.
};

/// \cond
namespace detail_names {
    inline std::string Trim(std::string const& s)
    {
        auto const first = s.find_first_not_of(" \t\r\n");
        if (first == std::string::npos)
            return {};
        auto const last = s.find_last_not_of(" \t\r\n");
        return s.substr(first, last - first + 1);
    }

    inline std::string Lower(std::string s)
    {
        std::transform(s.begin(), s.end(), s.begin(),
                       [](unsigned char c){ return static_cast<char>(std::tolower(c)); });
        return s;
    }

    // Levenshtein distance, for suggesting the name that was meant.
    inline std::size_t EditDistance(std::string const& a, std::string const& b)
    {
        std::vector<std::size_t> row(b.size() + 1);
        for (std::size_t j = 0; j <= b.size(); ++j)
            row[j] = j;
        for (std::size_t i = 1; i <= a.size(); ++i)
        {
            std::size_t diagonal = row[0];
            row[0] = i;
            for (std::size_t j = 1; j <= b.size(); ++j)
            {
                std::size_t const above = row[j];
                row[j] = std::min({row[j] + 1, row[j-1] + 1, diagonal + (a[i-1] == b[j-1] ? 0 : 1)});
                diagonal = above;
            }
        }
        return row[b.size()];
    }
}
/// \endcond

/**
\brief The known names closest to a misspelled one, nearest first; at most three.

A name is offered when it differs from the given one in at most three tenths of the longer one's
letters: close enough to catch a transposition, a doubled or a missing letter, far enough not
to guess.
*/
inline std::vector<std::string> ClosestClassicSettingNames(std::string const& name)
{
    auto const lower = detail_names::Lower(name);
    std::vector<std::pair<std::size_t, std::string>> close;
    for (auto const& known : KnownClassicSettingNames())
    {
        auto const d = detail_names::EditDistance(lower, known);
        if (10 * d <= 3 * std::max(lower.size(), known.size()))
            close.emplace_back(d, known);
    }
    std::sort(close.begin(), close.end());
    std::vector<std::string> names;
    for (std::size_t i = 0; i < close.size() && i < 3; ++i)
        names.push_back(close[i].second);
    return names;
}

/**
\brief The settings a classic `CONFIG` section gives, in order; refuses one that is not a setting
Bertini 2 knows (#680).

The classic settings parsers each pass over every text that is not one of their own names, so a
misspelled name, or a Bertini 1 setting Bertini 2 does not have, would otherwise give an ordinary
solve with the default in its place.  A known setting that the solve at hand does not use is
allowed, as in Bertini 1, where a file keeps the settings of other modes.

\param config_body The text between `CONFIG` and `END;`.  `%` comments are allowed.
\throws ParseError naming every unknown setting, with the known names close to each, and naming
text that is not a setting `name: value;`.
*/
inline std::vector<ClassicSetting> ClassicSettingsIn(std::string const& config_body)
{
    using detail_names::Trim;
    using detail_names::Lower;

    std::string text;
    {
        std::istringstream lines(config_body);
        for (std::string line; std::getline(lines, line); )
            text += line.substr(0, line.find('%')) + "\n";
    }

    std::vector<ClassicSetting> settings;
    std::vector<std::string> problems;
    std::size_t start = 0;
    while (start < text.size())
    {
        auto const semicolon = text.find(';', start);
        auto const statement = Trim(text.substr(start, semicolon == std::string::npos ? std::string::npos : semicolon - start));
        start = semicolon == std::string::npos ? text.size() : semicolon + 1;
        if (statement.empty())
            continue;

        auto const colon = statement.find(':');
        if (colon == std::string::npos)
        {
            problems.push_back("'" + statement + "' is not a setting: a setting is written `name: value;`.");
            continue;
        }
        if (semicolon == std::string::npos)
        {
            problems.push_back("'" + statement + "' does not end with ';', so it would not be read.");
            continue;
        }
        ClassicSetting setting{Lower(Trim(statement.substr(0, colon))), Trim(statement.substr(colon + 1))};
        if (KnownClassicSettingNames().count(setting.name))
        {
            settings.push_back(setting);
            continue;
        }

        auto const given = Trim(statement.substr(0, colon));
        std::string problem = "'" + given + "' is not a setting Bertini 2 knows.";
        if (setting.name == "parameterhomotopy")
            problem += "  The bertini2 command does not run parameter homotopies yet; from Python, "
                       "bertini.parameter_homotopy makes the parameter homotopy of a system with "
                       "parameters and bertini.HomotopySolver solves it from one set of values to another.";
        else if (setting.name == "userhomotopy")
            problem += "  The bertini2 command does not run a homotopy of your own yet; from Python, "
                       "bertini.HomotopySolver does.";
        else
        {
            auto const close = ClosestClassicSettingNames(given);
            if (close.size() == 1)
                problem += "  Did you mean '" + close[0] + "'?";
            else if (!close.empty())
            {
                problem += "  Did you mean one of";
                for (std::size_t i = 0; i < close.size(); ++i)
                    problem += (i ? ", '" : " '") + close[i] + "'";
                problem += "?";
            }
        }
        problems.push_back(problem);
    }

    if (!problems.empty())
    {
        std::string message = problems.size() == 1
            ? "the CONFIG section has a setting that cannot be used, so nothing was solved:"
            : "the CONFIG section has " + std::to_string(problems.size())
              + " settings that cannot be used, so nothing was solved:";
        for (auto const& problem : problems)
            message += "\n  - " + problem;
        throw ParseError(message);
    }
    return settings;
}

/// \brief Whether a classic `CONFIG` section's settings give a name.  \param settings From
/// ClassicSettingsIn.  \param name A lowercase name, from a ClassicNames table.
inline bool Gives(std::vector<ClassicSetting> const& settings, char const* name)
{
    return std::any_of(settings.begin(), settings.end(),
                       [name](ClassicSetting const& s){ return s.name == name; });
}


/**
\brief The bits that hold a number of decimal digits: the least b with 2^b >= 10^digits.
\param digits Decimal digits.
\return Bits, 0 for 0 digits.
*/
inline unsigned BitsForDigits(unsigned digits)
{
    if (digits == 0)
        return 0;
    mpz_int const ten_to_the = boost::multiprecision::pow(mpz_int(10), digits);
    return static_cast<unsigned>(boost::multiprecision::msb(ten_to_the - 1)) + 1;
}

/**
\brief The fewest decimal digits whose bits hold a number of bits: the least d with
BitsForDigits(d) >= bits.

So a precision in bits (Bertini 1's `precision`) is never lowered on its way into digits (96 bits
are 29 digits, which are 97 bits), and digits written as bits read back to the same digits.
\param bits Bits.
\return Decimal digits, 0 for 0 bits.
*/
inline unsigned DigitsForBits(unsigned bits)
{
    unsigned digits = static_cast<unsigned>(bits * 0.30102999566398120);   // log10(2), from below
    while (digits > 0 && BitsForDigits(digits - 1) >= bits)
        --digits;
    while (BitsForDigits(digits) < bits)
        ++digits;
    return digits;
}

/**
\brief Put the fixed precision a classic `CONFIG` section gives onto a solver's.
\param derived The solver's setting; changed in place when the section gives `precision`.
\param parsed The section's setting, as the classic parser read it (in digits).
\param given The settings the section gives, from ClassicSettingsIn.
*/
inline void PutGivenSettings(tracking::FixedPrecisionConfig & derived,
                             tracking::FixedPrecisionConfig const& parsed,
                             std::vector<ClassicSetting> const& given)
{
    if (Gives(given, ClassicNames<tracking::FixedPrecisionConfig>::precision))
        derived.precision = parsed.precision;
}

/**
\brief Put the adaptive-precision settings a classic `CONFIG` section gives onto a solver's.

A setting the section does not give keeps the solver's value; a bound the solver has as auto is
worked out from its homotopy when a solve starts (ADR-0116).  The two evaluation error bounds
(`phi`, `psi`) are worked out from the coefficient and degree bounds, so when the section gives
either of those, the two become auto again, to be worked out from the bounds in force, unless the
section gives them as well.
\param derived The solver's settings; changed in place.
\param parsed The section's settings, as the classic parser read them.
\param given The settings the section gives, from ClassicSettingsIn.
*/
inline void PutGivenSettings(tracking::AdaptiveMultiplePrecisionConfig & derived,
                             tracking::AdaptiveMultiplePrecisionConfig const& parsed,
                             std::vector<ClassicSetting> const& given)
{
    using N = ClassicNames<tracking::AdaptiveMultiplePrecisionConfig>;
    bool bounds_given = false;
    if (Gives(given, N::coefficient_bound)) { derived.coefficient_bound = parsed.coefficient_bound; bounds_given = true; }
    if (Gives(given, N::degree_bound))      { derived.degree_bound = parsed.degree_bound; bounds_given = true; }
    if (bounds_given)
    {
        derived.jacobian_eval_error_bound = tracking::AdaptivePrecisionBound::Auto();
        derived.function_eval_error_bound = tracking::AdaptivePrecisionBound::Auto();
    }
    if (Gives(given, N::linear_solve_error_bound))    derived.linear_solve_error_bound = parsed.linear_solve_error_bound;
    if (Gives(given, N::jacobian_eval_error_bound))   derived.jacobian_eval_error_bound = parsed.jacobian_eval_error_bound;
    if (Gives(given, N::function_eval_error_bound))   derived.function_eval_error_bound = parsed.function_eval_error_bound;
    if (Gives(given, N::safety_digits_1))             derived.safety_digits_1 = parsed.safety_digits_1;
    if (Gives(given, N::safety_digits_2))             derived.safety_digits_2 = parsed.safety_digits_2;
    if (Gives(given, N::maximum_precision))           derived.maximum_precision = parsed.maximum_precision;
    if (Gives(given, N::max_num_precision_decreases)) derived.max_num_precision_decreases = parsed.max_num_precision_decreases;
}


// ------------------------------------------------------------------------------ writing

/**
\brief Map a Bertini 2 `Predictor` to its Bertini 1 `odepredictor` number.

The inverse of the classic settings parser's predictor table, and Bertini 1's numbering: -1
constant, 0 Euler, 1 Heun, 2 fourth-order Runge-Kutta, 3 Heun with Euler for the error estimate,
4 Runge-Kutta-Norsett 3(4), 5 Runge-Kutta-Fehlberg 4(5), 6 Cash-Karp 4(5), 7 Dormand-Prince
5(6), 8 Verner 6(7).
*/
inline int PredictorToClassic(tracking::Predictor p)
{
    using P = tracking::Predictor;
    switch (p)
    {
        case P::Constant:          return -1;
        case P::Euler:             return 0;
        case P::Heun:              return 1;
        case P::RK4:               return 2;
        case P::HeunEuler:         return 3;
        case P::RKNorsett34:       return 4;
        case P::RKF45:             return 5;
        case P::RKCashKarp45:      return 6;
        case P::RKDormandPrince56: return 7;
        case P::RKVerner67:        return 8;
    }
    throw std::invalid_argument("PredictorToClassic: a predictor with no Bertini 1 number");
}

/**
\brief Writes classic settings, `name: value;`, one to a line, with each value as text the
classic settings parsers read back to the same value.

- A double is written with the fewest significant digits that read back to the same double.
- A rational is written exactly as a decimal when it has a finite one.  When it does not (1/3),
  it is written to 40 significant digits, with a comment that gives the exact fraction: neither
  Bertini 1 nor the classic settings parsers read a fraction.
- A bool is 1 or 0, and an enum its classic number.
*/
class ClassicSettingsWriter
{
public:
    /// \brief Write to a stream.  \param out Where the settings go.
    explicit ClassicSettingsWriter(std::ostream& out) : out_(out) {}

    /// \brief Write a double.  \param name The classic name.  \param value Its value.
    void operator()(char const* name, double value)
    {
        if (!std::isfinite(value))
        {
            out_ << "% " << name << ": " << value << " -- not written, since a classic setting is a finite number\n";
            return;
        }
        Line(name, Shortest(value));
    }

    /// \brief Write a rational.  \param name The classic name.  \param value Its value.
    void operator()(char const* name, mpq_rational const& value)
    {
        std::string exact;
        if (FiniteDecimal(value, exact))
            Line(name, exact);
        else
            Line(name, FortyDigits(value), value.str() + " exactly, which has no finite decimal; written to 40 significant digits");
    }

    /// \brief Write an unsigned integer.  \param name The classic name.  \param value Its value.
    void operator()(char const* name, unsigned long value) { Line(name, std::to_string(value)); }
    /// \brief Write an unsigned integer.  \param name The classic name.  \param value Its value.
    void operator()(char const* name, unsigned value) { Line(name, std::to_string(value)); }
    /// \brief Write an integer.  \param name The classic name.  \param value Its value.
    void operator()(char const* name, int value) { Line(name, std::to_string(value)); }
    /// \brief Write a bool as 1 or 0.  \param name The classic name.  \param value Its value.
    void operator()(char const* name, bool value) { Line(name, value ? "1" : "0"); }
    /// \brief Write a name, such as the path variable's.  \param name The classic name.  \param value Its value.
    void operator()(char const* name, std::string const& value) { Line(name, value); }

    /// \brief Write a comment line.  \param text The comment, without its `%`.
    void Comment(std::string const& text) { out_ << "% " << text << "\n"; }

    /**
    \brief The shortest decimal text of a double that reads back to it.
    \param value A finite double.
    \return The text, at most 17 significant digits, written as a rational is (DigitsWithExponent).
    */
    static std::string Shortest(double value)
    {
        int digits = 1;
        for (; digits < 17; ++digits)
        {
            std::ostringstream s;
            s << std::setprecision(digits) << value;
            if (std::strtod(s.str().c_str(), nullptr) == value)
                break;
        }
        // the same significant digits, then written as the rationals are
        std::ostringstream s;
        s << std::scientific << std::setprecision(digits - 1) << value;
        auto const text = s.str();
        auto const e = text.find('e');
        std::string mantissa = text.substr(0, e);
        mantissa.erase(std::remove(mantissa.begin(), mantissa.end(), '.'), mantissa.end());
        long const exponent = std::stol(text.substr(e + 1)) - (digits - 1);
        return DigitsWithExponent(mpz_int(mantissa), exponent);
    }

    /**
    \brief The exact decimal of a rational, when it has a finite one.
    \param value The rational.
    \param text Set to the decimal when there is one.
    \return Whether there is one: whether the reduced denominator has no prime factor but 2 and 5.
    */
    static bool FiniteDecimal(mpq_rational const& value, std::string & text)
    {
        mpz_int den = boost::multiprecision::denominator(value);
        mpz_int num = boost::multiprecision::numerator(value);
        unsigned twos = 0, fives = 0;
        while (den % 2 == 0) { den /= 2; ++twos; }
        while (den % 5 == 0) { den /= 5; ++fives; }
        if (den != 1)
            return false;
        unsigned const places = std::max(twos, fives);
        mpz_int scaled = num * boost::multiprecision::pow(mpz_int(10), places)
                         / boost::multiprecision::denominator(value);
        text = DigitsWithExponent(scaled, -static_cast<long>(places));
        return true;
    }

    /**
    \brief A rational to 40 significant digits, rounded to nearest.
    \param value The rational, not zero (zero has a finite decimal).
    \return The text, in scientific notation.
    */
    static std::string FortyDigits(mpq_rational const& value)
    {
        using boost::multiprecision::pow;
        mpz_int num = abs(boost::multiprecision::numerator(value));
        mpz_int const den = boost::multiprecision::denominator(value);
        // value = num/den; find E with 10^E <= value < 10^(E+1)
        long exponent = static_cast<long>(num.str().size()) - static_cast<long>(den.str().size());
        auto at_least = [&](long e){ return e >= 0 ? num >= den * pow(mpz_int(10), static_cast<unsigned>(e))
                                                   : num * pow(mpz_int(10), static_cast<unsigned>(-e)) >= den; };
        if (!at_least(exponent))
            --exponent;
        long const shift = 39 - exponent;
        mpz_int top = shift >= 0 ? num * pow(mpz_int(10), static_cast<unsigned>(shift)) : num;
        mpz_int bottom = shift >= 0 ? den : den * pow(mpz_int(10), static_cast<unsigned>(-shift));
        mpz_int digits = (2 * top + bottom) / (2 * bottom);
        if (digits == pow(mpz_int(10), 40))
        {
            digits /= 10;
            ++exponent;
        }
        std::string text = digits.str();
        text = text.substr(0, 1) + "." + text.substr(1);
        while (text.back() == '0')
            text.pop_back();
        if (text.back() == '.')
            text.pop_back();
        return (value < 0 ? "-" : "") + text + "e" + std::to_string(exponent);
    }

private:
    // value = digits * 10^exponent, written as Python writes a float: plainly when the leading
    // digit's power of ten is from -4 to 15 (0.0001, 100000), else as 1e-5 or 1e100
    static std::string DigitsWithExponent(mpz_int digits, long exponent)
    {
        bool const negative = digits < 0;
        if (negative)
            digits = -digits;
        if (digits == 0)
            return "0";
        while (digits % 10 == 0) { digits /= 10; ++exponent; }
        std::string d = digits.str();
        long const n = static_cast<long>(d.size());
        long const leading = n - 1 + exponent;     // the power of ten of the leading digit
        std::string text;
        if (exponent >= 0 && leading < 16)
            text = d + std::string(static_cast<std::size_t>(exponent), '0');
        else if (exponent < 0 && leading >= -4)
        {
            if (leading >= 0)
                text = d.substr(0, static_cast<std::size_t>(n + exponent)) + "." + d.substr(static_cast<std::size_t>(n + exponent));
            else
                text = "0." + std::string(static_cast<std::size_t>(-leading - 1), '0') + d;
        }
        else
            text = d.substr(0, 1) + (n > 1 ? "." + d.substr(1) : "") + "e" + std::to_string(leading);
        return (negative ? "-" : "") + text;
    }

    void Line(char const* name, std::string const& value, std::string const& comment = {})
    {
        out_ << name << ": " << value << ";";
        if (!comment.empty())
            out_ << "  % " << comment;
        out_ << "\n";
    }

    std::ostream& out_;
};


/// \brief Write the precision mode.  \param w The writer.  \param p The mode.
inline void WriteClassic(ClassicSettingsWriter& w, tracking::PrecisionType p)
{
    using P = tracking::PrecisionType;
    w(ClassicNames<P>::precision_type, p == P::Fixed ? 0 : p == P::FixedMultiple ? 1 : 2);
}

/// \brief Write a tracker's own settings.  \param w The writer.  \param c The config.
inline void WriteClassic(ClassicSettingsWriter& w, tracking::TrackerConfig const& c)
{
    using N = ClassicNames<tracking::TrackerConfig>;
    w(N::predictor, PredictorToClassic(c.predictor));
    w(N::path_truncation_threshold, c.path_truncation_threshold);
}

/// \brief Write step sizes and counts.  \param w The writer.  \param c The config.
inline void WriteClassic(ClassicSettingsWriter& w, tracking::SteppingConfig const& c)
{
    using N = ClassicNames<tracking::SteppingConfig>;
    w(N::max_step_size, c.max_step_size);
    w(N::step_size_success_factor, c.step_size_success_factor);
    w(N::step_size_fail_factor, c.step_size_fail_factor);
    w(N::steps_for_increase, c.consecutive_successful_steps_before_stepsize_increase);
    w(N::max_num_steps, c.max_num_steps);
}

/// \brief Write Newton's settings.  \param w The writer.  \param c The config.
inline void WriteClassic(ClassicSettingsWriter& w, tracking::NewtonConfig const& c)
{
    w(ClassicNames<tracking::NewtonConfig>::max_num_newton_iterations, c.max_num_newton_iterations);
}

/// \brief Write the fixed precision, in bits as Bertini 1 has it; nothing when it is unset (0).
/// \param w The writer.  \param c The config.
inline void WriteClassic(ClassicSettingsWriter& w, tracking::FixedPrecisionConfig const& c)
{
    if (c.precision != 0)
        w(ClassicNames<tracking::FixedPrecisionConfig>::precision, BitsForDigits(c.precision));
}

/**
\brief Write adaptive precision's settings, without the coefficient and degree bounds.

The two bounds are of a system, so a whole file writes them from its system
(`WriteSystemBounds` in classic_writer.hpp); a solver's are of its homotopy.
\param w The writer.
\param c The config.
*/
inline void WriteClassic(ClassicSettingsWriter& w, tracking::AdaptiveMultiplePrecisionConfig const& c)
{
    using N = ClassicNames<tracking::AdaptiveMultiplePrecisionConfig>;
    // an auto bound is not written: Bertini 1 works out a bound the file leaves out, as b2 does
    if (!c.linear_solve_error_bound.IsAuto())
        w(N::linear_solve_error_bound, c.linear_solve_error_bound.StatedValue());
    if (!c.jacobian_eval_error_bound.IsAuto())
        w(N::jacobian_eval_error_bound, c.jacobian_eval_error_bound.StatedValue());
    if (!c.function_eval_error_bound.IsAuto())
        w(N::function_eval_error_bound, c.function_eval_error_bound.StatedValue());
    w(N::safety_digits_1, c.safety_digits_1);
    w(N::safety_digits_2, c.safety_digits_2);
    w(N::maximum_precision, c.maximum_precision);
    w(N::max_num_precision_decreases, c.max_num_precision_decreases);
}

/// \brief Write the divergence check's settings.  \param w The writer.  \param c The config.
inline void WriteClassic(ClassicSettingsWriter& w, endgame::SecurityConfig const& c)
{
    using N = ClassicNames<endgame::SecurityConfig>;
    w(N::level, c.level);
    w(N::max_norm, c.max_norm);
}

/// \brief Write the settings every endgame has.  \param w The writer.  \param c The config.
inline void WriteClassic(ClassicSettingsWriter& w, endgame::EndgameConfig const& c)
{
    using N = ClassicNames<endgame::EndgameConfig>;
    w(N::sample_factor, c.sample_factor);
    w(N::num_sample_points, c.num_sample_points);
    w(N::min_track_time, c.min_track_time);
    w(N::final_tolerance, c.final_tolerance);
    w(N::cycle_cutoff_time, c.cycle_cutoff_time);
}

/// \brief Write the power-series endgame's settings.  \param w The writer.  \param c The config.
inline void WriteClassic(ClassicSettingsWriter& w, endgame::PowerSeriesConfig const& c)
{
    w(ClassicNames<endgame::PowerSeriesConfig>::max_cycle_number, c.max_cycle_number);
}

/// \brief Write the Cauchy endgame's settings.  \param w The writer.  \param c The config.
inline void WriteClassic(ClassicSettingsWriter& w, endgame::CauchyConfig const& c)
{
    w(ClassicNames<endgame::CauchyConfig>::ratio_cutoff_time, c.ratio_cutoff_time);
}

/// \brief Write the track-back endgame's settings.  \param w The writer.  \param c The config.
inline void WriteClassic(ClassicSettingsWriter& w, endgame::TrackBackConfig const& c)
{
    using N = ClassicNames<endgame::TrackBackConfig>;
    w(N::min_cycle, c.min_cycle);
    w(N::junk_removal_test, c.junk_removal_test);
    w(N::max_depth_LDT, c.max_depth_LDT);
}

/// \brief Write a solve's Newton tolerances.  \param w The writer.  \param c The config.
inline void WriteClassic(ClassicSettingsWriter& w, algorithm::TolerancesConfig const& c)
{
    using N = ClassicNames<algorithm::TolerancesConfig>;
    w(N::newton_before_endgame, c.newton_before_endgame);
    w(N::newton_during_endgame, c.newton_during_endgame);
}

/// \brief Write a zero-dimensional solve's settings.  \param w The writer.  \param c The config.
inline void WriteClassic(ClassicSettingsWriter& w, algorithm::ZeroDimConfig const& c)
{
    using N = ClassicNames<algorithm::ZeroDimConfig>;
    w(N::initial_precision, c.initial_precision);
    w(N::max_num_crossed_path_resolve_attempts, c.max_num_crossed_path_resolve_attempts);
    w(N::start_time, c.start_time);
    w(N::endgame_boundary, c.endgame_boundary);
    w(N::target_time, c.target_time);
    w(N::path_variable_name, c.path_variable_name);
    for (auto const& known : ClassicEndgameNumbers)
        if (known.endgame == c.endgame)
            w(N::endgame, known.number);
}

/// \brief Write the midpath check's settings.  \param w The writer.  \param c The config.
inline void WriteClassic(ClassicSettingsWriter& w, algorithm::MidpathConfig const& c)
{
    w(ClassicNames<algorithm::MidpathConfig>::same_point_tolerance, c.same_point_tolerance);
}

/// \brief Recording has nothing to write.  \param w The writer.  \param c The config.
inline void WriteClassic(ClassicSettingsWriter& w, algorithm::RecordsConfig const& c)
{
    (void)w; (void)c;
}

/// \brief What replaces the tracker's settings at the endgame boundary has nothing to write.  \param w The writer.  \param c The config.
inline void WriteClassic(ClassicSettingsWriter& w, algorithm::SettingsDuringEndgame const& c)
{
    (void)w; (void)c;
}

/// \brief Write the settings for tracking a crossed path again.  \param w The writer.  \param c The config.
inline void WriteClassic(ClassicSettingsWriter& w, algorithm::AutoRetrackConfig const& c)
{
    w(ClassicNames<algorithm::AutoRetrackConfig>::midpath_decrease_tolerance_factor, c.midpath_decrease_tolerance_factor);
}

/// \brief Write sharpening's settings.  \param w The writer.  \param c The config.
inline void WriteClassic(ClassicSettingsWriter& w, algorithm::SharpeningConfig const& c)
{
    using N = ClassicNames<algorithm::SharpeningConfig>;
    w(N::sharpendigits, c.sharpendigits);
    w(N::function_residual_tolerance, c.function_residual_tolerance);
    w(N::ratio_tolerance, c.ratio_tolerance);
}

/// \brief Write regeneration's settings.  \param w The writer.  \param c The config.
inline void WriteClassic(ClassicSettingsWriter& w, algorithm::RegenerationConfig const& c)
{
    using N = ClassicNames<algorithm::RegenerationConfig>;
    w(N::remove_infinite_endpoints, c.remove_infinite_endpoints);
    w(N::slice_newton_before_endgame, c.slice_newton_before_endgame);
    w(N::slice_newton_during_endgame, c.slice_newton_during_endgame);
    w(N::slice_final_tolerance, c.slice_final_tolerance);
    w(N::higher_dimension_check, c.higher_dimension_check);
    w(N::start_level, c.start_level);
}

/// \brief Write the settings for sorting endpoints.  \param w The writer.  \param c The config.
inline void WriteClassic(ClassicSettingsWriter& w, algorithm::PostProcessingConfig const& c)
{
    using N = ClassicNames<algorithm::PostProcessingConfig>;
    w(N::real_threshold, c.real_threshold);
    w(N::endpoint_finite_threshold, c.endpoint_finite_threshold);
    w(N::same_point_tolerance_multiplier, c.same_point_tolerance_multiplier);
    w(N::condition_number_threshold, c.condition_number_threshold);
}

/// \brief Write which algorithm.  \param w The writer.  \param c The choice.
inline void WriteClassic(ClassicSettingsWriter& w, algorithm::classic::AlgoChoice c)
{
    w(ClassicNames<algorithm::classic::AlgoChoice>::tracktype, static_cast<int>(c));
}

/// \brief Write the seed.  \param w The writer.  \param c The config.
inline void WriteClassic(ClassicSettingsWriter& w, algorithm::RandomConfig const& c)
{
    w(ClassicNames<algorithm::RandomConfig>::random_seed, c.random_seed);
}

/**
\brief A config as classic settings, one to a line, with no `CONFIG`/`END;` around them.
\param config The config.
\return The text.
*/
template<typename ConfigT>
std::string ToClassic(ConfigT const& config)
{
    std::ostringstream out;
    ClassicSettingsWriter w(out);
    WriteClassic(w, config);
    return out.str();
}

} // namespace classic
} // namespace bertini
