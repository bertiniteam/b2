//This file is part of Bertini 2.
//
//bertini2/nag_algorithms/zero_dim_parsed_configs.hpp is free software: you can redistribute it and/or modify
//it under the terms of the GNU General Public License as published by
//the Free Software Foundation, either version 3 of the License, or
//(at your option) any later version.
//
//bertini2/nag_algorithms/zero_dim_parsed_configs.hpp is distributed in the hope that it will be useful,
//but WITHOUT ANY WARRANTY; without even the implied warranty of
//MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
//GNU General Public License for more details.
//
//You should have received a copy of the GNU General Public License
//along with bertini2/nag_algorithms/zero_dim_parsed_configs.hpp.  If not, see <http://www.gnu.org/licenses/>.
//
// Copyright(C) Bertini2 Development Team
//
// See <http://www.gnu.org/licenses/> for a copy of the license,
// as well as COPYING.  Bertini2 is provided with permitted
// additional terms in the b2/licenses/ directory.

/**
\file bertini2/nag_algorithms/zero_dim_parsed_configs.hpp

\brief The definition of HomotopySolver::ApplyParsedConfigs: a solver's settings read from a
classic-input configuration string.

It lives apart from zero_dim_solve.hpp because it is the one part of the solver that needs the
classic settings parsers, which are Boost.Spirit Qi grammars and costly to include.  The solver
header is included by a great many files (every Python binding of a solver, every test of one),
and almost none of them parse a configuration (ADR-0004).

Who includes this header:
- the two files that instantiate the production solver types for the library
  (core/src/eti/zero_dim_eti.cpp and zero_dim_blackbox_eti.cpp), so that the member exists for
  them wherever it is called from;
- a file that instantiates a solver over types the library does not (the member is virtual, so
  such a file needs its definition whether or not it calls it).
*/

#pragma once

#include "bertini2/nag_algorithms/zero_dim_solve.hpp"
#include "bertini2/io/parsing/settings_parsers.hpp"
#include "bertini2/io/classic_settings.hpp"

namespace bertini {
namespace algorithm {

/// \brief Inject every element of a tuple of config structs into a Configured-derived target via Set<T>.
/// \tparam Target The Configured-derived target type.
/// \tparam Ts The config struct types in the tuple.
/// \param target The target to set the configs on.
/// \param t The tuple of config structs to inject.
// Injects every element of a std::tuple<Ts...> into `target` via Set<T>.
// Works for any Configured<>-derived target whose typelist contains all Ts.
template<typename Target, typename... Ts>
void InjectParsedTuple(Target& target, std::tuple<Ts...> const& t) {
    (target.template Set<Ts>(std::get<Ts>(t)), ...);
}

template<typename TrackerType, typename EndgameType, typename SystemType>
void
HomotopySolver<TrackerType,EndgameType,SystemType>
    ::ApplyParsedConfigs(std::string const& config_str)
{
    using namespace parsing::classic;

    // 0. every setting the section gives must be one Bertini 2 knows: each parser below passes
    //    over text that is not one of its own names, so an unknown one would vanish (#680)
    auto const given = ::bertini::classic::ClassicSettingsIn(config_str);

    // 1. solver-owned configs (Tolerances, PostProcessing, ZeroDimConf, AutoRetrack)
    using ZDConfs = typename Config::UsedConfigs;
    auto zd = ConfigParser<ZDConfs>::Parse(config_str);
    InjectParsedTuple(*this, zd);
    // The path variable name comes from ZeroDimConf, so the homotopy must be
    // re-formed if the parsed name differs from the one used at construction.
    // Only re-run setup in that case: re-running unconditionally re-randomizes
    // gamma and the start system for no reason, and (before Homogenize() was made
    // idempotent) re-corrupted the prepared target system.
    // Compare against the collision-free name actually used at construction (the configured
    // name is a base that UniquePathVariableName may have mangled), so an unchanged config
    // does not spuriously look like a rename and force a rebuild.
    auto const effective_path_variable_name =
        UniquePathVariableName(this->TargetSystem(), this->template Get<ZeroDimConf>().path_variable_name);
    if (!Homotopy().HavePathVariable()
        || Homotopy().GetPathVariable()->name() != effective_path_variable_name)
    {
        DefaultSystemSetup();
    }

    // 2. Tracker — the classic file's own tracker settings, then the phase tolerance the solver
    //    drives.  Setup() still takes stepping and Newton positionally.
    using TkConfs = detail::TypeList<
        tracking::SteppingConfig,
        tracking::NewtonConfig,
        tracking::TrackerConfig>;
    auto tk = ConfigParser<TkConfs>::Parse(config_str);
    tracker_.template Set<tracking::TrackerConfig>(std::get<tracking::TrackerConfig>(tk));
    tracker_.Setup(
        std::get<tracking::TrackerConfig>(tk).predictor,
        this->template Get<Tolerances>().newton_before_endgame,
        std::get<tracking::SteppingConfig>(tk),
        std::get<tracking::NewtonConfig>(tk));
    // The precision settings derive from the homotopy; the adaptive ones the section gives replace
    // the derived ones (#680: they were read, then dropped).
    PrecisionConfig precision(Homotopy());
    // So does a fixed-multiple solve's `precision` (Bertini 1's, in bits); a double-precision solve
    // has no precision to choose, and the setting is one it does not use.
    if constexpr (std::is_same<PrecisionConfig, tracking::AdaptiveMultiplePrecisionConfig>::value
                  || !std::is_same<BaseComplexT, complex_dbl>::value)
        ::bertini::classic::PutGivenSettings(precision, ConfigParser<PrecisionConfig>::Parse(config_str), given);
    tracker_.PrecisionSetup(precision);
    endgame_.SetTracker(tracker_); // keep endgame's tracker ref consistent after reconfigure

    // 3. Endgame-owned configs — endgame_ is the concrete EndgameType deriving from
    //    Configured<its_configs>, so Set<T> is available directly.
    //    AlgoTraits<EndgameType>::NeededConfigs is public (unlike EndgameType::Configs).
    using EGConfs = typename endgame::AlgoTraits<EndgameType>::NeededConfigs;
    auto eg = ConfigParser<EGConfs>::Parse(config_str);
    InjectParsedTuple(endgame_, eg);

    // 4. Midpath config
    SetMidpath(ConfigParser<MidPathConfig>::Parse(config_str));
}

} // ns algorithm
} // ns bertini
