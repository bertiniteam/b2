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

template<typename TrackerType, typename SystemType>
void
HomotopySolver<TrackerType,SystemType>
    ::ApplyParsedConfigs(std::string const& config_str)
{
    using namespace parsing::classic;

    // 0. Every setting the section gives must be one Bertini 2 knows: each parser below passes
    //    over text that is not one of its own names, so an unknown one would vanish (#680).
    auto const given = ::bertini::classic::ClassicSettingsIn(config_str);

    // 1. Every setting the solver holds -- its own (Tolerances, PostProcessing, ZeroDimConf with
    //    endgamenum, AutoRetrack), the tracker's (stepping, Newton, the predictor and truncation
    //    threshold, the precision config) and every endgame's -- each Set on the solver, which
    //    gives the tracker and the selected endgame theirs.
    //
    //    The precision config is put onto the solver's own setting by setting, only those the
    //    section gives (classic::PutGivenSettings).  For adaptive precision a bound the section
    //    does not state stays as the solver has it, auto unless it was given a number, and an
    //    auto bound is worked out from the homotopy when the solve starts (ADR-0116).  A
    //    fixed-multiple solve takes the section's `precision` (Bertini 1's, in bits); a
    //    double-precision solve has no precision to choose, and the setting is one it does not
    //    use, as in Bertini 1.
    using ZDConfs = typename Config::UsedConfigs;
    auto zd = ConfigParser<ZDConfs>::Parse(config_str);
    auto precision = this->template Get<PrecisionConfig>();
    if constexpr (tracking::TrackerTraits<TrackerType>::IsAdaptivePrec
                  || !std::is_same<BaseComplexT, complex_dbl>::value)
        ::bertini::classic::PutGivenSettings(precision, std::get<PrecisionConfig>(zd), given);
    std::get<PrecisionConfig>(zd) = precision;
    InjectParsedTuple(*this, zd);

    // 2. The tracking tolerance the solver starts each path with; it drives it per phase.
    auto tracker_config = this->template Get<tracking::TrackerConfig>();
    tracker_config.tracking_tolerance = this->template Get<Tolerances>().newton_before_endgame;
    this->template Set<tracking::TrackerConfig>(tracker_config);

    // 3. Midpath config
    SetMidpath(ConfigParser<MidPathConfig>::Parse(config_str));
}

} // ns algorithm
} // ns bertini
