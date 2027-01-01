//This file is part of Bertini 2.
//
//config_encoding.hpp is free software: you can redistribute it and/or modify
//it under the terms of the GNU General Public License as published by
//the Free Software Foundation, either version 3 of the License, or
//(at your option) any later version.
//
//config_encoding.hpp is distributed in the hope that it will be useful,
//but WITHOUT ANY WARRANTY; without even the implied warranty of
//MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
//GNU General Public License for more details.
//
//You should have received a copy of the GNU General Public License
//along with config_encoding.hpp.  If not, see <http://www.gnu.org/licenses/>.
//
// Copyright(C) Bertini2 Development Team
//
// See <http://www.gnu.org/licenses/> for a copy of the license,
// as well as COPYING.  Bertini2 is provided with permitted
// additional terms in the b2/licenses/ directory.

/**
\file config_encoding.hpp

\brief Canonical exact encoding + persistent digests for configuration structs
(ADR-0043; the structured-output-directory arc, rung 1).

A solver's settings are half of a computation's ask identity: records reference the
configuration a path was tracked under by digest, so equal settings must digest equally
FOREVER -- across runs, compilers, machines, and versions.  Hence the same rules as the
System encoding (ADR-0042):

- versioned header (`b2cfgenc/5`) baked into every digest -- a spec change is a new
  keyspace, never silent drift.  A spec change is not only an encoder's output: WHICH
  configs a solver folds into its settings text is equally part of the identity, and
  changing that set bumps the version too (b2cfgenc/4 added MidpathConfig, which governs
  path-crossing detection and had been left out).  The version registry hashes the
  encoders, so it does not see a composition change; the solver's own test does
  (`the_settings_text_lists_every_config_the_solve_reads`);
- exact values only: doubles encode as their IEEE-754 bit pattern (`d64:<16 hex>`),
  NEVER decimal round-trips; rationals via exact `.str()`; enums via fixed string
  tables (never numeric values or typeid); strings as netstrings;
- one encoder per struct, listing fields by name in declaration order.  Adding a field
  to a config struct REQUIRES extending its encoder (and bumping `b2cfgenc` if the
  change is identity-affecting) -- the golden fixture in config_digest_test.cpp fails
  loudly otherwise, and the append-only version registry
  (config_encoding_versions.txt, one keyspace hash per version ever used) fails if the
  encoding changes without the bump.

Deliberately excluded from encoding: `algorithm::RandomConfig` (the seed is its own slot
in the ask identity, beside the config digest -- never inside it) and the transient
`ZeroDimConfig::num_threads` / `ZeroDimConfig::recall` (thread count and recall-vs-retrack
change only whether/how the work runs, not what is computed), and the two wall-clock budgets,
`TrackerConfig::max_path_wall_clock_duration` and `ZeroDimConfig::max_solve_wall_clock_duration`
(how long to wait for an answer is not what the answer is).
*/

#pragma once

#include <string>

#include "bertini2/detail/sha256.hpp"
#include "bertini2/trackers/config.hpp"
#include "bertini2/endgames/config.hpp"
#include "bertini2/nag_algorithms/common/config.hpp"

namespace bertini {
namespace records {

/// \brief The version tag baked into every config digest; bump on any encoding change.
constexpr char ConfigEncodingVersion[] = "b2cfgenc/5";

/// \brief The fixed canonical name of a predictor choice (never its numeric value).
std::string CanonicalName(tracking::Predictor p);
/// \brief The fixed canonical name of an algorithm (track-type) choice.
std::string CanonicalName(algorithm::classic::AlgoChoice a);
/// \brief The fixed canonical name of an endgame.
std::string CanonicalName(algorithm::Endgame e);

/// \brief Canonical encoding of stepping settings.
std::string CanonicalEncoding(tracking::SteppingConfig const& c);
/// \brief Canonical encoding of Newton-corrector settings.
std::string CanonicalEncoding(tracking::NewtonConfig const& c);
/// \brief Canonical encoding of fixed-precision settings.
std::string CanonicalEncoding(tracking::FixedPrecisionConfig const& c);
/// \brief Canonical encoding of adaptive-multiple-precision settings.
std::string CanonicalEncoding(tracking::AdaptiveMultiplePrecisionConfig const& c);
/// \brief Canonical encoding of a predictor choice (as a one-field pseudo-config).
std::string CanonicalEncoding(tracking::Predictor p);

/// \brief Canonical encoding of the tracker's own settings (predictor and its two thresholds).
/// \param c The config to encode.
/// \return The canonical text.
std::string CanonicalEncoding(tracking::TrackerConfig const& c);

/**
\brief Canonical encoding of the size at which a path is abandoned as divergent.

Of TrackerConfig, a solve's settings text carries the predictor and this.  Its third field, the
tracking tolerance, is working state during a solve (set from the solver's own tolerances for each
stage), so it would make a solver's identity depend on whether it had already run.

\param threshold TrackerConfig::path_truncation_threshold.
\return The canonical text.
*/
std::string CanonicalPathTruncation(NumErrorT threshold);

/// \brief Canonical encoding of endgame security (divergence-bailout) settings.
std::string CanonicalEncoding(endgame::SecurityConfig const& c);
/// \brief Canonical encoding of common endgame settings.
std::string CanonicalEncoding(endgame::EndgameConfig const& c);
/// \brief Canonical encoding of power-series-endgame settings.
std::string CanonicalEncoding(endgame::PowerSeriesConfig const& c);
/// \brief Canonical encoding of Cauchy-endgame settings.
std::string CanonicalEncoding(endgame::CauchyConfig const& c);
/// \brief Canonical encoding of track-back endgame settings.
std::string CanonicalEncoding(endgame::TrackBackConfig const& c);

/// \brief Canonical encoding of Newton/path tolerances.
std::string CanonicalEncoding(algorithm::TolerancesConfig const& c);
/// \brief Canonical encoding of midpath (path-crossing check) settings.
std::string CanonicalEncoding(algorithm::MidpathConfig const& c);
/// \brief Canonical encoding of crossed-path auto-retrack settings.
std::string CanonicalEncoding(algorithm::AutoRetrackConfig const& c);
/// \brief Canonical encoding of solution-sharpening settings.
std::string CanonicalEncoding(algorithm::SharpeningConfig const& c);
/// \brief Canonical encoding of regeneration settings.
std::string CanonicalEncoding(algorithm::RegenerationConfig const& c);
/// \brief Canonical encoding of post-processing (classification) settings.
std::string CanonicalEncoding(algorithm::PostProcessingConfig const& c);
/// \brief Canonical encoding of top-level zero-dim solve settings.  Excludes
/// num_threads and recall (transient: they must not change identity).
std::string CanonicalEncoding(algorithm::ZeroDimConfig const& c);
/// \brief Canonical encoding of the algorithm (track-type) selection.
std::string CanonicalEncoding(algorithm::MetaConfig const& c);

/**
\brief Canonical encoding of what replaces the tracker's settings at the endgame boundary.

Its first line names the config and says, for each member, whether it is given: `stepping` and
`newton` read `given` or `as_before`, and `predictor` reads the predictor's name or `as_before`.
A stepping config that is given follows on a line of its own as `(cfg SteppingDuringEndgame ...)`,
and a Newton config as `(cfg NewtonDuringEndgame ...)`, with the fields of `Stepping` and `Newton`.

\param c The config to encode.
\return The canonical text: one line, or up to three with a newline between them and none at the end.
*/
std::string CanonicalEncoding(algorithm::SettingsDuringEndgame const& c);

/**
\brief The canonical text of a solve's settings for some of its paths: the digest preimage of the
`settings_per_path` slot of an ask.

The version line; then, for each entry that names a path, a line `(paths i j ...)` with its
indices in increasing order, and one line for each config it gives, in the order of
SettingsForSomePaths.  Of a tracker config it carries what a solver's settings text carries, the
predictor and the truncation threshold.  The choice of endgame is `(cfg EndgameChoice choice=...)`.

Entries are encoded in the order given, so two lists that mean the same and are ordered
differently are two asks.

\param settings_per_path The settings, as given to a solve.
\return The versioned canonical text, with a newline after every line.
*/
std::string CanonicalSettingsPerPathText(algorithm::SettingsPerPath const& settings_per_path);

/**
\brief Render a solve's canonical per-path settings text as pretty JSON, for archiving in a
structured records directory.

\param canonical_text What CanonicalSettingsPerPathText gave.
\param digest_hex The SHA-256 of that text, recorded alongside.
\return A JSON document: {"schema", "digest", "settings_per_path": [{"paths": [...], "configs": {Name: {k: v}}}]}.
*/
std::string SettingsPerPathTextAsJson(std::string const& canonical_text, std::string const& digest_hex);

/**
\brief The persistent digest of one configuration: SHA-256 over its versioned canonical
encoding.

\tparam ConfigT Any type with a CanonicalEncoding overload above.
\param config The configuration to digest.
\return The 256-bit digest (stable cross-session; the config half of an ask identity).
*/
template <typename ConfigT>
detail::Digest256 ConfigDigest(ConfigT const& config)
{
    return detail::Sha256(std::string(ConfigEncodingVersion) + "\n" + CanonicalEncoding(config));
}

/**
\brief One digest for a solver's FULL settings: the versioned concatenation of several
configs' canonical encodings, in the order given.

Order matters and is part of the contract: a given solver kind should always compose
its settings digest in one fixed order (document it at the call site).

\tparam ConfigTs Types each having a CanonicalEncoding overload.
\param configs The configurations, in the solver's fixed order.
\return The 256-bit digest of the combined settings.
*/
template <typename... ConfigTs>
detail::Digest256 SettingsDigest(ConfigTs const&... configs)
{
    std::string combined(ConfigEncodingVersion);
    ((combined += "\n" + CanonicalEncoding(configs)), ...);
    return detail::Sha256(combined);
}

/**
\brief Render one or more canonical config encodings as pretty JSON, for archiving in a
structured records directory.

The DIGEST contract stays on the canonical text (`b2cfgenc/<n>`); this JSON view is
derived from it mechanically -- exact values preserved as strings -- because JSON is the
format humans and tools in the directory already speak.

\param canonical_text Newline-separated canonical encodings, first line the version tag.
\param digest_hex The settings digest these encodings produce (recorded alongside).
\return A pretty-printed JSON document: {"schema", "digest", "configs": {Name: {k: v}}}.
*/
std::string ConfigTextAsJson(std::string const& canonical_text, std::string const& digest_hex);

} // namespace records
} // namespace bertini
