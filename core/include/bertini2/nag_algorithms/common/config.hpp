//This file is part of Bertini 2.
//
//nag_algorithms/config.hpp is free software: you can redistribute it and/or modify
//it under the terms of the GNU General Public License as published by
//the Free Software Foundation, either version 3 of the License, or
//(at your option) any later version.
//
//nag_algorithms/config.hpp is distributed in the hope that it will be useful,
//but WITHOUT ANY WARRANTY; without even the implied warranty of
//MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
//GNU General Public License for more details.
//
//You should have received a copy of the GNU General Public License
//along with nag_algorithms/config.hpp.  If not, see <http://www.gnu.org/licenses/>.
//
// Copyright(C) Bertini2 Development Team
//
// See <http://www.gnu.org/licenses/> for a copy of the license,
// as well as COPYING.  Bertini2 is provided with permitted
// additional terms in the b2/licenses/ directory.

#pragma once

#include "bertini2/system/start_systems.hpp"
#include "bertini2/trackers/config.hpp"
#include "bertini2/endgames/config.hpp"

#include <cstddef>
#include <optional>
#include <type_traits>
#include <vector>

namespace bertini{
    namespace algorithm{

template<typename T>
using SolnCont = std::vector<T>;

/**
\brief Which endgame finishes each path, from the endgame boundary to the target time.

A setting (ZeroDimConfig::endgame), not a type: one solver runs whichever is selected.  Bertini 1
calls it EndgameNum, 1 for power series and 2 for Cauchy; 0, the endgame off, is b2's own.
*/
enum class Endgame
{
    PowerSeries,   ///< The power-series endgame, Bertini 1's default (ADR-0058).
    Cauchy,        ///< The Cauchy endgame.
    None           ///< No endgame: track to the target time and sharpen there with Newton's method (endgame::NoEndgame, ADR-0123).  Justified only when you know that every endpoint is nonsingular, which nothing checks.
};

namespace classic{

enum class AlgoChoice
{
    EvalFunctions = -4,
    EvalFunctionJacobian = -3,
    NewtonIteration = -2,
    NewtonIterationCondNum = -1,
    ZeroDim = 0,
    NID = 1,
    SampleComponent = 2,
    MembershipTest = 3,
    ExtractWitnessSet = 4,
    WitnessSetProjection = 5,
    IsosingularStab = 6
};

} // namespace classic



/// \brief Newton and path-tracking tolerances.
struct TolerancesConfig
{
    using T = NumErrorT;  ///< The numeric (error) type.

    T newton_before_endgame = T(1)/T(100000); ///< Newton tolerance before the endgame (E.4.1).
    T newton_during_endgame = T(1)/T(1000000); ///< Newton tolerance during the endgame (E.4.2).

};


/// \brief Configuration for the midpath (path-crossing) check.
struct MidpathConfig
{
    using T = NumErrorT;  ///< The numeric (error) type.

    T same_point_tolerance = T(1)/T(100000);  ///< Two boundary points are "the same" if within this tolerance.
};



/// \brief Configuration for auto-retracking paths flagged as crossed.
struct AutoRetrackConfig
{
    using T = NumErrorT;  ///< The numeric (error) type.

    T midpath_decrease_tolerance_factor = T(1)/T(2);  ///< Factor by which tracking tolerances are tightened when re-tracking a crossed path.
};



/// \brief Configuration for sharpening computed solutions.
struct SharpeningConfig
{
    using T = NumErrorT;  ///< The numeric (error) type.

    unsigned sharpendigits = 0; ///< how many digits should be correct after sharpening.  0 = do not sharpen, which is Bertini 1's default.  Initialized, so that a default-constructed config has a default worth documenting: reading an uninitialized member is undefined, and a configuration reference cannot print what the library never decided (b2#406).

    // std::function<Vec<T>> sharpen_method_; ///< function taking a vector, and sharpening it.

    T function_residual_tolerance = Eigen::NumTraits<T>::dummy_precision(); ///< A polynomial (or any function, really) evaluated at a point is considered to be 0 if the magnitude is smaller than this value.  See also RatioTolerance.  **Note that this value depends on the current default precision when this scruct is constructed.**

    T ratio_tolerance = T(99)/T(100); ///<  A computed value is considered to be zero if the ratio of two different approximations is smaller than this value.  See also FunctionTolerance
};



/// \brief Configuration for the regeneration cascade.
struct RegenerationConfig
{
    using T = NumErrorT;  ///< The numeric (error) type.

    bool remove_infinite_endpoints = true; ///<  Bool indicating whether endpoints during the regeneration start point buildup step which are infinite should be discarded.  If you are not interested in infinite solutions, ensure this is true.  RegenRemoveInf

    bool higher_dimension_check = true; ///< RegenHigherDimTest
    unsigned start_level = 0;  ///< The regeneration level to start from.
    // These are the SLICE-moving tracking tolerances (Bertini 1's SliceTol* family) -- the tolerances
    // for moving the linear slices during regeneration, kept separate from the main tracking
    // tolerances in TolerancesConfig.  The slice_ prefix makes every config field name unique across
    // structs, which is what lets a field be set on an owner without naming its struct
    // (owner.update(field=...) routes by field).
    // Defaulted to the same values as the main tracking tolerances they shadow (TolerancesConfig),
    // which is where Bertini 1 takes its SliceTol* defaults from.  They were uninitialized, so a
    // default-constructed config read indeterminate memory and had no default to document (b2#406).
    // Regeneration is scaffolding today, so nothing computes differently for this.
    T slice_newton_before_endgame = T(1)/T(100000); ///< Slice-moving tracking tolerance before the endgame.  SliceTolBeforeEG
    T slice_newton_during_endgame = T(1)/T(1000000); ///< Slice-moving tracking tolerance during the endgame.  SliceTolDuringEG
    T slice_final_tolerance = T(1)/T(100000000000); ///< Final tolerance to track the slice move to, using the endgame.  SliceFinalTol
};



/// \brief Configuration for post-processing solutions (reality/finiteness/singularity classification).
struct PostProcessingConfig{
    using T = NumErrorT;  ///< The numeric (error) type.

    T real_threshold = T(1)/T(100000000); ///< Bertini 1's `ImagThreshold`.  Threshold on the imaginary parts of a (dehomogenized) solution, relative to its size: a point is real if the infinity norm of the imaginary parts is at most this times max(1, the infinity norm of the point), the measure the endpoint's accuracy is judged in (ADR-0084, ADR-0107).  Otherwise the point is considered complex.  Bertini 1's threshold is absolute; at size up to 1 the two agree.  Currently, this is the implemented available way in Bertini2 for determining this, but there are other methods.  Smale's alpha theory provides ways to prove that a point is real.  If this is something you need, please consider adding the method to the library, for all to use!  Or, if this is technically beyond your C++ capabilities, add as an issue on the github page, and indicate it as a feature request.  B1 default 1e-8.

    T endpoint_finite_threshold = T(100000);  ///< Bertini 1's `EndpointFiniteThreshold`.  An endpoint is considered to be at infinity if the infinity norm of its *dehomogenized* coordinates is larger than this value.  This uses the same dehomogenize-then-infinity-norm computation the endgame uses for its `Security::max_norm` divergence check (a separate, smaller threshold for bailing out *during* the endgame).  There is also `path_truncation_threshold` on the tracker, which tells it to abandon a path if exceeded.  B1 default 1e5.

    T same_point_tolerance_multiplier {T(10)}; ///< Bertini 1's `EndpointSameThreshold`.  A multiplier (>= 1) on `final_tolerance`: two endpoints are considered the same point if the infinity norm of the difference of their *dehomogenized* coordinates is below `final_tolerance * same_point_tolerance_multiplier`.  Keeping it a multiplier (rather than an absolute tolerance) means the same-point test always stays a fixed factor looser than the accuracy you tracked to, even if `final_tolerance` is changed.  B1 default 10.

    T condition_number_threshold {T(100000000)}; ///< Bertini 1's `CondNumThreshold`.  An endpoint is considered singular if it is the endpoint of multiple paths (multiplicity > 1), or if the approximation of the condition number (in the spectral norm, as estimated by the tracker) is larger than this value.  B1 default 1e8.
};

/**
\brief The default ambient precision for a ZeroDimConfig, by complex type.

Double-precision solves work at double; multiprecision solves work at the current default precision
-- which is the precision the MultiplePrecisionTracker is built at, so that in a fixed-multiple solve
the start points, the tracker, and the working ("thread") precision are all one and the same value.
(Defaulting to DoublePrecision() here left fixed-multiple solves with the tracker at DefaultPrecision()
but the ambient/thread precision at double -- a mismatch the tracker rejects at start.)
*/
template<typename ComplexT>
inline unsigned DefaultInitialPrecision()
{
    if constexpr (std::is_same<ComplexT, complex_dbl>::value)
        return DoublePrecision();
    else
        return DefaultPrecision();
}

/**
\brief Which recorded outcomes count as already answered when an identical ask is solved again.

The question recall answers is: a path for this same ask is on record -- may its record be used
in place of tracking it?  A path record is reusable when the run that would reuse it asks no more
of that path than the run that produced it.  A completed path (success, divergence, a failure under
settings that are part of the ask) always qualifies.  An abandonment -- a path somebody stopped, or
a wall-clock limit cut off -- was ended for a reason deliberately kept out of the ask, so whether to
reuse it is the user's call, and this is where they make it.  Transient, like num_threads: it says
how to use the records, not what was computed, so it is not part of the configuration's identity.
*/
enum class RecallPolicy
{
    Nothing,          ///< Track every path fresh, even when recorded (observers, benchmarking, re-verification).  The fresh run is still recorded.
    Completed,        ///< The default.  Reuse completed paths; re-track abandoned ones -- except one cut off by a wall-clock limit no smaller than the current per-path limit, which is reused since the run asks no more of it.  An interrupted path is always re-tracked.
    Everything,       ///< Reuse every recorded outcome as recorded, abandonments included; nothing is re-tracked.
};

/**
\brief How a recording algorithm uses the records it finds: not what to compute, but what
already-recorded work counts as done.

Its own struct, rather than a field of one algorithm's config, because the question is the same
for every algorithm that records paths.  Transient, like a thread count: nothing here is part of
any configuration's identity or digest.
*/
struct RecordsConfig
{
    RecallPolicy recall = RecallPolicy::Completed;  ///< Which recorded outcomes of an identical ask are reused in place of tracking (see RecallPolicy).  No effect when nothing is recorded.
};

// Not templated on the complex type: the three times are stored as exact, precision-free
// mpq_rational (real) and converted to the tracking complex type at the current working precision at
// use -- the same pattern SteppingConfig uses for its step sizes.  This keeps the config precision-
// agnostic (one struct, not a DoublePrec/Multiprec pair), and is in fact more correct under adaptive
// precision: a value like the endgame boundary 1/10 is materialized at full working precision rather
// than frozen at whatever precision the config happened to be constructed at.
//
// The times are real because a zero-dim solve tracks along the real t-axis (1 -> 0).  Complex
// homotopy times remain available at the endgame level (set directly), just not through this config.
/// \brief Top-level configuration for a zero-dimensional solve (times, precision, threading).
struct ZeroDimConfig
{
    // Per-complex-type default; the ZeroDim algorithm overwrites this in DefaultSettingsSetup with
    // DefaultInitialPrecision<BaseComplexT>() (it knows its tracking type, this struct does not).
    unsigned initial_precision = DefaultPrecision();  ///< Initial ambient (working) precision for the solve.
    unsigned max_num_crossed_path_resolve_attempts = 2; ///< The maximum number of times to attempt to re-solve crossed paths at the endgame boundary.

    /// Number of worker threads tracking paths, in a standalone solve and on each MPI rank.
    /// 0 (the default) = not set: the BERTINI_NUM_THREADS environment variable if it is set, else
    /// every CPU this process may run on (as OpenMP's default).  Any other value is this solve's
    /// own choice and wins over the variable; 1 = serial (no thread pool).  ADR-0100, #532.
    /// See parallel::EffectiveThreadCount.
    unsigned num_threads = 0;

    /// Wall-clock budget for the whole solve, in seconds; 0 (the default) means none.  Counted from
    /// the start of Solve().  Once it runs out, no further path is started (those stay NeverStarted)
    /// and any path in flight is abandoned between steps -- and the solve reads exactly as if it had
    /// been interrupted: WasStoppedEarly(), abandoned paths ExternallyTerminated, always re-tracked on
    /// recall.  The budget of each path (tracking::TrackerConfig::max_path_wall_clock_duration) is the
    /// finer tool: it guarantees progress path by path.  This one is for a caller who thinks in terms
    /// of the whole call.  Not part of the configuration's identity: a budget says how long to wait
    /// for an answer and not what the answer is.  Not applied to the MPI solve.
    double max_solve_wall_clock_duration = 0;

    Endgame endgame = Endgame::PowerSeries;  ///< Which endgame finishes each path, from the endgame boundary on.  Power series is Bertini 1's default (ADR-0058).

    mpq_rational start_time{1};          ///< Homotopy start time (t=1).
    mpq_rational endgame_boundary{1, 10}; ///< Time at which tracking hands off to the endgame (t=1/10).
    mpq_rational target_time{0};         ///< Homotopy target time (t=0).

    std::string path_variable_name = "ZERO_DIM_PATH_VARIABLE";  ///< Name given to the homotopy's path variable.
};

/**
\brief The tracker's settings from the endgame boundary on, in a zero-dimensional solve.

A solver's stepping, Newton and tracker settings are for the whole path.  A member given here
replaces the same setting when a path reaches the endgame boundary, for the rest of that path; a
member left empty means "as before the endgame".  Each is a whole config: one given here does not
inherit the fields of the one it replaces.

A config of the solver, set and read like any other, and part of its identity.
*/
struct SettingsDuringEndgame
{
    std::optional<tracking::SteppingConfig> stepping;  ///< The stepping settings during the endgame; empty means the path's own.
    std::optional<tracking::NewtonConfig> newton;      ///< The Newton corrector's settings during the endgame; empty means the path's own.
    std::optional<tracking::Predictor> predictor;      ///< The predictor during the endgame; empty means the one the path reached the boundary with.
};

/**
\brief Settings that some paths of one solve run with, in place of the solver's.

A member given replaces the solver's config of the same type for the paths named, whole; a member
left empty means "the solver's".  What a solve does to its paths together (the midpath check, the
grouping of endpoints into solutions) reads the solver's settings.

Of `tracker`, a path reads the predictor, the truncation threshold and the wall-clock budget; the
tracking tolerance is working state, which a solve sets from the path's `tolerances` at each stage.
*/
struct SettingsForSomePaths
{
    std::vector<std::size_t> paths;                          ///< The indices of the paths these settings are for.
    std::optional<tracking::SteppingConfig> stepping;         ///< The stepping settings.
    std::optional<tracking::NewtonConfig> newton;             ///< The Newton corrector's settings.
    std::optional<tracking::TrackerConfig> tracker;           ///< The tracker's own settings.
    std::optional<TolerancesConfig> tolerances;               ///< The tracking tolerances before and during the endgame.
    std::optional<SettingsDuringEndgame> during_endgame;      ///< What replaces the tracker's settings at the endgame boundary.
    std::optional<Endgame> endgame;                           ///< Which endgame finishes these paths.
    std::optional<endgame::EndgameConfig> endgame_config;     ///< The settings every endgame reads.
    std::optional<endgame::SecurityConfig> security;          ///< The endgames' divergence bailout.
    std::optional<endgame::PowerSeriesConfig> power_series;   ///< The power-series endgame's settings.
    std::optional<endgame::CauchyConfig> cauchy;              ///< The Cauchy endgame's settings.
};

/**
\brief The settings of a solve that are not the same for every path: an argument of a solve.

Each entry names paths and gives them settings.  No two entries may give one path the same member.
*/
using SettingsPerPath = std::vector<SettingsForSomePaths>;

/// \brief Top-level meta configuration: which algorithm to run.
struct MetaConfig
{
    classic::AlgoChoice tracktype = classic::AlgoChoice::ZeroDim;  ///< Which algorithm (track type) to run.
};

/**
The RNG seed a classic Bertini input file asks for, via `randomseed: N;`.  As in Bertini 1,
random_seed == 0 (the default) means "draw from entropy": the command-line program then draws
one and reports it, so the run can be reproduced.  The library API differs: to
SetGlobalSeed and bertini.set_random_seed, 0 is an ordinary seed.  Must be applied
before system construction (gamma, patch, TD-constants).
*/
struct RandomConfig
{
    unsigned long random_seed = 0;  ///< The classic input's seed; 0 means draw one from entropy and report it.
};


// a forward declare
template <typename T>
    struct AlgoTraits;


} } // namespaces
