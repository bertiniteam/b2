//This file is part of Bertini 2.
//
//include/bertini2/endgames/config.hpp is free software: you can redistribute it and/or modify
//it under the terms of the GNU General Public License as published by
//the Free Software Foundation, either version 3 of the License, or
//(at your option) any later version.
//
//include/bertini2/endgames/config.hpp is distributed in the hope that it will be useful,
//but WITHOUT ANY WARRANTY; without even the implied warranty of
//MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
//GNU General Public License for more details.
//
//You should have received a copy of the GNU General Public License
//along with include/bertini2/endgames/config.hpp.  If not, see <http://www.gnu.org/licenses/>.
//
// Copyright(C) Bertini2 Development Team
//
// See <http://www.gnu.org/licenses/> for a copy of the license,
// as well as COPYING.  Bertini2 is provided with permitted
// additional terms in the b2/licenses/ directory.

/**
\file include/bertini2/endgames/config.hpp

\brief Configs and settings for endgames.
*/

#pragma once

#include "bertini2/detail/typelist.hpp"
#include "bertini2/common/config.hpp"
#include "bertini2/mpfr_extensions.hpp"


namespace bertini{ namespace endgame{


        // // some forward declarations
// base
    template<class FlavorT, class PrecT>
    class EndgameBase;

// flavors
    template<typename PrecT>
    class PowerSeriesEndgame;

    template<typename PrecT>
    class CauchyEndgame;

    template<typename PrecT>
    class NoEndgame;

// precision types
    template<typename TrackerT>
    class FixedPrecEndgame;

    class AMPEndgame;

    // end forward declarations



    /**
    Base empty class
    */
    template <typename TrackerT>
    struct EGPrecSelector;

    // specialize this in the specific files it goes in, please





    /**
    \brief Facilitates lookup of required endgame type based on tracker type

    Your current choices are PSEG, Cauchy, or NoEndgame (the endgame that is off).

    To get the Power Series Endgame for Adaptive Precision Tracker, use the following example code:
    \code
    using EGT = EndgameSelector<AMPTracker>::PSEG
    \endcode

    \tparam TrackerT The type of tracker you want to use.
    */
    template<typename TrackerT>
    struct EndgameSelector
    {
        using EGPrecT = typename EGPrecSelector<TrackerT>::type;  ///< The precision policy type for the tracker.

        using PSEG = endgame::PowerSeriesEndgame<EGPrecT>;   ///< The power-series endgame for this tracker.
        using Cauchy = endgame::CauchyEndgame<EGPrecT>;      ///< The Cauchy endgame for this tracker.
        using NoEndgame = endgame::NoEndgame<EGPrecT>;       ///< The endgame that is off, for this tracker.
    };

    /// \brief Security (divergence-bailout) configuration for an endgame.
    struct SecurityConfig
    {
        int level = 0; ///< Security level; >0 disables the max-norm divergence check.
        NumErrorT max_norm = NumErrorT(1e4); ///< A path diverges if its norm exceeds this during the endgame.
    };


    /// \brief Configuration common to all endgames (sampling and final-approximation tolerances).
    struct EndgameConfig
    {
        using T = NumErrorT;  ///< The numeric (error) type.
        T sample_point_refinement_factor = 1e-2; ///< Extra tolerance for refining sample points before computing the final approximation.
        unsigned num_sample_points = 3; ///< Number of sample points used per approximation.
        T min_track_time = T(1e-100); ///< Smallest time the endgame will track to (the neighborhood radius).

        mpq_rational sample_factor{1, 2}; ///< Geometric factor between successive sample times (exact rational).

        unsigned max_num_refinements = 4; ///< Maximum Newton refinements when sharpening endgame sample points.  A tracked sample is already on the path to tracking tolerance (~1e-6), and Newton doubles the correct digits per iteration, so 4 covers any realistic refinement target (6 -> 12 -> 24 -> 48 -> 96 digits); more is never legitimately needed.  (The old default of 15 was a remnant of poorly scaled random coefficient draws, since fixed by seed-rooted derivation.)

        T final_tolerance = 1e-11;///< The accuracy asked of the endpoint, as a number of correct digits in the user's coordinates: the last two approximations, dehomogenized, differ by at most this times max(1, size of the endpoint).

        // When the adaptive-numeric-type (double-first) endgame crosses a sample set from double up into
        // mpfr, the retained samples are widened (zero-padded) -- they were already tracked/refined to
        // final_tolerance, so by default we do NOT spend a Newton refine to sharpen them.  Set true to
        // refine every retained sample to the new (higher) precision immediately after a precision
        // increase.  No effect on fixed-precision endgames.
        bool refine_when_increasing_precision = false; ///< When true, re-refine retained samples after the endgame migrates to higher precision (default false).

        // The operating-zone test, shared by every flavor since b2#402: successive c/k estimates
        // settling is what says the cycle-number estimate has settled, and so that the Puiseux
        // asymptotics dominate.  These lived in CauchyConfig while the test did, for historical
        // rather than mathematical reasons -- the estimate reads only the geometric approach
        // samples, which every endgame maintains.
        T min_for_c_over_k_stabilization = T(3)/T(4); ///< How closely successive c/k estimates must agree to count as settled, as a ratio of the smaller to the larger.
        unsigned int num_needed_for_stabilization = 3; ///< How many consecutive c/k estimates must agree before the path is called to be in the endgame operating zone.
        T cycle_cutoff_time = T(1)/T(100000000); ///< Distance from the target time below which the operating-zone test is no longer consulted.  The way out for a path whose c/k estimates never settle, such as one that does not move.
    };


    /// \brief Power-series-endgame configuration.
    struct PowerSeriesConfig
    {
        using T = NumErrorT;  ///< The numeric (error) type.

        unsigned max_cycle_number = 20; ///< Largest cycle number to consider.  A firm limit: a path that needs a larger one ends as CycleNumTooHigh.  Bertini 1 uses 6 (ADR-0085).
        unsigned cycle_number_amplification = 5; ///< Multiplier bounding the search for the cycle number.
        unsigned routine_max_cycle_number = 6; ///< Largest cycle number tried in every round.  Larger ones, up to max_cycle_number, are tried only when this one fits best, and once before accepting the endpoint.
        T cycle_number_fit_factor = 100; ///< How many times better another cycle number must fit the samples to overrule the one in use when the endpoint is about to be accepted.  The right number typically fits hundreds of times better than any other, or more; the factor keeps roundoff from deciding.
        unsigned max_rounds_past_max_cycle_number = 3; ///< How many times a path may converge while a cycle number past max_cycle_number fits better, before it ends as CycleNumTooHigh.
    };


    /// \brief Cauchy-endgame configuration.
    struct CauchyConfig
    {
        using T = NumErrorT;  ///< The numeric (error) type.

        T ratio_cutoff_time = T(1)/T(100000000000000); ///< Time below which the c/k ratio test stops.
        // min_for_c_over_k_stabilization and num_needed_for_stabilization moved to
        // EndgameConfig when the operating-zone test became shared (b2#402).
        T max_cauchy_ratio = T(1)/T(2); ///< Maximum accepted Cauchy ratio.
        unsigned int fail_safe_maximum_cycle_number = 250; ///< Max number of loops before giving up.

        // Number of consecutive circle-tracked Cauchy approximations that must report the SAME cycle
        // number before a converged approximation is trusted.  Guards against an UNRELIABLE cycle
        // number: when the working precision is too low to close the loop accurately (the circle of
        // radius |t| has enough path variation that tracking error breaks closure -- NOT monodromy:
        // at high precision a nonsingular endpoint closes at cycle 1 for every radius), the
        // loop-closing count thrashes (e.g. 41, 14, 36).  Requiring N consecutive identical cycle
        // numbers refuses to accept convergence until the estimate has genuinely settled.
        // See z_notes/20260629_endgame_stepsize_reset_rootcause.
        unsigned int num_consecutive_same_cycle_number = 2; ///< Consecutive identical cycle-number estimates required before trusting convergence (guards against an unreliable cycle number at too-low precision).

    };


    /// \brief Track-back endgame configuration.
    struct TrackBackConfig
    {
        unsigned min_cycle = 4; ///< Minimum cycle number for track-back.
        bool junk_removal_test = 1; ///< Whether to run the junk-removal test.
        unsigned max_depth_LDT = 3; ///< Maximum depth of the local dimension test.
    };


    // an empty base class
    template <typename T>
    struct AlgoTraits;

    /**
    specialization for PowerSeries, which uses CRTP
    */
    template<typename PrecT>
    struct AlgoTraits< PowerSeriesEndgame<PrecT>>
    {
        static constexpr char const* kRecordName = "powerseries";  ///< Stable endgame name for records (b2rec ask identity; never typeid).

        /// The config types this endgame reads.
        using NeededConfigs = detail::TypeList<
            PowerSeriesConfig,
            EndgameConfig,
            SecurityConfig
            >;

        using EmitterType = PowerSeriesEndgame<PrecT>;  ///< The event-emitter type for this endgame.
    };


    /**
    specialization for Cauchy, which uses CRTP
    */
    template<typename PrecT>
    struct AlgoTraits< CauchyEndgame<PrecT>>
    {
        static constexpr char const* kRecordName = "cauchy";  ///< Stable endgame name for records (b2rec ask identity; never typeid).

        /// The config types this endgame reads.
        using NeededConfigs = detail::TypeList<
            CauchyConfig,
            EndgameConfig,
            SecurityConfig>;
    };


    /**
    specialization for the endgame that is off, which uses CRTP
    */
    template<typename PrecT>
    struct AlgoTraits< NoEndgame<PrecT>>
    {
        static constexpr char const* kRecordName = "none";  ///< Stable endgame name for records (b2rec ask identity; never typeid).

        /// The config types this endgame reads: the final tolerance and the number of Newton steps
        /// from the first, the security level and max_norm from the second.
        using NeededConfigs = detail::TypeList<
            EndgameConfig,
            SecurityConfig>;
    };




} } // namespaces
