//This file is part of Bertini 2.
//
//bertini2/nag_algorithms/zero_dim_solve.hpp is free software: you can redistribute it and/or modify
//it under the terms of the GNU General Public License as published by
//the Free Software Foundation, either version 3 of the License, or
//(at your option) any later version.
//
//bertini2/nag_algorithms/zero_dim_solve.hpp is distributed in the hope that it will be useful,
//but WITHOUT ANY WARRANTY; without even the implied warranty of
//MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
//GNU General Public License for more details.
//
//You should have received a copy of the GNU General Public License
//along with bertini2/nag_algorithms/zero_dim_solve.hpp.  If not, see <http://www.gnu.org/licenses/>.
//
// Copyright(C) Bertini2 Development Team
//
// See <http://www.gnu.org/licenses/> for a copy of the license,
// as well as COPYING.  Bertini2 is provided with permitted
// additional terms in the b2/licenses/ directory.

/**
\file bertini2/nag_algorithms/zero_dim_solve.hpp

\brief Provides the algorithm for computing all zero-dimensional solutions for an algberaic system.
*/

#pragma once

#include "bertini2/num_traits.hpp"
#include "bertini2/common/error.hpp"
#include "bertini2/eigen_extensions.hpp"   // bertini::IsDistinct (issues #302, #304)
#include "bertini2/linalg/singular_values.hpp"

#include "bertini2/detail/visitable.hpp"
#include "bertini2/tracking.hpp"
#include "bertini2/endgames.hpp"
#include "bertini2/nag_algorithms/midpath_check.hpp"
#include "bertini2/nag_algorithms/zero_dim_metadata.hpp"
#include "bertini2/io/generators.hpp"

#include "bertini2/detail/configured.hpp"
#include "bertini2/detail/observable.hpp"

#include "bertini2/nag_algorithms/common/algorithm_base.hpp"
#include "bertini2/nag_algorithms/common/config.hpp"
#include "bertini2/nag_algorithms/common/indices_by_label.hpp"
#include "bertini2/nag_algorithms/events.hpp"
#include "bertini2/nag_algorithms/path_observers.hpp"
#include "bertini2/system/start_base.hpp"   // start_system::StartSystem + StartSystemFactory / MakeStartFactory
#include "bertini2/system/start/user_start_system.hpp"   // start_system::UserStartSystem: start points given as they are
#include "bertini2/system/parameter_homotopy.hpp"
#include "bertini2/parallel.hpp"
#include "bertini2/records/records_directory.hpp"
#include "bertini2/records/producer.hpp"
#include "bertini2/records/solver_recording.hpp"
#include "bertini2/records/path_metadata_json.hpp"
#include "bertini2/records/config_encoding.hpp"
#include "bertini2/records/parameter_homotopy_definition.hpp"
#include "bertini2/records/what_each_path_runs_with.hpp"
#include "bertini2/records/answers.hpp"
#include "bertini2/io/classic_writer.hpp"
#include "bertini2/io/json_writer.hpp"
#include <set>
#include <algorithm>
#include <atomic>
#include <chrono>

#include "bertini2/common/numerical_error.hpp"
#include "bertini2/common/stop_request.hpp"
#include <cstdlib>
#include <cmath>
#include <limits>
#include <mutex>
#include <iostream>
#include <map>
#include <optional>
#include <sstream>

#include <boost/serialization/utility.hpp>


namespace bertini {

    // forward-declare the interim default start system so ZeroDimSolver's default factory argument
    // (MakeStartFactory<TotalDegreeBinomial>) can name it; the concrete type rides in via start_systems.hpp
    // at every call site that actually constructs a ZeroDimSolver.
    namespace start_system { class TotalDegreeBinomial; }

    namespace algorithm {


/**
\brief The continuation primitive: given a homotopy + a source of start points, track each path
through the tracker and endgame, resolve crossings, classify the endpoints, and report.

This is the engine.  It holds the homotopy, the start system (which supplies the start points), and
a target system (for dehomogenize / residual / classification) by *reference* -- the caller owns
them.  ZeroDimSolver is the algorithm built on top: it owns and builds those systems, then drives
this engine (see below).
*/
template<typename TrackerType, typename SystemType>
struct HomotopySolver;

/**
\brief The zero-dimensional solve algorithm: given a polynomial system, form a start system and a
homotopy, then run the continuation engine.  Owns its systems; is-a HomotopySolver.
*/
template<typename TrackerType, typename SystemType>
struct ZeroDimSolver;



/**
specify the traits for the algorithm.  this is why we need the forward declare.  ZeroDimSolver
derives from HomotopySolver (and so inherits its Configured base), so only HomotopySolver needs
traits specialized here.
*/
template<typename TrackerType, typename SystemType>
struct AlgoTraits <HomotopySolver<TrackerType, SystemType>>
{
    using BaseRealT = typename tracking::TrackerTraits<TrackerType>::BaseRealT;        ///< The real number type of the tracker.
    using BaseComplexT = typename tracking::TrackerTraits<TrackerType>::BaseComplexT;  ///< The complex number type of the tracker.

    /// The config types this algorithm reads (drives the reusable Python config interface).  The
    /// tracker's settings and those of every endgame are among them, whichever ZeroDimConfig::endgame
    /// selects: the solver keeps every setting, and gives the tracker and the selected endgame theirs.
    using NeededConfigs = detail::TypeList<
                                TolerancesConfig,
                                PostProcessingConfig,
                                ZeroDimConfig,
                                AutoRetrackConfig,
                                RecordsConfig,
                                MidpathConfig,
                                tracking::SteppingConfig,
                                tracking::NewtonConfig,
                                tracking::TrackerConfig,
                                typename tracking::TrackerTraits<TrackerType>::PrecisionConfig,
                                endgame::EndgameConfig,
                                endgame::SecurityConfig,
                                endgame::PowerSeriesConfig,
                                endgame::CauchyConfig,
                                SettingsDuringEndgame
                                >;
};


struct AnyZeroDimResult;

/// \brief Type-erased base for a zero-dimensional solve, exposing output and config entry points.
struct AnyZeroDim : public virtual AnyAlgorithm
{
    /// \brief Write the human-readable main-data report of a solve of this solver to \p out.
    /// \param out Where to write.
    /// \param result What the solve returned.
    /// \throws InvalidArgument if \p result is not a result of this kind of solver.
    virtual void WriteMainData(std::ostream& out, AnyZeroDimResult const& result) const = 0;
    /// \brief Write the raw-data report of a solve of this solver to \p out.
    /// \param out Where to write.
    /// \param result What the solve returned.
    /// \throws InvalidArgument if \p result is not a result of this kind of solver.
    virtual void WriteRawData(std::ostream& out, AnyZeroDimResult const& result)  const = 0;
    // Bertini 1.7-compatible machine-readable solution files (count-led coordinate blocks).
    /// \brief Write the finite solutions of a result (Bertini 1.7 format) to \p out.
    /// \param out Where to write.
    /// \param result What the solve returned.
    virtual void WriteFiniteSolutions(std::ostream& out, AnyZeroDimResult const& result)      const = 0;
    /// \brief Write the real finite solutions of a result (Bertini 1.7 format) to \p out.
    /// \param out Where to write.
    /// \param result What the solve returned.
    virtual void WriteRealFiniteSolutions(std::ostream& out, AnyZeroDimResult const& result)  const = 0;
    /// \brief Write the nonsingular solutions of a result (Bertini 1.7 format) to \p out.
    /// \param out Where to write.
    /// \param result What the solve returned.
    virtual void WriteNonsingularSolutions(std::ostream& out, AnyZeroDimResult const& result) const = 0;
    /// \brief Write the singular solutions of a result (Bertini 1.7 format) to \p out.
    /// \param out Where to write.
    /// \param result What the solve returned.
    virtual void WriteSingularSolutions(std::ostream& out, AnyZeroDimResult const& result)    const = 0;
    /// \brief Write the raw solutions of a result (Bertini 1.7 format) to \p out.
    /// \param out Where to write.
    /// \param result What the solve returned.
    virtual void WriteRawSolutions(std::ostream& out, AnyZeroDimResult const& result)         const = 0;
    /// \brief Apply configuration settings parsed from a classic-input config string.
    virtual void ApplyParsedConfigs(std::string const& config_str) = 0;
    /// \brief Attach a structured records directory at \p path (records + resume; ADR-0046).
    /// Default no-op so non-recording derivers are unaffected; HomotopySolver overrides.
    virtual void RecordToPath(std::string const& /*path*/) {}
    /// \brief Append one raw record (a JSON object as text) to the attached directory;
    /// no-op when not recording.  Lets the CLI archive its input file as a `given`.
    virtual void AppendRecordJson(std::string const& /*record_json*/) {}
    /// \brief Store content as a definition of the given kind ("systems"/"configs"/
    /// "givens"), optionally labeled by role in the filename (e.g. "cli_input"), in
    /// the attached directory; returns its id (empty when not recording).
    virtual std::string PutRecordsDefinition(std::string const& /*content*/,
                                             std::string const& /*kind*/,
                                             std::string const& /*label*/ = {}) { return {}; }
    virtual ~AnyZeroDim() = default;
};




/// Index type for solutions/paths (over a double-precision solution container).
using SolnIndT = typename SolnCont<complex_dbl>::size_type;


/// metadata structs

/// \brief Solve-wide bookkeeping: path counts and timing.
struct AlgorithmMetaData
{

    SolnIndT number_path_failures = 0;   ///< Number of paths that failed.
    SolnIndT number_path_successes = 0;  ///< Number of paths that succeeded.
    SolnIndT number_paths_tracked = 0;   ///< Total number of paths tracked.

    std::chrono::system_clock::time_point start_time;  ///< Wall-clock time the solve started.
    std::chrono::microseconds elapsed_time;            ///< Total wall-clock time the solve took.
};


/**
\brief Summary of what the midpath (path-crossing) check found at the endgame boundary, and what the
algorithm did about it.

Two distinct paths landing on the same point at the endgame boundary is a probability-0 event: it
signals a path crossing (under-resolved tracking), not a benign coincidence.  The zero-dim algorithm
detects these at the boundary using a relaxed same-point tolerance and re-tracks the offending paths
with tightened settings (see ZeroDim::EGBoundaryAction).  This struct records the outcome so a caller
can tell whether a solve hit crossings and whether they were resolved.

\see ZeroDimResult::MidpathReport
*/
struct MidpathCheckReport
{
    bool passed = true;                                    ///< Did the final midpath check pass (no crossings remained)?
    unsigned num_crossings_detected = 0;                   ///< Number of crossed paths found on the *first* check, before any re-tracking.
    unsigned num_resolve_attempts = 0;                     ///< How many re-track attempts were actually performed.
    std::vector<unsigned long long> crossed_path_indices;  ///< Indices of the paths flagged as crossed on the first check.
};

/// \brief Stream insertion: write the midpath-check report fields one per line.
inline
std::ostream& operator<<(std::ostream & out, const MidpathCheckReport & r){
    out << "passed = " << std::boolalpha << r.passed << std::endl;
    out << "num_crossings_detected = " << r.num_crossings_detected << std::endl;
    out << "num_resolve_attempts = " << r.num_resolve_attempts << std::endl;
    out << "crossed_path_indices = [";
    for (size_t i = 0; i < r.crossed_path_indices.size(); ++i)
        out << (i ? ", " : "") << r.crossed_path_indices[i];
    out << "]" << std::endl;
    return out;
}

/**
\brief A concise, human-readable summary of a zero-dimensional solve: how every path ended up, and
-- crucially -- whether any path was lost.

A raw solution count can lie: if a near-singular path fails to track, a genuine root is silently
missing and the count comes back short.  This report buckets every endpoint into a finite solution,
a path ending at infinity, or a genuine FAILURE (the tracker gave up), records the failures by their named
SuccessCode, and exposes is_complete as the one-line health check.

\see ZeroDim::Report, SummarizeSolve
*/
struct SolveReport
{
    unsigned long long num_paths_tracked = 0;    ///< paths the solve was asked to track (the Bezout / start count, less the paths not selected); every one is in exactly one of finite endpoints, nonsolutions, infinite and failed
    unsigned long long num_paths_not_selected = 0;     ///< paths the solve was told not to track (SetPathsToTrack); they are in none of the categories below
    unsigned long long num_finite_solutions = 0; ///< DISTINCT finite solutions (round of sum 1/multiplicity)
    unsigned long long num_finite_endpoints = 0; ///< raw count of finite, successful endpoints
    unsigned long long num_infinite = 0;         ///< paths ending at infinity (Success & !finite, GoingToInfinity, or SecurityMaxNormReached truncation)
    unsigned long long num_failed = 0;           ///< paths the tracker could not resolve (no solution, no clean divergence)
    unsigned long long num_singular = 0;         ///< DISTINCT finite solutions flagged singular (multiple / ill-conditioned): one per multiplicity cluster, as many as ZeroDimResult::Solutions().Singular() has
    unsigned long long num_real = 0;             ///< DISTINCT finite solutions flagged real: one per multiplicity cluster, as many as ZeroDimResult::Solutions().Real() has
    unsigned long long num_nonsolutions = 0;     ///< finite endpoints that are NOT solutions of the target (nonsolutions of an over-determined, squared-up system)
    std::map<SuccessCode, unsigned long long> failures_by_reason; ///< histogram of the failed paths' SuccessCodes: the endgame's, or the pre-endgame track's for a path that never reached its endgame
    std::map<std::string, unsigned long long> numerical_errors;   ///< messages of the numerical errors that ended paths, each with how many paths it ended
    double max_condition_number = 0;             ///< largest condition number among finite solutions
    unsigned max_precision_used = 0;             ///< highest working precision any path needed (digits)
    MidpathCheckReport midpath;                  ///< the path-crossing check outcome
    bool is_complete = false;                    ///< whether every path was run, none failed and no crossing was left unresolved (IsComplete)
};

/**
\brief How a path of a zero-dimensional solve ended: each path ended in exactly one of these ways.

SolveReport counts the paths by it, and ZeroDimResult::PathView::HowItEnded says it for one path.

\see HowPathEnded, SummarizeSolve
*/
enum class PathEnding
{
    Solution,     ///< At a finite solution of the target system: successful, finite, and not a nonsolution.
    Nonsolution,  ///< At a finite point that is not a solution of the target (a nonsolution of an over-determined, squared-up system).
    Infinite,     ///< At infinity: the endgame saw the path diverge, or its successful endpoint is too large to be finite.
    Failed,       ///< Neither at a point nor cleanly at infinity: the tracker gave up, or the path was never begun or was stopped.
    NotSelected   ///< Not tracked, because the solve was told to track only other paths (SetPathsToTrack).
};

/**
\brief How a path ended, read from its metadata at the end of the solve.

A path the endgame's security check truncated near infinity (SecurityMaxNormReached) is diverging,
not failing: it is the security check catching a path on its way to infinity, exactly like a clean
GoingToInfinity, and with infinite-path truncation on by default it is expected.

\param metadata What is known of the path at the end of the solve.
\return The one way the path ended.
*/
template<typename ComplexT>
PathEnding HowPathEnded(ZeroDimMetaData<ComplexT> const& metadata)
{
    switch (metadata.endgame.success_code)
    {
        case SuccessCode::NotSelected:
            return PathEnding::NotSelected;
        case SuccessCode::Success:
            if (metadata.endpoint.is_nonsolution)
                return PathEnding::Nonsolution;
            return metadata.endpoint.is_finite ? PathEnding::Solution : PathEnding::Infinite;
        case SuccessCode::GoingToInfinity:
        case SuccessCode::SecurityMaxNormReached:
            return PathEnding::Infinite;
        default:
            return PathEnding::Failed;
    }
}

/**
\brief Whether a solve is complete: every path was run and none failed, and no crossing of two paths
was left unresolved.

This is the one definition of complete.  ZeroDimResult::IsComplete and SolveReport::is_complete
both read it.

A path that ended at infinity and one that ended at a nonsolution do not count against it: each
ended cleanly, and what it ended at is known.  A path that failed does, and so does one never
started because the solve was stopped, since HowPathEnded calls both Failed.  A path the solve was
told not to track counts against it too: the solve did not look for what that path would have found.
So does a crossing the midpath check could not resolve: nobody can vouch for the endpoints of the
crossed paths, even where their success codes say success.

\param metadata What is known of each path at the end of the solve.
\param midpath What the midpath check at the endgame boundary found.
\return Whether the solve is complete.
*/
template<typename ComplexT>
bool IsComplete(std::vector<ZeroDimMetaData<ComplexT>> const& metadata, MidpathCheckReport const& midpath)
{
    for (auto const& path : metadata)
    {
        auto const ending = HowPathEnded(path);
        if (ending == PathEnding::Failed || ending == PathEnding::NotSelected)
            return false;
    }
    return midpath.passed;
}

/**
\brief Build a SolveReport from the per-endpoint final metadata and the midpath-crossing report.
Pure aggregation -- one pass, no solve state -- so it is unit-testable on synthetic metadata.
Each path is counted by HowPathEnded.
*/
template<typename ComplexT>
SolveReport SummarizeSolve(std::vector<ZeroDimMetaData<ComplexT>> const& metadata,
                           MidpathCheckReport const& midpath)
{
    SolveReport r;
    r.midpath = midpath;
    double finite_distinct = 0;
    for (auto const& m : metadata)
    {
        auto const ending = HowPathEnded(m);
        if (ending == PathEnding::NotSelected)
        {
            ++r.num_paths_not_selected;
            continue;
        }
        ++r.num_paths_tracked;

        if (m.MaxPrecisionUsed() > r.max_precision_used)
            r.max_precision_used = m.MaxPrecisionUsed();

        switch (ending)
        {
            case PathEnding::Solution:
                ++r.num_finite_endpoints;
                finite_distinct += 1.0 / m.solution.multiplicity;
                // the solution's other paths ended at the same point and are not counted again
                if (m.solution.is_solution_representative)
                {
                    if (m.solution.is_singular) ++r.num_singular;
                    if (m.endpoint.is_real)     ++r.num_real;
                }
                if (static_cast<double>(m.endgame.condition_number_internal_coords) > r.max_condition_number)
                    r.max_condition_number = static_cast<double>(m.endgame.condition_number_internal_coords);
                break;
            case PathEnding::Nonsolution:
                ++r.num_nonsolutions;
                break;
            case PathEnding::Infinite:
                ++r.num_infinite;
                break;
            case PathEnding::Failed:
                ++r.num_failed;
                ++r.failures_by_reason[m.endgame.success_code == SuccessCode::NeverStarted ? m.pre_endgame.success_code
                                                                                           : m.endgame.success_code];
                if (!m.error_message.empty())
                    ++r.numerical_errors[m.error_message];
                break;
            case PathEnding::NotSelected:
                break;
        }
    }
    r.num_finite_solutions = static_cast<unsigned long long>(finite_distinct + 0.5);
    r.is_complete = IsComplete(metadata, midpath);
    return r;
}

/// \brief Stream insertion: write a human-readable summary of the solve report.
inline
std::ostream& operator<<(std::ostream & out, const SolveReport & r)
{
    out << "zero-dim solve -- " << r.num_paths_tracked << " paths tracked\n";
    if (r.num_paths_not_selected)
        out << "  not selected        " << r.num_paths_not_selected << "   (the solve was told not to track them)\n";
    out << "  finite solutions    " << r.num_finite_solutions << "   (distinct)\n";
    out << "  infinite            " << r.num_infinite << "\n";
    out << "  FAILED              " << r.num_failed;
    if (r.num_failed)
    {
        out << "    ";
        bool first = true;
        for (auto const& kv : r.failures_by_reason)
        {
            out << (first ? "" : ", ") << kv.second << " x " << kv.first;
            first = false;
        }
    }
    out << "\n";
    for (auto const& kv : r.numerical_errors)
        out << "    numerical error   " << kv.second << " x " << kv.first << "\n";
    out << "  ----\n";
    out << "  singular solutions  " << r.num_singular << "   (distinct)\n";
    out << "  real solutions      " << r.num_real << "   (distinct)\n";
    if (r.num_nonsolutions)
        out << "  nonsolutions        " << r.num_nonsolutions << "   (finite, but not solutions of the target)\n";
    out << "  path crossings      " << r.midpath.num_crossings_detected
        << (r.midpath.passed ? " (resolved)" : " (UNRESOLVED)") << "\n";
    out << "  max condition num   " << r.max_condition_number << "\n";
    out << "  max precision used  " << r.max_precision_used << " digits\n";
    out << "  complete?           " << (r.is_complete ? "yes" : "NO") << "\n";
    return out;
}

/**
\brief Group points that are the same point, and name one representative for each group.

Two points are the same when the infinity norm of their difference is below \p tol times max(1, the
larger of their sizes), the relative measure the endgames judge convergence by (ADR-0084), and so
are two points joined by a chain of such pairs.  Being the same point is therefore transitive: every
point is in exactly one group, and all members of a group agree on what the group is.  Points in
different groups are at least \p tol apart, representatives included (ADR-0056 relies on this).

\param points The points to group, all in the same coordinates.
\param eligible Which points take part (nonzero); the others are left alone, and may be empty.
\param tol The relative distance below which two points are the same.
\param set_of_point For each point, the set it belongs to, as any label: two points of different
sets are never the same point, however close, and their pair is not walked.  Empty, the default,
when all are of one set.
\return For each point, the index of its group's representative: the group's lowest index.  A point
that is not eligible is its own representative.
*/
// Counting each point's own neighbours instead is not a grouping: with A near B and B near C but A
// not near C, it gives the three members of one cluster multiplicities 2, 3 and 2 (#541).
template<typename ComplexT>
std::vector<std::size_t> GroupSamePoints(std::vector<Vec<ComplexT>> const& points,
                                         std::vector<char> const& eligible,
                                         NumErrorT tol,
                                         std::vector<std::size_t> const& set_of_point = {})
{
    std::vector<std::size_t> parent(points.size());
    for (std::size_t ii = 0; ii < parent.size(); ++ii)
        parent[ii] = ii;

    std::vector<NumErrorT> scale(points.size(), 1);
    for (std::size_t ii = 0; ii < points.size(); ++ii)
        if (eligible[ii])
            scale[ii] = std::max(NumErrorT(1), static_cast<NumErrorT>(points[ii].template lpNorm<Eigen::Infinity>()));

    auto find_root = [&parent](std::size_t ii)
    {
        while (parent[ii] != ii)
            ii = parent[ii] = parent[parent[ii]];
        return ii;
    };

    // Most pairs are far apart, and in double that is cheap to see; only a pair that might be within the
    // tolerance is measured at the points' precision, exactly as before (PointsInDouble).
    const PointsInDouble in_double(points.size(), [&points, &eligible](std::size_t ii)
        { return eligible[ii] ? &points[ii] : nullptr; });

    // Only the pairs of one set are walked, in the order of the double loop over all pairs that skips
    // the others (IndicesByLabel).
    const IndicesByLabel points_by_set(points.size(), set_of_point);

    for (std::size_t ii = 0; ii < points.size(); ++ii)
    {
        if (!eligible[ii]) continue;
        points_by_set.ForEachLaterIndexWithTheSameLabel(ii, [&](std::size_t jj)
        {
            if (!eligible[jj]) return;
            if (in_double.CertainlyFartherThan(ii, jj, static_cast<double>(tol * std::max(scale[ii], scale[jj]))))
                return;
            if (static_cast<NumErrorT>((points[ii] - points[jj]).template lpNorm<Eigen::Infinity>())
                    < tol * std::max(scale[ii], scale[jj]))
            {
                auto const a = find_root(ii);
                auto const b = find_root(jj);
                // the lower index stays the root, so a root is always its group's lowest index
                parent[std::max(a,b)] = std::min(a,b);
            }
        });
    }

    for (std::size_t ii = 0; ii < parent.size(); ++ii)
        parent[ii] = find_root(ii);
    return parent;
}

/**
\brief What a zero-dimensional solve's result says whatever the number type of its tracker.

A result of any solver type is held and passed on through this base; the typed result
(ZeroDimResult) gives the solutions.
*/
struct AnyZeroDimResult : public AnyResult
{
    /// \brief How many paths the solve had: one for each start point.
    virtual unsigned long long NumPaths() const = 0;

    /// \brief How many paths were taken from records and not computed.
    virtual unsigned long long NumPathsRecalled() const = 0;

    /// \brief Whether the solve was stopped before every path had finished.
    virtual bool WasStoppedEarly() const = 0;

    /// \brief How many paths were never begun, because the solve was stopped.
    virtual unsigned long long NumPathsNeverStarted() const = 0;

    /// \brief Whether every path of the solve was run and none failed, and no crossing was left
    /// unresolved.  A path at infinity and a nonsolution do not count against it.  \see algorithm::IsComplete
    virtual bool IsComplete() const = 0;

    /// \brief A concise summary of the solve: how every path ended, by category, and whether any path was lost.
    virtual SolveReport Report() const = 0;

    /// \brief The report of the midpath (path-crossing) check at the endgame boundary.
    virtual MidpathCheckReport const& MidpathReport() const = 0;

    /// \brief The solve's run id in the records; empty when it was not recording.
    virtual std::string const& RunId() const = 0;

    /// \brief Whether the solve was recorded: its run is in a records directory.
    virtual bool WasRecorded() const = 0;

    virtual ~AnyZeroDimResult() = default;
};

/**
\brief The values a system's parameters have: each parameter symbol and each slice that has one.
\param system The system.
\return The values; empty for a system with no parameters.
*/
inline ParameterValues ValuesOfTheParameters(System const& system)
{
    ParameterValues values;
    for (auto const& symbol : system.Parameters())
        if (system.HasParameterValue(symbol))
            values.Set(symbol, system.ParameterValue(symbol));
    for (auto const& slice : system.Slices())
        if (system.HasSliceValue(slice))
            values.Set(slice, system.SliceValue(slice));
    return values;
}


/// \brief Which point a path started at.
struct StartReference
{
    std::size_t index;    ///< The point's index in the set it was taken from: for a set that was a result's solutions, the solution's index there.
    std::string run_id;   ///< The id of the run that set came from; empty for points given bare.
};


/**
\brief Where the paths of a solve start: the points, where each was taken from, and the values of
the parameters they solve.

Point `k` starts path `k`.  A solve from a result's solutions fills it from the result; a solve
from points given bare has only the points and, for a parameter homotopy, their values.

A point may carry the key of the random streams its path draws from (`random_stream_keys`, ADR-0130).
A point taken from a result carries the key its path had there, so a path started again from it
draws what it drew before, whichever other points the solve has and wherever the point sits.
*/
template<typename ComplexT>
struct StartSet
{
    SampCont<ComplexT> points;         ///< The points, in the coordinates of the system they solve; a solver brings them onto its homotopy's patch.
    std::vector<std::size_t> indices;  ///< Each point's index in the set it was taken from; empty for 0, 1, 2, and so on.
    std::string run_id;                ///< The id of the run the set came from: a result's RunId(); empty for points given bare.
    ParameterValues parameters;        ///< The values of the parameters the points solve; for a parameter homotopy, every parameter's.
    std::vector<std::uint64_t> random_stream_keys;  ///< The key of the random streams of each point's path; empty for each path's index.  Two points may have the same key.
};


/**
\brief What one zero-dimensional solve computed: its paths, their endpoints, and what was found out
about them afterwards.

A solver makes one for each solve and fills it as the paths finish, and gives it to the caller when
the solve returns.  It answers for itself, and outlives the solver: it holds the system it was
solved for, to turn its endpoints into the user's coordinates, the two tolerances a point is matched
to a solution with, and the requests for observers on each path, all as they were when the solve
began.  Everything in it is indexed by path: entry `i` belongs to the path that began at start
point `i`.

\tparam ComplexT The complex number type of the tracker that ran the paths.
*/
template<typename ComplexT>
class ZeroDimResult : public AnyZeroDimResult
{
public:
    using ZeroDimMetaDataT = ZeroDimMetaData<ComplexT>;  ///< What is known of one path, stage by stage.

    /**
    \brief Every path's endpoint in the coordinates of the user's original variables, in path order.

    C++ reads one path's endpoint as `Paths()[i].Endpoint()`.  This whole container is what the
    Python bindings hand out by reference.

    The stored internal solutions are dehomogenized through the target
    system, once, lazily, into a cache; repeated calls return the cached
    container by const reference.  Assumes post-solve serial access, like
    the other accessors here.  A path with no endpoint, or whose endpoint is
    at infinity, has an empty one (PathView::HasEndpoint).

    \see SolutionsInternalCoords
    */
    const auto& SolutionsUserCoords() const
    {
        if (!solutions_user_coords_fresh_)
        {
            solutions_user_coords_.clear();
            solutions_user_coords_.reserve(solutions_post_endgame_.size());
            for (std::size_t index = 0; index < solutions_post_endgame_.size(); ++index)
            {
                // A path that failed before or during the endgame leaves its endpoint
                // slot default-constructed (zero coordinates).  Entry i stays path i's
                // by emitting an empty placeholder rather than trying to dehomogenize
                // an unset point.
                if (HasEndpointInUserCoords(index))
                    solutions_user_coords_.push_back(target_system_.DehomogenizePoint(solutions_post_endgame_[index]));
                else
                    solutions_user_coords_.emplace_back();
            }
            solutions_user_coords_fresh_ = true;
        }
        return solutions_user_coords_;
    }

    /**
    \brief Get the computed solutions in the solver's internal coordinates:
    homogenized, and lying on the target system's patch.

    These are the coordinates for continuing work -- start points for further
    tracking re-using the target system's patch, refinement, etc.  Take a
    user-coordinates point back to this representation with
    System::HomogenizePoint on the target system.

    C++ reads one path's endpoint here as `Paths()[i].EndpointInternalCoordinates()`.  This whole
    container is what the Python bindings hand out by reference.

    \see SolutionsUserCoords
    */
    const auto& SolutionsInternalCoords() const
    {
        return solutions_post_endgame_;
    }

    /**
    \brief Every path's metadata, stage by stage, in path order.

    C++ reads one path's metadata as `Paths()[i].Metadata()`.  This whole container is what the
    Python bindings hand out by reference.
    */
    const auto& PathMetadata() const
    {
        return path_metadata_;
    }

    /**
    \brief The default point-match tolerance for SolutionAtPoint.

    The solver's ``final_tolerance`` -- the accuracy each endpoint is computed to.  This is the right
    scale for "does this point equal that solution", and it is deliberately NOT the (looser)
    same-point clustering tolerance (\ref SamePointTolerance).  SolutionAtPoint matches against the
    solutions, which are at least SamePointTolerance apart by construction; since
    ``final_tolerance`` is that divided by ``same_point_tolerance_multiplier`` (>= 1), a match window
    this size holds at most one representative -- so a point taken straight from this solver's own
    solution lists (solutions(), real_solutions(), ..., which return representatives by default)
    matches its own representative back and can never be reported ambiguous.  Returned as
    \ref NumErrorT, the error/tolerance type (an alias for double), matching \ref IsDistinct.
    \see SamePointTolerance
    */
    NumErrorT DefaultPointMatchTolerance() const
    {
        return final_tolerance_;
    }

    /**
    \brief The same-point (clustering) tolerance: ``final_tolerance * same_point_tolerance_multiplier``.

    The tolerance PostProcessEndpointsIntoSolutions uses to decide two endpoints are the SAME solution and cluster
    them into one multiplicity.  Looser than \ref DefaultPointMatchTolerance on purpose: distinct
    paths to a single (especially singular) solution land farther apart than one endpoint's own
    accuracy.
    \see DefaultPointMatchTolerance
    */
    NumErrorT SamePointTolerance() const
    {
        return same_point_tolerance_;
    }

    /**
    \brief The thresholds this result's solutions were found with: the PostProcessingConfig that
    PostProcessEndgame was last given for it.

    For a result as the solve returned it, they are the solver's when the solve began.  For a copy
    postprocessed again under other thresholds, they are those.  Whether each endpoint is finite and
    real, which endpoints are one solution, and which solutions are singular were all decided
    against them.
    */
    PostProcessingConfig const& PostProcessingThresholds() const
    {
        return post_processing_thresholds_;
    }

    /**
    \brief Each path's point at the endgame boundary, where its track handed it to the endgame, in
    the solver's internal coordinates and in path order; empty for a path that did not get there.

    How that track ended, its last step size and its precision there are in the path's metadata,
    under `pre_endgame`.  C++ reads one path's point here as
    `Paths()[i].Tracks().PreEndgame().EndpointInternalCoordinates()`.  This whole container is
    what the Python bindings hand out by reference.
    */
    const auto& EndgameBoundaryPoints() const
    {
        return points_at_endgame_boundary_;
    }

    /**
    \brief The report of the midpath (path-crossing) check performed at the endgame boundary: how
    many crossings were detected, which paths, how many re-track attempts were made, and whether
    the check ultimately passed.

    \see MidpathCheckReport
    */
    MidpathCheckReport const& MidpathReport() const override
    {
        return midpath_report_;
    }

    /**
    \brief A concise summary of the solve: how every path ended, by category, and whether any
    path was lost.  Computed on demand from the final path metadata and the midpath report.

    \see SolveReport
    */
    SolveReport Report() const override
    {
        return SummarizeSolve(path_metadata_, midpath_report_);
    }

    /// \brief How many paths the solve had: one for each start point.
    unsigned long long NumPaths() const override { return path_metadata_.size(); }

    /// \brief How many paths were taken from records and not computed.
    unsigned long long NumPathsRecalled() const override { return num_recalled_; }

    /// \brief Whether the solve was stopped before every path had finished.
    bool WasStoppedEarly() const override { return stopped_early_; }

    /// \brief How many paths were never begun, because the solve was stopped.
    unsigned long long NumPathsNeverStarted() const override { return num_never_started_; }

    /**
    \brief Whether every path of the solve was run and none failed, and no crossing was left
    unresolved.

    A path that ended at infinity and one that ended at a nonsolution do not count against it.  A
    path that failed, one never started because the solve was stopped, one the solve was told not to
    track, and a crossing the midpath check could not resolve each make it false.  The report says
    the same in SolveReport::is_complete.

    \see algorithm::IsComplete, which is the definition.
    */
    bool IsComplete() const override
    {
        return algorithm::IsComplete(path_metadata_, midpath_report_);
    }

    /**
    \brief The id of what the solve was asked: the first 16 hex digits of the SHA-256 of its ask
    (the systems, the settings, the seed and where the paths start), recorded or not.  A
    recorded solve's run has this id in the records.
    */
    std::string const& RunId() const override { return run_id_; }

    /// \brief Whether the solve was recorded, so that its run, with RunId(), is in a records directory.
    bool WasRecorded() const override { return was_recorded_; }

    /**
    \brief The bounds of the adaptive-precision criteria that this solve's paths were tracked with.

    A tracker's config may leave a bound auto, to be worked out from the homotopy when the solve
    starts; these are the numbers that were worked out, beside the ones the caller chose.

    In a solve that gave each path its own start and target, the auto bounds are worked out once
    for each homotopy, which a start and a target make, so there is one answer only when every
    path had the same start and the same target.

    \return The five bounds; empty for a solve at fixed precision, which has none.
    \throws InvalidOperation if the paths had different start or target values; see HasOneStart()
    and HasOneTarget().
    */
    std::optional<tracking::AdaptivePrecisionBounds> const& AdaptivePrecisionBoundsUsed() const
    {
        RequireOneStart("the adaptive-precision bounds, which were worked out for each homotopy");
        RequireOneTarget("the adaptive-precision bounds, which were worked out for each homotopy");
        return adaptive_precision_bounds_used_;
    }

    /**
    \brief Whether this result can say which gamma its homotopy had: false only when the homotopy
    was a system the caller built, whose gamma, if it has one, is in its coefficients.
    */
    bool KnowsItsGamma() const { return gamma_used_.has_value(); }

    /**
    \brief The gamma of the homotopy the paths were tracked along: `Gamma::None()`, or the number,
    which for a random gamma is the one drawn.

    \return The gamma.
    \throws InvalidOperation if the homotopy was a system the caller built; see KnowsItsGamma().
    */
    Gamma const& GammaUsed() const
    {
        if (!gamma_used_)
            throw InvalidOperation("the homotopy of this solve was a system you built, so the solve cannot say its "
                                   "gamma: if it has one, it is in the system's coefficients");
        return *gamma_used_;
    }

    /**
    \brief The values of the parameters these solutions go with: those of the system the paths
    ended on, read off it.  Empty for a system with no parameters.
    \return A value for each parameter symbol and each slice that has one.
    \throws InvalidOperation if the paths ended on different targets; see HasOneTarget().  Each
    path and each solution says its own: `result_zd.Paths()[k].Parameters()`.
    */
    ParameterValues Parameters() const
    {
        RequireOneTarget("the values of the parameters");
        return ValuesOfTheParameters(target_system_);
    }

    /**
    \brief Whether every path of the solve had the same target values, so that the result has
    one target: one system the paths ended on, and one set of values of the parameters.

    True for every solve but one that gave each path its own values (Solve(start, start values
    for each path, target values for each path)) with targets that differ.  Two targets are
    the same when their values are equal as given, exactly (HaveTheSameValues).
    */
    bool HasOneTarget() const
    {
        return std::all_of(target_of_path_.begin(), target_of_path_.end(), [](std::size_t t){ return t == 0; });
    }

    /// \brief Whether every path of the solve had the same start values.  \see HasOneTarget
    bool HasOneStart() const { return has_one_start_; }

    /**
    \brief Whether this result can say what its homotopy started from: its start system, the
    values of the parameters there, and what moved.  False only when the homotopy was a system
    the caller built and nothing was told about its start.
    */
    bool KnowsItsStart() const { return knows_its_start_; }

    /// \brief The values of the parameters at the start of the homotopy: a parameter homotopy's
    /// start values; for any other homotopy, the start system's (none, for a start system the solver built).
    /// \return The values.
    /// \throws InvalidOperation if the result does not know its start (see KnowsItsStart()), or if
    /// the paths had different start values (see HasOneStart()): then each path says its own.
    ParameterValues const& StartParameters() const
    {
        RequireItsStart();
        RequireOneStart("the values of the parameters at the start");
        return start_parameters_;
    }

    /// \brief What moved between the start and the target: the parameter symbols, and the rows of
    /// each slice.  Empty for a homotopy between two systems, in which no parameter moves.
    /// \return What moved.
    /// \throws InvalidOperation if the result does not know its start (see KnowsItsStart()), or if
    /// the paths had different start or target values (see HasOneStart(), HasOneTarget()).
    bertini::MovingParameters const& MovedParameters() const
    {
        RequireItsStart();
        RequireOneStart("what moved");
        RequireOneTarget("what moved");
        return moved_parameters_;
    }

    /// \brief The content digest of the homotopy's start system, as hex: the family at its start
    /// values, for a parameter homotopy.
    /// \return The digest.
    /// \throws InvalidOperation if the result does not know its start (see KnowsItsStart()), or if
    /// the paths had different start values (see HasOneStart()).
    std::string const& StartSystemDigest() const
    {
        RequireItsStart();
        RequireOneStart("the start system's digest");
        return start_system_digest_;
    }

    class PathTracks;
    class SolutionView;

    /**
    \brief One path of a solve: `result_zd.Paths()[17]` is the path that began at start point 17.

    What the path computed is its Endpoint().  The solution it ended at, if it ended at one, is
    its Solution().  An endpoint is not a solution: the two paths to a double root have two
    endpoints and one solution.

    A view, not a copy: it reads the result it came from, and is good for as long as that
    result is.  An observer taken from it is held by shared_ptr and outlives the result.

    An observer that is not there is never given as an empty one: Get throws InvalidOperation
    and says why (the path was not selected, the observer was not stored, the path was not
    tracked, or the observer was released).
    */
    struct PathView
    {
        /// \brief How the path ended: at a solution, at a nonsolution, at infinity, failed, or not selected.
        PathEnding HowItEnded() const { return algorithm::HowPathEnded(Metadata()); }

        /// \brief Whether the path has an endpoint in the user's coordinates: it reached one, and
        /// the point is not at infinity.  A point at infinity has no user coordinates.
        bool HasEndpoint() const
        {
            return EndpointInternalCoordinates().size() != 0 && HowItEnded() != PathEnding::Infinite;
        }

        /// \brief The path's endpoint in the user's coordinates.
        /// \throws InvalidOperation if it has none, saying how the path ended; see HasEndpoint().
        Vec<ComplexT> Endpoint() const
        {
            if (!HasEndpoint())
                throw InvalidOperation("path " + std::to_string(index_) + " has no endpoint in the user's coordinates: "
                                       + result_->WhyThePathHasNoEndpoint(index_));
            return result_->target_system_.DehomogenizePoint(EndpointInternalCoordinates());
        }

        /// \brief The path's endpoint in the solver's internal coordinates: homogenized, on the
        /// patch.  Empty if the path reached none.  A point at infinity is read here and nowhere else.
        /// \throws InvalidOperation for an earlier attempt.
        Vec<ComplexT> const& EndpointInternalCoordinates() const
        {
            RequireLastAttempt("endpoint");
            return result_->solutions_post_endgame_[index_];
        }

        /// \brief The path's two tracking stages: its track to the endgame boundary, and its endgame.
        PathTracks Tracks() const { return PathTracks(*result_, index_); }

        /// \brief Whether the path ended at one of the result's solutions.
        bool EndedAtASolution() const { return HowItEnded() == PathEnding::Solution; }

        /// \brief The solution the path ended at.
        /// \throws InvalidOperation if it ended at none, saying how it ended; see EndedAtASolution().
        SolutionView Solution() const { return result_->SolutionAPathEndedAt(index_); }

        /// \brief Whether two views are of the same attempt at the same path of the same result.
        bool operator==(PathView const& other) const
        {
            return result_ == other.result_ && index_ == other.index_ && attempt_ == other.attempt_;
        }

        /// \brief The path's index: the position of its start point.
        std::size_t Index() const { return index_; }

        /**
        \brief Which point the path started at: its index in the set of start points it was
        taken from (for a set that was a result's solutions, the solution's index there), and the
        run that set came from (empty for points given bare).
        */
        StartReference Start() const
        {
            return StartReference{ result_->start_indices_.empty() ? index_ : result_->start_indices_[index_],
                                   result_->start_run_id_ };
        }

        /**
        \brief The key of the random streams the path drew from: its index, unless the solve was given
        keys with its start points (StartSet::random_stream_keys).  A solve from this path's endpoint
        that gives it this key draws for it what it drew here (ADR-0130).
        */
        std::uint64_t RandomStreamKey() const
        {
            return result_->random_stream_keys_.empty() ? static_cast<std::uint64_t>(index_)
                                                        : result_->random_stream_keys_[index_];
        }

        /// \brief The values of the parameters at the end of the path: the member of the family
        /// its endpoint goes with.  The result's, unless the solve gave each path its own values.
        /// \return A value for each parameter symbol and each slice that has one.
        ParameterValues Parameters() const
        {
            if (result_->target_parameters_per_path_.empty())
                return ValuesOfTheParameters(result_->target_system_);
            return result_->target_parameters_per_path_[index_];
        }

        /// \brief The values of the parameters at the start of the path.  The result's, unless the
        /// solve gave each path its own values.
        /// \return The values.
        /// \throws InvalidOperation if the result does not know its start; see ZeroDimResult::KnowsItsStart().
        ParameterValues const& StartParameters() const
        {
            result_->RequireItsStart();
            if (result_->start_parameters_per_path_.empty())
                return result_->start_parameters_;
            return result_->start_parameters_per_path_[index_];
        }

        /// \brief The result this is a view of.
        ZeroDimResult const& Result() const { return *result_; }

        /// \brief The path's metadata.  Only the last attempt's is kept.
        /// \throws InvalidOperation for an earlier attempt.
        ZeroDimMetaDataT const& Metadata() const
        {
            RequireLastAttempt("metadata");
            return result_->path_metadata_[index_];
        }

        /// \brief How many attempts at this path have observers stored: more than one if it was tracked again after a crossing.
        std::size_t NumAttempts() const { return result_->path_observers_[index_].size(); }

        /// \brief The view of one attempt at this path, 0 being the first.
        PathView Attempt(std::size_t which) const
        {
            if (which >= NumAttempts())
                throw InvalidArgument("path " + std::to_string(index_) + " has " + std::to_string(NumAttempts())
                                      + " attempt(s) with observers stored; there is no attempt " + std::to_string(which));
            PathView view(*result_, index_);
            view.attempt_ = which;
            return view;
        }

        /**
        \brief The observer that a request made for this path.

        \param key What ObservePaths returned for the request.
        \throws InvalidOperation with the reason, when there is no such observer to give.
        */
        template<class ObserverT>
        ObserverT const& Get(PathObserverKey<ObserverT> key) const
        {
            return static_cast<ObserverT const&>(*Stored(result_->PathObserverRequestWithId(key.request_id)));
        }

        /// \brief The observer that the request with this name made for this path, whatever its type.
        /// \throws InvalidOperation with the reason, when there is no such observer to give.
        std::shared_ptr<AnyObserver> Get(std::string const& name) const
        {
            return Stored(result_->PathObserverRequestNamed(name));
        }

    private:
        // A path is viewed only through the result: its Paths(), a solution's Paths(), or Attempt().
        friend class ZeroDimResult;

        /// \brief The view of the path with the given index, as its last attempt left it.
        PathView(ZeroDimResult const& result, std::size_t index) : result_(&result), index_(index)
        {}

        void RequireLastAttempt(std::string const& what) const
        {
            if (attempt_ && *attempt_ + 1 != NumAttempts())
                throw InvalidOperation("only the last attempt's " + what + " is kept; this is attempt "
                                       + std::to_string(*attempt_) + " of " + std::to_string(NumAttempts())
                                       + " at path " + std::to_string(index_));
        }

        std::shared_ptr<AnyObserver> const& Stored(PathObserverRequest const& request) const
        {
            auto const path = "path " + std::to_string(index_);
            auto const observer = "observer '" + request.name + "'";
            if (!request.store)
                throw InvalidOperation(observer + " is not stored (it was asked for with store = false), so " + path + " has none to give");
            if (!request.Selects(index_))
                throw InvalidOperation(path + " was not selected for " + observer);
            auto const& attempts = result_->path_observers_[index_];
            if (attempts.empty())
                throw InvalidOperation(path + " was not tracked in this solve, so " + observer
                                       + " did not watch it: the path was recalled from records, never started, or stopped by an error");
            for (auto const& slot : attempts[attempt_ ? *attempt_ : attempts.size() - 1])
            {
                if (slot.request_id != request.id)
                    continue;
                if (slot.released)
                    throw InvalidOperation(observer + " for " + path + " was given to its on_path_complete function and released");
                return slot.observer;
            }
            throw InvalidOperation(observer + " was asked for after " + path + " was tracked; solve again to have it watch");
        }

        ZeroDimResult const* result_;         ///< The result this views.
        std::size_t index_;                   ///< The path.
        std::optional<std::size_t> attempt_;  ///< Which attempt; none means the last.
    };

    /**
    \brief The system the paths of this solve ended on: the homogenized, patched system the endpoints
    in SolutionsInternalCoords lie on.
    \throws InvalidOperation if the paths ended on different targets; see HasOneTarget().
    */
    System const& TargetSystem() const
    {
        RequireOneTarget("the system the paths ended on");
        return target_system_;
    }

    /**
    \brief The system that corresponds to this result's endpoints: they are in its coordinates.  Its
    variables and its patch take a point between the user's coordinates and the internal ones
    (DehomogenizePoint, HomogenizePoint).  Every path's target has these coordinates.

    For a result with one target it is that target.  When the paths ended on different targets
    it is the family as the homotopy was built from it, whose parameters have no values.
    */
    System const& CorrespondingSystem() const { return target_system_; }

    /// \brief The requests for observers on each path, as they were when the solve began, in the order they were made.
    std::vector<PathObserverRequest> const& PathObserverRequests() const { return path_observer_requests_; }

    /**
    \brief One of the two tracking stages of a path, with the point it ended at: the track to the
    endgame boundary, or the endgame.

    \tparam StageMetaDataT TrackMetaData<ComplexT> for the track to the boundary, EndgameMetaData<ComplexT> for the endgame.
    */
    template<typename StageMetaDataT>
    class StageView
    {
    public:
        /// \brief Whether the stage ended at a point that has user coordinates: it reached one, and
        /// the point is not at infinity.
        bool HasEndpoint() const { return internal_->size() != 0 && !is_at_infinity_; }

        /// \brief The point the stage ended at, in the user's coordinates.
        /// \throws InvalidOperation if it has none, saying why; see HasEndpoint().
        Vec<ComplexT> Endpoint() const
        {
            if (!HasEndpoint())
                throw InvalidOperation("the " + stage_name_ + " of path " + std::to_string(path_index_)
                                       + " has no endpoint in the user's coordinates: " + why_not_);
            return result_->target_system_.DehomogenizePoint(*internal_);
        }

        /// \brief The point the stage ended at, in the solver's internal coordinates: homogenized,
        /// on the patch.  Empty if the stage reached none.
        Vec<ComplexT> const& EndpointInternalCoordinates() const { return *internal_; }

        /// \brief What the stage computed.
        StageMetaDataT const& Metadata() const { return *metadata_; }

    private:
        friend class PathTracks;

        StageView(ZeroDimResult const& result, std::size_t path_index, std::string stage_name,
                  Vec<ComplexT> const& internal, StageMetaDataT const& metadata,
                  bool is_at_infinity, std::string why_not)
            : result_(&result), path_index_(path_index), stage_name_(std::move(stage_name)),
              internal_(&internal), metadata_(&metadata), is_at_infinity_(is_at_infinity), why_not_(std::move(why_not))
        {}

        ZeroDimResult const* result_;     ///< The result this views.
        std::size_t path_index_;          ///< The path.
        std::string stage_name_;          ///< What to call the stage in a message.
        Vec<ComplexT> const* internal_;   ///< The point the stage ended at, in internal coordinates.
        StageMetaDataT const* metadata_;  ///< What the stage computed.
        bool is_at_infinity_;             ///< Whether the point was judged to be at infinity.
        std::string why_not_;             ///< Why there is no endpoint, for a message.
    };

    using TrackView = StageView<TrackMetaData<ComplexT>>;         ///< A path's track to the endgame boundary.
    using EndgameRunView = StageView<EndgameMetaData<ComplexT>>;  ///< A path's endgame: its whole run, from the boundary to the target.

    /// \brief The two tracking stages of one path: `result_zd.Paths()[17].Tracks()`.
    class PathTracks
    {
    public:
        /// \brief The track from the path's start to the endgame boundary.  Its endpoint is the
        /// point at the boundary.
        TrackView PreEndgame() const
        {
            auto const& metadata = result_->path_metadata_[path_index_].pre_endgame;
            std::ostringstream why_not;
            why_not << "the track ended as " << metadata.success_code << " and reached no point at the boundary";
            return TrackView(*result_, path_index_, "track to the endgame boundary",
                             result_->points_at_endgame_boundary_[path_index_], metadata,
                             /*is_at_infinity=*/false, why_not.str());
        }

        /// \brief The endgame, from the boundary to the target.  Its endpoint is the path's.
        EndgameRunView Endgame() const
        {
            return EndgameRunView(*result_, path_index_, "endgame",
                                  result_->solutions_post_endgame_[path_index_],
                                  result_->path_metadata_[path_index_].endgame,
                                  result_->HowPathEnded(path_index_) == PathEnding::Infinite,
                                  result_->WhyThePathHasNoEndpoint(path_index_));
        }

    private:
        friend struct PathView;

        PathTracks(ZeroDimResult const& result, std::size_t path_index) : result_(&result), path_index_(path_index) {}

        ZeroDimResult const* result_;  ///< The result this views.
        std::size_t path_index_;       ///< The path.
    };

    /**
    \brief One distinct finite solution of a solve: `result_zd.Solutions()[3]`.

    A solution is one point, however many paths ended there.  Its point is the endpoint of its
    representative path, the first of Paths().  The other paths that ended there have endpoints of
    their own, which agree with it to the accuracy they were computed to.
    */
    class SolutionView
    {
    public:
        /// \brief The solution's place among the result's distinct finite solutions, which are in
        /// path order of their representatives.  A view of some solutions never renumbers it.
        std::size_t Index() const { return index_; }

        /// \brief The solution's point: its representative path's endpoint, in the user's coordinates.
        Vec<ComplexT> Point() const { return RepresentativePath().Endpoint(); }

        /// \brief The path whose endpoint is given as the solution's point.
        PathView RepresentativePath() const { return PathView(*result_, representative_); }

        /// \brief Every path that ended at this solution: the representative first, then the others in path order.
        std::vector<PathView> Paths() const
        {
            std::vector<PathView> paths{ RepresentativePath() };
            for (std::size_t ii = 0; ii < result_->path_metadata_.size(); ++ii)
                if (ii != representative_ && result_->EndsAtFiniteSolution(ii)
                    && result_->ClusterRepresentative(ii) == std::optional<std::size_t>(representative_))
                    paths.push_back(PathView(*result_, ii));
            return paths;
        }

        /// \brief How many paths ended at it.  Only paths with the solution's target are counted:
        /// two paths that ended on different targets are never one solution.
        int Multiplicity() const { return Found().multiplicity; }

        /// \brief The values of the parameters the solution goes with: a solution is a solution of
        /// one member of the family, the target of the paths that ended at it.
        /// \return A value for each parameter symbol and each slice that has one.
        ParameterValues Parameters() const { return RepresentativePath().Parameters(); }

        /// \brief Whether the solution is real: whether its representative path's endpoint is.
        bool IsReal() const { return result_->path_metadata_[representative_].endpoint.is_real; }

        /// \brief Whether the solution is singular: multiple, or ill-conditioned.
        bool IsSingular() const { return Found().is_singular; }

        /// \brief Whether two views are of the same solution of the same result.
        bool operator==(SolutionView const& other) const
        {
            return result_ == other.result_ && representative_ == other.representative_;
        }

    private:
        friend class ZeroDimResult;

        SolutionView(ZeroDimResult const& result, std::size_t index, std::size_t representative)
            : result_(&result), index_(index), representative_(representative)
        {}

        /// What postprocessing found about this solution: it is kept with the representative path.
        SolutionMetaData const& Found() const { return result_->path_metadata_[representative_].solution; }

        ZeroDimResult const* result_;  ///< The result this views.
        std::size_t index_;            ///< Its place among the distinct finite solutions.
        std::size_t representative_;   ///< Its representative path's index.
    };

    /**
    \brief Some of a result's paths, in path order: `result_zd.Paths()`, or one of its views.

    Square brackets give the path at a PLACE in this view.  In `result_zd.Paths()` a path's place
    is its index; in a view of some paths it is not, and the path's Index() is still its own.
    */
    class PathsView
    {
    public:
        /// \brief Walks a PathsView, giving each path as a PathView.
        class Iterator
        {
        public:
            /// \brief The iterator at one place of one view.
            Iterator(PathsView const& view, std::size_t place) : view_(&view), place_(place) {}
            PathView operator*() const { return (*view_)[place_]; }               ///< The path at this place.
            Iterator& operator++() { ++place_; return *this; }                     ///< On to the next place.
            bool operator!=(Iterator const& other) const { return place_ != other.place_; }  ///< Whether two iterators are at different places.
        private:
            PathsView const* view_;  ///< The view being walked.
            std::size_t place_;      ///< The place in it.
        };

        /// \brief How many paths are in this view.
        std::size_t size() const { return some_ ? some_->size() : result_->path_metadata_.size(); }

        /// \brief Whether this view has no paths.
        bool empty() const { return size() == 0; }

        /// \brief The path at a place in this view.
        /// \throws InvalidArgument if the view has no such place.
        PathView operator[](std::size_t place) const
        {
            if (place >= size())
                throw InvalidArgument("there is no path at place " + std::to_string(place) + ": there are "
                                      + std::to_string(size()));
            return PathView(*result_, IndexAt(place));
        }

        Iterator begin() const { return Iterator(*this, 0); }        ///< The first place.
        Iterator end() const { return Iterator(*this, size()); }     ///< One past the last place.

        /// \brief The paths of this view that ended neither at a point nor cleanly at infinity.
        PathsView Failed() const { return Where(PathEnding::Failed); }

        /// \brief The paths of this view that ended at infinity.
        PathsView Infinite() const { return Where(PathEnding::Infinite); }

        /// \brief The paths of this view that ended at a finite point that is not a solution of the target.
        PathsView Nonsolutions() const { return Where(PathEnding::Nonsolution); }

        /// \brief The paths of this view that the solve was told not to track.
        PathsView NotSelected() const { return Where(PathEnding::NotSelected); }

    private:
        friend class ZeroDimResult;

        /// Every path of a result.  It keeps no list of them, so that reading one path of a
        /// result costs the same however many paths the result has.
        explicit PathsView(ZeroDimResult const& result) : result_(&result) {}

        /// Some paths of a result.
        PathsView(ZeroDimResult const& result, std::vector<std::size_t> indices)
            : result_(&result), some_(std::move(indices))
        {}

        /// The index of the path at a place of this view.
        std::size_t IndexAt(std::size_t place) const { return some_ ? (*some_)[place] : place; }

        /// The paths of this view that ended one way.
        PathsView Where(PathEnding ending) const
        {
            std::vector<std::size_t> kept;
            for (std::size_t place = 0; place < size(); ++place)
                if (result_->HowPathEnded(IndexAt(place)) == ending)
                    kept.push_back(IndexAt(place));
            return PathsView(*result_, std::move(kept));
        }

        ZeroDimResult const* result_;                    ///< The result this views.
        std::optional<std::vector<std::size_t>> some_;   ///< The indices of the paths of this view, ascending; empty for the view of every path.
    };

    /**
    \brief Some of a result's distinct finite solutions: `result_zd.Solutions()`, or one of its views.

    Square brackets give the solution at a PLACE in this view.  A solution's Index() is its place
    among all of the result's solutions, in every view.
    */
    class SolutionsView
    {
    public:
        /// \brief How many solutions are in this view.
        std::size_t size() const { return solutions_.size(); }

        /// \brief Whether this view has no solutions.
        bool empty() const { return solutions_.empty(); }

        /// \brief The solution at a place in this view.
        /// \throws InvalidArgument if the view has no such place.
        SolutionView operator[](std::size_t place) const
        {
            if (place >= solutions_.size())
                throw InvalidArgument("there is no solution at place " + std::to_string(place) + ": there are "
                                      + std::to_string(solutions_.size()));
            return solutions_[place];
        }

        auto begin() const { return solutions_.begin(); }  ///< The first solution.
        auto end() const { return solutions_.end(); }      ///< One past the last solution.

        /// \brief The real solutions of this view.
        SolutionsView Real() const { return Where([](SolutionView const& s){ return s.IsReal(); }); }

        /// \brief The solutions of this view that are not real.
        SolutionsView Nonreal() const { return Where([](SolutionView const& s){ return !s.IsReal(); }); }

        /// \brief The singular solutions of this view: multiple, or ill-conditioned.
        SolutionsView Singular() const { return Where([](SolutionView const& s){ return s.IsSingular(); }); }

        /// \brief The solutions of this view that are not singular.
        SolutionsView Nonsingular() const { return Where([](SolutionView const& s){ return !s.IsSingular(); }); }

        /// \brief The points of this view's solutions, in the user's coordinates, in this view's order.
        SolnCont<Vec<ComplexT>> Points() const
        {
            SolnCont<Vec<ComplexT>> points;
            for (auto const& solution : solutions_)
                points.push_back(solution.Point());
            return points;
        }

    private:
        friend class ZeroDimResult;

        explicit SolutionsView(std::vector<SolutionView> solutions) : solutions_(std::move(solutions)) {}

        /// The solutions of this view that a predicate keeps.
        template<typename Pred>
        SolutionsView Where(Pred keeps) const
        {
            std::vector<SolutionView> kept;
            for (auto const& solution : solutions_)
                if (keeps(solution))
                    kept.push_back(solution);
            return SolutionsView(std::move(kept));
        }

        std::vector<SolutionView> solutions_;  ///< The solutions of this view, in order of Index().
    };

    /// \brief Every path of the solve, in path order.
    PathsView Paths() const
    {
        return PathsView(*this);
    }

    /**
    \brief The distinct finite solutions of the solve: one for each set of paths that ended at the
    same point, in path order of their representatives.

    Nonsolutions and points at infinity are not among them: read those from Paths().Nonsolutions()
    and Paths().Infinite().
    */
    SolutionsView Solutions() const
    {
        std::vector<SolutionView> solutions;
        for (std::size_t ii = 0; ii < path_metadata_.size(); ++ii)
            if (IsDistinctFiniteSolution(ii))
                solutions.push_back(SolutionView(*this, solutions.size(), ii));
        return SolutionsView(std::move(solutions));
    }

    /**
    \brief The solution at a point: the one of this result's distinct finite solutions that \p point
    is, within a tolerance.

    The point is compared with each solution's point, relative to the points' size, as the grouping
    of endpoints into solutions compares (IsDistinct, ADR-0119).  What comes back is the solution,
    which says its multiplicity, its paths and their metadata.

    With DefaultPointMatchTolerance(), the solve's `final_tolerance`, a point taken from this
    result's own solutions matches itself and nothing else: two solutions of one target are at
    least SamePointTolerance() apart, which is larger (ADR-0056).  When the paths ended on
    different targets, one point may be a solution of two of them, and is then refused as any
    point that matches two solutions is.

    \param point The point, in the user's coordinates.
    \param tolerance The relative distance within which the point is a solution's point.
    \return The solution.
    \throws InvalidArgument if the point has another number of coordinates than a solution, if no
    solution matches, or if more than one does.
    */
    SolutionView SolutionAtPoint(Vec<ComplexT> const& point, NumErrorT tolerance) const
    {
        std::optional<SolutionView> found;
        for (auto const& solution : Solutions())
        {
            auto const of_the_solution = solution.Point();
            if (of_the_solution.size() != point.size())
                throw InvalidArgument("SolutionAtPoint: the point has " + std::to_string(point.size())
                                      + " coordinates, and a solution of this result has "
                                      + std::to_string(of_the_solution.size())
                                      + ".  Give the point in the user's coordinates");
            if (bertini::IsDistinct(of_the_solution, point, tolerance))
                continue;
            if (found)
                throw InvalidArgument("SolutionAtPoint: the point matches more than one solution within the tolerance, "
                                      "solutions " + std::to_string(found->Index()) + " and "
                                      + std::to_string(solution.Index()) + ".  Give a smaller tolerance"
                                      + (HasOneTarget() ? "" : "; the paths of this result ended on different "
                                         "targets, and one point may be a solution of two of them"));
            found = solution;
        }
        if (!found)
            throw InvalidArgument("SolutionAtPoint: no solution matches the point within the tolerance");
        return *found;
    }

    /// \brief The solution at a point, within DefaultPointMatchTolerance().  \see SolutionAtPoint(point, tolerance)
    /// \param point The point, in the user's coordinates.
    /// \return The solution.
    SolutionView SolutionAtPoint(Vec<ComplexT> const& point) const
    {
        return SolutionAtPoint(point, DefaultPointMatchTolerance());
    }

private:
    /// \brief The solution a path ended at, for PathView::Solution.
    /// \throws InvalidOperation if the path ended at none, saying how it ended.
    SolutionView SolutionAPathEndedAt(std::size_t path_index) const
    {
        auto const representative = ClusterRepresentative(path_index);
        if (!EndsAtFiniteSolution(path_index) || !representative || !EndsAtFiniteSolution(*representative))
            throw InvalidOperation("path " + std::to_string(path_index) + " ended at no solution: "
                                   + WhyThePathHasNoEndpoint(path_index));

        // the solution's place: how many distinct finite solutions come before its representative
        std::size_t place = 0;
        for (std::size_t ii = 0; ii < *representative; ++ii)
            if (IsDistinctFiniteSolution(ii))
                ++place;
        return SolutionView(*this, place, *representative);
    }

    /// \brief How one path of this solve ended, as Report() counts it: what PathView::HowItEnded says.
    PathEnding HowPathEnded(std::size_t path_index) const
    {
        return algorithm::HowPathEnded(path_metadata_[path_index]);
    }

    /**
    \brief Whether a path has an endpoint in the user's coordinates: what PathView::HasEndpoint says.

    A point at infinity has no user coordinates: dehomogenizing it divides by a homogenizing
    coordinate that is zero, or nearly, and gives meaningless numbers.  Its projective point is
    still in the internal coordinates, when the endgame reached it (security level 1).
    */
    bool HasEndpointInUserCoords(std::size_t path_index) const
    {
        return solutions_post_endgame_[path_index].size() != 0
            && HowPathEnded(path_index) != PathEnding::Infinite;
    }

    /// \brief In words, why a path has no endpoint in the user's coordinates, or ended at no solution.
    std::string WhyThePathHasNoEndpoint(std::size_t path_index) const
    {
        auto const& metadata = path_metadata_[path_index];
        std::ostringstream why;
        switch (HowPathEnded(path_index))
        {
            case PathEnding::Infinite:
                why << "it ended at infinity, and a point at infinity has no user coordinates";
                break;
            case PathEnding::NotSelected:
                why << "the solve was told not to track it";
                break;
            case PathEnding::Nonsolution:
                why << "it ended at a finite point that is not a solution of the target system";
                break;
            case PathEnding::Solution:
                why << "it ended at a solution";
                break;
            case PathEnding::Failed:
                if (metadata.pre_endgame.success_code != SuccessCode::Success)
                    why << "its track to the endgame boundary ended as " << metadata.pre_endgame.success_code;
                else
                    why << "its endgame ended as " << metadata.endgame.success_code;
                break;
        }
        return why.str();
    }

    /// \brief Whether the path was successful, finite and not a nonsolution.
    bool EndsAtFiniteSolution(std::size_t path_index) const
    {
        auto const& m = path_metadata_[path_index];
        return m.endgame.success_code == SuccessCode::Success && m.endpoint.is_finite && !m.endpoint.is_nonsolution;
    }

    /// \brief Whether the path is the representative of the cluster of a finite solution: one path for each of Solutions().
    bool IsDistinctFiniteSolution(std::size_t path_index) const
    {
        return EndsAtFiniteSolution(path_index) && path_metadata_[path_index].solution.is_solution_representative;
    }

    /// \brief The representative of the cluster the path belongs to; empty if the clusters were not formed.
    std::optional<std::size_t> ClusterRepresentative(std::size_t path_index) const
    {
        if (path_metadata_[path_index].solution.is_solution_representative)
            return path_index;
        if (path_index < cluster_representative_.size())
            return cluster_representative_[path_index];
        return std::nullopt;
    }

    template<typename, typename> friend struct HomotopySolver;   // the machine that fills it
    template<typename, typename> friend struct ZeroDimSolver;
    // the postprocessors that judge the endpoints and find the solutions among them, and set what they found
    template<typename C> friend void PostProcessEndgame(ZeroDimResult<C>& result_zd, PostProcessingConfig const& thresholds);
    template<typename C> friend void PostProcessEndpointsIntoSolutions(ZeroDimResult<C>& result_zd, PostProcessingConfig const& thresholds);
    // the answers a recorded solve writes, and the solutions a recall takes from them
    template<typename C> friend std::vector<boost::json::object> AnswersOfASolve(ZeroDimResult<C> const& result_zd,
        std::vector<std::size_t> const& target_values_place_of_path, std::size_t num_path_rows);
    template<typename C> friend void FindTheSolutionsTheAnswersSay(ZeroDimResult<C>& result_zd, records::RecordedAnswers const& answers,
        PostProcessingConfig const& thresholds);

    /// \brief The request for observers with this name, as it was when the solve began.
    /// \throws InvalidArgument if there is none.
    PathObserverRequest const& PathObserverRequestNamed(std::string const& name) const
    {
        for (auto const& request : path_observer_requests_)
            if (request.name == name)
                return request;
        throw InvalidArgument("no observer named '" + name + "' was asked for on each path in this solve");
    }

    /// \brief The request for observers with this id, as it was when the solve began.
    /// \throws InvalidArgument if there is none.
    PathObserverRequest const& PathObserverRequestWithId(std::size_t id) const
    {
        for (auto const& request : path_observer_requests_)
            if (request.id == id)
                return request;
        throw InvalidArgument("this key's observer was not asked for on each path in this solve");
    }

    std::string run_id_;                          ///< The id of the solve's ask, recorded or not.
    bool was_recorded_ = false;                   ///< Whether the solve's run is in a records directory.
    std::vector<PathObserverRequest> path_observer_requests_;   ///< The observers asked for on each path, as they were when the solve began.

    System target_system_;                               ///< The system the paths end on, as it was tracked: it turns an endpoint into the user's coordinates.
    NumErrorT final_tolerance_ = 0;               ///< The accuracy each endpoint was computed to.
    NumErrorT same_point_tolerance_ = 0;          ///< The distance within which two endpoints were taken as one solution.
    PostProcessingConfig post_processing_thresholds_;   ///< The thresholds the solutions were found with: what PostProcessEndgame was last given.

    SolnCont<Vec<ComplexT>> points_at_endgame_boundary_;            ///< For each path, its point at the endgame boundary, in the solver's internal coordinates; empty if it did not get there.
    SolnCont<Vec<ComplexT>> solutions_post_endgame_;                ///< For each path, its endpoint in the solver's internal coordinates; empty if it reached none.
    mutable SolnCont<Vec<ComplexT>> solutions_user_coords_;         ///< The endpoints in the user's coordinates, made at the first request.
    mutable bool solutions_user_coords_fresh_ = false;              ///< Whether solutions_user_coords_ is current.
    SolnCont<ZeroDimMetaDataT> path_metadata_;                      ///< For each path, its metadata, stage by stage.
    std::vector<std::size_t> cluster_representative_;               ///< For each path, the path that represents its solution's cluster; empty before the multiplicities are computed.
    MidpathCheckReport midpath_report_;                             ///< What the midpath check at the endgame boundary found.
    std::vector<std::vector<PathObserverSet>> path_observers_;      ///< For each path, the observers stored for each attempt at it, oldest first.
    unsigned long long num_recalled_ = 0;                           ///< Paths taken from records.
    bool stopped_early_ = false;                                    ///< Whether the solve was stopped partway.
    std::optional<tracking::AdaptivePrecisionBounds> adaptive_precision_bounds_used_;  ///< The adaptive-precision bounds the paths were tracked with; empty at fixed precision.
    std::optional<Gamma> gamma_used_;                                ///< The gamma of the homotopy; empty only for a homotopy the caller built as a system, and then GammaUsed() refuses.
    bool knows_its_start_ = false;                                   ///< Whether the solver knew the homotopy's start system.
    ParameterValues start_parameters_;                               ///< The values of the parameters at the start.
    bertini::MovingParameters moved_parameters_;                     ///< What moved between the start and the target.
    std::string start_system_digest_;                                ///< The start system's content digest, as hex.
    std::string start_run_id_;                                       ///< The run the start points came from; empty for points given bare.
    std::vector<std::size_t> start_indices_;                         ///< Each path's start point's index in its set; empty when path k started at point k.
    std::vector<std::uint64_t> random_stream_keys_;                  ///< Each path's random stream key; empty when each path's key is its index.
    ParameterValuesPerPath start_parameters_per_path_;              ///< For each path, every parameter's value at its start; empty unless the solve gave each path its own values.
    ParameterValuesPerPath target_parameters_per_path_;              ///< For each path, every parameter's value at its target; empty unless the solve gave each path its own values.
    std::vector<std::size_t> target_of_path_;                        ///< For each path, the lowest index of a path with the same target values; empty unless the solve gave each path its own values.
    bool has_one_start_ = true;                                      ///< Whether every path had the same start values.

    /// Refuse to say one thing for the whole result when its paths ended on different targets.
    void RequireOneTarget(std::string const& what) const
    {
        if (!HasOneTarget())
            throw InvalidOperation("the paths of this solve ended on different targets, so the result has no one answer for "
                                   + what + ".  Ask a path or a solution: result_zd.Paths()[k].Parameters(), "
                                   "result_zd.Solutions()[k].Parameters()");
    }

    /// Refuse to say one thing for the whole result when its paths had different start values.
    void RequireOneStart(std::string const& what) const
    {
        if (!HasOneStart())
            throw InvalidOperation("the paths of this solve had different start values, so the result has no one answer for "
                                   + what + ".  Ask a path: result_zd.Paths()[k].StartParameters()");
    }

    /// Refuse to say what the start was when the solver did not know it.
    void RequireItsStart() const
    {
        if (!knows_its_start_)
            throw InvalidOperation("the homotopy of this solve was a system you built, so the solve cannot say what it "
                                   "started from: its start system, the values there, and what moved");
    }
    unsigned long long num_never_started_ = 0;                      ///< Paths never begun, because the solve stopped.
};


/**
\brief Judge one path's endpoint against thresholds: whether it is finite, and whether it is real.
Sets the path's EndpointMetaData, and needs no other path.

An endpoint is finite when the infinity norm of its dehomogenized coordinates is at most
`endpoint_finite_threshold`: the measurement the endgames' `Security::max_norm` divergence test
makes (System::InfinityNormOfDehomogenized), so the verdict can never contradict the endgame's own.
A path the endgame already saw diverge (`GoingToInfinity`, `SecurityMaxNormReached`) is taken as
infinite without measuring.  A finite endpoint is real when the infinity norm of the imaginary parts
of its dehomogenized coordinates is at most `real_threshold` times max(1, its size) (System::IsReal,
ADR-0107).  A path whose endgame failed in any other way is neither finite nor real.  At infinity
the user's coordinates do not exist, so the endgame's measures in them are withdrawn (b2#653).

What this finds replaces what an earlier judgment found, except whether the endpoint is a
nonsolution, which is kept as it was: only the solver that squared up an over-determined system can
decide it.

\param path What is known of the path.  Its endgame's success code says whether there is an
endpoint to judge.  Its `endpoint` is set here, and for an endpoint at infinity its endgame's
measures in the user's coordinates are withdrawn.
\param endpoint The path's endpoint, in the solver's internal coordinates.  It is read only when the
endgame succeeded.
\param target The system the path ended on.  It renders both verdicts, since it is what knows which
of its coordinates the questions are about (b2#403).
\param thresholds The thresholds to judge with: `endpoint_finite_threshold` and `real_threshold`.
*/
template<typename ComplexT>
void PostProcessEndpoint(ZeroDimMetaData<ComplexT>& path, Vec<ComplexT> const& endpoint,
                         System const& target, PostProcessingConfig const& thresholds)
{
    bool const is_nonsolution = path.endpoint.is_nonsolution;
    path.endpoint = EndpointMetaData{};
    path.endpoint.is_nonsolution = is_nonsolution;

    if (path.endgame.success_code == SuccessCode::GoingToInfinity ||
        path.endgame.success_code == SuccessCode::SecurityMaxNormReached)
    {
        path.endpoint.is_finite = false; // the endgame already decided this path diverges
        return;
    }
    if (path.endgame.success_code != SuccessCode::Success)
        return;              // failed otherwise: not finite or real

    path.endpoint.is_finite = target.IsFinite(endpoint, thresholds.endpoint_finite_threshold);
    if (path.endpoint.is_finite)
        path.endpoint.is_real = target.IsReal(endpoint, thresholds.real_threshold);
    else    // at infinity the user's coordinates, and so what is measured in them, do not exist (b2#653)
    {
        path.endgame.condition_number_user_coords = std::numeric_limits<NumErrorT>::quiet_NaN();
        path.endgame.singular_values_user_coords.resize(0);
    }
}


/**
\brief Group the finite endpoints of a solve's paths into solutions, and set every path's
SolutionMetaData: the multiplicity of the solution it ended at, whether it is that solution's
representative, and whether the solution is singular.

It reads which endpoints are finite from each path's EndpointMetaData, which PostProcessEndpoint
sets, and leaves that struct as it found it.  What this finds replaces what an earlier grouping found.

Two finite endpoints are one solution when the infinity norm of the difference of their
*dehomogenized* coordinates is below `final_tolerance * same_point_tolerance_multiplier`, relative to
max(1, their size), or when a chain of such pairs joins them (GroupSamePoints).  Comparing the user's
coordinates, and not the internal ones, which carry the homogenizing variable and the patch's
scaling, is essential.  When the solve gave each path its own values, only endpoints of paths with
the same target values are compared: they solve the same member of the family, and two paths that
ended on different targets are two solutions however close their endpoints (ZeroDimResult::HasOneTarget).
Every path of a solution has the solution's multiplicity, and the one with
the lowest index is its representative.  As in Bertini 1, a solution is singular when it has more
than one path, or when the condition number at the endpoint, in the solver's internal coordinates,
exceeds `condition_number_threshold` (the tracker's running estimate is never used: see
HomotopySolver::EndpointSpectralConditionNumber).

\param result_zd The result whose endpoints to group; its `final_tolerance` is the one the endpoints
were computed to.  Its same-point tolerance is set here from \p thresholds.
\param thresholds The thresholds to group with: `same_point_tolerance_multiplier` and
`condition_number_threshold`.
*/
template<typename ComplexT>
void PostProcessEndpointsIntoSolutions(ZeroDimResult<ComplexT>& result_zd, PostProcessingConfig const& thresholds)
{
    auto& metadata = result_zd.path_metadata_;
    auto const& endpoints = result_zd.solutions_post_endgame_;
    System const& target = result_zd.target_system_;
    auto const num_paths = metadata.size();

    for (auto& path : metadata)
        path.solution = SolutionMetaData{};

    // the solutions, and their multiplicities
    result_zd.same_point_tolerance_ = result_zd.final_tolerance_ * thresholds.same_point_tolerance_multiplier;

    std::vector<Vec<ComplexT>> user_points(num_paths);
    std::vector<char> eligible(num_paths, 0);
    for (std::size_t ii = 0; ii < num_paths; ++ii)
        if (metadata[ii].endgame.success_code == SuccessCode::Success && metadata[ii].endpoint.is_finite)
        {
            user_points[ii] = target.DehomogenizePoint(endpoints[ii]);
            eligible[ii] = 1;
        }

    // endpoints of one target are grouped together, and two targets are never mixed
    result_zd.cluster_representative_ = GroupSamePoints(user_points, eligible, result_zd.same_point_tolerance_,
                                                        result_zd.target_of_path_);

    std::vector<int> cluster_size(num_paths, 0);
    for (auto representative : result_zd.cluster_representative_)
        ++cluster_size[representative];

    for (std::size_t ii = 0; ii < num_paths; ++ii)
    {
        metadata[ii].solution.multiplicity = cluster_size[result_zd.cluster_representative_[ii]];
        metadata[ii].solution.is_solution_representative = (result_zd.cluster_representative_[ii] == ii);
    }

    // singular
    for (auto& path : metadata)
        if (path.endgame.success_code == SuccessCode::Success)
            path.solution.is_singular = (path.solution.multiplicity > 1)
                                     || (path.endgame.condition_number_internal_coords > thresholds.condition_number_threshold);
}


/**
\brief Find the solutions among the endpoints of a solve's paths: judge each endpoint finite or not,
and real or not, with PostProcessEndpoint on every path; then group the finite ones into solutions
and decide each solution's multiplicity and whether it is singular, with
PostProcessEndpointsIntoSolutions.  Sets each path's EndpointMetaData and SolutionMetaData.

Every solve runs it.  It works in place, so to keep a result as it was, copy it first and
postprocess the copy.  That is how the solutions are found again under other thresholds without
tracking again.

Whether an endpoint is a nonsolution is kept as it was: only the solver that squared up an
over-determined system can decide it.

\param result_zd The result whose endpoints to postprocess; its `final_tolerance` is the one the
endpoints were computed to.  It keeps \p thresholds (ZeroDimResult::PostProcessingThresholds), and
its same-point tolerance is set from them.
\param thresholds The thresholds to judge and group with.
*/
template<typename ComplexT>
void PostProcessEndgame(ZeroDimResult<ComplexT>& result_zd, PostProcessingConfig const& thresholds)
{
    result_zd.post_processing_thresholds_ = thresholds;

    // The endpoints in the user's coordinates are made once and kept, and a path has one there only
    // while its endpoint is finite (PathView::HasEndpoint).  The verdicts below may change which
    // endpoints are finite, so what was kept is made again at the next request.
    result_zd.solutions_user_coords_fresh_ = false;

    for (std::size_t ii = 0; ii < result_zd.path_metadata_.size(); ++ii)
        PostProcessEndpoint(result_zd.path_metadata_[ii], result_zd.solutions_post_endgame_[ii],
                            result_zd.target_system_, thresholds);

    PostProcessEndpointsIntoSolutions(result_zd, thresholds);
}


/**
\brief The answers of a solve, as its run's file holds them (records/answers.hpp): a header line, then
one line for each target, in order of the target's first path.

The header says the thresholds the verdicts used, how many paths ended each way (HowPathEnded), how
many solutions there are, whether the solve is complete (IsComplete), and how many rows the paths file
had, so that rows appended later are known not to be answered.  A target's line names its values by
their place among the run's sets of values, and holds its solutions, each with its index among the
result's solutions, its point in the user's coordinates, its multiplicity, whether it is real and
singular, its representative's condition number and accuracy estimate in the user's coordinates, and
the paths of its group with its representative; then its other paths, by how they ended: those at
infinity and those that failed as lists, and those at a nonsolution as the groups the grouping found.
Numbers are exact, as the paths file writes them.

\param result_zd The result, after the solutions were found among its endpoints.
\param target_values_place_of_path For each path, the place of its target values among the run's sets
of values; empty for a solve of a system with no parameters.
\param num_path_rows How many rows the run's paths file has.
\return The lines.
*/
template<typename ComplexT>
std::vector<boost::json::object> AnswersOfASolve(ZeroDimResult<ComplexT> const& result_zd,
                                                 std::vector<std::size_t> const& target_values_place_of_path,
                                                 std::size_t num_path_rows)
{
    auto const& metadata = result_zd.path_metadata_;
    auto const num_paths = metadata.size();
    auto const representative = [&result_zd](std::size_t path)
    {
        return path < result_zd.cluster_representative_.size() ? result_zd.cluster_representative_[path] : path;
    };
    auto const indices = [](std::vector<std::size_t> const& paths)
    {
        boost::json::array out;
        for (auto const path : paths)
            out.emplace_back(static_cast<std::uint64_t>(path));
        return out;
    };

    // the targets, in order of their first path, and the place of each path's
    std::vector<std::size_t> target_of_path(num_paths, 0), first_path_of_target;
    std::map<std::size_t, std::size_t> place_of_label;
    for (std::size_t path = 0; path < num_paths; ++path)
    {
        auto const label = result_zd.target_of_path_.empty() ? 0 : result_zd.target_of_path_[path];
        auto const [found, is_new] = place_of_label.emplace(label, first_path_of_target.size());
        if (is_new)
            first_path_of_target.push_back(path);
        target_of_path[path] = found->second;
    }

    // the groups of endpoints the grouping found, each by its representative, in path order
    std::vector<std::vector<std::size_t>> group_of(num_paths);
    for (std::size_t path = 0; path < num_paths; ++path)
        if (metadata[path].endgame.success_code == SuccessCode::Success && metadata[path].endpoint.is_finite)
            group_of[representative(path)].push_back(path);

    auto const num_targets = first_path_of_target.size();
    std::vector<boost::json::array> solutions(num_targets), nonsolutions(num_targets);
    std::vector<std::vector<std::size_t>> infinite(num_targets), failed(num_targets);
    std::map<PathEnding, std::uint64_t> num_ending;
    std::uint64_t num_solutions = 0;
    for (std::size_t path = 0; path < num_paths; ++path)
    {
        auto const ending = result_zd.HowPathEnded(path);
        ++num_ending[ending];
        auto const target = target_of_path[path];
        if (ending == PathEnding::Infinite)
            infinite[target].push_back(path);
        else if (ending == PathEnding::Failed || ending == PathEnding::NotSelected)
            failed[target].push_back(path);
        if (group_of[path].empty())
            continue;           // not a group's representative
        if (!result_zd.IsDistinctFiniteSolution(path))
        {
            nonsolutions[target].push_back(indices(group_of[path]));
            continue;
        }
        auto const& m = metadata[path];
        solutions[target].push_back(boost::json::object{
            {"index", num_solutions++},
            {"point", records::EncodePoint(result_zd.Paths()[path].Endpoint())},
            {"multiplicity", m.solution.multiplicity},
            {"is_real", m.endpoint.is_real},
            {"is_singular", m.solution.is_singular},
            {"condition_number_user_coords", records::ExactDoubleText(static_cast<double>(m.endgame.condition_number_user_coords))},
            {"accuracy_estimate_user_coords", records::ExactDoubleText(static_cast<double>(m.endgame.accuracy_estimate_user_coords))},
            {"paths", indices(group_of[path])},
            {"representative", static_cast<std::uint64_t>(path)}});
    }

    std::vector<boost::json::object> lines;
    lines.push_back({{"kind", records::AnswersLineKind},
                     {"run", result_zd.RunId()},
                     {"thresholds", records::ThresholdsAsJson(result_zd.post_processing_thresholds_,
                                                              static_cast<double>(result_zd.final_tolerance_))},
                     {"num_paths", static_cast<std::uint64_t>(num_paths)},
                     {"num_path_rows", static_cast<std::uint64_t>(num_path_rows)},
                     {"paths_by_ending", {{"solution", num_ending[PathEnding::Solution]},
                                          {"nonsolution", num_ending[PathEnding::Nonsolution]},
                                          {"infinite", num_ending[PathEnding::Infinite]},
                                          {"failed", num_ending[PathEnding::Failed] + num_ending[PathEnding::NotSelected]}}},
                     {"num_solutions", num_solutions},
                     {"is_complete", result_zd.IsComplete()},
                     {"num_targets", static_cast<std::uint64_t>(num_targets)}});
    for (std::size_t target = 0; target < num_targets; ++target)
    {
        boost::json::object line{{"kind", records::TargetLineKind}, {"place", static_cast<std::uint64_t>(target)}};
        if (!target_values_place_of_path.empty())
            line["parameter_values"] = static_cast<std::uint64_t>(target_values_place_of_path.at(first_path_of_target[target]));
        line["solutions"] = std::move(solutions[target]);
        boost::json::object no_solution;
        if (!infinite[target].empty())
            no_solution["infinite"] = indices(infinite[target]);
        if (!failed[target].empty())
            no_solution["failed"] = indices(failed[target]);
        if (!nonsolutions[target].empty())
            no_solution["nonsolution"] = std::move(nonsolutions[target]);
        line["paths_with_no_solution"] = std::move(no_solution);
        lines.push_back(std::move(line));
    }
    return lines;
}


/**
\brief Find the solutions among a recalled solve's endpoints as its recorded answers say, comparing no
pair of endpoints: what PostProcessEndgame does, with the grouping read and not computed.

Each path's EndpointMetaData is computed again from its endpoint (PostProcessEndpoint), which is cheap.
The grouping is read: every path of a solution of the answers takes that solution's multiplicity and
whether it is singular, and its representative; every path of a group at a nonsolution takes the
group's size as its multiplicity, and its first path as its representative.  A path in no group is
its own representative with multiplicity 1.  A path that is not a solution's is singular as
PostProcessEndpointsIntoSolutions decides: when its group has more than one path, or its condition
number exceeds the threshold.

\param result_zd The result of a solve that recalled every path.
\param answers The run's answers, whose thresholds are \p thresholds.
\param thresholds The thresholds of the solve.
\throws ParseError when the answers name a path the result does not have, or one path twice.
*/
template<typename ComplexT>
void FindTheSolutionsTheAnswersSay(ZeroDimResult<ComplexT>& result_zd, records::RecordedAnswers const& answers,
                                   PostProcessingConfig const& thresholds)
{
    result_zd.post_processing_thresholds_ = thresholds;
    result_zd.solutions_user_coords_fresh_ = false;
    result_zd.same_point_tolerance_ = result_zd.final_tolerance_ * thresholds.same_point_tolerance_multiplier;

    auto& metadata = result_zd.path_metadata_;
    auto const num_paths = metadata.size();
    for (std::size_t ii = 0; ii < num_paths; ++ii)
        PostProcessEndpoint(metadata[ii], result_zd.solutions_post_endgame_[ii], result_zd.target_system_, thresholds);

    for (auto& path : metadata)
        path.solution = SolutionMetaData{};
    result_zd.cluster_representative_.resize(num_paths);
    for (std::size_t ii = 0; ii < num_paths; ++ii)
        result_zd.cluster_representative_[ii] = ii;

    std::vector<char> is_named(num_paths, 0);
    auto const path_named = [&](boost::json::value const& v)
    {
        auto const path = boost::json::value_to<std::size_t>(v);
        if (path >= num_paths)
            throw ParseError("the answers of run " + result_zd.RunId() + " name path " + std::to_string(path)
                             + ", and the run has " + std::to_string(num_paths));
        if (is_named[path])
            throw ParseError("the answers of run " + result_zd.RunId() + " name path " + std::to_string(path) + " twice");
        is_named[path] = 1;
        return path;
    };
    auto const is_ill_conditioned = [&](std::size_t path)
    {
        return metadata[path].endgame.condition_number_internal_coords > thresholds.condition_number_threshold;
    };

    for (auto const& target : answers.targets)
    {
        for (auto const& said : target.at("solutions").as_array())
        {
            auto const& solution = said.as_object();
            auto const representative = boost::json::value_to<std::size_t>(solution.at("representative"));
            auto const multiplicity = boost::json::value_to<int>(solution.at("multiplicity"));
            bool const is_singular = solution.at("is_singular").as_bool();
            for (auto const& v : solution.at("paths").as_array())
            {
                auto const path = path_named(v);
                result_zd.cluster_representative_[path] = representative;
                metadata[path].solution.multiplicity = multiplicity;
                metadata[path].solution.is_solution_representative = path == representative;
                metadata[path].solution.is_singular = is_singular;
            }
        }
        auto const& no_solution = target.at("paths_with_no_solution").as_object();
        if (auto const* groups = no_solution.if_contains("nonsolution"))
            for (auto const& group : groups->as_array())
            {
                auto const& paths = group.as_array();
                auto const representative = boost::json::value_to<std::size_t>(paths.at(0));
                for (auto const& v : paths)
                {
                    auto const path = path_named(v);
                    result_zd.cluster_representative_[path] = representative;
                    metadata[path].solution.multiplicity = static_cast<int>(paths.size());
                    metadata[path].solution.is_solution_representative = path == representative;
                    metadata[path].solution.is_singular = paths.size() > 1 || is_ill_conditioned(path);
                }
            }
    }

    // a path in no group: its own, and singular only when ill-conditioned
    for (std::size_t ii = 0; ii < num_paths; ++ii)
        if (!is_named[ii] && metadata[ii].endgame.success_code == SuccessCode::Success)
            metadata[ii].solution.is_singular = is_ill_conditioned(ii);
}


/**
\brief A result's distinct finite solutions as the start of another solve: their points in the user's
coordinates, each solution's index, the result's run id, the values of the parameters they go with,
and the random stream key of each solution's representative path.
\param result The result.
\return The start set.
*/
template<typename ComplexT>
StartSet<ComplexT> MakeStartSet(ZeroDimResult<ComplexT> const& result)
{
    StartSet<ComplexT> start;
    for (auto const& solution : result.Solutions())
    {
        start.points.push_back(solution.Point());
        start.indices.push_back(solution.Index());
        start.random_stream_keys.push_back(solution.RepresentativePath().RandomStreamKey());
    }
    start.run_id = result.RunId();
    start.parameters = result.Parameters();
    return start;
}


/**
\brief The continuation engine -- track a set of start points through a (caller-owned) homotopy,
run the endgame, classify the endpoints, report.  See the forward-declare doc above.
*/
        template<typename TrackerType, typename SystemType>
        struct HomotopySolver :
                            public virtual AnyZeroDim,
                            public detail::Configured<
                                typename AlgoTraits< HomotopySolver<TrackerType, SystemType>>::NeededConfigs>
        {
            // these usings are for getters in python
            using TrackerT          = TrackerType;   ///< The path-tracker type.
            using EndgameSelectionT = endgame::EndgameSelection<TrackerType>;  ///< The endgames this solver can run, one held at a time.
            using SystemT           = SystemType;    ///< The system type.
            // the engine sees the start system only through the polymorphic base
            using StartSystemT       = bertini::start_system::StartSystem;  ///< The start-system type (seen polymorphically).
            using StartSystemBaseT   = bertini::start_system::StartSystem;  ///< The start-system base type.

            // This engine emits its lifecycle events on the AnyZeroDim base, so a
            // single observer type can watch any templated solver.  Accept observers
            // declared for AnyZeroDim (in addition to the exact concrete type).
            bool ObservableIsA(std::type_index t) const override
            {
                return Observable::ObservableIsA(t) || t == std::type_index(typeid(AnyZeroDim));
            }




/// a bunch of using statements to reduce typing.
            using BaseComplexT  = typename tracking::TrackerTraits<TrackerType>::BaseComplexT;  ///< The complex number type of the tracker.
            using BaseRealT     = typename tracking::TrackerTraits<TrackerType>::BaseRealT;     ///< The real number type of the tracker.

            using PrecisionConfig   = typename tracking::TrackerTraits<TrackerType>::PrecisionConfig;  ///< The tracker's precision-configuration type.

            using SolnIndT          = typename SolnCont<BaseComplexT>::size_type;  ///< Index type for solutions/paths.


            /// The Configured base storing this solver's configuration structs.
            using Config = detail::Configured<
                                typename AlgoTraits<HomotopySolver<TrackerType, SystemType>>::NeededConfigs>;

            /// Retrieve a stored configuration struct by type (inherited from Configured).  The solver
            /// holds every setting, the tracker's and those of every endgame included.
            using Config::Get;

            /**
            \brief Set a configuration struct of type \p T on the solver, give it to the tracker or
            the selected endgame if that reads it, and put in place the endgame
            ZeroDimConfig::endgame selects.

            The solver's settings are the only ones.  The tracker and the selected endgame have
            copies of those they read, kept up to date here, and the solver hands out neither:
            a tracker or an endgame made alone is configured by whoever made it.

            A fixed precision is a number of digits, and the solver's FixedPrecisionConfig always
            holds the precision in effect: the tracker adopts one given here at once (a double
            tracker refuses any but 16), and 0 is refused.

            \param t The new value of the configuration.
            \throws InvalidArgument for a fixed precision of 0, or one a double tracker cannot take.
            */
            template<typename T>
            void Set(T const& t)
            {
                if constexpr (std::is_same_v<T, PrecisionConfig> && !tracking::TrackerTraits<TrackerType>::IsAdaptivePrec)
                {
                    if (t.precision == 0)
                        throw InvalidArgument("a fixed precision is a number of digits, and 0 is none: give the precision "
                                              "to track at");
                    tracker_.PrecisionSetup(t);      // refuses before anything is stored, for a double tracker
                }
                Config::Set(t);
                if constexpr (ListHas<T>(typename tracking::TrackerTraits<TrackerType>::NeededConfigs{}))
                    tracker_.template Set<T>(t);
                std::visit([&t](auto& selected)
                {
                    if constexpr (EndgameReads<std::decay_t<decltype(selected)>, T>())
                        selected.Set(t);
                }, endgame_);
                PutTheSelectedEndgameInPlace();
            }

        private:

            /// \brief Whether endgame type \p EndgameT reads config \p ConfigT.
            template<typename EndgameT, typename ConfigT>
            static constexpr bool EndgameReads()
            {
                return ListHas<ConfigT>(typename endgame::AlgoTraits<EndgameT>::NeededConfigs{});
            }

            /// \brief Whether \p ConfigT is one of the types of a type list.
            template<typename ConfigT, typename... Ts>
            static constexpr bool ListHas(detail::TypeList<Ts...>)
            {
                return (std::is_same_v<ConfigT, Ts> || ...);
            }

        public:


            using Tolerances = TolerancesConfig;          ///< Tolerances configuration type.
            using PostProcessing = PostProcessingConfig;  ///< Post-processing configuration type.
            using ZeroDimConf = ZeroDimConfig;            ///< Zero-dim configuration type.
            using AutoRetrack = AutoRetrackConfig;        ///< Auto-retrack configuration type.


            using ZeroDimMetaDataT = ZeroDimMetaData<BaseComplexT>;  ///< What is known of one path, stage by stage.
            using ResultT = ZeroDimResult<BaseComplexT>;             ///< What a solve returns.

            // --- what the solver tracks --------------------------------------------------------
            // The solver keeps its homotopy and its target for as long as it lives: one solver
            // serves many solves.  Where the paths start is not the solver's: each solve is given
            // its start points, and they are the solver's only while that solve runs.
            // ZeroDimSolver, which builds a start system of its own, is the exception: it builds its
            // systems when it solves, and when an accessor asks for them before a solve
            // (BuildTheSystemsOfTheSolveItWouldRunNow), so where its paths start is set from a
            // const accessor too, and is mutable.
        protected:
            std::shared_ptr<const SystemType> target_system_;         ///< The system the paths end on.
            std::shared_ptr<const SystemType> homotopy_;              ///< The homotopy the paths are tracked along.
            mutable const StartSystemBaseT*   start_system_ = nullptr; ///< Where the paths start: the start points of the solve in progress, or ZeroDimSolver's own start system once built.

            /// \brief Take \p start as where the paths start, and count its points.
            /// \param start The start system; it must outlive the solve.
            void StartFrom(StartSystemBaseT const& start) const
            {
                start_system_     = &start;
                num_start_points_ = start.NumStartPoints();
            }

            /**
            \brief For a solver that builds its systems when it solves (ZeroDimSolver): outside a solve,
            build those of the solve it would run now, under the seed that solve would derive, unless
            they are built under that seed already.  Every accessor of the systems calls it first.
            A solver given its homotopy builds nothing, and this does nothing.
            */
            virtual void BuildTheSystemsOfTheSolveItWouldRunNow() const {}

            /**
            \brief The kind of start system this solver builds when it solves, as its ask says it.
            \return The kind (a start system's `kind`); empty for a solver given its homotopy.
            */
            virtual std::optional<std::string> StartSystemItBuilds() const { return std::nullopt; }

            /// \brief Gives a solve its start points, and takes them back when the solve ends.
            struct StartsFromForOneSolve
            {
                HomotopySolver& solver_;   ///< The solver that is solving.

                /// \brief Give \p solver the start points of the solve that is beginning.
                /// \param solver The solver.
                /// \param start Where its paths start.
                StartsFromForOneSolve(HomotopySolver& solver, StartSystemBaseT const& start) : solver_(solver)
                {
                    solver_.StartFrom(start);
                }
                /// \brief The solve is over: the solver has no start points.
                ~StartsFromForOneSolve() { solver_.start_system_ = nullptr; }

                StartsFromForOneSolve(StartsFromForOneSolve const&) = delete;
                StartsFromForOneSolve& operator=(StartsFromForOneSolve const&) = delete;
            };

            /**
            \brief Gives a solve the settings some of its paths run with, and takes them back when
            the solve ends, when it also puts the solver's own settings back on its tracker and
            its endgame.
            */
            struct SettingsPerPathForOneSolve
            {
                HomotopySolver& solver_;   ///< The solver that is solving.

                /// \brief Give \p solver the settings of the solve that is beginning.
                /// \param solver The solver.
                /// \param settings_per_path The settings, as the solve was given them.
                SettingsPerPathForOneSolve(HomotopySolver& solver, SettingsPerPath const& settings_per_path) : solver_(solver)
                {
                    solver_.settings_per_path_.clear();
                    solver_.settings_entries_by_path_.clear();
                    for (auto const& some : settings_per_path)
                    {
                        if (some.paths.empty())
                            continue;   // settings for no path decide nothing
                        for (auto const path : some.paths)
                        {
                            auto& entries = solver_.settings_entries_by_path_[static_cast<SolnIndT>(path)];
                            if (entries.empty() || entries.back() != solver_.settings_per_path_.size())
                                entries.push_back(solver_.settings_per_path_.size());
                        }
                        solver_.settings_per_path_.push_back(some);
                    }
                }
                /// \brief The solve is over: no path has settings of its own, and the solver's
                /// tracker and endgame have the solver's again.
                ~SettingsPerPathForOneSolve()
                {
                    solver_.settings_per_path_.clear();
                    solver_.settings_entries_by_path_.clear();
                    try { solver_.GiveThePartsTheSolversSettings(); } catch (...) {}
                }

                SettingsPerPathForOneSolve(SettingsPerPathForOneSolve const&) = delete;
                SettingsPerPathForOneSolve& operator=(SettingsPerPathForOneSolve const&) = delete;
            };

            /**
            \brief Keeps the start provenance declared for a solve (SetRecordedStartProvenance) for
            that solve alone: it is forgotten when the solve ends, however the solve ends, so a
            later solve records only what is declared for it (b2#699).
            */
            struct StartProvenanceForOneSolve
            {
                HomotopySolver& solver_;   ///< The solver that is solving.

                /// \brief Keep what was declared for the solve that is beginning.
                /// \param solver The solver.
                explicit StartProvenanceForOneSolve(HomotopySolver& solver) : solver_(solver) {}
                /// \brief The solve is over: no start provenance is declared.
                ~StartProvenanceForOneSolve() { solver_.records_start_refs_.clear(); }

                StartProvenanceForOneSolve(StartProvenanceForOneSolve const&) = delete;
                StartProvenanceForOneSolve& operator=(StartProvenanceForOneSolve const&) = delete;
            };

            /// \brief What a solve that gives each path its own start and target keeps while it runs.
            struct ValuesPerPath
            {
                ParameterValuesPerPath every_value_at_the_start;    ///< For each path, every parameter's value at its start.
                ParameterValuesPerPath every_value_at_the_target;   ///< For each path, every parameter's value at its target.
                std::vector<std::size_t> homotopy_of_path;          ///< For each path, the lowest index of a path with the same start and the same target.
                std::vector<std::size_t> target_of_path;            ///< For each path, the lowest index of a path with the same target.
                bool has_one_start = true;                          ///< Whether every path has the same start values.
                ParameterValuesPerPath const* start_values_as_given = nullptr;    ///< The start values of each path as the solve was given them.
                ParameterValuesPerPath const* target_values_as_given = nullptr;   ///< The target values of each path as the solve was given them.
                std::string digest_of_the_values_of_each_path;      ///< SHA-256, as hex, over the digests of each distinct start and target and each path's place among them: what is asked, with no gamma.
                /// For the first path of each homotopy, the ContentDigest() of its start values and of its target values, as hex; empty strings at the other indices.
                std::vector<std::pair<std::string, std::string>> digests_of_the_values_of_homotopy;
                /// At adaptive precision, for the first path of each homotopy, the tracker's config with its auto bounds worked out from that homotopy: every path along it tracks with it.  Empty at the other indices, and at fixed precision.
                std::vector<std::optional<tracking::AdaptiveMultiplePrecisionConfig>> adaptive_precision_of_homotopy;
                SystemType target_of_the_path;                     ///< The system the path a serial solve is tracking ends on.
            };

            /**
            \brief In a solve that gives each path its own start and target, once the solve's gamma is in
            place on \p homotopy: work out the auto adaptive-precision bounds of each homotopy some path
            has, from the stream a solve works its bounds out from.
            \param homotopy The solver's parameter homotopy, with the solve's gamma.
            */
            void WorkOutTheHomotopyOfEachPath(ParameterHomotopy const& homotopy)
            {
                auto& values = *values_per_path_;
                auto const num_paths = values.homotopy_of_path.size();
                values.adaptive_precision_of_homotopy.assign(num_paths, std::nullopt);
                if constexpr (tracking::TrackerTraits<TrackerType>::IsAdaptivePrec)
                {
                    ParameterHomotopy trial(homotopy);
                    for (std::size_t path = 0; path < num_paths; ++path)
                        if (values.homotopy_of_path[path] == path)
                        {
                            trial.SetStartAndTarget((*values.start_values_as_given)[path], (*values.target_values_as_given)[path]);
                            KeepsTheThreadStream const keeps_the_stream;
                            ReseedThisThread(stream_key_of_the_bounds_estimate_);
                            values.adaptive_precision_of_homotopy[path] =
                                tracker_.template Get<tracking::AdaptiveMultiplePrecisionConfig>()
                                    .WithAutoBoundsWorkedOutFrom(trial.AsSystem());
                        }
                }
            }

            std::optional<ValuesPerPath> values_per_path_;   ///< Present during a solve that gives each path its own start and target.

            /// \brief Marks a solve as one that gives each path its own start and target, until the solve ends.
            struct ValuesPerPathForOneSolve
            {
                HomotopySolver& solver_;   ///< The solver that is solving.

                /// \brief The solve is beginning: \p solver has a place for its paths' values.
                /// \param solver The solver.
                explicit ValuesPerPathForOneSolve(HomotopySolver& solver) : solver_(solver)
                {
                    solver_.values_per_path_.emplace();
                }
                /// \brief The solve is over: no path has values of its own.
                ~ValuesPerPathForOneSolve() { solver_.values_per_path_.reset(); }

                ValuesPerPathForOneSolve(ValuesPerPathForOneSolve const&) = delete;
                ValuesPerPathForOneSolve& operator=(ValuesPerPathForOneSolve const&) = delete;
            };

            /**
            \brief Everything one path runs with: the solver's settings, with what
            `settings_per_path` gives this path in their place, and with what a re-track after a
            crossing tightens.
            */
            struct SettingsOfOnePath
            {
                tracking::SteppingConfig stepping;      ///< The stepping settings, to the endgame boundary.
                tracking::NewtonConfig newton;          ///< The Newton corrector's settings, to the endgame boundary.
                tracking::TrackerConfig tracker;        ///< The predictor, the truncation threshold and the wall-clock budget.
                NumErrorT tolerance_before_endgame;     ///< The tracking tolerance to the endgame boundary.
                NumErrorT tolerance_during_endgame;     ///< The tracking tolerance from the boundary on.
                SettingsDuringEndgame during_endgame;   ///< What replaces the tracker's settings at the endgame boundary.
                Endgame endgame;                        ///< Which endgame finishes the path.
                /// The endgames' settings, each read by the endgames that list it in their NeededConfigs.
                std::tuple<endgame::EndgameConfig, endgame::SecurityConfig,
                           endgame::PowerSeriesConfig, endgame::CauchyConfig> endgame_configs;
            };

            /// \brief The gamma of the homotopy the paths are tracked along, for the result to report.
            /// \return The gamma the solver was told the homotopy was built with; empty when the
            /// homotopy is a system the caller built and no gamma was given with it.  A solver
            /// that built its homotopy says which.
            virtual std::optional<Gamma> GammaOfTheHomotopy() const { return gamma_of_the_homotopy_; }

            std::optional<Gamma> gamma_of_the_homotopy_;   ///< The gamma the homotopy was built with, when the solver was told it, or the one this solve uses.

            /// \brief What a solve's result is to say about where its paths started.
            struct StartOfASolve
            {
                bool is_known = false;               ///< Whether the solver knows the homotopy's start system.
                ParameterValues parameters;          ///< The start system's parameter values.
                bertini::MovingParameters moved;     ///< What moved between the start and the target.
                std::string system_digest;           ///< The start system's content digest, as hex.
                std::string run_id;                  ///< The run the start points came from; empty for points given bare.
                std::vector<std::size_t> indices;    ///< Each start point's index in its set; empty for 0, 1, 2, and so on.
                std::vector<std::uint64_t> random_stream_keys;   ///< Each path's random stream key; empty for each path's index.
            };

            StartOfASolve start_told_;            ///< What the solver knows of its homotopy's start apart from any solve: a straight-line homotopy's start system, told at construction, or the start system a ZeroDimSolver built under the seed it keeps.
            StartOfASolve start_of_this_solve_;   ///< What the solve in progress, or the last one, is to say about its start.
            std::shared_ptr<ParameterHomotopy> parameter_homotopy_;   ///< The family's parameter homotopy this solver tracks along; null for a homotopy given as a system.

            /// \brief Refuse a solve that gives values when the homotopy was given as a system.
            /// \param what The call, for the message.
            /// \return The parameter homotopy.
            ParameterHomotopy& RequireAParameterHomotopy(std::string const& what)
            {
                if (!parameter_homotopy_)
                    throw InvalidOperation(what + ": this solver tracks a homotopy given as a system, which has no "
                                           "parameters to give values to.  Give the start alone: Solve(start)");
                return *parameter_homotopy_;
            }

            /// \brief Refuse a solve that gives no values when the homotopy is a family's parameter homotopy.
            /// \param what The call, for the message.
            void RequireAHomotopyGivenAsASystem(std::string const& what) const
            {
                if (parameter_homotopy_)
                    throw InvalidOperation(what + ": this solver tracks a family's parameter homotopy, so each solve "
                                           "says the values at its start and its target: Solve(start, target)");
            }

            /// \brief Refuse a start set whose indices are not one for each point.
            /// \param start The start set.
            template<typename C>
            static void RequireAnIndexForEachPoint(StartSet<C> const& start)
            {
                if (!start.indices.empty() && start.indices.size() != start.points.size())
                    throw InvalidArgument("a start set gives each point an index in the set it came from, or none at all; "
                                          "this one has " + std::to_string(start.points.size()) + " points and "
                                          + std::to_string(start.indices.size()) + " indices");
            }

            /// \brief Refuse a start set whose random stream keys are not one for each point.
            /// \param start The start set.
            template<typename C>
            static void RequireAKeyForEachPointOrNone(StartSet<C> const& start)
            {
                if (!start.random_stream_keys.empty() && start.random_stream_keys.size() != start.points.size())
                    throw InvalidArgument("a start set gives each point the key of its path's random streams, or none at all, "
                                          "when each path's key is its index; this one has "
                                          + std::to_string(start.points.size()) + " points and "
                                          + std::to_string(start.random_stream_keys.size()) + " keys");
                for (auto const key : start.random_stream_keys)
                    if (key >= stream_key_of_the_gamma_)
                        throw InvalidArgument("the random stream key " + std::to_string(key) + " is one of the two largest, "
                                              "whose streams a random gamma and the adaptive-precision bounds draw from; "
                                              "a path's key is below " + std::to_string(stream_key_of_the_gamma_));
            }

            /**
            \brief What the solve in progress is to say about its start, for a homotopy given as a system:
            what the solver knows apart from any solve, and where \p start's points came from.
            \param start The start set.
            */
            template<typename C>
            void TakeWhereTheStartCameFrom(StartSet<C> const& start)
            {
                RequireAnIndexForEachPoint(start);
                RequireAKeyForEachPointOrNone(start);
                start_of_this_solve_ = start_told_;
                start_of_this_solve_.run_id = start.run_id;
                start_of_this_solve_.indices = start.indices;
                start_of_this_solve_.random_stream_keys = start.random_stream_keys;
                KeepThePointsAsGiven(start);
            }

            /**
            \brief Keep the points of a start set taken from a run, as they were given, for the records
            (StartPointsAsSolutionsOfAnEarlierRun compares them with that run's solutions).  Points given
            bare are not kept.
            \param start The start set.
            */
            template<typename C>
            void KeepThePointsAsGiven(StartSet<C> const& start)
            {
                if (start.run_id.empty())
                    start_points_as_given_ = std::monostate{};
                else
                    start_points_as_given_ = start.points;
            }

            /// The points of the start set of the solve in progress as they were given, when they were taken from a run; nothing otherwise.
            std::variant<std::monostate, SampCont<complex_dbl>, SampCont<complex_mp>> start_points_as_given_;

            /**
            \brief The points, on the homotopy's patch.  A point with fewer coordinates than the homotopy
            has variables is taken to be in the target's own coordinates and brought onto the patch
            with the target's HomogenizePoint; any other is taken as it is, and the tracker checks it.
            \param points The points.
            \return The points to track from.
            */
            template<typename C>
            SampCont<C> OnTheHomotopysPatch(SampCont<C> const& points) const
            {
                auto const num_variables = static_cast<Eigen::Index>(Homotopy().NumVariables());
                bool const target_is_over_the_homotopys_coordinates =
                    static_cast<Eigen::Index>(TargetSystem().NumVariables()) == num_variables;
                SampCont<C> on_the_patch;
                for (auto const& point : points)
                {
                    on_the_patch.push_back(point.size() < num_variables && target_is_over_the_homotopys_coordinates
                                           ? TargetSystem().template HomogenizePoint<C>(point) : point);
                    if (on_the_patch.back().size() != num_variables)
                        throw InvalidArgument("start point " + std::to_string(on_the_patch.size() - 1) + " has "
                            + std::to_string(point.size()) + " coordinate(s) but the homotopy has "
                            + std::to_string(num_variables) + " variable(s) (the path variable is not a coordinate); "
                            "every start point needs one coordinate per variable, in the order of the variables, "
                            "or one per variable of the system it solves");
                }
                return on_the_patch;
            }

            /// \brief Puts this thread's draw stream back as it was, when it goes out of scope.
            struct KeepsTheThreadStream
            {
                records::DrawStream stream_at_entry_ = records::ThreadDrawStream();  ///< The stream as it was.
                /// \brief Put the stream back.
                ~KeepsTheThreadStream() { records::ThreadDrawStream() = stream_at_entry_; }
            };

            /// The key of the stream a random gamma is drawn from.  The tracks of paths use the keys
            /// PathRandomStreamKey gives, which are far below this, and the bounds estimate the largest
            /// key, so nothing else draws here.
            static constexpr uint64_t stream_key_of_the_gamma_ = std::numeric_limits<uint64_t>::max() - 1;

            /**
            \brief The gamma of this solve, put in place on the parameter homotopy: the one it was
            built with, or, for `Gamma::Random()`, a number of modulus one drawn now.

            The draw is from a stream keyed by the solve's seed alone, and the thread's stream is put
            back, so a solve repeats its gamma on any number of threads and processes.  It is made once
            the solve runs under its seed (DrawWhatComesFromTheSeed), and never before.

            \param homotopy The parameter homotopy.
            \return The gamma, as a result reports it.
            */
            static Gamma GammaForThisSolve(ParameterHomotopy& homotopy)
            {
                if (!homotopy.ChosenGamma().IsRandom())
                    return homotopy.ChosenGamma();
                ExactNumber drawn;
                {
                    KeepsTheThreadStream const keeps_the_stream;
                    ReseedThisThread(stream_key_of_the_gamma_);
                    ScopedThreadPrecision const at_the_ceiling(MaxPrecisionAllowed());
                    drawn = ExactNumber(RandomUnit<complex_mp>());
                }
                homotopy.SetGamma(drawn);
                return Gamma::Value(drawn);
            }

            /**
            \brief Put a parameter homotopy solve's start and target in place: the homotopy's values,
            the system the paths end on, and what the result is to say about its start.  A random
            gamma is drawn later, once the solve runs under its seed (DrawWhatComesFromTheSeed).

            \param start Where the paths start, and the values there.
            \param target The values at the end of the paths.
            \param what The call, for a refusal's message.
            \return The start points, on the homotopy's patch.
            */
            template<typename C>
            SampCont<C> PutTheStartAndTargetInPlace(StartSet<C> const& start, ParameterValues const& target,
                                                    std::string const& what)
            {
                auto& homotopy = RequireAParameterHomotopy(what);
                RequireAnIndexForEachPoint(start);
                RequireAKeyForEachPointOrNone(start);
                // the solver tracks its own copy of the homotopy (a worker of an earlier solve on a
                // group may have been tracking the manager's)
                homotopy_ = std::shared_ptr<const SystemType>(parameter_homotopy_, &homotopy.AsSystem());
                tracker_.SetSystem(Homotopy());

                homotopy.SetStartAndTarget(start.parameters, target);
                target_system_ = std::make_shared<const SystemType>(homotopy.TargetSystem());
                start_of_this_solve_ = StartOfASolve{ true, homotopy.StartParameters(), homotopy.MovingParameters(),
                                                      homotopy.StartSystem().ContentDigest().Hex(),
                                                      start.run_id, start.indices, start.random_stream_keys };
                KeepThePointsAsGiven(start);
                return OnTheHomotopysPatch(start.points);
            }

            /**
            \brief Draw what a solve draws from its seed before its paths: a random gamma for a solve of
            a family's parameter homotopy, and, in a solve that gives each path its own start and target,
            the auto adaptive-precision bounds of each of its homotopies.  A ZeroDimSolver builds its
            target, start system and homotopy here.

            Called once the solve runs under its seed (ADR-0130), and on a group of processes by the
            manager alone, which then sends the homotopy to the other ranks.
            */
            virtual void DrawWhatComesFromTheSeed()
            {
                if (!parameter_homotopy_)
                    return;     // a homotopy given as a system was made, with its gamma, by the caller
                auto& homotopy = *parameter_homotopy_;
                gamma_of_the_homotopy_ = GammaForThisSolve(homotopy);
                if (values_per_path_)
                    WorkOutTheHomotopyOfEachPath(homotopy);
            }

            /**
            \brief A solver for a family's parameter homotopy, shared with nobody: this solver's copy.
            \param homotopy The copy.
            */
            explicit HomotopySolver(std::shared_ptr<ParameterHomotopy> homotopy)
             : HomotopySolver(std::shared_ptr<const SystemType>(homotopy, &homotopy->AsSystem()),
                              std::make_shared<const SystemType>(homotopy->PreparedFamily()))
            {
                parameter_homotopy_ = std::move(homotopy);
            }

            // Hook: install rank 0's authoritative systems on every rank before a distributed solve.
            // A user-supplied homotopy (plain HomotopySolver) is the user's responsibility across
            // ranks, so this sends nothing for one; a family's parameter homotopy is sent with its
            // values and the gamma the manager drew; ZeroDimSolver, which builds its systems, overrides it.
            /// \brief Before a distributed solve, make every rank's systems rank 0's: for a family's
            /// parameter homotopy, the manager's homotopy with its values and its gamma, and nothing else.
            /// \param group The processes that run the solve.
            virtual void DistributeSystems(parallel::ProcessGroup& group)
            {
                if (!parameter_homotopy_)
                    return;
                System homotopy_with_its_values;
                if (group.IsManager())
                    homotopy_with_its_values = Homotopy();
                group.Broadcast(homotopy_with_its_values);
                if (!group.IsManager())
                    homotopy_ = std::make_shared<const SystemType>(std::move(homotopy_with_its_values));
            }

            /**
            \brief A solver that shares \p homotopy and \p target with whoever built them
            (ZeroDimSolver, which builds its own).

            \param homotopy The homotopy the paths are tracked along.
            \param target The system the paths end on.
            */
            HomotopySolver(std::shared_ptr<const SystemType> homotopy, std::shared_ptr<const SystemType> target)
             : target_system_(std::move(target)), homotopy_(std::move(homotopy)),
               tracker_(*homotopy_),
               endgame_(std::in_place_index<0>, tracker_)
            {
                DefaultSetup();
                PutTheSelectedEndgameInPlace();
            }

        public:
            // A ZeroDimSolver builds its systems when it solves.  Outside a solve, each accessor below
            // gives those of the solve it would run now: built, under the seed that solve would derive,
            // when first asked for, and kept until the seed differs.

            /// \return The target system being solved: for a ZeroDimSolver, the target as it tracks it (squared up, homogenized, patched).
            const SystemType&       TargetSystem() const { BuildTheSystemsOfTheSolveItWouldRunNow(); return *target_system_; }
            /// \return Whether this solver tracks a family's parameter homotopy, whose solves say the values at their start and target.
            bool IsForAParameterHomotopy() const { return parameter_homotopy_ != nullptr; }
            /// \return Whether the solver has a start system now: during a solve, and for ZeroDimSolver always.
            bool HasStartSystem() const { BuildTheSystemsOfTheSolveItWouldRunNow(); return start_system_ != nullptr; }
            /// \return Where the paths start.  Outside a solve only ZeroDimSolver has one.
            /// \throws InvalidOperation if there is none.
            const StartSystemBaseT& StartSystem()  const
            {
                BuildTheSystemsOfTheSolveItWouldRunNow();
                if (!start_system_)
                    throw InvalidOperation("this solver has no start points now: each solve is given its own, "
                                           "and they are the solver's only while that solve runs");
                return *start_system_;
            }
            /// \return The homotopy.
            const SystemType&       Homotopy()     const { BuildTheSystemsOfTheSolveItWouldRunNow(); return *homotopy_; }



/// constructors

            /**
            \brief A solver for one homotopy, which then serves any number of solves.

            The solver keeps copies of both systems, so they need not outlive it, and changing
            either afterwards does not change the solver.  Each solve is given its start points:
            Solve(start).

            \param homotopy The system with a path variable, tracked from the start time to the target time.
            \param target The system the solutions satisfy at the target time: endpoints are
            written in its coordinates, and residuals and classification are against it.
            */
            HomotopySolver(SystemType const& homotopy, SystemType const& target)
             : HomotopySolver(std::make_shared<const SystemType>(Clone(homotopy)),
                              std::make_shared<const SystemType>(Clone(target)))
            {}

            /**
            \brief A solver for a homotopy that MakeStraightLineHomotopy built from \p start to \p target
            with \p gamma, so that its results can say what it started from and which gamma it had.
            Otherwise as HomotopySolver(homotopy, target).

            \param homotopy The homotopy, as MakeStraightLineHomotopy returned it.
            \param target The system the solutions satisfy at the target time.
            \param start The system it was built from at the start time.
            \param gamma The gamma it was built with: `Gamma::None()`, or the number, also when it was drawn.
            \throws InvalidArgument if \p gamma is `Gamma::Random()`: the number drawn is what a result reports.
            */
            HomotopySolver(SystemType const& homotopy, SystemType const& target, SystemType const& start, Gamma const& gamma)
             : HomotopySolver(homotopy, target)
            {
                if (gamma.IsRandom())
                    throw InvalidArgument("give the gamma a straight-line homotopy was built with as the number that was "
                                          "drawn, not as Gamma::Random()");
                gamma_of_the_homotopy_ = gamma;
                start_told_.is_known = true;
                start_told_.parameters = ValuesOfTheParameters(start);
                start_told_.system_digest = start.ContentDigest().Hex();
            }

            /**
            \brief A solver for a family's parameter homotopy, which then serves any number of solves.

            The solver keeps its own copy, which shares the compiled program.  Each solve gives the
            start points, the values of the parameters there, and the values at the target:
            Solve(start, target).

            \param homotopy The homotopy, as MakeParameterHomotopyProjectivized or
            MakeParameterHomotopyAsGiven made it; any start and target it has are replaced by each solve's.
            */
            explicit HomotopySolver(ParameterHomotopy const& homotopy)
             : HomotopySolver(std::make_shared<ParameterHomotopy>(homotopy))
            {}


            /**
            \brief Restores the ambient session state a solve may perturb: "a solve
            leaves the session as it found it".

            Two globals otherwise leak: the mpfr default precision (an adaptive solve
            historically left it at the tracking precision -- e.g. 16 after a
            double-fast-lane finish), and the calling thread's RNG streams (serial
            tracking rekeys them to per-path domains via ReseedThisThread).  Either
            leak makes what a LATER solve computes -- its config identity, its drawn
            coefficients -- depend on whether THIS solve computed or recalled, which
            cascades into phantom new asks on rerun.  Scoped restoration makes recall
            and compute indistinguishable to the rest of the session; the records the
            solve wrote are its only trace.
            */
            struct ScopedSessionState
            {
                ScopedDefaultPrecision precision_; ///< Restores the default precisions, global and this thread's.
                records::DrawStream stream_;       ///< The calling thread's pinned draw stream at entry.

                /// \brief Capture the ambient session state.
                ScopedSessionState()
                    : stream_(records::ThreadDrawStream())
                {}
                /// \brief Restore it, whatever the solve did in between.
                ~ScopedSessionState()
                {
                    records::ThreadDrawStream() = stream_;
                }
                ScopedSessionState(ScopedSessionState const&) = delete;             ///< Non-copyable.
                ScopedSessionState& operator=(ScopedSessionState const&) = delete;  ///< Non-assignable.
            };

            /**
            \brief Not for this solver, which is given its start points: Solve(start).

            Run() takes nothing, and is how the command-line program runs a ZeroDimSolver, which
            builds its own start system.

            \return Nothing: it throws.
            \throws InvalidOperation always.
            */
            std::unique_ptr<AnyResult> Run() override
            {
                throw InvalidOperation("a HomotopySolver is given its start points with each solve: Solve(start)");
            }

            /// \brief What the manager tells the workers after each round of paths.
            enum class AfterRound : int
            {
                Done = 0,      ///< The tracking is over.
                AnotherRound,  ///< Crossed paths are tracked again, with escalated settings.
                Failed,        ///< An error stopped the solve; its message follows, and every rank throws.
            };

            /**
            \brief Solve on a group of processes from the points of \p start: Solve(start set) on a group.
            \param group The processes that run this solve.
            \param start On the manager, the points and where each came from; every rank's must have the
            manager's number of points (the manager sends each worker its points).
            \param settings_per_path Settings that some paths of this solve run with in place of the solver's;
            none by default.  On a group of processes every rank gives the same.
            \return The result on the manager; an empty one on a worker.
            */
            template<typename C>
            ZeroDimResult<BaseComplexT> RunParallel(parallel::ProcessGroup& group, StartSet<C> const& start,
                                                    SettingsPerPath const& settings_per_path = {})
            {
                RequireAHomotopyGivenAsASystem("RunParallel(group, start)");
                TakeWhereTheStartCameFrom(start);
                start_system::UserStartSystem const from_the_points(TargetSystem(), OnTheHomotopysPatch(start.points));
                StartsFromForOneSolve const starting{*this, from_the_points};
                return SolveOnGroupFromTheStartSystem(group, settings_per_path);
            }

            /**
            \brief Solve on a group of processes, from the start points of \p start.

            See Solve(start) for the solve, and SolveOnGroupFromTheStartSystem for what the
            processes do.  Every rank calls this; the manager's start points are the ones tracked.

            \param group The processes that run this solve.
            \param start Where the paths start; it must outlive this call.
            \param settings_per_path Settings that some paths of this solve run with in place of the solver's;
            none by default.  On a group of processes every rank gives the same.
            \return The result on the manager; an empty one on a worker.
            */
            ZeroDimResult<BaseComplexT> RunParallel(parallel::ProcessGroup& group, StartSystemBaseT const& start,
                                                    SettingsPerPath const& settings_per_path = {})
            {
                RequireAHomotopyGivenAsASystem("RunParallel(group, start)");
                start_of_this_solve_ = start_told_;
                StartsFromForOneSolve const starting{*this, start};
                return SolveOnGroupFromTheStartSystem(group, settings_per_path);
            }

        protected:
            /**
            \brief Manager-worker parallel solve on a group of processes (#620), from StartSystem().

            If an error that is not numerical happens on any rank, every rank throws: the rank it
            happened on throws the error itself, the others a bertini::Error with its message, the
            rank and the path.  Rank 0 keeps the paths that finished (ADR-0092).

            All ranks of \p group must have already constructed an identical ZeroDim from the same
            input.  The group's rank 0 acts as manager; its ranks 1..P-1 are workers.  Everything the
            solve needs to know about processes comes from \p group, never the world, so a solve can
            run on any group, for instance on each part of a split world at once.

            Phase 1: workers track paths to the endgame boundary.
                     Manager gathers results, runs EGBoundaryAction (midpath check).
            Phase 2: manager distributes successful paths (with boundary data) to workers.
                     Workers run the endgame, send final solutions back.
            Manager runs PostEGAction (multiplicities, same-point detection).

            \param group The processes that run this solve.
            \param settings_per_path Settings that some paths run with in place of the solver's.  Every
            rank gives the same, as every rank has the same solver's settings: none of them is sent.
            \return The result on the manager; an empty one on a worker, which has none to give.
            If an error ends the solve, the manager's result so far is HasPartialResult().
            */
            ZeroDimResult<BaseComplexT> SolveOnGroupFromTheStartSystem(parallel::ProcessGroup& group,
                                                                       SettingsPerPath const& settings_per_path = {})
            {
                if (group.Size() == 1)
                    return SolveFromTheStartSystem(settings_per_path);    // no workers to send paths to

                using Result = SentPathResult;
                using Task   = parallel::StartPointTask<BaseComplexT>;

                SettingsPerPathForOneSolve const with_settings{*this, settings_per_path};
                StartProvenanceForOneSolve const with_start_provenance{*this};

                // before anything is sent: an observer that is stored with its path has to be able
                // to travel from the rank that runs the path, and every rank must ask for the same
                CheckPathObserversCanCrossRanks(group);
                CheckEveryRankHasTheSameSettingsPerPath(group);

                ScopedSessionState const session_state_guard{};   // a solve leaves the session as it found it

                mpfr_free_cache(); // reproducibility: clear this rank's mpfr constant cache (see Solve())
                member_endgame_homotopy_.reset();   // the homotopy may have changed in place since the last solve

                BeginResult();
                KeepsPartialResultOnError const keep_on_error{*this, group.IsManager()};

                // Every rank tracks along one homotopy, the manager's: a ZeroDimSolver's manager builds
                // its target, start system and homotopy under the solve's seed and broadcasts them to
                // every rank.  These are all exact (rational coefficients + integer/rational patch),
                // so serialization carries them bit-for-bit, and the distributed homotopy is
                // identical to a serial solve's.  The manager derives the
                // solve's seed (ADR-0130) and every rank runs under it, so a random gamma and every
                // path's streams are the ones a serial solve draws; the ranks derive none.  Each path's
                // random stream key goes to every rank too, as the start points do.
                SettleTheFixedPrecision();
                std::optional<ScopedSolveSeed> under_the_solves_seed;
                {
                    unsigned long seed = group.IsManager() ? SeedOfThisSolve() : 0ul;
                    group.Broadcast(seed);
                    under_the_solves_seed.emplace(seed);
                    group.Broadcast(start_of_this_solve_.random_stream_keys);
                    if (group.IsManager())
                        DrawWhatComesFromTheSeed();

                    // Install rank 0's authoritative systems on every rank.  The plain engine over a
                    // user-supplied homotopy does nothing here (the user owns cross-rank consistency);
                    // a family's parameter homotopy is sent with its values and gamma; ZeroDimSolver,
                    // which owns its systems, overrides DistributeSystems to broadcast rank 0's
                    // target / start / homotopy and re-seat the engine's references.
                    DistributeSystems(group);

                    num_start_points_ = StartSystem().NumStartPoints();
                    tracker_.SetSystem(Homotopy());
                }

                PreSolveChecks();
                PreSolveSetup();

                // threads per rank: the same rule as the standalone solve (BERTINI_NUM_THREADS,
                // then num_threads, then every CPU this rank may run on)
                const int n_threads = static_cast<int>(
                    parallel::EffectiveThreadCount(this->template Get<ZeroDimConf>().num_threads));

                // One round = dispatch a set of path indices, each executed as a WHOLE path
                // (pre-endgame + endgame) by a worker.  Round 0 is every path; later rounds re-run
                // only the crossed paths with escalated settings -- the re-track is path-independent,
                // so it rides the same demand-driven worker pool (no idle-manager bottleneck).
                if (group.IsManager())
                {
                    // The workers are in a round from here on, waiting for this rank.  So an error
                    // here is noted, the round is still run (with nothing to do) to release them, and
                    // every rank throws at the end (ADR-0092).
                    parallel::RoundError error;
                    auto note_error_here = [&error]()
                    {
                        if (!error.happened)
                        {
                            error.local = std::current_exception();
                            error.happened = true;
                        }
                    };
                    auto run_round = [&](std::queue<Task>& q)
                    {
                        auto const round_error = parallel::RunManagerLoop<Task, Result>(group, q,
                            [this](Result const& r){ StoreSentPathResult(r); });
                        if (!error.happened)
                            error = round_error;
                    };

                    std::vector<Vec<BaseComplexT>> start_points(num_start_points_);
                    std::vector<SolnIndT> indices_to_run;
                    std::queue<Task> queue;
                    try
                    {
                        // Rank 0 computes every start point once, authoritatively, and ships each to the
                        // worker that tracks it.  Cached so re-track rounds reuse the identical points.
                        for (decltype(num_start_points_) ii{0}; ii < num_start_points_; ++ii)
                            start_points[ii] = ComputeStartPoint(static_cast<SolnIndT>(ii));

                        // This rank's observers hear the solve begin and end, and each path complete
                        // as its result arrives.  The paths themselves begin on other ranks.
                        this->NotifyObservers(AlgorithmStarted<AnyZeroDim>(*this));

                        // the records seam (ADR-0046): the manager is the sole writer; recall what
                        // is already recorded and dispatch only the rest
                        MaybeAttachAmbientRecords();
                        for (decltype(num_start_points_) ii{0}; ii < num_start_points_; ++ii)
                            indices_to_run.push_back(static_cast<SolnIndT>(ii));
                        if (records_)
                        {
                            EnsureRunRecorded(start_points);
                            indices_to_run = RecallRecordedPaths(indices_to_run);
                        }
                        KeepOnlyRequestedPaths(indices_to_run);
                        MarkPathsNotSelected();
                        AnnouncePathsRecalled();

                        for (auto idx : indices_to_run)
                            queue.push(Task{ idx, start_points[idx] });
                    }
                    catch (...)
                    {
                        note_error_here();
                        queue = std::queue<Task>{};
                    }
                    run_round(queue);

                    // Midpath/crossing check on the collected boundary points, then bounded parallel
                    // resolve rounds.  A continue/stop flag is broadcast to the workers each round so
                    // they know whether to run again (and escalate their settings first), or to throw.
                    // The check compares paths with each other, so it needs all of them.
                    bool passed = true;
                    bool is_midpath_outcome_recalled = false;
                    std::vector<CrossedPath> crossed;
                    MidpathFindings findings(result_.path_metadata_.size());
                    result_.midpath_report_ = MidpathCheckReport{};
                    try
                    {
                        // a solve that recalled every path and whose check is on record reads
                        // what the check found, and compares no pair of paths
                        if (!error.happened && paths_to_track_.empty())
                            is_midpath_outcome_recalled = RecallMidpathOutcome();
                        if (!error.happened && paths_to_track_.empty() && !is_midpath_outcome_recalled)
                        {
                            crossed = CheckForPathCrossings();
                            passed = crossed.empty();
                            findings.NoteCrossings(crossed);
                            result_.midpath_report_.passed = passed;
                            for (auto const& v : crossed)
                                result_.midpath_report_.crossed_path_indices.push_back(v.Index());
                            result_.midpath_report_.num_crossings_detected =
                                static_cast<unsigned>(result_.midpath_report_.crossed_path_indices.size());
                        }
                    }
                    catch (...) { note_error_here(); }

                    const auto max_attempts = this->template Get<ZeroDimConf>().max_num_crossed_path_resolve_attempts;
                    unsigned num_resolve_attempts = 0;
                    while (true)
                    {
                        auto what_next = (!passed && num_resolve_attempts < max_attempts) ? AfterRound::AnotherRound
                                                                                          : AfterRound::Done;
                        if (error.happened)
                            what_next = AfterRound::Failed;
                        int what_next_as_int = static_cast<int>(what_next);
                        group.Broadcast(what_next_as_int);
                        if (what_next != AfterRound::AnotherRound)
                            break;

                        std::queue<Task> redo;
                        for (auto const& v : crossed)
                            if (v.IsToBeTrackedAgain())
                            {
                                auto idx = static_cast<SolnIndT>(v.Index());
                                redo.push(Task{ idx, start_points[idx] });
                                findings.NoteTrackedAgain(idx);
                            }
                        run_round(redo);

                        try
                        {
                            if (!error.happened)
                            {
                                crossed = CheckForPathCrossings();
                                passed = crossed.empty();
                                findings.NoteCrossings(crossed);
                            }
                        }
                        catch (...) { note_error_here(); }
                        ++num_resolve_attempts;
                    }

                    TallyStoppedSolve(indices_to_run, error.happened);
                    if (error.happened)
                    {
                        std::string message = error.local
                            ? "the solve was stopped by an error on rank 0: " + ErrorMessage(error.local)
                            : "the solve was stopped by an error on path " + std::to_string(error.path_index)
                              + ", tracked by rank " + std::to_string(error.rank) + ": " + error.message;
                        group.Broadcast(message);
                        KeepFinishedPaths();
                        try { this->NotifyObservers(AlgorithmComplete<AnyZeroDim>(*this)); } catch (...) {}
                        if (error.local)
                            std::rethrow_exception(error.local);
                        throw Error(message);
                    }

                    if (!is_midpath_outcome_recalled)
                    {
                        result_.midpath_report_.num_resolve_attempts = num_resolve_attempts;
                        result_.midpath_report_.passed = passed;
                        if (paths_to_track_.empty())
                        {
                            GiveEachPathItsMidpathMetaData(findings, crossed, passed);
                            RecordMidpathOutcome();
                        }
                    }
                    WarnOfUnresolvedCrossings();

                    PostEGAction();

                    RecordAnswers();

                    result_.was_recorded_ = !records_run_id_.empty();
                    this->NotifyObservers(AlgorithmComplete<AnyZeroDim>(*this, &result_));
                    return TakeResult();
                }
                else // worker
                {
                    auto run_worker_round = [&]() -> std::exception_ptr
                    {
                        if (n_threads <= 1)
                        {
                            // Single-threaded worker: execute whole paths on the rank's member
                            // tracker/endgame directly, from rank 0's authoritative start point.
                            std::optional<PathObserverSet> made;    // the path's observers, between tracking it and packing it
                            return parallel::RunWorkerLoop<Task, Result>(group,
                                [this, &made](Task const& task){ made = ExecuteOnePath(MemberDuringEGContext(), static_cast<SolnIndT>(task.path_index), task.start_point); },
                                [this, &made](Task const& task) -> Result { return PackToSend(static_cast<SolnIndT>(task.path_index), made); });
                        }
                        else
                        {
                            // Threaded worker: each thread owns a self-contained PathThreadState clone
                            // so concurrent whole-path execution shares no mutable state.  Cloned per
                            // round so it inherits any escalation (predictor bump) applied to the rank's
                            // member tracker between rounds.
                            auto state_factory = MakeThreadStateFactory();

                            auto track_fn = [this](std::unique_ptr<PathThreadState>& state, Task const& task) -> Result
                            {
                                auto idx = static_cast<SolnIndT>(task.path_index);
                                auto const made = ExecuteOnePath(state->Context(), idx, task.start_point);
                                return PackToSend(idx, made);
                            };

                            return parallel::RunWorkerLoopThreaded<Task, Result>(
                                group, state_factory, track_fn, n_threads);
                        }
                    }; // run_worker_round

                    while (true)
                    {
                        auto const error_here = run_worker_round();

                        int what_next = 0;
                        group.Broadcast(what_next);
                        if (what_next == static_cast<int>(AfterRound::Failed))
                        {
                            // every rank throws: the one the error happened on throws the error itself
                            std::string message;
                            group.Broadcast(message);
                            if (error_here)
                                std::rethrow_exception(error_here);
                            throw Error(message);
                        }
                        if (what_next == static_cast<int>(AfterRound::Done))
                            break;

                        // Match the escalation the serial RunMidpathResolution applies between
                        // re-track passes: each path of the next round starts with a tighter
                        // tolerance and at least the default predictor (SettingsThePathRunsWith).
                        EscalateRetrackSettings();
                    }
                    return ZeroDimResult<BaseComplexT>{};
                }
            }

        public:
            // Definitions are out-of-line at the bottom of this file, after
            // output.hpp is included (avoiding a circular-include chicken-and-egg).
            void WriteMainData(std::ostream& out, AnyZeroDimResult const& result) const override;
            void WriteRawData(std::ostream& out, AnyZeroDimResult const& result)  const override;
            void WriteFiniteSolutions(std::ostream& out, AnyZeroDimResult const& result)      const override;
            void WriteRealFiniteSolutions(std::ostream& out, AnyZeroDimResult const& result)  const override;
            void WriteNonsingularSolutions(std::ostream& out, AnyZeroDimResult const& result) const override;
            void WriteSingularSolutions(std::ostream& out, AnyZeroDimResult const& result)    const override;
            void WriteRawSolutions(std::ostream& out, AnyZeroDimResult const& result)         const override;
            // defined in bertini2/nag_algorithms/zero_dim_parsed_configs.hpp, which brings the
            // settings parsers with it; this header does not (ADR-0004)
            void ApplyParsedConfigs(std::string const& config_str) override;

            virtual ~HomotopySolver() = default;
/// setup functions
            // NOTE: feasibility checking (ConsistencyCheck) and start-system construction live in
            // ZeroDimSolver, which owns the systems; the engine is handed a ready homotopy.


            void DefaultSetup()
            {
                DefaultSettingsSetup();
                DefaultTrackerSetup();
            }



            /**
            Fills the tolerances and retrack settings from default values.
            */
            void DefaultSettingsSetup()
            {
                // this code can be made generic using Boost.Hana.
                // see https://stackoverflow.com/questions/28764085/how-to-create-an-element-for-each-type-in-a-typelist-and-add-it-to-a-vector-in-c,
                // for example
                //
                // all that would need to be done is to extract a hana::tuple_t from the
                // typelist contained in this::Config, and then hana::for_each() over it.

                this->template Set<Tolerances>(Tolerances());
                this->template Set<PostProcessing>(PostProcessing());
                // ZeroDimConfig is not templated on the complex type, so it cannot pick its own
                // per-type ambient-precision default.  Set it here, where the tracking type is known.
                ZeroDimConf zdc;
                zdc.initial_precision = DefaultInitialPrecision<BaseComplexT>();
                // Default settings leave the endgame alone, its choice as its settings: when the
                // endgame was a template argument no setup could change it, and a solver set up
                // again runs the endgame it was given.
                zdc.endgame = this->template Get<ZeroDimConf>().endgame;
                this->template Set<ZeroDimConf>(zdc);
                this->template Set<AutoRetrack>(AutoRetrack());
            }

            /**
            \brief Set the precision at which start points are computed.

            Defaults to the initial ambient precision.  Set this to carry a higher precision forward
            (e.g. when one solve's output seeds the next).  Once set, PreSolveSetup will not override it.
            */
            void SetStartPointPrecision(unsigned p)
            {
                start_point_precision_ = p;
                start_point_precision_set_by_user_ = true;
            }

            /// \return The precision at which start points are computed.
            unsigned StartPointPrecision() const
            {
                return start_point_precision_;
            }


            /// \brief Apply a configuration to the midpath (path-crossing) check.
            ///
            /// Stored on the SOLVER, which is the one home for the setting, and given to each
            /// check (PostProcessMidpath).  A checker object used to be the only holder, which put
            /// the setting out of reach of the solver's settings surface -- the one computational
            /// setting a caller could not name (b2#364).
            /// \param mp The midpath configuration to apply.
            void SetMidpath(MidpathConfig const& mp)
            {
                this->template Set<MidpathConfig>(mp);
            }

            /**
            \brief Takes the default action to set up the zero dim algorithm with the default constructed tracker.

            \note should be called after the homotopy is set up, ideally.
            */
            void DefaultTrackerSetup()
            {
                // the homotopy the tracker has now, built or not: setting the tracker up builds nothing
                tracker_.SetSystem(*homotopy_);
                // default stepping, Newton and precision settings; the predictor and the truncation
                // threshold as they are, so that one chosen survives DefaultSetup; and the tracking
                // tolerance the solver starts each path with
                auto tracker_config = this->template Get<tracking::TrackerConfig>();
                tracker_config.tracking_tolerance = this->template Get<Tolerances>().newton_before_endgame;
                Config::Set(tracker_config);
                Config::Set(tracking::SteppingConfig());
                Config::Set(tracking::NewtonConfig());

                tracker_.template Set<tracking::TrackerConfig>(tracker_config);
                tracker_.Setup(tracker_config.predictor, tracker_config.tracking_tolerance,
                               tracking::SteppingConfig(), tracking::NewtonConfig());

                // adaptive precision: the default config, its bounds auto.  Fixed precision: the
                // precision the tracker works at, which it holds in its config (16 for double, the
                // default precision for multiple), so the solver's says the precision in effect.
                if constexpr (tracking::TrackerTraits<TrackerType>::IsAdaptivePrec)
                {
                    Config::Set(PrecisionConfig(*homotopy_));
                    tracker_.PrecisionSetup(this->template Get<PrecisionConfig>());
                }
                else
                    Config::Set(tracker_.template Get<PrecisionConfig>());
            }


///  the tracker and the endgame: the solver hands out neither.  Their settings are the solver's,
///  given with Set() and read with Get(); a tracker or an endgame made alone is configured by
///  whoever made it.

        private:

            /// \brief Make endgame_ the endgame that ZeroDimConfig::endgame selects (see Select).
            void PutTheSelectedEndgameInPlace()
            {
                switch (Config::template Get<ZeroDimConf>().endgame)
                {
                    case Endgame::PowerSeries:
                        Select<typename endgame::EndgameSelector<TrackerType>::PSEG>();
                        break;
                    case Endgame::Cauchy:
                        Select<typename endgame::EndgameSelector<TrackerType>::Cauchy>();
                        break;
                    case Endgame::None:
                        Select<typename endgame::EndgameSelector<TrackerType>::NoEndgame>();
                        break;
                }
            }

            /**
            \brief Make endgame_ an \p EndgameT, if it is not one already, with the solver's settings
            for it.
            */
            template<typename EndgameT>
            void Select()
            {
                if (std::holds_alternative<EndgameT>(endgame_))
                    return;
                auto& incoming = endgame_.template emplace<EndgameT>(tracker_);
                GiveTheEndgameItsSettings(incoming, typename endgame::AlgoTraits<EndgameT>::NeededConfigs{});
            }

            /**
            \brief Give \p incoming the solver's value of each of the configs it reads.

            \param incoming The endgame that is now selected.
            \tparam ConfigTs The configs it reads, its AlgoTraits::NeededConfigs.
            */
            template<typename EndgameT, typename... ConfigTs>
            void GiveTheEndgameItsSettings(EndgameT& incoming, detail::TypeList<ConfigTs...>) const
            {
                (incoming.Set(Config::template Get<ConfigTs>()), ...);
            }

        public:

/// the main functions



            /**
            \brief Track a path from each start point of \p start to the target, and classify the endpoints.

            Each path is tracked to the endgame boundary, where crossed paths are looked for and
            tracked again, and then through the endgame; the endpoints are post-processed together.
            The solver is left as it was, ready for another solve from other start points.

            \param start Where the paths start: its point `i` starts path `i`.  It must outlive this call.
            \param settings_per_path Settings that some paths of this solve run with in place of the
            solver's (SettingsForSomePaths); none by default.  They are this solve's only.
            \return What the solve computed.  The solver keeps none of it.  A solve that was stopped
            (a stop request, the wall-clock budget) returns normally, with WasStoppedEarly() true.
            \throws Whatever ended the solve, when an error does; the paths that had finished are then
            kept in PartialResult(), until the next solve.
            */
            ZeroDimResult<BaseComplexT> Solve(StartSystemBaseT const& start, SettingsPerPath const& settings_per_path = {})
            {
                RequireAHomotopyGivenAsASystem("Solve(start)");
                start_of_this_solve_ = start_told_;
                StartsFromForOneSolve const starting{*this, start};
                return SolveFromTheStartSystem(settings_per_path);
            }

            /**
            \brief Track a path from each point of \p start to the target, and classify the endpoints.

            \param start The points, where each came from, and no parameter values: this solver's
            homotopy was given as a system.  A point in the target's own coordinates is brought
            onto the homotopy's patch.
            \param settings_per_path Settings that some paths of this solve run with in place of the solver's;
            none by default.
            \return What the solve computed; see Solve(start system).
            */
            template<typename C>
            ZeroDimResult<BaseComplexT> Solve(StartSet<C> const& start, SettingsPerPath const& settings_per_path = {})
            {
                RequireAHomotopyGivenAsASystem("Solve(start)");
                if (start.parameters.NumValues() != 0)
                    throw InvalidArgument("Solve(start): this solver tracks a homotopy given as a system, which has no "
                                          "parameters; the start set gives values for some");
                TakeWhereTheStartCameFrom(start);
                start_system::UserStartSystem const from_the_points(TargetSystem(), OnTheHomotopysPatch(start.points));
                StartsFromForOneSolve const starting{*this, from_the_points};
                return SolveFromTheStartSystem(settings_per_path);
            }

            /**
            \brief A solve of a family's parameter homotopy: from the points of \p start, which solve the
            family at `start.parameters`, to the family at \p target.

            The start gives every parameter a value; the target names what moves, and what it does
            not name is held (ParameterHomotopy::SetStartAndTarget).  A random gamma is drawn for
            the solve from the solve's seed, which is derived from the master seed and what is asked
            (ADR-0130): every path of the solve has that one gamma, a solve of another member has
            another, and a solve from some of these start points has this one.  A sweep that wants
            one gamma for all its members states it (`Gamma::Value`).  The points are in the
            family's own coordinates, and are brought onto the homotopy's patch.

            \param start The points, where each came from, and the values they solve.
            \param target The values at the end of the paths.
            \param settings_per_path Settings that some paths of this solve run with in place of the solver's;
            none by default.
            \return What the solve computed; its result says the values, what moved, the gamma and
            where each path started.
            \throws InvalidOperation if this solver's homotopy was given as a system.
            */
            template<typename C>
            ZeroDimResult<BaseComplexT> Solve(StartSet<C> const& start, ParameterValues const& target,
                                              SettingsPerPath const& settings_per_path = {})
            {
                auto const points = PutTheStartAndTargetInPlace(start, target, "Solve(start, target)");
                start_system::UserStartSystem const from_the_points(TargetSystem(), points);
                StartsFromForOneSolve const starting{*this, from_the_points};
                return SolveFromTheStartSystem(settings_per_path);
            }

            /**
            \brief A solve of a family's parameter homotopy in which each path has its own start and
            target: path `k` goes from `start.points[k]`, which solves the family at `start_values[k]`,
            to the family at `target_values[k]`.

            Each path's values are those a solve of one start and target would be given: the start
            gives every parameter a value, and the target names what moves.  Every path's values
            are tried before any path is tracked, so a path whose values are refused (nothing
            moves, a parameter has no value) refuses the whole solve, and the message names the path.
            One gamma is drawn for the solve.

            Paths with the same target values end on one member of the family, and their endpoints
            are grouped into that member's solutions.  Two targets are never mixed: endpoints of
            paths with different targets are different solutions however close they are.  Targets
            are the same when their values are equal as given, exactly (HaveTheSameValues).  The
            midpath check compares only paths with the same start and the same target.  At adaptive
            precision the bounds left auto are worked out once for each homotopy: once for each
            start and target that some path has.

            The result says what each path and each solution goes with (`Paths()[k].Parameters()`,
            `Paths()[k].StartParameters()`, `Solutions()[k].Parameters()`), and says one thing for
            the whole solve only where the paths agree (ZeroDimResult::HasOneTarget, HasOneStart).

            This solve runs on threads, and not on a group of processes.  It is recorded and recalled
            as any solve is: its run's file says each distinct set of values, each homotopy some path
            has and which one each path runs on (ADR-0128).

            \param start The points, and where each came from.  Its `parameters` is empty: \p start_values says them.
            \param start_values For each point, the values of every parameter, which the point solves.
            \param target_values For each point, the values at the end of its path.
            \param settings_per_path Settings that some paths of this solve run with in place of the solver's;
            none by default.
            \return What the solve computed.
            \throws InvalidOperation if this solver's homotopy was given as a system.
            \throws InvalidArgument if the start set gives values, if there is no point, if there is not one
            entry of \p start_values and of \p target_values for each point, or if a path's values are refused.
            */
            template<typename C>
            ZeroDimResult<BaseComplexT> Solve(StartSet<C> const& start, ParameterValuesPerPath const& start_values,
                                              ParameterValuesPerPath const& target_values,
                                              SettingsPerPath const& settings_per_path = {})
            {
                std::string const what = "Solve(start, start values for each path, target values for each path)";
                auto& homotopy = RequireAParameterHomotopy(what);
                RequireAnIndexForEachPoint(start);
                RequireAKeyForEachPointOrNone(start);
                if (start.parameters.NumValues() != 0)
                    throw InvalidArgument(what + ": the start set gives values of the parameters, and so does the second "
                                          "argument.  The start values are given one way: leave the start set's "
                                          "`parameters` empty, or solve with one start and target, Solve(start, target)");
                auto const num_paths = start.points.size();
                if (num_paths == 0)
                    throw InvalidArgument(what + ": there is no start point, so no path to give a start and a target");
                if (start_values.size() != num_paths || target_values.size() != num_paths)
                    throw InvalidArgument(what + ": each path has its own start and target values, one entry for each "
                                          "start point.  There are " + std::to_string(num_paths) + " start points, "
                                          + std::to_string(start_values.size()) + " start values and "
                                          + std::to_string(target_values.size()) + " target values");

                homotopy_ = std::shared_ptr<const SystemType>(parameter_homotopy_, &homotopy.AsSystem());
                tracker_.SetSystem(Homotopy());

                ValuesPerPathForOneSolve const with_values{*this};
                auto& values = *values_per_path_;
                values.start_values_as_given = &start_values;
                values.target_values_as_given = &target_values;

                // Every path's values are tried, on a copy, before any path is tracked.  Path 0's go
                // onto the solver's own homotopy, whose target gives the result its coordinates.
                auto const try_values = [&](ParameterHomotopy& on, std::size_t path)
                {
                    try { on.SetStartAndTarget(start_values[path], target_values[path]); }
                    catch (InvalidArgument const& refusal)
                    {
                        throw InvalidArgument(what + ": the values of path " + std::to_string(path) + " are refused.  "
                                              + refusal.what());
                    }
                };
                try_values(homotopy, 0);
                target_system_ = std::make_shared<const SystemType>(homotopy.TargetSystem());
                start_of_this_solve_ = StartOfASolve{ true, homotopy.StartParameters(), homotopy.MovingParameters(),
                                                      homotopy.StartSystem().ContentDigest().Hex(),
                                                      start.run_id, start.indices, start.random_stream_keys };
                KeepThePointsAsGiven(start);

                // The paths are grouped by their values here, with nothing drawn: a random gamma, and
                // the bounds of each homotopy, which depend on it, come from the solve's seed
                // (DrawWhatComesFromTheSeed), which is derived from what is asked, and so from these
                // values by their digests and never from a homotopy's, which holds gamma.
                ParameterHomotopy trial(homotopy);
                std::string digests_of_the_values;
                for (std::size_t path = 0; path < num_paths; ++path)
                {
                    try_values(trial, path);
                    values.every_value_at_the_start.push_back(trial.StartParameters());
                    values.every_value_at_the_target.push_back(trial.TargetParameters());

                    // the lowest earlier path with the same target, and with the same start and target
                    std::size_t same_target = path, same_homotopy = path;
                    for (std::size_t earlier = 0; earlier < path; ++earlier)
                    {
                        if (values.target_of_path[earlier] != earlier)
                            continue;   // not the first of its target: the first was compared, or will be
                        if (HaveTheSameValues(values.every_value_at_the_target[earlier], values.every_value_at_the_target[path]))
                        {
                            same_target = earlier;
                            break;
                        }
                    }
                    for (std::size_t earlier = same_target; earlier < path; ++earlier)
                        if (values.target_of_path[earlier] == same_target && values.homotopy_of_path[earlier] == earlier
                            && HaveTheSameValues(values.every_value_at_the_start[earlier], values.every_value_at_the_start[path]))
                        {
                            same_homotopy = earlier;
                            break;
                        }
                    values.target_of_path.push_back(same_target);
                    values.homotopy_of_path.push_back(same_homotopy);
                    if (!HaveTheSameValues(values.every_value_at_the_start[0], values.every_value_at_the_start[path]))
                        values.has_one_start = false;
                    values.digests_of_the_values_of_homotopy.emplace_back();
                    if (same_homotopy == path)
                    {
                        auto& digests = values.digests_of_the_values_of_homotopy.back();
                        digests = {values.every_value_at_the_start[path].ContentDigest().Hex(),
                                   values.every_value_at_the_target[path].ContentDigest().Hex()};
                        digests_of_the_values += digests.first + ' ' + digests.second;
                    }
                    digests_of_the_values += ' ' + std::to_string(same_homotopy) + '\n';
                }
                values.digest_of_the_values_of_each_path = detail::Sha256(digests_of_the_values).Hex();
                // With more than one target the result has no one system the paths ended on: what it
                // keeps for its coordinates is the family with no values, which can mislead nobody.
                if (std::any_of(values.target_of_path.begin(), values.target_of_path.end(), [](std::size_t t){ return t != 0; }))
                    target_system_ = std::make_shared<const SystemType>(homotopy.PreparedFamily());

                auto const points = OnTheHomotopysPatch(start.points);
                start_system::UserStartSystem const from_the_points(TargetSystem(), points);
                StartsFromForOneSolve const starting{*this, from_the_points};
                return SolveFromTheStartSystem(settings_per_path);
            }

            /**
            \brief A solve of a family's parameter homotopy on a group of processes.

            Every rank calls this.  The manager's start and target are the solve's, since a worker's
            need not be anything: an earlier result on a worker is empty.  The manager puts them in
            place, draws a random gamma, and sends every rank the homotopy with its values, the
            system the paths end on, and the start points; the paths are then tracked as in any
            solve on a group.  If the manager refuses the start or the target, every rank throws:
            the manager the refusal itself, a worker an InvalidArgument with its message.

            \param group The processes that run this solve.
            \param start On the manager, where the paths start; elsewhere, not read.
            \param target On the manager, the values at the end of the paths; elsewhere, not read.
            \param settings_per_path Settings that some paths of this solve run with in place of the solver's;
            none by default.  On a group of processes every rank gives the same.
            \return The result on the manager; an empty one on a worker.
            */
            template<typename C>
            ZeroDimResult<BaseComplexT> RunParallel(parallel::ProcessGroup& group, StartSet<C> const& start,
                                                    ParameterValues const& target,
                                                    SettingsPerPath const& settings_per_path = {})
            {
                RequireAParameterHomotopy("RunParallel(group, start, target)");

                SampCont<C> points;
                System homotopy_with_its_values, system_the_paths_end_on;
                std::exception_ptr refusal;
                std::string refusal_in_words;
                if (group.IsManager())
                {
                    try
                    {
                        points = PutTheStartAndTargetInPlace(start, target, "RunParallel(group, start, target)");
                        homotopy_with_its_values = Homotopy();
                        system_the_paths_end_on = TargetSystem();
                    }
                    catch (std::exception const& e)
                    {
                        refusal = std::current_exception();
                        refusal_in_words = e.what();
                    }
                }
                group.Broadcast(refusal_in_words);
                if (!refusal_in_words.empty())
                {
                    if (refusal)
                        std::rethrow_exception(refusal);
                    throw InvalidArgument("the manager of this group refused the solve: " + refusal_in_words);
                }

                group.Broadcast(homotopy_with_its_values);
                group.Broadcast(system_the_paths_end_on);
                group.Broadcast(points);
                if (!group.IsManager())
                {
                    homotopy_ = std::make_shared<const SystemType>(std::move(homotopy_with_its_values));
                    target_system_ = std::make_shared<const SystemType>(std::move(system_the_paths_end_on));
                    tracker_.SetSystem(Homotopy());
                }
                start_system::UserStartSystem const from_the_points(TargetSystem(), points);
                StartsFromForOneSolve const starting{*this, from_the_points};
                return SolveOnGroupFromTheStartSystem(group, settings_per_path);
            }

            /**
            \brief A solve of a family's parameter homotopy from points given bare.
            \param start_points The points, in the family's own coordinates.
            \param start The values of every parameter, which the points solve.
            \param target The values at the end of the paths.
            \param settings_per_path Settings that some paths of this solve run with in place of the solver's;
            none by default.
            \return What the solve computed; see Solve(start set, target).
            */
            template<typename C>
            ZeroDimResult<BaseComplexT> Solve(SampCont<C> const& start_points, ParameterValues const& start,
                                              ParameterValues const& target,
                                              SettingsPerPath const& settings_per_path = {})
            {
                return Solve(StartSet<C>{start_points, {}, {}, start}, target, settings_per_path);
            }

            /**
            \brief A solve in which each path has its own start and target, from points given bare.
            \param start_points The points, in the family's own coordinates.
            \param start_values For each point, the values of every parameter, which the point solves.
            \param target_values For each point, the values at the end of its path.
            \param settings_per_path Settings that some paths of this solve run with in place of the solver's;
            none by default.
            \return What the solve computed; see Solve(start set, start values for each path, target values for each path).
            */
            template<typename C>
            ZeroDimResult<BaseComplexT> Solve(SampCont<C> const& start_points, ParameterValuesPerPath const& start_values,
                                              ParameterValuesPerPath const& target_values,
                                              SettingsPerPath const& settings_per_path = {})
            {
                return Solve(StartSet<C>{start_points, {}, {}, {}}, start_values, target_values, settings_per_path);
            }

            /**
            \brief A solve of a family's parameter homotopy from the solutions of an earlier solve: its
            distinct finite solutions, at the values it was solved for.
            \param start The earlier result.
            \param target The values at the end of the paths.
            \param settings_per_path Settings that some paths of this solve run with in place of the solver's;
            none by default.
            \return What the solve computed; each path's Start() names a solution of \p start.
            */
            template<typename C>
            ZeroDimResult<BaseComplexT> Solve(ZeroDimResult<C> const& start, ParameterValues const& target,
                                              SettingsPerPath const& settings_per_path = {})
            {
                return Solve(MakeStartSet(start), target, settings_per_path);
            }

            /**
            \brief Track a path from each of \p start_points to the target, and classify the endpoints.

            \param start_points The start points, in the homotopy's coordinates: point `i` starts path `i`.
            \param settings_per_path Settings that some paths of this solve run with in place of the solver's;
            none by default.
            \return What the solve computed; see Solve(start).
            */
            template<typename C>
            ZeroDimResult<BaseComplexT> Solve(SampCont<C> const& start_points, SettingsPerPath const& settings_per_path = {})
            {
                return Solve(StartSet<C>{start_points, {}, {}, {}}, settings_per_path);
            }

        protected:
            /**
            \brief The solve, from StartSystem(): what Solve(start) runs once the start is in place,
            and what ZeroDimSolver runs from its own start system.

            This function iterates over all start points to the start system, tracking from each to the endgame boundary.  At the endgame boundary, path crossings are checked for.  Multiple paths which jump onto each other will not be detected, unless you are using a certified tracker, in which case this is prevented in the first place.

            Paths which have crossed are re-run, up to a certain number of times.

            Then, the points at the endgame boundary are tracked using the prescribed endgame toward the final time.

            Finally, results are post-processed.

            \param settings_per_path Settings that some paths run with in place of the solver's.
            \return What the solve computed.
            \throws Whatever ended the solve, when an error does.
            */
            ZeroDimResult<BaseComplexT> SolveFromTheStartSystem(SettingsPerPath const& settings_per_path = {})
            {
                SettingsPerPathForOneSolve const with_settings{*this, settings_per_path};
                StartProvenanceForOneSolve const with_start_provenance{*this};

                // Reproducibility: clear this thread's mpfr constant cache (pi, etc.) at the solve
                // boundary.  mpfr caches transcendental constants at the precision last requested; the
                // Cauchy endgame needs pi (roots of unity), so a high-precision solve leaves pi cached
                // at high precision.  A subsequent lower-precision solve would otherwise reuse that
                // cached value rounded down -- differing by ~1 ULP from a freshly-computed
                // low-precision pi -- making a solve's behaviour depend on what ran before it in the
                // process (non-reproducible).  Clearing here makes each solve independent of history.
                // Cheap (one constant recompute per solve); thread-local (each worker thread clears its
                // own when it starts a solve).
                mpfr_free_cache();
                member_endgame_homotopy_.reset();   // the homotopy may have changed in place since the last solve

                ScopedSessionState const session_state_guard{};   // a solve leaves the session as it found it

                BeginResult();
                KeepsPartialResultOnError const keep_on_error{*this, true};

                // The solve runs under its own seed, derived from the master seed and what is asked
                // (ADR-0130), unless a ScopedSolveSeed says which; then what comes from the seed is
                // drawn (a ZeroDimSolver builds its systems), before the checks, which count the
                // paths, and before the auto bounds, the ask and the run id (PreSolveSetup).
                SettleTheFixedPrecision();
                std::optional<ScopedSolveSeed> under_the_solves_seed;
                if (!IsAScopedSolveSeedAlive())
                    under_the_solves_seed.emplace(SeedOfThisSolve());
                DrawWhatComesFromTheSeed();

                PreSolveChecks();
                PreSolveSetup();

                // the whole-solve wall-clock budget, counted from here; none unless asked for
                // (PreSolveSetup began the solve with none)
                if (auto const limit = this->template Get<ZeroDimConf>().max_solve_wall_clock_duration; limit > 0)
                    solve_deadline_ = std::chrono::steady_clock::now()
                        + std::chrono::duration_cast<std::chrono::steady_clock::duration>(std::chrono::duration<double>(limit));

                this->NotifyObservers(AlgorithmStarted<AnyZeroDim>(*this));

                // Speculative-full-path model: carry every path all the way through (pre-endgame +
                // endgame) as one unit, then detect crossings from the collected boundary points and
                // re-run any crossed path in full.  This is the same shape the distributed solve uses
                // (one worker per whole path), so serial and distributed share the per-path primitive
                // -- including computing the start point via the same ComputeStartPoint.

                // Compute every start point once, up front (deterministic per index, as the MPI
                // manager does).  The threaded dispatch ships each worker its start point, and the
                // serial path / crossed-path re-tracks reuse the identical points from here.
                std::vector<Vec<BaseComplexT>> start_points(num_start_points_);
                std::vector<SolnIndT>          all_indices(num_start_points_);
                for (decltype(num_start_points_) ii{0}; ii < num_start_points_; ++ii)
                {
                    auto idx = static_cast<SolnIndT>(ii);
                    start_points[ii] = ComputeStartPoint(idx);
                    all_indices[ii]  = idx;
                }

                // the records seam (ADR-0046): ensure the run is on record, recall any paths
                // already recorded (solve() is ensure-answered), and compute only the rest
                MaybeAttachAmbientRecords();
                std::vector<SolnIndT> indices_to_run = all_indices;
                if (records_)
                {
                    EnsureRunRecorded(start_points);
                    // which recorded outcomes are reused is RecallPolicy's business, applied inside
                    indices_to_run = RecallRecordedPaths(all_indices);
                }
                KeepOnlyRequestedPaths(indices_to_run);
                MarkPathsNotSelected();
                AnnouncePathsRecalled();

                // num_threads: 0 = not set (BERTINI_NUM_THREADS if set, else every CPU this process
                // may run on), 1 = serial, N = N threads, whatever the variable says (ADR-0100).
                // n_threads <= 1 takes the pool-free serial path.
                const unsigned n_threads =
                    parallel::EffectiveThreadCount(this->template Get<ZeroDimConf>().num_threads);

                // An error that is not about one path's numbers ends the solve, but only after the
                // finished paths are kept: it is held here and thrown at the end (ADR-0092).
                std::exception_ptr error;
                try
                {
                    if (n_threads <= 1)
                    {
                        for (auto idx : indices_to_run)
                        {
                            if (StopRequested() || SolveDeadlinePassed())
                                break;          // ExecuteOnePath would no-op; this just stops asking
                            auto observers = ExecuteOnePath(MemberDuringEGContext(), idx, start_points[idx]);
                            // the serial path installs results directly (no StoreFullPathResult),
                            // so it writes the path's row here
                            RecordCompletedPath(idx);
                            StorePathObservers(idx, std::move(observers));
                        }
                    }
                    else
                    {
                        RunPathsThreaded(indices_to_run, start_points, n_threads);
                    }
                }
                catch (...) { error = std::current_exception(); }

                TallyStoppedSolve(indices_to_run, bool(error));

                // Crossed-path re-tracks run on the main thread against the (escalated) member
                // tracker.  They are typically rare (often none); running them in parallel too is a
                // deferred optimization.
                //
                // Skipped entirely when the solve was stopped: the midpath check compares paths
                // against each other at the endgame boundary, and a set where an arbitrary
                // number of paths never ran has nothing meaningful to compare.  Re-tracking
                // under a standing stop request would also just abandon each path again.
                // A solve asked for only some of its paths cannot compare them all either.
                if (!result_.stopped_early_ && paths_to_track_.empty())
                {
                    try
                    {
                        // a solve that recalled every path and whose check is on record reads
                        // what the check found, and compares no pair of paths
                        if (RecallMidpathOutcome())
                            WarnOfUnresolvedCrossings();
                        else
                            RunMidpathResolution([this, &start_points](SolnIndT idx){
                                auto observers = ExecuteOnePath(MemberDuringEGContext(), idx, start_points[idx]);
                                RecordCompletedPath(idx);   // a re-track appends a fresh row (the last counts)
                                StorePathObservers(idx, std::move(observers));
                            });
                    }
                    catch (...)
                    {
                        error = std::current_exception();
                        TallyStoppedSolve(indices_to_run, true);
                    }
                }

                if (error)
                {
                    KeepFinishedPaths();
                    try { this->NotifyObservers(AlgorithmComplete<AnyZeroDim>(*this)); } catch (...) {}
                    std::rethrow_exception(error);
                }

                PostEGAction();

                RecordAnswers();

                result_.was_recorded_ = !records_run_id_.empty();
                this->NotifyObservers(AlgorithmComplete<AnyZeroDim>(*this, &result_));
                return TakeResult();
            }

        public:
            /**
            \brief Whether an error ended the last solve and its result so far is kept.

            False before any solve, and after any solve that returned.
            */
            bool HasPartialResult() const { return partial_result_.has_value(); }

            /**
            \brief What the paths that finished computed, when an error ended the last solve.

            Kept until the next solve begins.  A solve that returns has no partial result.

            \throws InvalidOperation if there is none.
            */
            ZeroDimResult<BaseComplexT> const& PartialResult() const
            {
                if (!partial_result_)
                    throw InvalidOperation("this solver has no partial result: none of its solves ended on an error, or another solve has begun since");
                return *partial_result_;
            }




            /**
            \brief The tolerance a point is matched to a solution with unless another is given: the
            solver's `final_tolerance`, the accuracy each endpoint is computed to.
            \see SamePointTolerance, ZeroDimResult::DefaultPointMatchTolerance
            */
            NumErrorT DefaultPointMatchTolerance() const
            {
                return this->template Get<endgame::EndgameConfig>().final_tolerance;
            }

            /**
            \brief The tolerance within which two endpoints are one solution:
            `final_tolerance * same_point_tolerance_multiplier`.  PostProcessEndpointsIntoSolutions groups the endpoints with it.
            \see DefaultPointMatchTolerance, ZeroDimResult::SamePointTolerance
            */
            NumErrorT SamePointTolerance() const
            {
                return this->template Get<endgame::EndgameConfig>().final_tolerance *
                       this->template Get<PostProcessing>().same_point_tolerance_multiplier;
            }

        private:

            /**
            \brief Make the result of the solve that is beginning: empty, with the observers asked for
            on each path as they are now.  Drops the partial result of an earlier solve.
            */
            void BeginResult()
            {
                partial_result_.reset();
                result_ = ResultT{};
                result_.path_observer_requests_ = path_observer_requests_;
                records_run_id_.clear();   // set again if this solve records
                records_num_path_rows_ = 0;
                records_target_values_place_of_path_.clear();
                answers_were_recalled_ = false;
            }

            /// \brief Give the finished result to the caller, leaving the solver's empty.
            ResultT TakeResult()
            {
                ResultT finished = std::move(result_);
                result_ = ResultT{};
                return finished;
            }

            /**
            \brief Keep the result as far as it got, for PartialResult(), when an error ends a solve.

            Does nothing when a solve has set up no paths, or one was already kept.
            */
            void KeepAsPartialResult() noexcept
            {
                if (partial_result_ || result_.path_metadata_.empty())
                    return;
                result_.was_recorded_ = !records_run_id_.empty();
                partial_result_.emplace(std::move(result_));
                result_ = ResultT{};
            }

            /// \brief Keeps the result of a solve that is ended by an exception, for PartialResult().
            struct KeepsPartialResultOnError
            {
                HomotopySolver& solver_;   ///< The solver whose solve this watches.
                bool active_;              ///< Whether this process keeps a result: not a worker of a distributed solve.
                int uncaught_ = std::uncaught_exceptions();   ///< The exceptions in flight when the solve began.

                /// \brief Keep the result if an exception is leaving the solve.
                ~KeepsPartialResultOnError()
                {
                    if (active_ && std::uncaught_exceptions() > uncaught_)
                        solver_.KeepAsPartialResult();
                }
            };

            void PreSolveChecks() const
            {
                RequirePathsExist(paths_to_track_);

                if (num_start_points_ > result_.points_at_endgame_boundary_.max_size())
                    throw NotSupported("start system has more solutions than container for results.  I refuse to continue until this has been addressed.");

                RequireSettingsPerPathThatFit();
                RequireAStepBudgetThatCanReach();
            }

            /**
            \brief Refuse a solve whose step settings cannot reach the end of a tracking call the
            solver makes: from the start time to the endgame boundary, and, with the endgame off,
            from the boundary to the target time, which NoEndgame tracks in one call.

            Every path would spend its whole budget and fail, so the solve is refused before any
            path starts.  The endgames' own tracking calls are shorter, and are not checked.

            \throws InvalidArgument naming the leg, the distance, and the steps it needs.
            */
            void RequireAStepBudgetThatCanReach() const
            {
                RequireAStepBudgetThatCanReach(this->template Get<tracking::SteppingConfig>(),
                                               this->template Get<SettingsDuringEndgame>(),
                                               this->template Get<ZeroDimConf>().endgame, "");
                for (auto const& path_and_entries : settings_entries_by_path_)
                {
                    auto const settings = SettingsThePathRunsWith(path_and_entries.first);
                    RequireAStepBudgetThatCanReach(settings.stepping, settings.during_endgame, settings.endgame,
                                                   "for path " + std::to_string(path_and_entries.first) + ", ");
                }
            }

            /**
            \brief RequireAStepBudgetThatCanReach for one set of settings: the solver's, or one path's.

            \param stepping The stepping settings to the endgame boundary.
            \param during_endgame What replaces them at the boundary; its stepping, when given, is what the endgame that is off tracks with.
            \param which_endgame The endgame that finishes the path.
            \param whose How the message begins: empty for the solver's settings, "for path N, " for a path's own.
            \throws InvalidArgument naming the leg, the distance, and the steps it needs.
            */
            void RequireAStepBudgetThatCanReach(tracking::SteppingConfig const& stepping,
                                                SettingsDuringEndgame const& during_endgame,
                                                Endgame which_endgame, std::string const& whose) const
            {
                auto const& zero_dim = this->template Get<ZeroDimConf>();

                auto const require_reach = [&whose](tracking::SteppingConfig const& stepping, mpq_rational const& from,
                                                    mpq_rational const& to, std::string const& leg)
                {
                    mpq_rational const distance = from > to ? mpq_rational(from - to) : mpq_rational(to - from);
                    if (!tracking::IsStepBudgetInsufficient(stepping, distance))
                        return;
                    std::ostringstream message;
                    message << whose << "the step settings cannot reach " << leg << ", a distance of " << distance
                            << ": at most max_num_steps = " << stepping.max_num_steps << " steps of at most max_step_size = "
                            << stepping.max_step_size << " cover " << mpq_rational(stepping.max_num_steps) * stepping.max_step_size;
                    if (stepping.max_step_size > 0)
                    {
                        mpq_rational const ratio = distance / stepping.max_step_size;
                        auto const steps_needed = (numerator(ratio) + denominator(ratio) - 1) / denominator(ratio);
                        message << "; it needs at least " << steps_needed << " steps of that size";
                    }
                    throw InvalidArgument(message.str());
                };

                require_reach(stepping, zero_dim.start_time, zero_dim.endgame_boundary,
                              "the endgame boundary from the start time");
                if (which_endgame == Endgame::None)
                    require_reach(during_endgame.stepping ? *during_endgame.stepping : stepping,
                                  zero_dim.endgame_boundary, zero_dim.target_time,
                                  "the target time from the endgame boundary, which the endgame that is off tracks in one call");
            }

            /**
            \brief Refuse settings for a path the solve does not have, and two entries of
            `settings_per_path` that give one path the same member.

            \throws std::out_of_range for an index no path has.
            \throws InvalidArgument for a member given twice, naming the path and the member.
            */
            void RequireSettingsPerPathThatFit() const
            {
                for (auto const& [path, entries] : settings_entries_by_path_)
                {
                    if (static_cast<unsigned long long>(path) >= num_start_points_)
                        throw std::out_of_range("settings_per_path: there is no path "
                            + std::to_string(static_cast<unsigned long long>(path)) + "; this solve has "
                            + std::to_string(num_start_points_));
                    std::set<std::string> given_so_far;
                    for (auto const which : entries)
                        for (auto const* member : MembersGiven(settings_per_path_[which]))
                            if (!given_so_far.insert(member).second)
                                throw InvalidArgument("settings_per_path: two entries give path "
                                    + std::to_string(static_cast<unsigned long long>(path)) + " its `" + member
                                    + "`; a path takes each of its settings from at most one entry");
                }
            }

            /// \brief The names of the members an entry of `settings_per_path` gives.
            /// \param some The entry.
            /// \return The names, in the order of SettingsForSomePaths.
            static std::vector<char const*> MembersGiven(SettingsForSomePaths const& some)
            {
                std::vector<char const*> given;
                if (some.stepping)       given.push_back("stepping");
                if (some.newton)         given.push_back("newton");
                if (some.tracker)        given.push_back("tracker");
                if (some.tolerances)     given.push_back("tolerances");
                if (some.during_endgame) given.push_back("during_endgame");
                if (some.endgame)        given.push_back("endgame");
                if (some.endgame_config) given.push_back("endgame_config");
                if (some.security)       given.push_back("security");
                if (some.power_series)   given.push_back("power_series");
                if (some.cauchy)         given.push_back("cauchy");
                return given;
            }


            void PreSolveSetup()
            {
                // Pair the endgame with the tracker for this solve.  An endgame may keep what it
                // built from the tracker's homotopy across the paths of a solve (the Cauchy
                // endgame's log-polar homotopy, ADR-0098); the homotopy may have changed since the
                // last solve, and this is where the endgame hears that it may have.
                PutTheSelectedEndgameInPlace();
                std::visit([this](auto& selected){ selected.SetTracker(tracker_); }, endgame_);

                // The tracker tracks as the solver's settings say, whatever an earlier solve did to
                // it: the retrack of crossed paths raises its predictor (EscalateRetrackSettings),
                // and that must not reach the next solve (ADR-0071).  The precision config is not
                // given again: it has not changed, and giving it works out the auto bounds again.
                tracker_.template Set<tracking::SteppingConfig>(this->template Get<tracking::SteppingConfig>());
                tracker_.template Set<tracking::NewtonConfig>(this->template Get<tracking::NewtonConfig>());
                tracker_.template Set<tracking::TrackerConfig>(this->template Get<tracking::TrackerConfig>());

                // Nobody attaches an observer to the solver's own tracker or endgame: the solver hands
                // out neither, and the observers asked for on each path come off when the path ends.
                // One an observer of the solve attached during a path that an error then ended would
                // hear this solve's paths, so the solve begins without them.
                tracker_.RemoveAllObservers();
                std::visit([](auto const& selected){ selected.RemoveAllObservers(); }, endgame_);

                // what the result needs to answer for itself once it is read without the solver
                result_.target_system_ = TargetSystem();
                result_.final_tolerance_ = DefaultPointMatchTolerance();
                result_.same_point_tolerance_ = SamePointTolerance();
                result_.post_processing_thresholds_ = this->template Get<PostProcessing>();

                auto num_as_size_t = static_cast<SolnIndT>(num_start_points_);

                // Emptied, not only sized: a path this solve does not reach must not show what an
                // earlier solve found for it.
                result_.path_metadata_.assign(num_as_size_t, ZeroDimMetaDataT{});
                // every path is named by its index, the paths this solve never begins too
                for (SolnIndT ii = 0; ii < num_as_size_t; ++ii)
                    result_.path_metadata_[ii].path_index = ii;
                result_.points_at_endgame_boundary_.assign(num_as_size_t, Vec<BaseComplexT>{});
                result_.solutions_post_endgame_.assign(num_as_size_t, Vec<BaseComplexT>{});
                result_.path_observers_.assign(num_as_size_t, {});

                result_.gamma_used_ = GammaOfTheHomotopy();
                result_.knows_its_start_ = start_of_this_solve_.is_known;
                result_.start_parameters_ = start_of_this_solve_.parameters;
                result_.moved_parameters_ = start_of_this_solve_.moved;
                result_.start_system_digest_ = start_of_this_solve_.system_digest;
                result_.start_run_id_ = start_of_this_solve_.run_id;
                result_.start_indices_ = start_of_this_solve_.indices;
                result_.random_stream_keys_ = start_of_this_solve_.random_stream_keys;
                if (values_per_path_)
                {
                    result_.start_parameters_per_path_ = values_per_path_->every_value_at_the_start;
                    result_.target_parameters_per_path_ = values_per_path_->every_value_at_the_target;
                    result_.target_of_path_ = values_per_path_->target_of_path;
                    result_.has_one_start_ = values_per_path_->has_one_start;
                }
                WorkOutAutoBoundsForThisSolve();

                num_retrack_escalations_ = 0;

                // No solve reads a deadline an earlier solve left: every solve begins with none, and
                // the serial solve sets its own whole-solve budget after this (b2#699).  Whether a
                // solve on a group of processes applies that budget is b2#701.
                solve_deadline_.reset();

                // the start provenance is one reference for each path, or none
                if (!records_start_refs_.empty() && records_start_refs_.size() != num_start_points_)
                    throw InvalidArgument("the start provenance declared for this solve has "
                        + std::to_string(records_start_refs_.size()) + " references, and the solve has "
                        + std::to_string(num_start_points_) + " paths: declare one reference for each "
                        "path, or none");

                // Default the start-point precision to the initial ambient precision.  A caller can
                // override it via SetStartPointPrecision (e.g. to carry a higher precision forward
                // from a previous solve whose output feeds this one).
                if (!start_point_precision_set_by_user_)
                    start_point_precision_ = this->template Get<ZeroDimConf>().initial_precision;

                // what the solve is asked, settled now: its id is the result's, recorded or not.  A
                // worker of a group solving a family's parameter homotopy was given the manager's
                // homotopy with its values as a system and knows no values to ask by; its result
                // is empty, and the manager's has the id.
                if (!parameter_homotopy_ || parameter_homotopy_->HasStartAndTarget())
                    result_.run_id_ = RunId(RecordsAsk());
            }

            /**
            \brief Fixed-multiple precision: FixedPrecisionConfig.precision, the precision in effect, is
            the authoritative precision for the whole solve.  Lift the tracker, the ambient/thread
            precision, the start-point precision (via initial_precision), and the systems all to that one
            value -- TrackerLoopInitialization requires them to agree.  (Double is fixed at 16 and
            adaptive manages its own precision, so neither enters here.)

            Done before the solve's seed is derived, since it changes a setting, and so what is asked: a
            solve's seed must not depend on whether an earlier solve ran.
            */
            void SettleTheFixedPrecision()
            {
                if constexpr (!tracking::TrackerTraits<TrackerType>::IsAdaptivePrec)
                {
                    // Double validates (its PrecisionSetup throws on any precision other than 16);
                    // fixed-multiple adopts the value into precision_.
                    tracker_.PrecisionSetup(this->template Get<PrecisionConfig>());
                    auto const settled = ZeroDimConfigAsASolveSettlesIt();
                    if (settled.initial_precision != this->template Get<ZeroDimConf>().initial_precision)
                        this->template Set<ZeroDimConf>(settled);
                }
            }

            /**
            \brief The zero-dim config as SettleTheFixedPrecision leaves it: at fixed multiple precision with
            a precision given, its initial precision is that precision (the thread's and the start points').

            The settings text says this config, so the text, and what is asked, are the same before a
            solve settles the precision as during the solve: a ZeroDimSolver asked for its systems before
            a solve builds them under the seed the solve derives.
            \return The config.
            */
            ZeroDimConf ZeroDimConfigAsASolveSettlesIt() const
            {
                ZeroDimConf zdc = this->template Get<ZeroDimConf>();
                if constexpr (!tracking::TrackerTraits<TrackerType>::IsAdaptivePrec
                              && !std::is_same<BaseComplexT, complex_dbl>::value)
                {
                    auto const fp = this->template Get<PrecisionConfig>();
                    if (fp.precision != 0)
                        zdc.initial_precision = fp.precision;
                }
                return zdc;
            }

            /// \brief The id of an ask: the first 16 hex digits of the SHA-256 of its JSON text.
            /// \param ask The ask.
            /// \return The id.
            static std::string RunId(boost::json::object const& ask)
            {
                return detail::Sha256(boost::json::serialize(ask)).Hex().substr(0, 16);
            }

            /**
            \brief Adaptive precision: work out the bounds the tracker's config leaves auto, from the
            homotopy as it is for this solve, and note in the result the bounds the paths are tracked with.

            The coefficient bound is estimated at a random point.  That point is drawn from a
            stream keyed by the seed alone, with a key no path uses, and the thread's stream is
            then put back.  So the bounds are the same on one thread, on many, and on every rank
            of a distributed solve, they do not depend on what was drawn before the solve, and
            working them out moves no later draw.  The per-thread trackers are copies of this
            one, made afterwards, so every path of the solve tracks with the same bounds.

            A solve at fixed precision has no such bounds, and this does nothing.
            */
            void WorkOutAutoBoundsForThisSolve()
            {
                if constexpr (tracking::TrackerTraits<TrackerType>::IsAdaptivePrec)
                {
                    KeepsTheThreadStream const keeps_the_stream;

                    ReseedThisThread(stream_key_of_the_bounds_estimate_);
                    tracker_.WorkOutAutoBounds();
                    result_.adaptive_precision_bounds_used_ = tracker_.AdaptivePrecisionInForce().Bounds();
                }
            }

            /// The key of the stream the bounds estimate draws its point from.  The tracks of paths
            /// use the keys PathRandomStreamKey gives, which are far below this, so no path draws from
            /// this stream.
            static constexpr uint64_t stream_key_of_the_bounds_estimate_ = std::numeric_limits<uint64_t>::max();

            /**
            \brief The key of a path's random streams: the key its start point was given
            (StartSet::random_stream_keys), else its index.

            This is the one place that says what a path's key is; nothing else may compute a key
            from an index.  A path's track draws from the stream ReseedThisThread gives for this key,
            and its endgame from the one ReseedThisThreadForTheEndgame gives.  So a path's draws
            depend on its key and the solve's seed, and not on how many paths the solve has or where
            the path sits among them (ADR-0071, ADR-0130).

            \param soln_ind The path's index.
            \return The key of the path's streams.
            */
            uint64_t PathRandomStreamKey(SolnIndT soln_ind) const
            {
                auto const& keys = start_of_this_solve_.random_stream_keys;
                return keys.empty() ? static_cast<uint64_t>(soln_ind) : keys[static_cast<std::size_t>(soln_ind)];
            }

        protected:
            /**
            \brief The seed this solve runs under: the one SeedForASolve derives from the master seed
            and what is asked (WhatIsAsked); while a ScopedSolveSeed lives, the global seed as it is.
            \return The seed.
            */
            unsigned long SeedOfThisSolve() const
            {
                if (IsAScopedSolveSeedAlive())
                    return GetGlobalSeed();
                return SeedForASolve(detail::Sha256(boost::json::serialize(WhatIsAsked())).Hex());
            }

        private:

            /// \brief The SHA-256, as hex, of the text of the paths' random stream keys, one to a line in path order.
            /// \return The digest; meaningful only when the solve was given keys.
            std::string DigestOfTheRandomStreamKeys() const
            {
                std::ostringstream text;
                text << "b2keys/1 " << start_of_this_solve_.random_stream_keys.size() << '\n';
                for (auto const key : start_of_this_solve_.random_stream_keys)
                    text << key << '\n';
                return detail::Sha256(text.str()).Hex();
            }

            /**
            \brief What the start points of this solve are, the same whether the solve is recorded or not:
            the run they were taken from and the index of each in it, when the start set says so, and
            otherwise the digest of the points given (UserStartSystem::GivenStartIdentity).
            \return The SHA-256, as hex; empty for a start system that is not points given from outside.
            */
            std::string StartIdentityOfThisSolve() const
            {
                if (start_of_this_solve_.run_id.empty())
                    return StartSystem().GivenStartIdentity();
                std::ostringstream text;
                text << "b2start/1 run " << start_of_this_solve_.run_id << ' ' << num_start_points_ << '\n';
                for (decltype(num_start_points_) ii{0}; ii < num_start_points_; ++ii)
                    text << (start_of_this_solve_.indices.empty() ? static_cast<std::size_t>(ii)
                                                                  : start_of_this_solve_.indices[ii]) << '\n';
                return detail::Sha256(text.str()).Hex();
            }

            /**
            \brief Where this solve's start points came from, when every one is a solution of one
            earlier run whose answers are in the attached directory: then the run's record names its
            start points there, and files none.

            The start set says which run its points were taken from and each point's index there, a
            solution's index among that run's solutions.  The run's file is looked for by the one name
            it can have, and each point given must be, digit for digit, the point of the solution its
            index names in the run's last answers, as records::SolutionsOfARunAsGiven makes it: as the
            answers write it, or, for the doubles of a run in double precision, made a multiprecision
            number at the digits the point was given at.  The points are compared as they were given
            (KeepThePointsAsGiven), value and precision.  So the record says exactly where the paths
            started.

            \return The path table's `start_points_came_from`: `{"kind":"solutions_of_a_run","run":...}`,
            with `digits` for doubles given as multiprecision numbers; empty when the start set names no
            run, the run's file or its answers are not there, or a point is not its solution's.
            */
            std::optional<boost::json::object> StartPointsAsSolutionsOfAnEarlierRun() const
            {
                auto const& run_id = start_of_this_solve_.run_id;
                if (!records_ || run_id.empty() || std::holds_alternative<std::monostate>(start_points_as_given_))
                    return std::nullopt;
                auto const* given_in_double = std::get_if<SampCont<complex_dbl>>(&start_points_as_given_);
                auto const* given_in_multiple_precision = std::get_if<SampCont<complex_mp>>(&start_points_as_given_);
                auto const num_given = given_in_double ? given_in_double->size() : given_in_multiple_precision->size();
                if (num_given == 0 || num_given != num_start_points_)
                    return std::nullopt;

                auto const are_the_points_given = [&](std::optional<unsigned> digits)
                {
                    try
                    {
                        auto const solutions = records::SolutionsOfARunAsGiven(*records_, run_id, digits, TargetSystem());
                        if (solutions->IsGivenInDouble() != (given_in_double != nullptr))
                            return false;
                        auto const is_the_point = [](auto const& solution, auto const& given_point)
                        {
                            return boost::json::serialize(records::EncodePoint(solution))
                                == boost::json::serialize(records::EncodePoint(given_point));
                        };
                        for (std::size_t path = 0; path < num_given; ++path)
                        {
                            auto const index = start_of_this_solve_.indices.empty() ? path : start_of_this_solve_.indices[path];
                            if (index >= solutions->NumStartPoints())
                                return false;
                            bool const is_its_point = given_in_double
                                ? is_the_point(solutions->PointsGivenInDouble().at(index), given_in_double->at(path))
                                : is_the_point(solutions->PointsGivenInMultiplePrecision().at(index),
                                               given_in_multiple_precision->at(path));
                            if (!is_its_point)
                                return false;
                        }
                        return true;
                    }
                    catch (std::exception const&)
                    {
                        return false;      // no file, or no answers
                    }
                };

                boost::json::object came_from{{"kind", "solutions_of_a_run"}, {"run", run_id}};
                if (are_the_points_given(std::nullopt))
                    return came_from;
                if (given_in_double || given_in_multiple_precision->front().size() == 0)
                    return std::nullopt;
                auto const digits = static_cast<unsigned>(given_in_multiple_precision->front()(0).precision());
                if (!are_the_points_given(digits))
                    return std::nullopt;
                came_from["digits"] = digits;
                return came_from;
            }

            /**
            Reference-bundle over the tracker/endgame/systems/observers a single path needs.
            Lets one set of per-path execution bodies (ExecuteBeforeEG / ExecuteDuringEG) serve
            both the serial flow (members) and the distributed worker (thread-owned clones), so
            there is exactly ONE per-path code path and serial/distributed cannot diverge.
            */
            struct BeforeEGContext
            {
                TrackerType& tracker;
                tracking::PathPrecisionRecorder<TrackerType>& path_prec;
            };
            struct DuringEGContext
            {
                // const ref: the residual/dehomogenize/precision calls are const-callable, and the
                // RefToGiven policy hands back a const target system.  A mutable thread-owned clone
                // binds here too.
                SystemType const& target_sys;
                TrackerType& tracker;
                EndgameSelectionT& endgame;
                tracking::PathPrecisionRecorder<TrackerType>& path_prec;
                // a copy of the tracker's homotopy that the endgame tracks on, so that each path's
                // endgame can have a patch of its own without touching the homotopy (b2#651)
                System& endgame_homotopy;
                // In a solve that gives each path its own start and target (GiveThePathItsValues):
                // the parameter homotopy `tracker` tracks, which each path sets its values on, and
                // `target_sys` to assign to.  Null in any other solve.
                ParameterHomotopy* homotopy_of_the_path = nullptr;
                SystemType* target_of_the_path = nullptr;
            };

            BeforeEGContext MemberBeforeEGContext()
            {
                return BeforeEGContext{ tracker_, path_prec_ };
            }
            DuringEGContext MemberDuringEGContext()
            {
                if (values_per_path_)
                    return DuringEGContext{ values_per_path_->target_of_the_path, tracker_, endgame_, path_prec_,
                                            MemberEndgameHomotopy(), parameter_homotopy_.get(),
                                            &values_per_path_->target_of_the_path };
                return DuringEGContext{ TargetSystem(), tracker_, endgame_, path_prec_, MemberEndgameHomotopy() };
            }

            /**
            \brief The serial solve's copy of the homotopy for the endgame: cloned from the tracker's
            homotopy on first use, again when the tracker tracks another system, and at the start of
            every solve (Solve, RunParallel), since a homotopy may have changed in place between solves.
            */
            System& MemberEndgameHomotopy()
            {
                System const* const source = &tracker_.GetSystem();
                if (!member_endgame_homotopy_ || member_endgame_homotopy_source_ != source)
                {
                    member_endgame_homotopy_.emplace(Clone(*source));
                    member_endgame_homotopy_source_ = source;
                }
                return *member_endgame_homotopy_;
            }

            /**
            \brief Fold the precision record of a stage of a path into that stage's metadata: called
            at the end of the stage, before the record begins the next.

            \param stage The metadata of the stage: the path's `pre_endgame` or its `endgame`.
            \param rec The path's precision record, which has seen this stage only.
            */
            template<typename StageMetaDataT>
            static void HarvestStagePrecision(StageMetaDataT& stage,
                                              tracking::PathPrecisionRecorder<TrackerType> const& rec)
            {
                if (rec.DidPrecisionIncrease() && !stage.precision_changed)
                {
                    stage.precision_changed = true;
                    stage.time_of_first_prec_increase = rec.TimeOfIncrease();
                }
                using std::max;
                stage.max_precision_used = max(stage.max_precision_used, rec.MaxPrecision());
            }

            /**
            \brief Compute the start point for one path, authoritatively.

            The single source of a start point.  The serial flow calls this directly; in a distributed
            solve rank 0 calls it and ships the result to the worker (the worker never derives its own),
            so start points are identical across serial and distributed runs.  Computed at
            start_point_precision_ (defaults to the initial ambient precision; settable so a chained
            solve can carry precision forward).  StartPoint() mutates the shared start system's
            expression-tree value caches, so generation is serialized.
            */
            Vec<BaseComplexT> ComputeStartPoint(SolnIndT soln_ind)
            {
                ThreadPrecision(start_point_precision_);
                static std::mutex start_point_mutex;
                std::lock_guard<std::mutex> lock(start_point_mutex);
                return StartSystem().template StartPoint<BaseComplexT>(soln_ind);
            }

            /**
            \brief Track one path from the start time to the endgame boundary, against `ctx`.

            The single before-endgame body, shared by the serial flow and the distributed worker.
            Uses ThreadPrecision (thread-local) throughout, so it is correct on the main thread
            and concurrently on worker threads alike.  Writes the boundary point and the path's
            `pre_endgame` metadata.

            \param ctx The tracker the path runs on, and its precision record.
            \param soln_ind The path's index.
            \param start_point Where the path starts.
            \param wall_clock_limit The path's wall-clock budget in seconds, for both its stages; 0 means none.
            */
            void ExecuteBeforeEG(BeforeEGContext ctx, SolnIndT soln_ind, Vec<BaseComplexT> const& start_point,
                                 double wall_clock_limit)
            {
                ReseedThisThread(PathRandomStreamKey(soln_ind));

                auto& pre_endgame = result_.path_metadata_[soln_ind].pre_endgame;

                // The tracker's step tally spans the whole path -- this track and every sub-track
                // the endgame will issue -- so it starts here, and each stage's steps are read off
                // it as the difference between the tally at the stage's end and at its start.
                ctx.tracker.ResetCumulativeStepCounts();

                // The wall-clock budget, likewise per path and spanning both stages: armed here as
                // a deadline (so the endgame's many sub-tracks share it), cleared when the path is
                // over.  Recorded with the path whether or not it bites.
                pre_endgame.wall_clock_limit_seconds = wall_clock_limit;
                ctx.tracker.ClearMaxWallClockTime();
                if (wall_clock_limit > 0)
                    ctx.tracker.SetMaxWallClockDuration(std::chrono::duration<double>(wall_clock_limit));
                // the whole-solve deadline, when there is one and it comes first, is the one that binds
                if (solve_deadline_ && (!ctx.tracker.MaxWallClockTime() || *solve_deadline_ < *ctx.tracker.MaxWallClockTime()))
                    ctx.tracker.SetMaxWallClockTime(*solve_deadline_);

                auto initial_prec = this->template Get<ZeroDimConf>().initial_precision;
                // ThreadPrecision: writes thread-local only, safe from concurrent threads.
                ThreadPrecision(initial_prec);

                // Draw the condition-number probe direction ONCE here, for the whole track of this
                // point (pre-endgame AND endgame).  We have just reseeded this thread's RNG to a value
                // determined solely by the seed and the path's stream key, so the probe is deterministic per path and
                // identical whether the path is tracked in a serial loop or on a distributed worker --
                // regardless of how the paths were split across ranks.  It is NOT refreshed for the
                // endgame (which would churn the RNG across its sample-circle sub-tracks), so the same
                // direction persists start to finish.
                ctx.tracker.RefreshConditionDirection();

                // The times are stored precision-free (mpq_rational); materialize them as the tracking
                // complex type at the current working precision.
                BaseComplexT t_start           ( BaseRealT(this->template Get<ZeroDimConf>().start_time) );
                BaseComplexT t_endgame_boundary( BaseRealT(this->template Get<ZeroDimConf>().endgame_boundary) );

                // The start point is supplied by the caller (computed once, authoritatively, via
                // ComputeStartPoint) rather than regenerated here.  In a distributed solve rank 0
                // computes it and sends it with the task, so a worker never derives its own -- that,
                // plus authoritative pi (issue #156), is what makes the start point identical across
                // serial and distributed runs.

                // Reset to the configured initial step size for this fresh path.  In the
                // speculative-full-path model a path's endgame runs immediately before the next
                // path's pre-endgame tracking on the same tracker, and the endgame leaves
                // ReinitializeInitialStepSize(false) with a tiny step; without restoring it here the
                // next path would crawl from the start time with that tiny step (effectively a hang).
                ctx.tracker.ReinitializeInitialStepSize(true);

                // Begin every AMP path in hardware double precision; the AMP step criteria escalate to
                // multiprecision only where a path actually needs it (and the endgame, which clears
                // this override below, manages its own precision).  Total-degree start points are born
                // at LowestMultiplePrecision (the generator's arithmetic widens past the requested
                // digits, see issue #308), and initial_precision is itself a multiprecision
                // value, so without forcing double here the tracker starts -- and, in practice, stays
                // -- in multiprecision on every path, even trivially well-conditioned ones.
                if constexpr (tracking::TrackerTraits<TrackerType>::IsAdaptivePrec)
                    ctx.tracker.SetStartPrecision(DoublePrecision());

                Vec<BaseComplexT> result;
                auto tracking_success = ctx.tracker.TrackPath(result, t_start, t_endgame_boundary, start_point);

                // what the endgame continues from: the point, the step size and the precision
                result_.points_at_endgame_boundary_[soln_ind] = std::move(result);
                pre_endgame.success_code = tracking_success;
                pre_endgame.last_used_stepsize = ctx.tracker.CurrentStepsize();
                pre_endgame.final_precision = ctx.tracker.Precision();

                // Clear the start-precision override so it does not leak into the endgame, which
                // shares this tracker instance for its sample circles.
                if constexpr (tracking::TrackerTraits<TrackerType>::IsAdaptivePrec)
                    ctx.tracker.SetStartPrecision(std::nullopt);

                if (tracking::TrackerTraits<TrackerType>::IsAdaptivePrec)
                    HarvestStagePrecision(pre_endgame, ctx.path_prec);

                StampWhereTheStageGotTo(pre_endgame, ctx.tracker, tracking_success, ctx.tracker.CurrentTime(),
                                        0, 0);
            }

            /**
            \brief Record where a path got to in one of its stages.

            The tracker still holds its position when TrackPath returns: the time it reached,
            the point there, its working precision, and (cumulatively, see
            ResetCumulativeStepCounts) every step it took on this path.  All of it goes into the
            stage's metadata for every path, so a path that did not succeed says where it was
            abandoned instead of reading a time of zero and no point.  The point is kept only for
            a stage that did not succeed -- a successful path's endpoint is its solution -- and
            cleared otherwise, since metadata slots are reused when a path is re-tracked.

            \param stage The metadata of the stage: the path's `pre_endgame` or its `endgame`.
            \param tracker The tracker that just ran this stage.
            \param code The stage's outcome.
            \param time_reached The time to stamp: the tracker's own time, or the endgame's latest time on a successful endgame.
            \param successful_steps_before The tracker's tally of successful steps when the stage began: 0 for the track to the boundary, that track's for the endgame.
            \param failed_steps_before The tracker's tally of failed steps when the stage began.
            */
            template<typename StageMetaDataT>
            void StampWhereTheStageGotTo(StageMetaDataT& stage, TrackerType const& tracker,
                                         SuccessCode code, BaseComplexT const& time_reached,
                                         unsigned successful_steps_before, unsigned failed_steps_before) const
            {
                using std::max;
                stage.latest_time_used      = time_reached;
                stage.num_successful_steps = tracker.CumulativeSuccessfulSteps() - successful_steps_before;
                stage.num_failed_steps     = tracker.CumulativeFailedSteps() - failed_steps_before;
                stage.max_precision_used   = max(stage.max_precision_used,
                                                 static_cast<decltype(stage.max_precision_used)>(tracker.Precision()));
                if (code == SuccessCode::Success)
                    stage.latest_path_point.resize(0);
                else
                    stage.latest_path_point = tracker.CurrentPoint();
            }

            /**
            Self-contained per-thread state for executing one WHOLE path on a worker thread --
            used by both the standalone (MPI-less) threaded solve and the threaded MPI worker.
            Each std::thread owns one: a homotopy copy (tracked by `tracker`), a target-system copy
            (residual evaluation mutates System precision state), a Tracker and Endgame, and its own
            precision recorder so observer-derived metadata matches serial runs.  Build a
            DuringEGContext from it to drive ExecuteOnePath.
            */
            /// What a thread hands back for one path: the result, and the observers made for it.  The
            /// observers stay in this process, so they are not part of the result that MPI sends.
            struct ThreadedPathResult
            {
                parallel::FullPathResult<BaseComplexT> result;   ///< The path's result.
                std::optional<PathObserverSet> observers;        ///< The observers made for this attempt; none if the path was not begun.
            };

            /**
            What a worker rank sends back for one path: the result, and the path's stored observers
            as bytes, each with the id of its request.
            */
            struct SentPathResult
            {
                parallel::FullPathResult<BaseComplexT> result;  ///< The path's result.
                bool begun = false;                             ///< Whether the path was begun; if not, it has no observers and completes nothing.
                std::vector<std::pair<std::size_t, std::string>> observers;  ///< Each stored observer of this attempt: its request's id, and the observer written out.

                /// \cond PATH_RESULT_SERIALIZATION
                template<class Archive>
                void serialize(Archive& ar, unsigned const)
                {
                    ar & result;
                    ar & begun;
                    ar & observers;
                }
                /// \endcond
            };

            /// \brief On a worker rank: a path's result with its stored observers written out, to send.
            SentPathResult PackToSend(SolnIndT idx, std::optional<PathObserverSet> const& made) const
            {
                SentPathResult sent;
                sent.result = PackFullPathResult(idx);
                sent.begun = bool(made);
                if (made)
                    for (auto const& slot : *made)
                        sent.observers.emplace_back(slot.request_id, PathObserverRequestWithId(slot.request_id).write(slot.observer));
                return sent;
            }

            /**
            \brief On the manager rank: install a path's result as it arrives from a worker, tell
            this rank's observers the path is complete, and store its observers, each made fresh
            here and read from the bytes the worker sent.
            */
            void StoreSentPathResult(SentPathResult const& sent)
            {
                StoreFullPathResult(sent.result);
                if (!sent.begun)
                    return;
                auto const idx = static_cast<SolnIndT>(sent.result.path_index);
                auto const code = sent.result.pre_endgame_success_code == SuccessCode::Success
                                    ? sent.result.endgame_success_code : sent.result.pre_endgame_success_code;
                this->NotifyObservers(PathComplete<AnyZeroDim>(*this, static_cast<std::size_t>(idx), nullptr, code));

                PathObserverSet made;
                for (auto const& [request_id, written] : sent.observers)
                {
                    auto const& request = PathObserverRequestWithId(request_id);
                    auto observer = request.make();
                    request.read(observer, written);
                    made.push_back(PathObserverSlot{ request_id, std::move(observer), false });
                }
                StorePathObservers(idx, std::move(made));
            }

            /**
            \brief Before an MPI solve: no rank may have observers on its own tracker or endgame,
            every rank must have the same requests for observers on each path, and every one that
            stores must be sendable.

            Collective: every rank calls it, and either all return or all throw, so no rank is left
            waiting for another.

            \throws InvalidOperation on every rank, if any rank finds a fault.
            */
            /// \param group The processes that run the solve.
            void CheckPathObserversCanCrossRanks(parallel::ProcessGroup& group) const
            {
                std::string mine;
                std::string fault;
                for (auto const& request : path_observer_requests_)
                {
                    mine += request.name + '\x1f' + request.type.name() + '\x1f' + (request.store ? '1' : '0') + '\x1e';
                    if (request.store && !request.CanBeSent() && fault.empty())
                        fault = "observer '" + request.name + "' is stored with its path, and this is an MPI solve, but it cannot be "
                                "sent from the rank that runs the path: give its type a serialize member, or ask for it with "
                                "store = false if it need not be read afterwards";
                }
                std::string managers = mine;
                group.Broadcast(managers);
                if (fault.empty() && managers != mine)
                    fault = "this rank was asked for different observers on each path than rank 0: every rank of an MPI solve "
                            "must make the same requests, in the same order";

                if (!group.AllTrue(fault.empty()))
                    throw InvalidOperation(fault.empty()
                        ? "another rank cannot run this MPI solve with the observers asked for on each path; see its error"
                        : fault);
            }

            /**
            \brief Before an MPI solve: every rank must have been given the same `settings_per_path`.

            A path runs on whichever rank takes it, with that rank's settings, and none of them is
            sent.  Collective: every rank calls it, and either all return or all throw.

            \param group The processes that run the solve.
            \throws InvalidArgument on every rank, if any rank's differ from the manager's.
            */
            void CheckEveryRankHasTheSameSettingsPerPath(parallel::ProcessGroup& group) const
            {
                std::string const mine = records::CanonicalSettingsPerPathText(settings_per_path_);
                std::string managers = mine;
                group.Broadcast(managers);
                bool const same = managers == mine;
                if (!group.AllTrue(same))
                    throw InvalidArgument(same
                        ? "another rank was given other settings_per_path than rank 0; see its error"
                        : "this rank was given other settings_per_path than rank 0: every rank of an MPI solve "
                          "must be given the same");
            }

            struct PathThreadState
            {
                System          sys;         // homotopy, tracked by `tracker`
                System          target_sys;  // for function residuals / dehomogenization
                TrackerType     tracker;
                EndgameSelectionT endgame;
                tracking::PathPrecisionRecorder<TrackerType> path_prec;
                System          endgame_sys; // the endgame's copy of `sys`, on each path's own patch (b2#651)
                // In a solve that gives each path its own start and target: this thread's copy of the
                // parameter homotopy, which `tracker` then tracks in place of `sys`.
                std::optional<ParameterHomotopy> homotopy_of_the_path;

                DuringEGContext Context()
                {
                    return DuringEGContext{ target_sys, tracker, endgame, path_prec, endgame_sys,
                                            homotopy_of_the_path ? &*homotopy_of_the_path : nullptr, &target_sys };
                }
            };

            /**
            \brief Build the per-thread state factory: a callable () -> unique_ptr<PathThreadState>
            that each worker thread invokes once at startup.

            Clone() (deep copy), not a plain copy: System copies are SHALLOW (they share
            expression-tree nodes whose value caches mutate on Eval), so two threads sharing a System
            copy would race on those caches.  Clone() deep-copies the tree, giving each thread a fully
            independent homotopy + target system.  The tracker/endgame are copied and re-pointed at the
            thread's own systems, and the thread's mpfr precision is set.  Shared by the standalone
            threaded solve and the threaded MPI worker.
            */
            auto MakeThreadStateFactory()
            {
                return [this]() -> std::unique_ptr<PathThreadState>
                {
                    // Trackers/Endgames have no default ctor, so aggregate-init via new; {} defaults
                    // the path's precision recorder.
                    std::unique_ptr<PathThreadState> s(
                        new PathThreadState{ Clone(tracker_.GetSystem()), Clone(TargetSystem()),
                                             tracker_, endgame_, {}, Clone(tracker_.GetSystem()), {} });
                    if (values_per_path_)
                    {
                        // a copy shares the compiled program and has its own values, which each path sets
                        s->homotopy_of_the_path.emplace(*parameter_homotopy_);
                        s->tracker.SetSystem(s->homotopy_of_the_path->AsSystem());
                    }
                    else
                        s->tracker.SetSystem(s->sys);       // re-point the copy at its own System
                    std::visit([&s](auto& selected){ selected.SetTracker(s->tracker); }, s->endgame);  // ... and the endgame at that tracker
                    ThreadPrecision(this->template Get<ZeroDimConf>().initial_precision);
                    return s;
                };
            }

            /**
            \brief Build the per-path track function: (PathThreadState&, StartPointTask) -> FullPathResult.

            Executes one whole path against the thread-local state, then packs the result.  The pack
            (read shared [idx] slots into a value) + main-thread StoreFullPathResult (install) split is
            what keeps the shared result arrays race-free across worker threads.  Shared by the
            standalone threaded solve and the threaded MPI worker.
            */
            auto MakeThreadTrackFn()
            {
                return [this](std::unique_ptr<PathThreadState>& state,
                              parallel::StartPointTask<BaseComplexT> const& task)
                           -> ThreadedPathResult
                {
                    auto idx = static_cast<SolnIndT>(task.path_index);
                    auto observers = ExecuteOnePath(state->Context(), idx, task.start_point);
                    return ThreadedPathResult{ PackFullPathResult(idx), std::move(observers) };
                };
            }

            /**
            \brief Track a set of whole paths across a shared-memory thread pool (no MPI).

            Each worker thread owns a PathThreadState clone; this (the main) thread submits all the
            given path indices, then collects exactly that many outcomes and installs each result serially via
            StoreFullPathResult.  An error that is not numerical is thrown from here once every path in
            flight has finished and been installed; see WorkerThreadPool for which error that is.  `start_points` is indexed by global path index, so a subset of
            `indices` (e.g. crossed paths) reuses the identical authoritative start points.
            */
            void RunPathsThreaded(std::vector<SolnIndT> const& indices,
                                  std::vector<Vec<BaseComplexT>> const& start_points,
                                  unsigned n_threads)
            {
                using Task   = parallel::StartPointTask<BaseComplexT>;
                using Result = ThreadedPathResult;

                auto state_factory = MakeThreadStateFactory();
                auto track_fn      = MakeThreadTrackFn();

                parallel::WorkerThreadPool<Task, Result, decltype(state_factory), decltype(track_fn)>
                    pool(static_cast<int>(n_threads), state_factory, track_fn);

                for (auto idx : indices)
                    pool.submit(Task{ static_cast<std::size_t>(idx), start_points[idx] });

                std::exception_ptr store_error;
                for (std::size_t k = 0; k < indices.size(); ++k)
                {
                    auto result = pool.collect();
                    if (!result)
                        continue;   // this path threw, or was not begun because another did
                    try
                    {
                        StoreFullPathResult(result->result);
                        StorePathObservers(static_cast<SolnIndT>(result->result.path_index), std::move(result->observers));
                    }
                    catch (...)
                    {
                        // it installs before it records, so what failed is the record; keep the rest
                        if (!store_error)
                            store_error = std::current_exception();
                        pool.Stop();
                    }
                }
                pool.shutdown();

                if (store_error)
                    std::rethrow_exception(store_error);
                if (auto const failure = pool.FirstError(); failure.error)
                    std::rethrow_exception(failure.error);
            }

            /**
            \brief Apply one step of escalation to the tracker before re-tracking crossed paths.

            Two remedies are applied: (1) tighten the tracking tolerance, and (2) raise the ODE
            predictor to the default (RKF45) if a low-order predictor is in use -- a too-low-order
            predictor (notably Euler) is the most common cause of spurious boundary crossings, and
            no amount of tolerance-tightening on a first-order predictor is as effective as moving to
            a higher-order one.  The predictor bump is idempotent (once at RKF45's order it is a
            no-op).

            \note Future work: this single step wants to become a *configurable, ordered remedy list*
            (tighten tolerance, more Newton iterations, bump predictor, shrink min step size, ...),
            applied in sequence until exhausted.  That strategy abstraction is intentionally deferred;
            for now the escalation is a fixed, minimal two-remedy step.  Termination is guaranteed
            regardless, because EGBoundaryAction bounds the number of attempts.
            */
            void EscalateRetrackSettings()
            {
                // Counted here and applied to each path when it starts (SettingsThePathRunsWith),
                // on top of the path's own settings, so that nothing is left on a tracker.
                ++num_retrack_escalations_;
            }

            /**
            \brief What path \p soln_ind runs with now: the solver's settings, then what
            `settings_per_path` gives the path in their place, then what the re-tracks of this
            solve so far tighten (EscalateRetrackSettings).

            A re-track multiplies the tracking tolerance to the endgame boundary by
            `midpath_decrease_tolerance_factor` once for each escalation, and raises a predictor
            of lower order than the default to the default.  The predictor it raises is the one
            the path tracks to the boundary with, and the path keeps it through the endgame
            unless `during_endgame` names one.

            \param soln_ind The path's index.
            \return Its settings.
            */
            SettingsOfOnePath SettingsThePathRunsWith(SolnIndT soln_ind) const
            {
                auto const& tolerances = this->template Get<Tolerances>();
                SettingsOfOnePath settings{
                    this->template Get<tracking::SteppingConfig>(),
                    this->template Get<tracking::NewtonConfig>(),
                    this->template Get<tracking::TrackerConfig>(),
                    tolerances.newton_before_endgame,
                    tolerances.newton_during_endgame,
                    this->template Get<SettingsDuringEndgame>(),
                    this->template Get<ZeroDimConf>().endgame,
                    { this->template Get<endgame::EndgameConfig>(), this->template Get<endgame::SecurityConfig>(),
                      this->template Get<endgame::PowerSeriesConfig>(), this->template Get<endgame::CauchyConfig>() } };

                if (auto const found = settings_entries_by_path_.find(soln_ind); found != settings_entries_by_path_.end())
                    for (auto const which : found->second)
                    {
                        auto const& given = settings_per_path_[which];
                        if (given.stepping)
                            settings.stepping = *given.stepping;
                        if (given.newton)
                            settings.newton = *given.newton;
                        if (given.tracker)
                            settings.tracker = *given.tracker;
                        if (given.tolerances)
                        {
                            settings.tolerance_before_endgame = given.tolerances->newton_before_endgame;
                            settings.tolerance_during_endgame = given.tolerances->newton_during_endgame;
                        }
                        if (given.during_endgame)
                            settings.during_endgame = *given.during_endgame;
                        if (given.endgame)
                            settings.endgame = *given.endgame;
                        if (given.endgame_config)
                            std::get<endgame::EndgameConfig>(settings.endgame_configs) = *given.endgame_config;
                        if (given.security)
                            std::get<endgame::SecurityConfig>(settings.endgame_configs) = *given.security;
                        if (given.power_series)
                            std::get<endgame::PowerSeriesConfig>(settings.endgame_configs) = *given.power_series;
                        if (given.cauchy)
                            std::get<endgame::CauchyConfig>(settings.endgame_configs) = *given.cauchy;
                    }

                if (num_retrack_escalations_ > 0)
                {
                    auto const factor = this->template Get<AutoRetrack>().midpath_decrease_tolerance_factor;
                    for (unsigned escalation = 0; escalation < num_retrack_escalations_; ++escalation)
                        settings.tolerance_before_endgame *= factor;
                    auto const default_predictor = tracking::predict::DefaultPredictor();
                    if (tracking::predict::Order(settings.tracker.predictor) < tracking::predict::Order(default_predictor))
                        settings.tracker.predictor = default_predictor;
                }
                return settings;
            }

            /**
            \brief Give a path's tracker and endgame what the path runs with, before it starts.

            Every path sets all of it, whatever the path before it ran with, so that a path's
            result does not depend on which paths its tracker ran earlier (ADR-0071).  The
            endgame in \p ctx becomes the one the path's settings select.

            \param ctx The tracker and the endgame the path runs on.
            \param settings What the path runs with.
            */
            void GiveThePathItsSettings(DuringEGContext ctx, SettingsOfOnePath const& settings) const
            {
                ctx.tracker.template Set<tracking::SteppingConfig>(settings.stepping);
                ctx.tracker.template Set<tracking::NewtonConfig>(settings.newton);
                auto tracker_config = settings.tracker;
                tracker_config.tracking_tolerance = settings.tolerance_before_endgame;
                ctx.tracker.template Set<tracking::TrackerConfig>(tracker_config);

                switch (settings.endgame)
                {
                    case Endgame::PowerSeries:
                        PutInPlace<typename endgame::EndgameSelector<TrackerType>::PSEG>(ctx.endgame, ctx.tracker);
                        break;
                    case Endgame::Cauchy:
                        PutInPlace<typename endgame::EndgameSelector<TrackerType>::Cauchy>(ctx.endgame, ctx.tracker);
                        break;
                    case Endgame::None:
                        PutInPlace<typename endgame::EndgameSelector<TrackerType>::NoEndgame>(ctx.endgame, ctx.tracker);
                        break;
                }
                std::visit([&settings](auto& selected)
                {
                    GiveTheEndgameSettings(selected, settings.endgame_configs,
                                           typename endgame::AlgoTraits<std::decay_t<decltype(selected)>>::NeededConfigs{});
                }, ctx.endgame);
            }

            /**
            \brief In a solve that gives each path its own start and target, give path \p soln_ind
            its values; in any other solve, nothing.

            The values go onto the parameter homotopy the path's tracker tracks, onto the endgame's
            copy of that homotopy, and into the system the path ends on.  The endgame drops what it
            keeps from the path before (the Cauchy endgame keeps a system made from the homotopy),
            and at adaptive precision the tracker is given the bounds worked out for the path's
            homotopy when the solve began.  So a path's result does not depend on the paths its
            tracker ran earlier (ADR-0071).

            \param ctx The tracker, the endgame and the systems the path runs on.
            \param soln_ind The path's index.
            */
            void GiveThePathItsValues(DuringEGContext ctx, SolnIndT soln_ind) const
            {
                if (!values_per_path_)
                    return;
                auto const path = static_cast<std::size_t>(soln_ind);
                auto& homotopy = *ctx.homotopy_of_the_path;
                homotopy.SetStartAndTarget(values_per_path_->every_value_at_the_start[path],
                                           values_per_path_->every_value_at_the_target[path]);
                *ctx.target_of_the_path = homotopy.TargetSystem();
                ctx.endgame_homotopy = Clone(homotopy.AsSystem());
                std::visit([&ctx](auto& selected){ selected.SetTracker(ctx.tracker); }, ctx.endgame);
                if constexpr (tracking::TrackerTraits<TrackerType>::IsAdaptivePrec)
                    ctx.tracker.SetAdaptivePrecisionInForce(
                        *values_per_path_->adaptive_precision_of_homotopy[values_per_path_->homotopy_of_path[path]]);
            }

            /// \brief Make \p selection hold an \p EndgameT paired with \p tracker, if it does not hold one already.
            /// \param selection The endgame a path runs on.
            /// \param tracker The tracker the path runs on.
            template<typename EndgameT>
            static void PutInPlace(EndgameSelectionT& selection, TrackerType& tracker)
            {
                if (!std::holds_alternative<EndgameT>(selection))
                    selection.template emplace<EndgameT>(tracker);
            }

            /// \brief Give \p selected each of the configs it reads, from \p configs.
            /// \param selected An endgame.
            /// \param configs The endgames' settings for one path.
            /// \tparam ConfigTs The configs \p selected reads, its AlgoTraits::NeededConfigs.
            template<typename EndgameT, typename ConfigsT, typename... ConfigTs>
            static void GiveTheEndgameSettings(EndgameT& selected, ConfigsT const& configs, detail::TypeList<ConfigTs...>)
            {
                (selected.Set(std::get<ConfigTs>(configs)), ...);
            }

            /**
            \brief Put the solver's own settings on its tracker and its endgame, and make the
            endgame the one ZeroDimConfig::endgame selects.

            A path of a serial solve runs on these two, with its own settings; when the solve
            ends they are the solver's again, as they are between solves.
            */
            void GiveThePartsTheSolversSettings()
            {
                tracker_.template Set<tracking::SteppingConfig>(this->template Get<tracking::SteppingConfig>());
                tracker_.template Set<tracking::NewtonConfig>(this->template Get<tracking::NewtonConfig>());
                tracker_.template Set<tracking::TrackerConfig>(this->template Get<tracking::TrackerConfig>());
                PutTheSelectedEndgameInPlace();
                std::visit([this](auto& selected)
                {
                    GiveTheEndgameItsSettings(selected, typename endgame::AlgoTraits<std::decay_t<decltype(selected)>>::NeededConfigs{});
                }, endgame_);
            }



            /**
            \brief Execute one whole path: start -> endgame boundary -> target, against `ctx`.

            The unit of work in the speculative-full-path model: a single worker/thread carries a
            path through both the pre-endgame tracking and the endgame, so the boundary state never
            leaves the executing context (no serialize-the-handoff, hence no precision-transfer gap).
            The path runs with SettingsThePathRunsWith(soln_ind), which GiveThePathItsSettings puts
            on the tracker and the endgame of `ctx` before the path starts.

            \return The observers made for this attempt at the path that are to be stored (see
            ObservePaths), for the caller to hand to StorePathObservers on the main thread; nothing if
            the path was not begun.

            \throws Any error that is not numerical.  The path is then marked ExternallyTerminated,
            and the tracker is as fit for the next path as after any other.
            */
            std::optional<PathObserverSet> ExecuteOnePath(DuringEGContext ctx, SolnIndT soln_ind, Vec<BaseComplexT> const& start_point)
            {
                // Carry the executing tracker on the path events: &ctx.tracker is the member tracker
                // in a serial solve and the thread-local clone in a threaded one, so a meta-observer
                // attaches its per-path sub-observer to the tracker that actually runs this path.
                Observable const* exec_tracker = &ctx.tracker;

                // Somebody asked us to stop before this path began, so do not begin it.  Its
                // metadata keeps the default NeverStarted, which is the honest description and
                // is already distinguishable from a path we started and abandoned.  Checked
                // here rather than only in the dispatch loops so the threaded pool, which has
                // every task submitted up front, drains without doing work.
                if (StopRequested() || SolveDeadlinePassed())
                    return std::nullopt;

                // Start from empty slots: what a path reports is about this run of it, never about an
                // earlier solve or an earlier try (ADR-0071).
                ThreadPrecision(this->template Get<ZeroDimConf>().initial_precision);
                auto& smd = result_.path_metadata_[soln_ind];
                smd = ZeroDimMetaDataT{};
                smd.path_index     = soln_ind;
                result_.points_at_endgame_boundary_[soln_ind].resize(0);
                result_.solutions_post_endgame_[soln_ind].resize(0);

                // The observers asked for on each path (ObservePaths).  This thread makes this path's,
                // and nothing else touches them until the path is done.
                std::vector<std::shared_ptr<AnyObserver>> watching;
                PathObserverSet to_store;

                bool finished = false;
                try
                {
                    // wall-clock the whole path (pre-endgame + endgame).  steady_clock: monotonic, safe on
                    // the worker thread; written to this path's own metadata slot, so no cross-path race.
                    auto const path_start_clock = std::chrono::steady_clock::now();

                    // before anything observes the path: its endgame is the one its settings select
                    auto const settings = SettingsThePathRunsWith(soln_ind);
                    GiveThePathItsSettings(ctx, settings);
                    GiveThePathItsValues(ctx, soln_ind);

                    this->NotifyObservers(PathStarted<AnyZeroDim>(*this, static_cast<std::size_t>(soln_ind), exec_tracker));

                    AttachPathObservers(ctx, soln_ind, watching, to_store);
                    auto const code = TrackOnePath(ctx, soln_ind, start_point, path_start_clock, settings);
                    LeaveTrackerAsFound(ctx);
                    DetachPathObservers(ctx, watching);
                    smd.time_seconds = SecondsSince(path_start_clock);
                    finished = true;

                    this->NotifyObservers(PathComplete<AnyZeroDim>(*this, static_cast<std::size_t>(soln_ind), exec_tracker, code));
                }
                catch (...)
                {
                    // Not this path's fault, so not its failure: it reads as interrupted, which a
                    // later solve of the same ask tracks again.
                    LeaveTrackerAsFound(ctx);
                    DetachPathObservers(ctx, watching);
                    if (!finished)
                        EndPathWithCode(soln_ind, SuccessCode::ExternallyTerminated);
                    throw;
                }
                return to_store;
            }

            /**
            \brief Make this path's observers from the requests that select it, and attach each to
            the path's tracker, its endgame, or both, by the kind of thing it observes.

            \param[out] watching Every observer attached, so that all of them can be taken off again.
            \param[out] to_store Those that are to be stored with the path.
            */
            void AttachPathObservers(DuringEGContext ctx, SolnIndT soln_ind,
                                     std::vector<std::shared_ptr<AnyObserver>>& watching, PathObserverSet& to_store) const
            {
                for (auto const& request : path_observer_requests_)
                {
                    if (!request.Selects(static_cast<std::size_t>(soln_ind)))
                        continue;
                    watching.push_back(request.make());     // listed before it is attached, so an error still detaches it
                    std::visit([&](auto& selected){ AttachWhereItObserves(watching.back(), ctx.tracker, selected); }, ctx.endgame);
                    if (request.store)
                        to_store.push_back(PathObserverSlot{ request.id, watching.back(), false });
                }
            }

            /// \brief Take this path's observers off its tracker and endgame, however the path ended (ADR-0071).
            void DetachPathObservers(DuringEGContext ctx, std::vector<std::shared_ptr<AnyObserver>> const& watching) const
            {
                for (auto const& observer : watching)
                    if (observer)
                        std::visit([&](auto& selected){ DetachEverywhere(*observer, ctx.tracker, selected); }, ctx.endgame);
            }

            /**
            \brief Store the observers made for one attempt at a path, as that path's latest attempt.

            Called on the thread that runs Solve(), as results are installed, so nothing stored is
            written from two threads.  A request's on_path_complete function is called here, with the
            path, and that request's observer for the path is then released.
            */
            void StorePathObservers(SolnIndT idx, std::optional<PathObserverSet>&& made)
            {
                if (!made)
                    return;     // the path was not begun
                result_.path_observers_[idx].push_back(std::move(*made));
                for (auto& slot : result_.path_observers_[idx].back())
                {
                    auto const found = on_path_complete_.find(slot.request_id);
                    if (found == on_path_complete_.end())
                        continue;
                    found->second(result_.Paths()[idx]);
                    slot.observer.reset();
                    slot.released = true;
                }
            }

            /**
            \brief Track one path through both stages, and turn a numerical error into the path's failure.

            An overflow, say, is about this path's numbers, so it ends this path only, as
            SuccessCode::NumericalError with the error's message.  Any other error passes through and
            ends the solve (ADR-0092).

            \param ctx The tracker, the endgame and the systems the path runs on, with the path's settings already on them.
            \param soln_ind The path's index.
            \param start_point Where the path starts.
            \param path_start_clock When the path began.
            \param settings What the path runs with (SettingsThePathRunsWith).
            \return The code the path ended with: the endgame's, or the pre-endgame track's if that failed.
            */
            SuccessCode TrackOnePath(DuringEGContext ctx, SolnIndT soln_ind, Vec<BaseComplexT> const& start_point,
                                     std::chrono::steady_clock::time_point path_start_clock,
                                     SettingsOfOnePath const& settings)
            {
                auto& smd = result_.path_metadata_[soln_ind];
                constexpr bool adaptive = tracking::TrackerTraits<TrackerType>::IsAdaptivePrec;
                auto stage_start_clock = std::chrono::steady_clock::now();

                try
                {
                    // One precision record for the path, across the track to the boundary and every
                    // endgame sub-track: started here, read at the end of each stage, and begun again
                    // for the endgame, detached at the end.
                    if (adaptive)
                    {
                        ctx.path_prec.Reset();
                        ctx.tracker.AddObserver(ctx.path_prec);
                    }

                    ctx.tracker.SetTrackingTolerance(settings.tolerance_before_endgame);
                    ExecuteBeforeEG(BeforeEGContext{ ctx.tracker, ctx.path_prec }, soln_ind, start_point,
                                    settings.tracker.max_path_wall_clock_duration);
                    smd.pre_endgame.time_seconds = SecondsSince(stage_start_clock);
                    ReadSolveTimeoutAsAnInterrupt(smd.pre_endgame.success_code, path_start_clock,
                                                  settings.tracker.max_path_wall_clock_duration);
                    if (smd.pre_endgame.success_code != SuccessCode::Success)
                        return smd.pre_endgame.success_code;

                    // The endgame is a stage of its own: its precision facts are its own, judged
                    // against the precision the track to the boundary ended at.
                    if (adaptive)
                        ctx.path_prec.BeginNextStage();
                    // It begins where that track ended, so until it says where it got to, that is
                    // the last time it reached.
                    smd.endgame.latest_time_used = smd.pre_endgame.latest_time_used;
                    stage_start_clock = std::chrono::steady_clock::now();

                    // The endgame boundary: what SettingsDuringEndgame gives replaces the tracker's
                    // settings for the rest of the path, and the tolerance is the endgame's.
                    if (settings.during_endgame.stepping)
                        ctx.tracker.template Set<tracking::SteppingConfig>(*settings.during_endgame.stepping);
                    if (settings.during_endgame.newton)
                        ctx.tracker.template Set<tracking::NewtonConfig>(*settings.during_endgame.newton);
                    if (settings.during_endgame.predictor)
                        ctx.tracker.SetPredictor(*settings.during_endgame.predictor);
                    ctx.tracker.SetTrackingTolerance(settings.tolerance_during_endgame);
                    ExecuteDuringEG(ctx, soln_ind);
                    smd.endgame.time_seconds = SecondsSince(stage_start_clock);
                    ReadSolveTimeoutAsAnInterrupt(smd.endgame.success_code, path_start_clock,
                                                  settings.tracker.max_path_wall_clock_duration);
                    return smd.endgame.success_code;
                }
                catch (std::exception const& e)
                {
                    if (!IsNumericalError(e))
                        throw;
                    smd.error_message = e.what();
                }

                // The error ended the stage EndPathWithCode gives the code to, and that stage is
                // the one stamped.
                bool const in_the_endgame = smd.pre_endgame.success_code == SuccessCode::Success;
                EndPathWithCode(soln_ind, SuccessCode::NumericalError);
                if (in_the_endgame)
                {
                    StampWhereTheStageGotTo(smd.endgame, ctx.tracker, SuccessCode::NumericalError, ctx.tracker.CurrentTime(),
                                            smd.pre_endgame.num_successful_steps, smd.pre_endgame.num_failed_steps);
                    if (adaptive)
                        HarvestStagePrecision(smd.endgame, ctx.path_prec);
                    smd.endgame.time_seconds = SecondsSince(stage_start_clock);
                }
                else
                {
                    StampWhereTheStageGotTo(smd.pre_endgame, ctx.tracker, SuccessCode::NumericalError, ctx.tracker.CurrentTime(),
                                            0, 0);
                    if (adaptive)
                        HarvestStagePrecision(smd.pre_endgame, ctx.path_prec);
                    smd.pre_endgame.time_seconds = SecondsSince(stage_start_clock);
                }
                return SuccessCode::NumericalError;
            }

            /// \brief The wall-clock time since \p start, in seconds.
            static double SecondsSince(std::chrono::steady_clock::time_point start)
            {
                return std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
            }

            /// \brief Give a path that an error cut short its code, in the stage it was in, and no solution.
            void EndPathWithCode(SolnIndT soln_ind, SuccessCode code)
            {
                auto& smd = result_.path_metadata_[soln_ind];
                if (smd.pre_endgame.success_code == SuccessCode::Success)
                    smd.endgame.success_code = code;
                else
                    smd.pre_endgame.success_code = code;
                result_.solutions_post_endgame_[soln_ind].resize(0);
            }

            /// \brief Take off the tracker what was put on it for one path, however the path ended.
            void LeaveTrackerAsFound(DuringEGContext ctx)
            {
                if constexpr (tracking::TrackerTraits<TrackerType>::IsAdaptivePrec)
                {
                    ctx.tracker.RemoveObserver(ctx.path_prec);
                    ctx.tracker.SetStartPrecision(std::nullopt);    // an error may have come before it was cleared
                }
                ctx.tracker.ClearMaxWallClockTime();   // the budget was this path's; do not carry it to the next
            }


            /**
            \brief Detect path crossings from the collected boundary points and, for each crossed
            path, re-run it via `redo_one` (a full-path redo) with escalated settings.

            The serial flow's; the distributed manager runs the same rounds in its own loop.
            Populates result_.midpath_report_ and each path's MidpathMetaData.
            Bounded by max_num_crossed_path_resolve_attempts (0 = detect-and-report only), so it always
            terminates.  Unresolved crossings stay tracked but observable (report.passed == false +
            warning).
            */
            template<typename RedoOne>
            void RunMidpathResolution(RedoOne&& redo_one)
            {
                MidpathFindings findings(result_.path_metadata_.size());
                auto crossed = CheckForPathCrossings();
                findings.NoteCrossings(crossed);
                auto passed = crossed.empty();

                result_.midpath_report_ = MidpathCheckReport{};
                result_.midpath_report_.passed = passed;
                for (auto const& v : crossed)
                    result_.midpath_report_.crossed_path_indices.push_back(v.Index());
                result_.midpath_report_.num_crossings_detected =
                    static_cast<unsigned>(result_.midpath_report_.crossed_path_indices.size());

                const auto max_attempts = this->template Get<ZeroDimConf>().max_num_crossed_path_resolve_attempts;
                unsigned num_resolve_attempts = 0;
                while (!passed && num_resolve_attempts < max_attempts)
                {
                    EscalateRetrackSettings();
                    for (auto const& v : crossed)
                        if (v.IsToBeTrackedAgain())
                        {
                            redo_one(static_cast<SolnIndT>(v.Index()));
                            findings.NoteTrackedAgain(static_cast<SolnIndT>(v.Index()));
                        }
                    crossed = CheckForPathCrossings();
                    findings.NoteCrossings(crossed);
                    passed = crossed.empty();
                    ++num_resolve_attempts;
                }

                result_.midpath_report_.num_resolve_attempts = num_resolve_attempts;
                result_.midpath_report_.passed = passed;
                GiveEachPathItsMidpathMetaData(findings, crossed, passed);
                RecordMidpathOutcome();
                WarnOfUnresolvedCrossings();
            }

            /// \brief Warn, on the standard error, when the midpath check of this solve left crossings unresolved; nothing otherwise.
            void WarnOfUnresolvedCrossings() const
            {
                auto const& report = result_.midpath_report_;
                if (!report.passed)
                    std::cerr << "warning: " << report.num_crossings_detected
                              << " path crossing(s) detected at the endgame boundary remained unresolved "
                              << "after " << report.num_resolve_attempts << " re-track attempt(s); "
                              << "the affected solutions may be wrong.  Consider a higher-order predictor "
                              << "or a tighter tracking tolerance.  See MidpathReport()." << std::endl;
            }


            /// \brief One midpath check of this solve's tracks to the endgame boundary, with the solver's settings.
            /// \return The paths found at the same point as another; empty when the check passed.
            std::vector<CrossedPath> CheckForPathCrossings() const
            {
                // in a solve that gives each path its own start and target, only paths along one
                // homotopy are compared
                return PostProcessMidpath(result_.points_at_endgame_boundary_, result_.path_metadata_,
                                          StartSystem(), this->template Get<MidpathConfig>(),
                                          values_per_path_ ? values_per_path_->homotopy_of_path : std::vector<std::size_t>{});
            }

            /**
            \brief What the midpath checks of one solve found about each path.

            Kept apart from the paths' metadata while the resolve rounds go on, because tracking a
            path again starts its metadata afresh; GiveEachPathItsMidpathMetaData puts it there at the end.
            */
            struct MidpathFindings
            {
                std::vector<MidpathMetaData> each_path;   ///< What was found about each path, in path order.

                /// \brief Nothing found yet about any of \p num_paths paths.
                explicit MidpathFindings(std::size_t num_paths) : each_path(num_paths) {}

                /// \brief Note the paths that one check found at the same point as another.
                void NoteCrossings(std::vector<CrossedPath> const& crossed)
                {
                    for (auto const& v : crossed)
                        each_path[static_cast<std::size_t>(v.Index())].crossing_detected = true;
                }

                /// \brief Note that a path is being tracked again.
                void NoteTrackedAgain(SolnIndT path_index)
                {
                    ++each_path[static_cast<std::size_t>(path_index)].num_times_tracked_again;
                }
            };

            /**
            \brief Give each path its MidpathMetaData: what the checks found, and this solve's verdict.

            Called once the resolve rounds are over, in both the serial flow and the distributed
            manager, so the per-path verdict matches the report and the warning: an endpoint the
            library cannot vouch for carries `crossing_unresolved = true` in its metadata even
            though its success codes may read Success (b2#365).

            It clears the verdict as well as sets it, because it is this solve's verdict and not an
            accumulation of every solve's: a path recalled from a record that flagged it arrives
            with the flag already true, and if this run's check can vouch for it, saying so is the
            whole point of having checked.

            \param findings What the checks found about each path, and how often each was tracked again.
            \param last_crossed The paths the last check found at the same point as another.
            \param passed Whether the last check found no crossings.
            */
            void GiveEachPathItsMidpathMetaData(MidpathFindings const& findings, std::vector<CrossedPath> const& last_crossed, bool passed)
            {
                for (std::size_t ii = 0; ii < result_.path_metadata_.size(); ++ii)
                {
                    result_.path_metadata_[ii].midpath = findings.each_path[ii];
                    result_.path_metadata_[ii].midpath.crossing_unresolved = false;
                }
                if (passed)
                    return;
                for (auto const& v : last_crossed)
                    result_.path_metadata_[static_cast<SolnIndT>(v.Index())].midpath.crossing_unresolved = true;
            }

            /**
            \brief Write the endgame-boundary crossing check's outcome into the run's file.

            One `midpath` line, written on every recording solve whose check ran, pass or fail, so a
            directory can answer "did this run's check pass, and how hard did it try" directly, and so
            silence means the check did not run (a solve cut short skips it) rather than a clean bill
            of health.  It holds the report and what the check found about each path, the paths whose
            crossing stayed unresolved among them: a path's row is written the moment the path
            finishes, which is what makes a killed run's record worth having, and whether a path
            crossed another is decidable only once every path has reached the boundary.

            \see GiveEachPathItsMidpathMetaData, RecallMidpathOutcome
            */
            void RecordMidpathOutcome()
            {
                if (!records_ || recalling_ || records_run_id_.empty())
                    return;

                auto const indices = [](auto const& values)
                {
                    boost::json::array out;
                    for (auto const i : values)
                        out.push_back(boost::json::value(static_cast<std::int64_t>(i)));
                    return out;
                };
                std::vector<SolnIndT> detected, unresolved;
                boost::json::array tracked_again;
                for (SolnIndT idx = 0; idx < result_.path_metadata_.size(); ++idx)
                {
                    auto const& midpath = result_.path_metadata_[idx].midpath;
                    if (midpath.crossing_detected)
                        detected.push_back(idx);
                    if (midpath.crossing_unresolved)
                        unresolved.push_back(idx);
                    if (midpath.num_times_tracked_again > 0)
                        tracked_again.push_back(boost::json::array{static_cast<std::int64_t>(idx),
                                                                   static_cast<std::int64_t>(midpath.num_times_tracked_again)});
                }
                auto const& report = result_.midpath_report_;
                records_->AppendToRunFile(records_run_id_,
                    {{"kind", "midpath"},
                     {"run", records_run_id_},
                     {"passed", report.passed},
                     {"num_crossings_detected", static_cast<std::int64_t>(report.num_crossings_detected)},
                     {"num_resolve_attempts", static_cast<std::int64_t>(report.num_resolve_attempts)},
                     {"crossed_path_indices", indices(report.crossed_path_indices)},
                     {"crossing_detected", indices(detected)},
                     {"num_times_tracked_again", std::move(tracked_again)},
                     {"crossing_unresolved", indices(unresolved)}});
            }

            /**
            \brief Give this solve the midpath check's outcome its run's file holds, when every path was
            recalled.

            A solve that recalled every path computed nothing, so what its check would find is what the
            check of the run found, re-tracks included: the report and each path's MidpathMetaData are
            read from the run's last `midpath` line, and no pair of paths is compared.  A solve that
            computed some of its paths, or whose run has no such line (it was cut short before the
            check), runs the check.

            \return Whether the outcome was read.
            */
            bool RecallMidpathOutcome()
            {
                if (!records_ || records_run_id_.empty() || num_start_points_ == 0
                    || result_.num_recalled_ != num_start_points_)
                    return false;
                std::optional<boost::json::object> outcome;
                for (auto const& line : records_->RunFile(records_run_id_))
                    if (auto const* kind = line.if_contains("kind"); kind && kind->is_string() && kind->get_string() == "midpath")
                        outcome = line;
                if (!outcome)
                    return false;

                auto const count = [](boost::json::value const& v){ return static_cast<unsigned>(boost::json::value_to<std::int64_t>(v)); };
                auto const path = [this](boost::json::value const& v) -> MidpathMetaData&
                {
                    auto const idx = static_cast<SolnIndT>(boost::json::value_to<std::int64_t>(v));
                    if (idx >= result_.path_metadata_.size())
                        throw ParseError("the midpath line of run " + records_run_id_ + " names path "
                                         + std::to_string(idx) + ", which the run does not have");
                    return result_.path_metadata_[idx].midpath;
                };
                auto& report = result_.midpath_report_;
                report = MidpathCheckReport{};
                report.passed = outcome->at("passed").as_bool();
                report.num_crossings_detected = count(outcome->at("num_crossings_detected"));
                report.num_resolve_attempts = count(outcome->at("num_resolve_attempts"));
                for (auto const& i : outcome->at("crossed_path_indices").as_array())
                    report.crossed_path_indices.push_back(static_cast<unsigned long long>(boost::json::value_to<std::int64_t>(i)));

                for (auto& metadata : result_.path_metadata_)
                    metadata.midpath = MidpathMetaData{};
                for (auto const& i : outcome->at("crossing_detected").as_array())
                    path(i).crossing_detected = true;
                for (auto const& pair : outcome->at("num_times_tracked_again").as_array())
                    path(pair.as_array().at(0)).num_times_tracked_again = count(pair.as_array().at(1));
                for (auto const& i : outcome->at("crossing_unresolved").as_array())
                    path(i).crossing_unresolved = true;
                return true;
            }

            /**
            \brief Run the endgame on one path (boundary→target), against `ctx`.

            The single during-endgame body, shared by the serial flow and the distributed worker.
            Resumes at the precision the path was using at the boundary (its
            `pre_endgame.final_precision`) and writes the endpoint and the path's `endgame` metadata.
            */
            void ExecuteDuringEG(DuringEGContext ctx, SolnIndT soln_ind)
            {
                std::visit([&](auto& selected){ ExecuteDuringEG(selected, ctx, soln_ind); }, ctx.endgame);
            }

            /**
            \brief ExecuteDuringEG with the endgame the context selects.

            \param endgame The endgame that runs the path: the one `ctx.endgame` holds.
            \param ctx The tracker, systems and precision record the path is run with.
            \param soln_ind The path's index.
            */
            template<typename EndgameT>
            void ExecuteDuringEG(EndgameT& endgame, DuringEGContext ctx, SolnIndT soln_ind)
            {
                ReseedThisThreadForTheEndgame(PathRandomStreamKey(soln_ind));

                auto const& pre_endgame = result_.path_metadata_[soln_ind].pre_endgame;
                auto& endgame_metadata = result_.path_metadata_[soln_ind].endgame;

                const auto& bdry_point = result_.points_at_endgame_boundary_[soln_ind];

                ctx.tracker.SetStepSize(pre_endgame.last_used_stepsize);
                ctx.tracker.ReinitializeInitialStepSize(false);

                // Resume the endgame at the precision the path was actually using at the boundary,
                // rather than inferring it from the (always-multiprecision) point's mantissa, which
                // is unreliable for paths that tracked in double.
                auto start_prec = pre_endgame.final_precision;
                ThreadPrecision(start_prec);

                // The stepping settings may have been replaced at the boundary
                // (SettingsDuringEndgame), and no step is larger than they allow now.
                if (BaseRealT const largest(ctx.tracker.template Get<tracking::SteppingConfig>().max_step_size);
                    largest < pre_endgame.last_used_stepsize)
                    ctx.tracker.SetStepSize(largest);

                endgame.SetBoundaryTime(BaseComplexT(BaseRealT(this->template Get<ZeroDimConf>().endgame_boundary)));
                endgame.SetTargetTime  (BaseComplexT(BaseRealT(this->template Get<ZeroDimConf>().target_time)));

                // The endgame tracks on the conjugate patch at the boundary point (b2#651, ADR-0109),
                // on a copy of the homotopy of its own.  A random patch nearly degenerate at the root
                // puts a pole of the internal path inside the endgame; on this patch the boundary
                // point has unit length in each group, and the patch stays good while the projective
                // point moves less than a right angle.  A system without a patch is tracked as it is.
                // Every point handed back is put on the homotopy's own patch again, which the
                // solutions, the records and post-processing share across paths.
                System const& homotopy = ctx.tracker.GetSystem();
                bool const repatch = homotopy.IsPatched();
                Vec<BaseComplexT> endgame_start = bdry_point;
                if (repatch)
                {
                    ctx.endgame_homotopy.SetPatch(homotopy.ConjugatePatchAt(bdry_point));
                    ctx.endgame_homotopy.RescalePointToFitPatchInPlace(endgame_start);
                    ctx.tracker.SetSystem(ctx.endgame_homotopy);
                }
                struct TrackHomotopyAgain       // however the endgame ends, the tracker goes back
                {
                    TrackerType& tracker; System const& homotopy; bool on;
                    ~TrackHomotopyAgain() { if (on) tracker.SetSystem(homotopy); }
                } const track_homotopy_again{ ctx.tracker, homotopy, repatch };
                auto const on_common_patch = [&homotopy, repatch](Vec<BaseComplexT>& x)
                {
                    if (repatch && x.size() > 0)
                        homotopy.RescalePointToFitPatchInPlace(x);
                };

                auto eg_success = endgame.Run(endgame_start);

                // The endgame writes its approximation only when it converges, so on a failure
                // the accessor still holds whatever the PREVIOUS path on this endgame left there.
                // A failed path's solution slot is therefore emptied, never copied: its stamp
                // (latest_path_point, latest_time_used) says where it got to.
                if (eg_success == SuccessCode::Success)
                {
                    result_.solutions_post_endgame_[soln_ind] = endgame.template FinalApproximation<BaseComplexT>();
                    on_common_patch(result_.solutions_post_endgame_[soln_ind]);
                }
                else
                    result_.solutions_post_endgame_[soln_ind].resize(0);

                endgame_metadata.success_code = eg_success;
                StampWhereTheStageGotTo(endgame_metadata, ctx.tracker, eg_success,
                                        eg_success == SuccessCode::Success ? endgame.LatestTime()
                                                                           : ctx.tracker.CurrentTime(),
                                        pre_endgame.num_successful_steps, pre_endgame.num_failed_steps);
                on_common_patch(endgame_metadata.latest_path_point);

                // Harvest the endgame's precision record REGARDLESS of its outcome: the
                // precision a path used is a fact about the tracking that happened, and it is
                // exactly the FAILED paths -- e.g. slow divergers escalating in the mp lane --
                // whose precision honesty matters most for diagnostics.
                if (tracking::TrackerTraits<TrackerType>::IsAdaptivePrec)
                    HarvestStagePrecision(endgame_metadata, ctx.path_prec);

                // an unsuccessful endgame has no final approximation, so the final-point-dependent
                // metadata cannot be computed.
                if (eg_success != SuccessCode::Success)
                    return;
                if (tracking::TrackerTraits<TrackerType>::IsAdaptivePrec)
                {
                    assert(Precision(result_.solutions_post_endgame_[soln_ind])==Precision(endgame.template FinalApproximation<BaseComplexT>()));
                    ThreadPrecision(Precision(result_.solutions_post_endgame_[soln_ind]));
                    // the system no longer needs aligning by hand -- the Eval below does it
                    // from the point it is handed (#377)
                }
                endgame_metadata.function_residual = static_cast<NumErrorT>(ctx.target_sys.Eval(result_.solutions_post_endgame_[soln_ind]).template lpNorm<Eigen::Infinity>());
                endgame_metadata.singular_values_internal_coords  = EndpointSingularValues(ctx.target_sys, result_.solutions_post_endgame_[soln_ind]);
                endgame_metadata.condition_number_internal_coords = SpectralConditionNumber(endgame_metadata.singular_values_internal_coords, ctx.target_sys.IsPatched());
                // computed for every successful endpoint; PostProcessEndpoint withdraws them for one
                // at infinity, where the user's coordinates do not exist
                endgame_metadata.singular_values_user_coords  = EndpointSingularValuesUserCoords(ctx.target_sys, result_.solutions_post_endgame_[soln_ind]);
                endgame_metadata.condition_number_user_coords = SpectralConditionNumber(endgame_metadata.singular_values_user_coords, false);
                endgame_metadata.newton_residual = ctx.tracker.LatestNormOfStep();

                endgame_metadata.accuracy_estimate_internal_coords = endgame.ApproximateError();
                endgame_metadata.accuracy_estimate_user_coords =
                    static_cast<NumErrorT>( (ctx.target_sys.DehomogenizePoint(result_.solutions_post_endgame_[soln_ind]) -
                    ctx.target_sys.DehomogenizePoint(endgame.template PreviousApproximation<BaseComplexT>())).template lpNorm<Eigen::Infinity>() );
                // with the endgame off nothing estimates a cycle number, and the path's stays empty
                if constexpr (!std::is_same_v<EndgameT, typename endgame::EndgameSelector<TrackerType>::NoEndgame>)
                    endgame_metadata.cycle_number = endgame.CycleNumber();

                // Honest precision/accuracy of this solution, as digit counts.  precision_digits is the
                // precision the endgame actually finished in -- which is exactly the precision of the
                // stored solution point (DoublePrecision() for a fast-lane path, the mpfr precision for an
                // escalated one).  accuracy_digits is how many of those digits the convergence agreement
                // supports: floor(-log10(ConvergenceError())), clamped to [0, precision_digits].
                endgame_metadata.precision_digits = static_cast<unsigned>(Precision(result_.solutions_post_endgame_[soln_ind]));
                {
                    using std::log10; using std::floor; using std::min; using std::max;
                    double err = static_cast<double>(endgame.ConvergenceError());
                    unsigned acc = (err > 0.0)
                        ? static_cast<unsigned>(max(0.0, floor(-log10(err))))
                        : endgame_metadata.precision_digits;
                    endgame_metadata.accuracy_digits = min(acc, endgame_metadata.precision_digits);
                }
            }


        protected:
            // virtual so ZeroDimSolver can append its extraneous-solution filter after the engine's
            // postprocessing (it overrides this to call the base, then filter against the original
            // over-determined system).  Everything from here down -- the measuring helpers, the
            // pack/store helpers, and the data members -- is protected so the derived algorithm can
            // read the per-endpoint metadata and endpoints it needs for that filter.
            /**
            \brief Action taken after the endgame: find the solutions among the endpoints (ZeroDimSolver
            overrides to also filter extraneous solutions).

            A solve that recalled every path of a run whose answers are current and were found with
            its thresholds takes the grouping from the answers and compares no pair of endpoints
            (FindTheSolutionsTheAnswersSay); any other solve groups them (PostProcessEndgame).
            */
            virtual void PostEGAction()
            {
                auto const& thresholds = this->template Get<PostProcessing>();
                if (auto const answers = AnswersThatCanBeRecalled())
                {
                    FindTheSolutionsTheAnswersSay(result_, *answers, thresholds);
                    answers_were_recalled_ = true;
                }
                else
                    PostProcessEndgame(result_, thresholds);
            }


            /**
            \brief The spectral-norm condition number of the system's Jacobian at an endpoint.

            This is the quantity Bertini 1's `CondNumThreshold` is specified against ("an
            approximation of the condition number, in the spectral norm"), evaluated AT the endpoint,
            at the endpoint's own precision.

            For a patched system it is measured on the conjugate patch at the endpoint, never on the
            system's own random patch (b2#645): the patched Jacobian's condition number depends on
            the patch, and a random patch that is nearly degenerate at the endpoint made a regular
            root look ill-conditioned (x^2+1: 8155 on seed 136, where the conjugate patch says 2).  At the endpoint's unit representative
            (System::UnitRepresentative) the conjugate patch's rows are orthonormal and orthogonal to
            the rows of the functions' Jacobian DF (Euler's relation, DF x = 0 at a root, group by
            group), so the patched Jacobian's singular values are DF's and one 1 per patched group.
            Its condition number is therefore max(s_1, 1) / min(s_n, 1), with s = DF's singular
            values (EndpointSingularValues): no patch enters it.

            An unpatched system -- one tracked in the user's own coordinates, as a real numerical
            decomposition does to keep real paths real -- has no patch to choose, and its condition
            number is the plain s_1 / s_n of its whole Jacobian at the endpoint.

            The tracker's running estimate (`LatestConditionNumber()`: `norm_J * norm_J_inverse`
            from a random-RHS LU probe, refreshed only every `frequency_of_CN_estimation` steps,
            on the homotopy mid-path) is NOT a substitute and must not be used for classification:
            endpoints lying exactly on a positive-dimensional component -- whose Jacobian is
            provably rank-deficient, spectral condition number effectively infinite -- have been
            observed carrying tracker estimates as low as ~1e3, silently classifying as
            nonsingular.  The tracker estimate remains available per-step via observers.

            A singular-to-working-precision Jacobian (smallest singular value 0, or an empty
            singular value list) yields +infinity, which compares correctly against any threshold.

            \param sys The system whose Jacobian to measure; its precision must already match the
                       endpoint's.
            \param endpoint The solution point, in the system's internal coordinates.
            \return The spectral condition number, as `NumErrorT`.
            */
            static NumErrorT EndpointSpectralConditionNumber(SystemType const& sys, Vec<BaseComplexT> const& endpoint)
            {
                return SpectralConditionNumber(EndpointSingularValues(sys, endpoint), sys.IsPatched());
            }

            /**
            \brief The singular values of the system's Jacobian at an endpoint, largest first.

            The spectrum behind `EndpointSpectralConditionNumber`, kept whole: it is what a caller
            needs to read a numerical rank at a tolerance of its own choosing (b2#409).  For a
            patched system they are the singular values of the functions' own Jacobian DF, without
            the patch's rows, at the endpoint's unit representative (System::UnitRepresentative):
            one per function, and none of them depends on the patch (b2#645).  For an unpatched
            system they are those of its whole Jacobian at the endpoint.

            They are computed at the endpoint's precision: in hardware double for an endpoint at
            DoublePrecision() digits, and otherwise by linalg::SingularValues at the endpoint's own
            precision.

            \param sys The system whose Jacobian to measure; its precision must already match the
                       endpoint's.
            \param endpoint The solution point, in the system's internal coordinates.
            \return The singular values in decreasing order, as `NumErrorT`.
            */
            static Vec<NumErrorT> EndpointSingularValues(SystemType const& sys, Vec<BaseComplexT> const& endpoint)
            {
                auto jacobian = [&sys](auto const& x)
                {
                    if (!sys.IsPatched())
                        return sys.Jacobian(x);
                    // the functions' rows, which come first; the conjugate patch's would be 1s
                    auto J = sys.Jacobian(sys.UnitRepresentative(x));
                    J.conservativeResize(static_cast<Eigen::Index>(sys.NumNaturalFunctions()), Eigen::NoChange);
                    return J;
                };
                return AtEndpointPrecision(endpoint, jacobian);
            }

            /**
            \brief The singular values of the system's Jacobian in the user's coordinates at an
            endpoint, largest first (b2#653).

            Those of System::JacobianInUserCoordinates at the endpoint: the user's functions
            differentiated with respect to the user's own variables, at the user's point.  They are
            published raw, beside their ratio `condition_number_user_coords`, because no one measure
            made from them serves every caller: the ratio says how distorted the Jacobian is but not
            how small, so it cannot see a root at which the Jacobian shrinks evenly; anchoring them
            at 1, as the internal measure is by the conjugate patch, would make the number depend on
            the units of the user's variables and equations; and the smallest alone bounds the error
            in the user's units.  The solver computes them for every successful endpoint and withdraws
            them for one at infinity, where the user's coordinates do not exist (PostProcessEndpoint).

            \param sys The system; its precision must already match the endpoint's.
            \param endpoint The solution point, in the system's internal coordinates.
            \return The singular values in decreasing order, as `NumErrorT`.
            */
            static Vec<NumErrorT> EndpointSingularValuesUserCoords(SystemType const& sys, Vec<BaseComplexT> const& endpoint)
            {
                auto jacobian = [&sys](auto const& x){ return sys.JacobianInUserCoordinates(x); };
                return AtEndpointPrecision(endpoint, jacobian);
            }

            /**
            \brief The singular values of a matrix made from an endpoint, at the endpoint's precision.

            An endpoint the endgame finished in double precision (an adaptive solve's double lane hands
            it back as complex_mp at DoublePrecision() digits) is measured in hardware double: the values
            differ from a 16-digit multiprecision SVD's at the level of roundoff, and it is about 180
            times faster.  A higher-precision endpoint is measured at its own precision, by an SVD that
            allocates nothing per operation.

            \tparam MakeMatrix A callable taking a point (complex_dbl or BaseComplexT) and returning the
                    matrix to measure at it.
            \param endpoint The solution point, in the system's internal coordinates.
            \param make_matrix Makes the matrix.
            \return Its singular values in decreasing order, as `NumErrorT`.
            */
            template<typename MakeMatrix>
            static Vec<NumErrorT> AtEndpointPrecision(Vec<BaseComplexT> const& endpoint, MakeMatrix const& make_matrix)
            {
                if constexpr (std::is_same<BaseComplexT, complex_dbl>::value)
                    return SingularValuesAsNumErrorT(linalg::SingularValues<complex_dbl>().Compute(make_matrix(endpoint)));
                else
                {
                    if (endpoint.size() > 0 && Precision(endpoint) <= DoublePrecision())
                    {
                        Vec<complex_dbl> endpoint_dbl(endpoint.size());
                        for (Eigen::Index i = 0; i < endpoint.size(); ++i)
                            endpoint_dbl(i) = complex_dbl(endpoint(i));
                        return SingularValuesAsNumErrorT(linalg::SingularValues<complex_dbl>().Compute(make_matrix(endpoint_dbl)));
                    }
                    return SingularValuesAsNumErrorT(linalg::SingularValues<complex_mp>().Compute(make_matrix(endpoint)));
                }
            }

            /**
            \brief Singular values converted to NumErrorT, in the order given.
            \tparam RealT The real type they are held in.
            \param sv The singular values.
            \return The same values as NumErrorT.
            */
            template<typename RealT>
            static Vec<NumErrorT> SingularValuesAsNumErrorT(Vec<RealT> const& sv)
            {
                Vec<NumErrorT> out(sv.size());
                for (Eigen::Index i = 0; i < sv.size(); ++i)
                    out(i) = static_cast<NumErrorT>(sv(i));
                return out;
            }

            /**
            \brief The spectral condition number from a spectrum.

            Without the conjugate patch, the largest singular value over the smallest.  With it, the
            spectrum is completed by the patch's singular values, each exactly 1 (see
            EndpointSpectralConditionNumber), so the ratio is max(s_1, 1) / min(s_n, 1).

            A singular-to-working-precision Jacobian (smallest singular value 0, or an empty list)
            yields +infinity, which compares correctly against any threshold.

            \param singular_values_internal_coords The singular values, largest first (see EndpointSingularValues).
            \param with_conjugate_patch Whether to complete the spectrum with the conjugate patch's 1s.
            \return The spectral condition number, as `NumErrorT`.
            */
            static NumErrorT SpectralConditionNumber(Vec<NumErrorT> const& singular_values_internal_coords, bool with_conjugate_patch)
            {
                if (singular_values_internal_coords.size() == 0)
                    return std::numeric_limits<NumErrorT>::infinity();
                NumErrorT largest = singular_values_internal_coords(0);
                NumErrorT smallest = singular_values_internal_coords(singular_values_internal_coords.size()-1);
                if (with_conjugate_patch)
                {
                    if (largest < NumErrorT(1)) largest = NumErrorT(1);
                    if (smallest > NumErrorT(1)) smallest = NumErrorT(1);
                }
                if (smallest <= 0)
                    return std::numeric_limits<NumErrorT>::infinity();
                return largest / smallest;
            }



        ///////
        //  pack/store helpers for paths that cross processes or threads
        ///////

            // Pack everything computed for one whole path into a single result value.  Used as the
            // thread-safe handoff in BOTH the MPI protocol (serialized over the wire) and the
            // standalone threaded solve (a worker thread packs, the main thread installs via
            // StoreFullPathResult) -- the compute/install split is what keeps shared result arrays
            // race-free when several threads run distinct paths.
            /// \brief Pack everything computed for one whole path into a single result value (thread/MPI handoff).
            /// \param idx The path index to pack.
            /// \return The packed whole-path result.
            parallel::FullPathResult<BaseComplexT> PackFullPathResult(SolnIndT idx) const
            {
                return PathResultFromMetaData(idx, result_.path_metadata_[idx],
                                              result_.points_at_endgame_boundary_[idx], result_.solutions_post_endgame_[idx]);
            }

            /**
            \brief One whole path's result, made from what the path computed by itself.

            \param idx The path's index.
            \param smd The path's metadata; its `midpath`, `endpoint` and `solution` are not read.
            \param boundary_point The point at the endgame boundary.
            \param solution The endpoint, in the solver's coordinates.
            \return The result StoreFullPathResult installs.
            */
            static parallel::FullPathResult<BaseComplexT> PathResultFromMetaData(SolnIndT idx, ZeroDimMetaData<BaseComplexT> const& smd,
                                                                                 Vec<BaseComplexT> const& boundary_point,
                                                                                 Vec<BaseComplexT> const& solution)
            {
                auto const& pre_endgame = smd.pre_endgame;
                auto const& endgame_metadata = smd.endgame;

                parallel::FullPathResult<BaseComplexT> r;
                r.path_index          = idx;
                r.pre_endgame_success_code = pre_endgame.success_code;
                r.boundary_point      = boundary_point;
                r.boundary_stepsize   = pre_endgame.last_used_stepsize;
                r.boundary_precision  = pre_endgame.final_precision;

                r.endgame_success_code   = endgame_metadata.success_code;
                r.solution    = solution;
                r.function_residual = endgame_metadata.function_residual;
                r.condition_number_internal_coords  = endgame_metadata.condition_number_internal_coords;
                r.condition_number_user_coords = endgame_metadata.condition_number_user_coords;
                r.singular_values_user_coords  = endgame_metadata.singular_values_user_coords;
                r.singular_values_internal_coords   = endgame_metadata.singular_values_internal_coords;
                r.newton_residual   = endgame_metadata.newton_residual;
                r.accuracy_estimate_internal_coords = endgame_metadata.accuracy_estimate_internal_coords;
                r.accuracy_estimate_user_coords = endgame_metadata.accuracy_estimate_user_coords;
                r.cycle_number      = endgame_metadata.cycle_number;
                r.precision_digits = endgame_metadata.precision_digits;
                r.accuracy_digits  = endgame_metadata.accuracy_digits;
                r.wall_clock_limit_seconds = pre_endgame.wall_clock_limit_seconds;
                r.path_time_seconds = smd.time_seconds;

                // each stage's own numbers
                r.pre_endgame_num_successful_steps = pre_endgame.num_successful_steps;
                r.pre_endgame_num_failed_steps = pre_endgame.num_failed_steps;
                r.pre_endgame_precision_changed = pre_endgame.precision_changed;
                r.pre_endgame_time_of_first_prec_increase = pre_endgame.time_of_first_prec_increase;
                r.pre_endgame_max_precision_used = pre_endgame.max_precision_used;
                r.pre_endgame_latest_time_used = pre_endgame.latest_time_used;
                r.pre_endgame_latest_path_point = pre_endgame.latest_path_point;
                r.pre_endgame_time_seconds = pre_endgame.time_seconds;
                r.endgame_num_successful_steps = endgame_metadata.num_successful_steps;
                r.endgame_num_failed_steps = endgame_metadata.num_failed_steps;
                r.endgame_precision_changed = endgame_metadata.precision_changed;
                r.endgame_time_of_first_prec_increase = endgame_metadata.time_of_first_prec_increase;
                r.endgame_max_precision_used = endgame_metadata.max_precision_used;
                r.endgame_latest_time_used = endgame_metadata.latest_time_used;
                r.endgame_latest_path_point = endgame_metadata.latest_path_point;
                r.endgame_time_seconds = endgame_metadata.time_seconds;
                r.error_message = smd.error_message;
                return r;
            }

            // Install a whole-path result on the manager.  Overwrites cleanly, so re-dispatching a
            // crossed path in a later resolve round simply replaces its earlier (crossed) result.
            /// \brief Install a whole-path result (from PackFullPathResult) into the shared result arrays.
            /// \param r The packed whole-path result to store.
            void StoreFullPathResult(parallel::FullPathResult<BaseComplexT> const& r)
            {
                auto idx = static_cast<SolnIndT>(r.path_index);
                result_.points_at_endgame_boundary_[idx] = r.boundary_point;
                result_.solutions_post_endgame_[idx] = r.solution;

                // Every field of the stages is written, so a path tracked again in a later round
                // keeps nothing of its earlier attempt.  What postprocessing finds is not touched:
                // it is found once every path is in.
                auto& smd = result_.path_metadata_[idx];
                smd.path_index = idx;
                smd.time_seconds = r.path_time_seconds;
                smd.error_message = r.error_message;

                auto& pre_endgame = smd.pre_endgame;
                pre_endgame = TrackMetaData<BaseComplexT>{};
                pre_endgame.success_code = r.pre_endgame_success_code;
                pre_endgame.num_successful_steps = r.pre_endgame_num_successful_steps;
                pre_endgame.num_failed_steps = r.pre_endgame_num_failed_steps;
                pre_endgame.precision_changed = r.pre_endgame_precision_changed;
                pre_endgame.time_of_first_prec_increase = r.pre_endgame_time_of_first_prec_increase;
                pre_endgame.max_precision_used = r.pre_endgame_max_precision_used;
                pre_endgame.final_precision = r.boundary_precision;
                pre_endgame.last_used_stepsize = r.boundary_stepsize;
                pre_endgame.latest_time_used = r.pre_endgame_latest_time_used;
                pre_endgame.latest_path_point = r.pre_endgame_latest_path_point;
                pre_endgame.time_seconds = r.pre_endgame_time_seconds;
                pre_endgame.wall_clock_limit_seconds = r.wall_clock_limit_seconds;

                // what the midpath check finds is given to every path once the check is over
                smd.midpath = MidpathMetaData{};

                auto& endgame_metadata = smd.endgame;
                endgame_metadata = EndgameMetaData<BaseComplexT>{};
                endgame_metadata.success_code = r.endgame_success_code;
                endgame_metadata.function_residual = r.function_residual;
                endgame_metadata.condition_number_internal_coords = r.condition_number_internal_coords;
                endgame_metadata.condition_number_user_coords = r.condition_number_user_coords;
                endgame_metadata.singular_values_user_coords = r.singular_values_user_coords;
                endgame_metadata.singular_values_internal_coords = r.singular_values_internal_coords;
                endgame_metadata.newton_residual = r.newton_residual;
                endgame_metadata.accuracy_estimate_internal_coords = r.accuracy_estimate_internal_coords;
                endgame_metadata.accuracy_estimate_user_coords = r.accuracy_estimate_user_coords;
                endgame_metadata.cycle_number = r.cycle_number;
                endgame_metadata.precision_digits = r.precision_digits;
                endgame_metadata.accuracy_digits = r.accuracy_digits;
                endgame_metadata.latest_time_used = r.endgame_latest_time_used;
                endgame_metadata.latest_path_point = r.endgame_latest_path_point;
                endgame_metadata.num_successful_steps = r.endgame_num_successful_steps;
                endgame_metadata.num_failed_steps = r.endgame_num_failed_steps;
                endgame_metadata.precision_changed = r.endgame_precision_changed;
                endgame_metadata.time_of_first_prec_increase = r.endgame_time_of_first_prec_increase;
                endgame_metadata.max_precision_used = r.endgame_max_precision_used;
                endgame_metadata.time_seconds = r.endgame_time_seconds;

                // the records seam (ADR-0046): every topology installs completed paths here on
                // the main/manager thread, so the paths file has one writer by construction
                RecordCompletedPath(idx);
            }


        ////////////////////
        //
        //  the structured records directory seam (records; ADR-0046)
        //
        //////////////////

        public:

            /**
            \brief Attach a structured records directory: this solve records to (and
            memoizes/resumes from) it.  Null detaches.  See ADR-0046.
            */
            void RecordTo(std::shared_ptr<records::RecordsDirectory> directory)
            {
                records_ = std::move(directory);
            }

            /// \brief Attach a records directory by path (the AnyZeroDim polymorphic hook).
            /// Uses the process-shared instance for the path: one session history file
            /// per directory per process, however many solvers attach.
            void RecordToPath(std::string const& path) override
            {
                RecordTo(records::RecordsDirectory::Shared(path));
            }

            /**
            \brief The system the records name as this solve's TARGET: what the user
            asked about.

            For the bare engine that is TargetSystem() itself; ZeroDimSolver overrides
            with the pristine user-supplied system -- never the squared/homogenized/
            patched preparation, whose per-solve random coefficients would make two
            asks about the SAME system look like different targets.  The prepared
            system actually tracked is archived completely inside the homotopy.
            */
            virtual SystemType const& RecordsTargetSystem() const { return TargetSystem(); }

            /// \brief Append a raw JSON record to the attached directory (no-op if none).
            void AppendRecordJson(std::string const& record_json) override
            {
                if (records_)
                    records_->Append(boost::json::parse(record_json).as_object());
            }

            /// \brief Store a definition of the given kind (optional role label in the
            /// filename) in the attached directory (empty id if none).
            std::string PutRecordsDefinition(std::string const& content,
                                             std::string const& kind,
                                             std::string const& label = {}) override
            {
                return records_ ? records_->PutDefinition(content, kind, std::nullopt, label)
                                : std::string();
            }

            /**
            \brief Append this solve's answers to its run's file (AnswersOfASolve): called once the
            solutions are found, on every recording solve whose paths all finished and whose checks
            ran.  A solve that took its solutions from the answers writes none, and neither does a
            solve that was stopped, or asked for only some of its paths.  When answers were written
            before, these are appended after them, and the last answers count.
            */
            void RecordAnswers()
            {
                if (!records_ || records_run_id_.empty() || answers_were_recalled_ || result_.stopped_early_
                    || !paths_to_track_.empty())
                    return;
                for (auto const& line : AnswersOfASolve(result_, records_target_values_place_of_path_, records_num_path_rows_))
                    records_->AppendToRunFile(records_run_id_, line);
            }

            /**
            \brief The run's answers, when this solve may take its solutions from them: it recalled
            every path, the answers answer every row of the paths file (no path was tracked again
            after they were written), and they were found with this solve's thresholds.
            \return The answers; empty otherwise.
            */
            std::optional<records::RecordedAnswers> AnswersThatCanBeRecalled() const
            {
                if (!records_ || records_run_id_.empty() || num_start_points_ == 0
                    || result_.num_recalled_ != num_start_points_ || !paths_to_track_.empty())
                    return std::nullopt;
                auto answers = records::LastAnswers(records_->RunFile(records_run_id_));
                if (!answers)
                    return std::nullopt;
                auto const& header = answers->header;
                auto const* num_path_rows = header.if_contains("num_path_rows");
                auto const* num_paths = header.if_contains("num_paths");
                auto const* thresholds = header.if_contains("thresholds");
                if (!num_path_rows || !num_paths || !thresholds || !num_path_rows->is_number() || !num_paths->is_number()
                    || boost::json::value_to<std::size_t>(*num_path_rows) != records_num_path_rows_
                    || boost::json::value_to<unsigned long long>(*num_paths) != num_start_points_
                    || *thresholds != boost::json::value(records::ThresholdsAsJson(this->template Get<PostProcessing>(),
                                                                                   static_cast<double>(result_.final_tolerance_))))
                    return std::nullopt;
                return answers;
            }

            /// \brief The attached records directory (null when not recording).
            std::shared_ptr<records::RecordsDirectory> const& Records() const { return records_; }

            /// \brief How many paths there are to answer: the start system's start point count.
            ///
            /// Known once PreSolveSetup has run, which is before the first path event, so a
            /// watcher can size itself from the AlgorithmStarted event.  Zero before that, except for
            /// a ZeroDimSolver, which counts the points of the start system of the solve it would run now.
            unsigned long long NumPaths() const { BuildTheSystemsOfTheSolveItWouldRunNow(); return num_start_points_; }

            /**
            \brief What may be said when asking for an observer on each path, besides its type and name.
            */
            struct PathObserverOptions
            {
                std::function<bool(std::size_t)> paths;  ///< Whether the path with this index gets an observer; empty means every path.
                bool store = true;  ///< Whether the observer is stored with its path when the path ends.  If not, it hears its path and is let go.
                std::function<void(typename ResultT::PathView const&)> on_path_complete;  ///< Called with each finished path, on the thread running Solve(), one call at a time; the observer is then released.  Requires store.
            };

            /**
            \brief Ask for an observer on each path of the solves that follow (ADR-0095).

            For each path the solver runs, it makes a fresh ObserverT, attaches it to the tracker
            that runs the path, to its endgame, or to both, by the kind of thing ObserverT observes,
            and takes it off when the path ends.  This is the same in a serial, a threaded and an MPI
            solve, and no observer is touched by two threads.

            \code
            auto steps = solver.template ObservePaths<StepCounter<TrackerType>>("steps");
            auto const result_zd = solver.Solve();
            auto const& counter = result_zd.Paths()[17].Get(steps);
            \endcode

            Do not call it while a solve is running.

            \tparam ObserverT The observer type.  This overload default-constructs it.
            \param name The name of the request, used by result_zd.Paths()[i].Get(name) and in error messages.
            \param options Which paths, whether to store, and a function to call with each finished path.
            \return The key that gets this request's observer from a path.
            \throws InvalidArgument if the name is empty or taken, or the options contradict each other.
            \throws IncompatibleObserver if ObserverT observes neither this solver's tracker nor its endgame.
            */
            template<class ObserverT>
            PathObserverKey<ObserverT> ObservePaths(std::string name, PathObserverOptions options = {})
            {
                return ObservePaths<ObserverT>(std::move(name), [](){ return std::make_shared<ObserverT>(); }, std::move(options));
            }

            /**
            \brief Ask for an observer on each path, made by the given function.

            \tparam ObserverT The observer type.
            \param name The name of the request.
            \param make Called with no arguments, on the thread that runs a path, to make that path's observer: returns std::shared_ptr<ObserverT>.
            \param options Which paths, whether to store, and a function to call with each finished path.
            \return The key that gets this request's observer from a path.
            \see ObservePaths(std::string, PathObserverOptions)
            */
            template<class ObserverT, class MakeT, typename = std::enable_if_t<std::is_invocable_r_v<std::shared_ptr<ObserverT>, MakeT&>>>
            PathObserverKey<ObserverT> ObservePaths(std::string name, MakeT make, PathObserverOptions options = {})
            {
                auto const id = AddPathObserverRequest(std::move(name), typeid(ObserverT),
                    [make]() mutable -> std::shared_ptr<AnyObserver> { return make(); }, std::move(options));
                SetHowToSend<ObserverT>(path_observer_requests_.back());
                return PathObserverKey<ObserverT>{ id };
            }

            /**
            \brief Ask for an observer on each path, of a type known only when the program runs.

            What ObservePaths is built on, and what the Python bindings call.

            \param name The name of the request.
            \param type The type of observer `make` returns.
            \param make Makes a fresh observer.
            \param options Which paths, whether to store, and a function to call with each finished path.
            \return The id of the request.
            */
            std::size_t AddPathObserverRequest(std::string name, std::type_index type,
                                               std::function<std::shared_ptr<AnyObserver>()> make, PathObserverOptions options = {})
            {
                if (name.empty())
                    throw InvalidArgument("an observer asked for on each path needs a name");
                for (auto const& request : path_observer_requests_)
                    if (request.name == name)
                        throw InvalidArgument("there is already an observer named '" + name + "' on each path; stop observing with it first, or choose another name");
                if (options.on_path_complete && !options.store)
                    throw InvalidArgument("observer '" + name + "': on_path_complete is given the stored observer, so it cannot be combined with store = false");

                // Make one now, so that a request that cannot work fails here and not on the first path.
                auto const probe = make();
                if (!probe)
                    throw InvalidArgument("observer '" + name + "': the function that makes it returned no observer");
                auto const kind = probe->ObservedKind();
                bool const the_endgame_observes = std::visit([&kind](auto const& selected){ return selected.ObservableIsA(kind); }, endgame_);
                if (!tracker_.ObservableIsA(kind) && !the_endgame_observes)
                    throw IncompatibleObserver("observer '" + name + "' observes " + boost::core::demangle(kind.name())
                                               + ", which is neither this solver's tracker nor its endgame");

                PathObserverRequest request;
                request.id = next_path_observer_request_id_++;
                request.name = std::move(name);
                request.type = type;
                request.make = std::move(make);
                request.selects = std::move(options.paths);
                request.store = options.store;
                if (options.on_path_complete)
                    on_path_complete_[request.id] = std::move(options.on_path_complete);
                path_observer_requests_.push_back(std::move(request));
                return path_observer_requests_.back().id;
            }

            /**
            \brief Stop making the observer with this name on each path.

            The results of earlier solves keep the observers they hold.

            \throws InvalidArgument if there is no request with that name.
            */
            void StopObservingPaths(std::string const& name)
            {
                auto const id = PathObserverRequestNamed(name).id;
                on_path_complete_.erase(id);
                path_observer_requests_.erase(std::remove_if(path_observer_requests_.begin(), path_observer_requests_.end(),
                    [id](PathObserverRequest const& request){ return request.id == id; }), path_observer_requests_.end());
            }

            /**
            \brief Say how the observers of a request are sent from the rank that ran their path.

            ObservePaths does this itself for a type with a serialize member.  The Python bindings
            call it for an observer written in Python, which is sent by pickling.

            \param name The request.
            \param write Writes an observer into bytes.
            \param read Reads those bytes into a fresh observer.
            */
            void SetHowToSendPathObservers(std::string const& name,
                                           std::function<std::string(std::shared_ptr<AnyObserver> const&)> write,
                                           std::function<void(std::shared_ptr<AnyObserver> const&, std::string const&)> read)
            {
                auto const id = PathObserverRequestNamed(name).id;
                for (auto& request : path_observer_requests_)
                    if (request.id == id)
                    {
                        request.write = std::move(write);
                        request.read = std::move(read);
                    }
            }

            /// \brief The observers asked for on each path, in the order they were asked for.
            std::vector<PathObserverRequest> const& PathObserverRequests() const { return path_observer_requests_; }

            /// \brief The request with this name.
            /// \throws InvalidArgument if there is none.
            PathObserverRequest const& PathObserverRequestNamed(std::string const& name) const
            {
                for (auto const& request : path_observer_requests_)
                    if (request.name == name)
                        return request;
                throw InvalidArgument("no observer named '" + name + "' was asked for on each path");
            }

            /// \brief The request with this id.
            /// \throws InvalidArgument if there is none, which means observing with it was stopped.
            PathObserverRequest const& PathObserverRequestWithId(std::size_t id) const
            {
                for (auto const& request : path_observer_requests_)
                    if (request.id == id)
                        return request;
                throw InvalidArgument("this key's observer is no longer asked for on each path");
            }

            /**
            \brief Track only these paths in the solves that follow; an empty list means all.

            A path tracked this way is the same computation as in a full solve, because a path
            depends on the systems, settings, seed and its index, not on the paths before it
            (ADR-0071).  What a full solve does to paths *together* is left out: the crossing
            check at the endgame boundary, and so any re-track it would have asked for.  The
            other paths read NotSelected, and are not counted as never started.

            \param indices The path indices to track, each below the number of start points.
            \throws std::out_of_range for an index no path has: here when the solver has its start
            points already (ZeroDimSolver), and otherwise when a solve begins.
            */
            void SetPathsToTrack(std::vector<SolnIndT> indices)
            {
                auto asked_for = std::set<SolnIndT>(indices.begin(), indices.end());
                if (HasStartSystem())
                    RequirePathsExist(asked_for);
                paths_to_track_ = std::move(asked_for);
            }

            /// \brief Refuse an index that no path of the start points in place has.
            /// \param indices The path indices asked for.
            /// \throws std::out_of_range for the first one that is too large.
            void RequirePathsExist(std::set<SolnIndT> const& indices) const
            {
                for (auto const idx : indices)
                    if (static_cast<unsigned long long>(idx) >= num_start_points_)
                        throw std::out_of_range("SetPathsToTrack: there is no path "
                            + std::to_string(static_cast<unsigned long long>(idx)) + "; this solve has "
                            + std::to_string(num_start_points_));
            }

            /// \brief The digest of this solver's settings, as a records ask carries it: SHA-256
            /// of CanonicalSettingsText().
            std::string SettingsDigestHex() const
            {
                return detail::Sha256(CanonicalSettingsText()).Hex();
            }

            /**
            \brief Attach the ambient records directory (manager rank only; workers never
            touch the records).

            Recording is OPT-IN for every solver, the CLI and `bertini.solve` alike
            (ADR-0091): `BERTINI_RECORDS_DIR` names the directory, and without it nothing
            is recorded.  The resolution lives in `records::AmbientRecordsPath`.  An
            explicit `RecordTo(...)` always wins over the ambient resolution.
            */
            void MaybeAttachAmbientRecords()
            {
                if (records_)
                    return;
                if (auto const dir = records::AmbientRecordsPath())
                    records_ = records::RecordsDirectory::Shared(*dir);
            }

            /**
            \brief Declare where this solve's start points came from, for the records
            (chains and givens).

            By default a solve's start points derive from the target + seed (canonical
            start labels -- provenance bottoms out at the start system).  When the caller
            supplies start points -- a prior run's solutions (a CHAIN) or external data (a
            GIVEN) -- pass one reference object per path, e.g.
            `{"kind":"point_ref","run":<id>,"index":i}` or
            `{"kind":"given_ref","given":<definition id>,"index":i}`.  They are written in
            the paths' records and are not part of the ask: the ask names the start points
            from the start set (the run and indices they came from, else the points), so it
            is the same whether the solve is recorded or not.

            Call before Solve() (and before RecordsAsk()/EnsureRunRecorded()).  What is declared
            is for the next solve alone, which forgets it when it ends, and that solve refuses a
            number of references other than its number of paths.

            \param refs One provenance object per start point, in path-index order.
            */
            void SetRecordedStartProvenance(std::vector<boost::json::object> refs)
            {
                records_start_refs_ = std::move(refs);
            }

            /**
            \brief The canonical text of this solver's FULL settings: the algorithm-level
            configs, then the tracker's own, then the endgame's -- everything that decides
            what gets computed (the second plank of archiving the algorithms).

            The order is the contract (fixed per solver kind): version line; ZeroDimConf,
            Tolerances, AutoRetrack, PostProcessing; the tracker's Stepping, Newton,
            Predictor, and precision config (fixed or adaptive); then the endgame's configs
            in its AlgoTraits::NeededConfigs declaration order; then Midpath; then the
            tracker's path truncation threshold (missing until b2cfgenc/5); then what replaces
            the tracker's settings at the endgame boundary (SettingsDuringEndgame, one line and
            one more for each of its stepping and Newton configs that is given).  One encoding
            per line, trailing newline.  The settings digest is SHA-256 over exactly this text.

            Midpath sits last because the order is extended by APPENDING, never by inserting
            or reordering (ADR-0043) -- it is an algorithm-level config and reads out of
            place there, which is the visible price of a rule worth keeping.  It was missing
            until b2cfgenc/4: it governs path-crossing detection, so two solves that disagree
            about `same_point_tolerance` can reach different answers, and until the bump they
            were the same ask and recalled each other's results.

            \return The versioned canonical settings text.
            */
            std::string CanonicalSettingsText() const
            {
                std::ostringstream text;
                text << records::ConfigEncodingVersion << "\n"
                     << records::CanonicalEncoding(ZeroDimConfigAsASolveSettlesIt()) << "\n"
                     << records::CanonicalEncoding(this->template Get<Tolerances>()) << "\n"
                     << records::CanonicalEncoding(this->template Get<AutoRetrack>()) << "\n"
                     << records::CanonicalEncoding(this->template Get<PostProcessing>()) << "\n"
                     << records::CanonicalEncoding(this->template Get<tracking::SteppingConfig>()) << "\n"
                     << records::CanonicalEncoding(this->template Get<tracking::NewtonConfig>()) << "\n"
                     << records::CanonicalEncoding(this->template Get<tracking::TrackerConfig>().predictor) << "\n"
                     // as given for adaptive precision (its bounds may be auto, ADR-0116); for fixed
                     // precision, the precision in effect
                     << records::CanonicalEncoding(this->template Get<PrecisionConfig>()) << "\n";
                std::visit([this, &text](auto const& selected)
                {
                    using SelectedT = std::decay_t<decltype(selected)>;
                    AppendEndgameConfigEncodings(text, typename endgame::AlgoTraits<SelectedT>::NeededConfigs{});
                }, endgame_);
                text << records::CanonicalEncoding(this->template Get<MidpathConfig>()) << "\n"
                     << records::CanonicalPathTruncation(this->template Get<tracking::TrackerConfig>().path_truncation_threshold) << "\n"
                     << records::CanonicalEncoding(this->template Get<SettingsDuringEndgame>()) << "\n";
                return text.str();
            }

            /**
            \brief The ask of this solve: what is asked (WhatIsAsked), then what tells two runs of it
            apart and what the solve used.

            After the slots of WhatIsAsked come, in this order: `computed_by`, the release line and
            BehaviorNumber of this build (records::ComputedBy), so a record of another build is not
            recalled (#420); `gamma_value`, for a solve of a family's parameter homotopy with a gamma,
            the number the solve used, drawn or stated, as its canonical text
            (ExactNumber::CanonicalText); `homotopy`, for a ZeroDimSolver, the content digest of the
            homotopy it built from the seed, so that a solve built again from the ask can be checked
            against it; `start`, what the start points are (the run and the
            indices they were taken from, else a digest of the points), when they were given from
            outside; `random_stream_keys`, the digest of the paths' keys, when keys were assigned;
            and `seed`, the seed the solve ran under.

            The ask is the same whether the solve is recorded or not.  Its id is the run's
            (RunId).

            \return The ask as a json object (hashed for the run id).
            */
            boost::json::object RecordsAsk() const
            {
                auto ask = WhatIsAsked();
                // recall promises what THIS build would compute (#420); it is not what the caller
                // stated, so it is not in the text the seed is derived from
                ask["computed_by"] = records::ComputedBy();
                if (auto const value = GammaValueOfThisSolve())
                    ask["gamma_value"] = value->CanonicalText();
                // the homotopy a ZeroDimSolver built from the seed: redundant with the seed, and there
                // so that a solve built again from the ask can be checked against it
                if (StartSystemItBuilds())
                    ask["homotopy"] = Homotopy().ContentDigest().Hex();
                // start points from outside are identity: the run and the indices they were taken
                // from, else the points themselves.  Without it, two solves of one homotopy from
                // different given points were one ask, and the second was answered with the first's
                // endpoints (bertiniteam/b2#498).  It is the same whether the solve is recorded or not.
                auto const start_identity = StartIdentityOfThisSolve();
                if (!start_identity.empty())
                    ask["start"] = start_identity;
                // keys given with the start points name the paths' streams, so they are asked
                if (!start_of_this_solve_.random_stream_keys.empty())
                    ask["random_stream_keys"] = DigestOfTheRandomStreamKeys();
                ask["seed"] = static_cast<std::int64_t>(GetGlobalSeed());
                return ask;
            }

            /**
            \brief The value of gamma in a solve of a family's parameter homotopy: the stated number,
            or the one drawn for the solve.
            \return The number; empty for a homotopy given as a system, for `Gamma::None()`, and for a
            random gamma not yet drawn.
            */
            std::optional<ExactNumber> GammaValueOfThisSolve() const
            {
                if (!parameter_homotopy_)
                    return std::nullopt;
                auto const& chosen = parameter_homotopy_->ChosenGamma();
                if (chosen.IsStated())
                    return chosen.StatedValue();
                if (chosen.IsRandom() && gamma_of_the_homotopy_ && gamma_of_the_homotopy_->IsStated())
                    return gamma_of_the_homotopy_->StatedValue();
                return std::nullopt;
            }

            /**
            \brief What this solve is asked: the part of its ask that does not come from its seed, which
            is what the caller stated.  Its digest and the master seed give the solve its seed
            (SeedForASolve, ADR-0130).

            Its slots: `op`, `tracker`, `endgame`; then for a solve of a family's parameter homotopy
            `parameter_homotopy`, the homotopy's digest with no values
            (ParameterHomotopy::ParameterizedHomotopyDigest), `gamma`, gamma as stated (`none`,
            `random`, or the stated number's canonical text), and the start and target values by the
            digests of their canonical texts (`start_values`, `target_values`), or for a solve that
            gives each path its own values `values_of_each_path`; for a ZeroDimSolver, which builds its
            homotopy from the seed when it solves, `target`, the content digest of the system as the
            caller gave it, and `start_system`, the kind of start system it builds; for a homotopy
            given as a system, whose homotopy and gamma the caller made, `target` and `homotopy`,
            content digests; then `config`, and `settings_per_path` when some path was given settings.
            No slot holds a digest of a homotopy drawn from the seed, with a random gamma or a start
            system's coefficients; nothing about the build that computes it is in it
            (`computed_by` is in the ask alone), so a new build or release gives a solve the same
            random numbers; and the start points and their keys are not in it, so a solve from some
            of another's start points runs under the same seed, and every path to a target is a path
            of one homotopy.

            The text is the same whether the solve is recorded or not.

            \return What is asked, as a json object.
            */
            boost::json::object WhatIsAsked() const
            {
                boost::json::object asked;
                asked["op"] = "zerodim";
                asked["tracker"] = tracking::TrackerTraits<TrackerType>::kRecordName;
                asked["endgame"] = std::visit([](auto const& selected)
                {
                    return endgame::AlgoTraits<std::decay_t<decltype(selected)>>::kRecordName;
                }, endgame_);
                if (parameter_homotopy_)
                {
                    auto const& homotopy = *parameter_homotopy_;
                    asked["parameter_homotopy"] = homotopy.ParameterizedHomotopyDigest().Hex();
                    asked["gamma"] = records::GammaAsStated(homotopy.ChosenGamma());
                    if (values_per_path_)
                        asked["values_of_each_path"] = values_per_path_->digest_of_the_values_of_each_path;
                    else
                    {
                        asked["start_values"] = homotopy.StartParameters().ContentDigest().Hex();
                        asked["target_values"] = homotopy.TargetParameters().ContentDigest().Hex();
                    }
                }
                else if (auto const start_system = StartSystemItBuilds())
                {
                    // the homotopy comes from the seed, so it is in the ask and not here
                    asked["target"] = RecordsTargetSystem().ContentDigest().Hex();
                    asked["start_system"] = *start_system;
                }
                else
                {
                    asked["target"] = RecordsTargetSystem().ContentDigest().Hex();
                    asked["homotopy"] = Homotopy().ContentDigest().Hex();
                }
                asked["config"] = SettingsDigestHex();
                if (!settings_per_path_.empty())
                    asked["settings_per_path"] =
                        detail::Sha256(records::CanonicalSettingsPerPathText(settings_per_path_)).Hex();
                return asked;
            }

            /**
            \brief Append the canonical encodings of the selected endgame's configs (its
            AlgoTraits::NeededConfigs, in declaration order) to the settings text: the settings of
            the endgame that runs, and not those of the others.

            \tparam EGConfTs The endgame's config types, from its NeededConfigs list.
            \param text The settings text being built.
            */
            template <typename... EGConfTs>
            void AppendEndgameConfigEncodings(std::ostringstream& text,
                                              detail::TypeList<EGConfTs...>) const
            {
                ((text << records::CanonicalEncoding(
                    this->template Get<EGConfTs>()) << "\n"), ...);
            }

            /**
            \brief Ensure this solve's run header is on record (appending it if absent) and
            set the run id.  Requires an attached directory; call after PreSolveSetup.

            Everything needed to track the run again is on disk when this returns, before any
            path is tracked, so a run that throws or is killed can still be reproduced (#555).

            \param start_points The points the paths start from, in path-index order.
            */
            void EnsureRunRecorded(std::vector<Vec<BaseComplexT>> const& start_points)
            {
                auto const ask = RecordsAsk();
                records_run_id_ = result_.run_id_;   // RunId(ask), worked out in PreSolveSetup

                // Where the paths start.  For a ZeroDimSolver, at the points of the start system it
                // built, which the ask makes again, so no point is filed.  When every start point is a
                // solution of one earlier run whose answers are in this directory, the path table names
                // that run and each path's solution of it, and no point is filed.  Otherwise the distinct start points are
                // filed, each once, before the run's file names them, and the path table gives each
                // path its point; and where they came from: points somebody gave us bare are a given,
                // points the start system made are named by their index, and points the caller took
                // from earlier runs by the references the caller declared.
                records::PathTable table;
                table.num_paths = static_cast<std::size_t>(num_start_points_);
                bool cites_start_points = false;
                auto const as_solutions = StartPointsAsSolutionsOfAnEarlierRun();
                std::optional<std::string> earlier_run;
                // (unless the caller declared where they came from, which are then filed as declared)
                auto const start_system_it_builds = records_start_refs_.empty() ? StartSystemItBuilds() : std::nullopt;
                if (start_system_it_builds)
                {
                    // the points of the start system the solver built from the target and the seed,
                    // which the ask holds: path i starts at its point i, made again, and none is filed
                    table.start_points_came_from = {{"kind", "start_system"}};
                }
                else if (as_solutions)
                {
                    earlier_run = std::string(as_solutions->at("run").as_string());
                    table.start_points_came_from = *as_solutions;
                    for (std::size_t path = 0; path < table.num_paths; ++path)
                        table.start_point_of_path.push_back(start_of_this_solve_.indices.empty() ? path : start_of_this_solve_.indices[path]);
                }
                else
                {
                    cites_start_points = records_start_refs_.empty() && !StartSystem().GivenStartIdentity().empty();
                    std::vector<Vec<BaseComplexT>> distinct;
                    std::map<std::string, std::size_t> place_of_point;
                    for (auto const& point : start_points)
                    {
                        auto const [found, is_new] = place_of_point.emplace(boost::json::serialize(records::EncodePoint(point)), distinct.size());
                        if (is_new)
                            distinct.push_back(point);
                        table.start_point_of_path.push_back(found->second);
                    }
                    table.start_points = records_->PutDefinition(records::StartPointsAsJson(distinct), "start_points");
                    if (!records_start_refs_.empty())
                    {
                        boost::json::array refs;
                        for (auto const& ref : records_start_refs_)
                            refs.push_back(ref);
                        table.start_points_came_from = {{"kind", "point_refs"}, {"refs", std::move(refs)}};
                    }
                    else if (cites_start_points)
                        table.start_points_came_from = {{"kind", "given_ref"}, {"given", table.start_points}};
                    else
                        table.start_points_came_from = {{"kind", "start_label"}};
                }
                bool is_the_index = true;
                for (std::size_t path = 0; path < table.start_point_of_path.size() && is_the_index; ++path)
                    is_the_index = table.start_point_of_path[path] == path;
                if (is_the_index)
                    table.start_point_of_path.clear();
                table.random_stream_keys = start_of_this_solve_.random_stream_keys;

                // the run's two files are made BEFORE anything refers to them: the run's file
                // begins with the lines of the ask, its header and what each path runs with, so a
                // wandering file says what run and ask it answers and any path can be tracked again
                // from it; the paths file begins with the names of the fields of its rows.
                // Idempotent on resume.
                bool const never_asked = records_->EnsureRunFile(records_run_id_, RunFileHeader(ask),
                    LinesOfWhatEachPathRunsWith(table));
                records_->EnsurePathsFile(records_run_id_,
                    {{"kind", "fields"},
                     {"schema", records::RecordSchemaVersion},
                     {"run", records_run_id_},
                     {"rows", "path"},
                     {"fields", records::PathRowFields<BaseComplexT>()}});

                // A run's file nobody had made means a new ask, so the history is not read
                // at all.  When the file was there the run header usually is too, but a kill
                // between the two leaves the file alone, and then the header is still owed.
                // The recall event narrating a re-ask lands after recall runs
                // (RecallRecordedPaths knows the counts).
                records_run_resumed_ = !never_asked && records_->HasRun(records_run_id_);
                if (records_run_resumed_)
                    return;

                boost::json::object header;
                header["kind"] = "run";
                header["schema"] = records::RecordSchemaVersion;
                header["when"] = records::TimeStampNow();
                header["run"] = records_run_id_;
                header["op"] = "zerodim";
                // which software wrote this, commit included -- descriptive; what decides
                // recall is the ask's computed_by
                header["producer"] = records::ProducerInfo();
                header["ask"] = ask;
                if (parameter_homotopy_)
                {
                    // a family's parameter homotopy is filed once, with no values, whatever members
                    // its solves go to; no system is filed: the run's file holds the values
                    records::FileParameterHomotopy(*records_, *parameter_homotopy_);
                    header["family_digest"] = parameter_homotopy_->Family().ParameterizedSystemDigest().Hex();
                }
                else
                    ArchiveTheSystemsOfThisSolve(ask, header);
                // the settings, reconstructible: the SAME canonical text the digest is over
                std::string const config_digest_hex(ask.at("config").as_string());
                if (!records_->HasDefinition(config_digest_hex, "configs"))
                    records_->PutDefinition(
                        records::ConfigTextAsJson(CanonicalSettingsText(), config_digest_hex),
                        "configs", config_digest_hex);
                // and the settings some paths ran with, likewise
                if (auto const* per_path = ask.if_contains("settings_per_path"))
                {
                    std::string const per_path_digest_hex(per_path->as_string());
                    if (!records_->HasDefinition(per_path_digest_hex, "configs"))
                        records_->PutDefinition(
                            records::SettingsPerPathTextAsJson(
                                records::CanonicalSettingsPerPathText(settings_per_path_), per_path_digest_hex),
                            "configs", per_path_digest_hex);
                }
                {
                    auto [variable_names, user_variable_names] = VariableNamesForTheRecords();
                    header["variables"] = std::move(variable_names);
                    header["variables_user"] = std::move(user_variable_names);
                }
                header["num_paths"] = static_cast<std::int64_t>(num_start_points_);
                if (start_system_it_builds)
                    header["start_system"] = *start_system_it_builds;
                else if (earlier_run)
                    header["start_points_are_solutions_of"] = *earlier_run;
                else
                    header["start_points"] = table.start_points;
                // where this run's record is: history refers, runs/ holds
                header["run_file"] = records::RecordsDirectory::RunFileName(records_run_id_);
                header["paths_file"] = records::RecordsDirectory::PathsFileName(records_run_id_);
                records_->Append(header);
                if (cites_start_points)
                    records_->Append({{"kind", "given"},
                                      {"source", table.start_points},
                                      {"role", "start_points"},
                                      {"run", records_run_id_},
                                      {"when", records::TimeStampNow()}});
            }

            /**
            \brief For a solve that is not of a family's parameter homotopy: file the systems it was
            asked about and tracked, and say them in the history's run line.  A ZeroDimSolver files the
            target alone, once, since it builds everything else from the target and the seed.

            \param ask The ask.
            \param header The history's run line, which gains `target_digest`, at adaptive precision
            `adaptive_precision_bounds`, and for a homotopy given as a system `tracked_target`.
            */
            void ArchiveTheSystemsOfThisSolve(boost::json::object const& ask, boost::json::object& header)
            {
                // the archived system is a JSON document (like the configs): a
                // structured "system" parts view (variable groups, functions, ...) and
                // the CANONICAL ENCODING (b2sysenc) -- exact and complete: every block
                // (slices, randomization, blends), patch, and gamma survives.  Classic
                // syntax appears nowhere (an input/compat format, not an output one).
                // The encoding is the digest PREIMAGE, so the definition id EQUALS
                // target_digest and a copied-out file verifies itself (hash .encoding).
                // A system already stored is not rendered again: a sweep solves one target
                // many times.
                auto const archive_system = [this](SystemType const& system, std::string const& digest_hex)
                {
                    if (records_->HasDefinition(digest_hex, "systems"))
                        return;
                    records_->PutDefinition(
                        records::SystemEncodingAsJson(system.CanonicalEncodingText(), digest_hex,
                                                      io::SystemPartsJson(system)),
                        "systems", digest_hex);
                };
                std::string const target_digest_hex(ask.at("target").as_string());
                archive_system(RecordsTargetSystem(), target_digest_hex);
                // the field holds a DIGEST -- dereferencing it to the definitions/
                // file is the reader's job (its id equals this digest)
                header["target_digest"] = target_digest_hex;
                // The adaptive-precision bounds the paths are tracked with.  They are in the header
                // and not in the ask: the ask's config says which of them are auto, and those
                // follow from the homotopy and the seed, which the ask holds.
                if (auto const bounds = BoundsAsJson(result_.adaptive_precision_bounds_used_); !bounds.is_null())
                    header["adaptive_precision_bounds"] = bounds;
                // A ZeroDimSolver built its homotopy and the target it tracked from the target, the
                // kind of start system and the seed, which the ask holds, so neither is filed: a
                // re-track builds them again (ADR-0131).
                if (StartSystemItBuilds())
                    return;
                // A homotopy given as a system is archived: its exact coefficients (gamma,
                // start-system constants, blend structure) are what the paths followed, and no seed
                // can rebuild a homotopy constructed before this solve began.
                archive_system(Homotopy(), std::string(ask.at("homotopy").as_string()));
                // the target as the solver used it judges the endpoints (residual, finiteness), so a
                // re-track needs that one.  For the bare engine it is the target already stored.
                auto const tracked_target_digest_hex = TargetSystem().ContentDigest().Hex();
                archive_system(TargetSystem(), tracked_target_digest_hex);
                // what it takes to track this run again, beside the ask's homotopy, config, seed
                header["tracked_target"] = tracked_target_digest_hex;
            }

            /**
            \brief Adaptive-precision bounds as the records write them: each by its name, `auto` or
            the number as exact text (records::ExactDoubleText).
            \param bounds The bounds; empty at fixed precision.
            \return The object; null when there are no bounds.
            */
            static boost::json::value BoundsAsJson(std::optional<tracking::AdaptivePrecisionBounds> const& bounds)
            {
                if (!bounds)
                    return nullptr;
                auto as_json = [](tracking::AdaptivePrecisionBound const& bound) -> boost::json::value
                {
                    if (bound.IsAuto())
                        return "auto";
                    return boost::json::value(records::ExactDoubleText(bound.StatedValue()));
                };
                return boost::json::object{
                    {"coefficient_bound",         as_json(bounds->coefficient_bound)},
                    {"degree_bound",              as_json(bounds->degree_bound)},
                    {"linear_solve_error_bound",  as_json(bounds->linear_solve_error_bound)},
                    {"jacobian_eval_error_bound", as_json(bounds->jacobian_eval_error_bound)},
                    {"function_eval_error_bound", as_json(bounds->function_eval_error_bound)}};
            }

            /**
            \brief The lines of the run's file after its header: for a solve of a family's parameter
            homotopy gamma, the distinct sets of parameter values, the distinct homotopies and the
            path table; for any other solve the path table alone (records/what_each_path_runs_with.hpp).
            Notes for the answers the place of each path's target values.

            \param table The path table, with where each path starts and its key said; the homotopy of
            each path is said here.
            \return The lines.
            */
            std::vector<boost::json::object> LinesOfWhatEachPathRunsWith(records::PathTable table)
            {
                std::vector<boost::json::object> lines;
                if (parameter_homotopy_)
                {
                    auto const& homotopy = *parameter_homotopy_;
                    table.is_of_a_parameter_homotopy = true;
                    lines.push_back(records::GammaLine(homotopy.ChosenGamma(), GammaValueOfThisSolve()));

                    // each distinct set of values once, by its digest; each distinct homotopy once
                    std::map<std::string, std::size_t> place_of_values;
                    std::vector<boost::json::object> value_lines, homotopy_lines;
                    auto const place_of = [&](ParameterValues const& values, std::string const& digest_hex)
                    {
                        auto const [found, is_new] = place_of_values.emplace(digest_hex, place_of_values.size());
                        if (is_new)
                            value_lines.push_back(records::ParameterValuesLine(found->second, values, digest_hex));
                        return found->second;
                    };
                    if (!values_per_path_)
                    {
                        auto const start = place_of(homotopy.StartParameters(), homotopy.StartParameters().ContentDigest().Hex());
                        auto const target = place_of(homotopy.TargetParameters(), homotopy.TargetParameters().ContentDigest().Hex());
                        homotopy_lines.push_back(records::HomotopyLine(0, start, target,
                                                                       BoundsAsJson(result_.adaptive_precision_bounds_used_)));
                        records_target_values_place_of_path_.assign(table.num_paths, target);
                    }
                    else
                    {
                        auto const& values = *values_per_path_;
                        std::vector<std::size_t> place_of_homotopy(values.homotopy_of_path.size());
                        std::vector<std::size_t> target_of_homotopy;
                        for (std::size_t path = 0; path < values.homotopy_of_path.size(); ++path)
                        {
                            if (values.homotopy_of_path[path] != path)
                            {
                                place_of_homotopy[path] = place_of_homotopy[values.homotopy_of_path[path]];
                                continue;
                            }
                            auto const& digests = values.digests_of_the_values_of_homotopy[path];
                            auto const start = place_of(values.every_value_at_the_start[path], digests.first);
                            auto const target = place_of(values.every_value_at_the_target[path], digests.second);
                            place_of_homotopy[path] = homotopy_lines.size();
                            std::optional<tracking::AdaptivePrecisionBounds> bounds;
                            if (auto const& config = values.adaptive_precision_of_homotopy[path])
                                bounds = config->Bounds();
                            homotopy_lines.push_back(records::HomotopyLine(homotopy_lines.size(), start, target,
                                                                           BoundsAsJson(bounds)));
                            target_of_homotopy.push_back(target);
                        }
                        records_target_values_place_of_path_.clear();
                        for (auto const place : place_of_homotopy)
                            records_target_values_place_of_path_.push_back(target_of_homotopy[place]);
                        table.homotopy_of_path = std::move(place_of_homotopy);
                    }
                    lines.insert(lines.end(), value_lines.begin(), value_lines.end());
                    lines.insert(lines.end(), homotopy_lines.begin(), homotopy_lines.end());
                }
                auto table_lines = records::PathTableLines(table);
                lines.insert(lines.end(), table_lines.begin(), table_lines.end());
                return lines;
            }

            /**
            \brief The names of the target's variables, in the solver's coordinates and in the user's.

            The solver's order labels an endpoint's coordinates truthfully (a homogenized point has
            more coordinates than the user's variables); the user's, in dehomogenized-point order,
            labels the endpoint in the user's coordinates.

            \return The solver's names, then the user's.
            */
            std::pair<boost::json::array, boost::json::array> VariableNamesForTheRecords() const
            {
                boost::json::array variable_names, user_variable_names;
                auto const& homogenizers = TargetSystem().HomogenizingVariables();
                for (auto const& v : TargetSystem().Variables())
                {
                    variable_names.push_back(boost::json::value(v->name()));
                    bool const is_homogenizer = std::find(homogenizers.begin(),
                        homogenizers.end(), v) != homogenizers.end();
                    if (!is_homogenizer)
                        user_variable_names.push_back(boost::json::value(v->name()));
                }
                return {std::move(variable_names), std::move(user_variable_names)};
            }

            /**
            \brief The first line of this run's file: what the file is, what was asked, who wrote it,
            what a reader of the paths file needs beside it, and the file of the directory that says
            what every line means (`lines_described_in`).

            For a ZeroDimSolver it also says the kind of start system (`start_system`); for a homotopy
            given as a system, the system the endpoints are judged against (`tracked_target`); a solve
            of a parameter homotopy has a member for each target, which its homotopies say.

            \param ask The ask.
            \return The header.
            */
            boost::json::object RunFileHeader(boost::json::object const& ask) const
            {
                boost::json::object header;
                header["kind"] = "header";
                header["schema"] = records::RecordSchemaVersion;
                header["run"] = records_run_id_;
                header["ask"] = ask;
                header["producer"] = records::ProducerInfo();
                auto [variable_names, user_variable_names] = VariableNamesForTheRecords();
                header["variables"] = std::move(variable_names);
                header["variables_user"] = std::move(user_variable_names);
                // for a ZeroDimSolver the kind of start system, in words: the target it tracked is built
                // again from the ask, and the target's own variable structure, homogenized, takes an
                // endpoint to the user's coordinates.  For a homotopy given as a system, the system the
                // endpoints are judged against, whose variable structure does.
                if (auto const start_system = StartSystemItBuilds())
                    header["start_system"] = *start_system;
                else if (!parameter_homotopy_)
                    header["tracked_target"] = TargetSystem().ContentDigest().Hex();
                // the file at the top of the directory that says what every kind of line in the
                // file, and every field, means, written once for the directory
                header["lines_described_in"] = records::LinesDescriptionFileName;
                return header;
            }

            /// \brief Drop the paths SetPathsToTrack did not ask for (nothing, when it asked for all).
            void KeepOnlyRequestedPaths(std::vector<SolnIndT>& indices) const
            {
                if (paths_to_track_.empty())
                    return;
                indices.erase(std::remove_if(indices.begin(), indices.end(),
                                             [this](SolnIndT idx){ return paths_to_track_.count(idx) == 0; }),
                              indices.end());
            }

            /**
            \brief Mark the paths SetPathsToTrack did not ask for as NotSelected (nothing, when it asked for all).

            A path that was recalled from records keeps what was recalled for it.
            */
            void MarkPathsNotSelected()
            {
                if (paths_to_track_.empty())
                    return;
                for (SolnIndT idx = 0; idx < result_.path_metadata_.size(); ++idx)
                {
                    auto& metadata = result_.path_metadata_[idx];
                    if (paths_to_track_.count(idx) != 0 || metadata.pre_endgame.success_code != SuccessCode::NeverStarted)
                        continue;
                    metadata.pre_endgame.success_code = SuccessCode::NotSelected;
                    metadata.endgame.success_code = SuccessCode::NotSelected;
                }
            }

            /// \brief Tell the observers how many paths were recalled from the records; nothing, when none were.
            void AnnouncePathsRecalled()
            {
                if (result_.num_recalled_ > 0)
                    this->NotifyObservers(PathsRecalled<AnyZeroDim>(*this, result_.num_recalled_));
            }

            /**
            \brief Under RecallPolicy::Completed, may this recorded path stand in for tracking it?

            A completed path always may.  An interrupted path never may.  A path a wall-clock
            limit cut off may only while the current per-path limit is set and asks no more
            patience than the recorded one -- the same amount of waiting, or less, on the same
            machine; across machines the comparison is a heuristic, which is why the stamp
            (steps, precision, time reached) travels with the record too.

            \param metadata The recorded path's metadata.
            \param current_limit This run's per-path wall-clock limit in seconds (0 = none).
            \return Whether the record is reusable.
            */
            static bool AbandonmentIsReusable(ZeroDimMetaData<BaseComplexT> const& metadata, double current_limit)
            {
                auto const is = [&](SuccessCode c){
                    return metadata.pre_endgame.success_code == c || metadata.endgame.success_code == c; };
                if (is(SuccessCode::ExternallyTerminated))
                    return false;
                auto const recorded_limit = metadata.pre_endgame.wall_clock_limit_seconds;
                if (is(SuccessCode::WallClockLimitReached))
                    return current_limit > 0 && recorded_limit > 0 && current_limit <= recorded_limit;
                return true;
            }

            /**
            \brief Recall recorded paths into the solver's state and return the indices
            still to compute.

            Each path's last row is read back and replayed through StoreFullPathResult --
            recalled state is identical to computed state by construction (boundary data
            included, so the midpath check works on resume).
            */
            std::vector<SolnIndT> RecallRecordedPaths(std::vector<SolnIndT> const& all_indices)
            {
                std::map<std::size_t, boost::json::object> recorded;   // the last row for an index counts
                auto const rows = records_->PathRows(records_run_id_);
                records_num_path_rows_ = rows.size();
                for (auto const& row : rows)
                    if (auto const* idx = row.if_contains("path_index"); idx && idx->is_number())
                        recorded[static_cast<std::size_t>(boost::json::value_to<std::int64_t>(*idx))] = row;

                auto const policy = this->template Get<RecordsConfig>().recall;
                result_.num_recalled_ = 0;
                // Recalling until the recall ends, however it ends: a row that cannot be read
                // throws, and a flag left set would keep every later solve of this solver from
                // recording its paths (b2#699).
                recalling_ = true;
                struct StopsRecalling { bool& is_recalling; ~StopsRecalling(){ is_recalling = false; } } stops_recalling{recalling_};
                std::vector<SolnIndT> missing;
                for (auto const idx : all_indices)
                {
                    auto const found = recorded.find(static_cast<std::size_t>(idx));
                    if (found == recorded.end() || policy == RecallPolicy::Nothing)
                    {
                        missing.push_back(idx);
                        continue;
                    }

                    auto const decoded = records::DecodePathRow<BaseComplexT>(found->second);

                    // The rule for reusing a record: a path record is reusable when the run
                    // that would reuse it asks no more of that path than the run that produced
                    // it.  A completed path -- success, divergence, a failure under settings
                    // that are part of the ask -- always qualifies, since nothing more is being
                    // asked.  An ABANDONED path was ended for a reason deliberately kept out of
                    // the ask, so the record says "we gave up here", which is true and is not
                    // an answer; whether to reuse it is the user's call (RecallPolicy).  Under
                    // the default: a path somebody stopped is always re-tracked, since an
                    // interrupt has no budget to compare; one a wall-clock limit cut off is
                    // reused only while the current budget asks no more patience than the one
                    // that abandoned it, and re-tracked once the budget goes up -- which is
                    // exactly when paying again is the point.  Either way its record stays, so
                    // the store still says what happened; it is simply not mistaken for a
                    // conclusion.
                    if (policy == RecallPolicy::Completed
                        && !AbandonmentIsReusable(decoded.metadata, SettingsThePathRunsWith(idx).tracker.max_path_wall_clock_duration))
                    {
                        missing.push_back(idx);
                        continue;
                    }

                    StoreFullPathResult(PathResultFromMetaData(idx, decoded.metadata, decoded.boundary_point, decoded.endpoint));
                    ++result_.num_recalled_;
                }

                // the narrative stays complete: a recalled ask WAS asked.  One small
                // history line per re-ask -- when, how much came from the store, how
                // much this session still computed (the kill-and-rerun story, in the
                // record).  Fresh runs (no prior header) narrate via their run header.
                if (records_run_resumed_)
                    records_->Append({{"kind", "recall"},
                                      {"run", records_run_id_},
                                      {"when", records::TimeStampNow()},
                                      {"num_recalled", static_cast<std::int64_t>(result_.num_recalled_)},
                                      {"num_computed", static_cast<std::int64_t>(missing.size())},
                                      {"producer", records::ProducerInfo()}});
                return missing;
            }

            /**
            \brief After dispatching paths, work out whether this solve was cut short, and say so.

            A solve is stopped early if a stop was requested while it ran, which shows up two
            ways among the paths it was asked to run: one that was in flight came back
            `ExternallyTerminated`, and one not yet reached is still `NeverStarted`.  Either is
            enough; both are counted, because "we abandoned four and never reached nine hundred"
            is a more useful thing to be told than "we stopped".

            \param dispatched The paths the solve was to track.
            \param ended_by_error Whether an error ended the solve, which always cuts it short: even
            if every path was tracked, what follows the tracking was not done.
            */
            void TallyStoppedSolve(std::vector<SolnIndT> const& dispatched, bool ended_by_error)
            {
                result_.num_never_started_ = 0;
                bool abandoned_any = false;

                for (auto idx : dispatched)
                {
                    auto const code = result_.path_metadata_[idx].pre_endgame.success_code;
                    if (code == SuccessCode::NeverStarted)
                        ++result_.num_never_started_;
                    else if (code == SuccessCode::ExternallyTerminated)
                        abandoned_any = true;

                    if (result_.path_metadata_[idx].endgame.success_code
                            == SuccessCode::ExternallyTerminated)
                        abandoned_any = true;
                }

                result_.stopped_early_ = ended_by_error || abandoned_any || result_.num_never_started_ > 0;
            }

            /**
            \brief After an error stopped the solve: classify the paths that did finish, as after an
            interrupt.  A solve that did not finish writes no answers.

            That may fail too, often for the same reason.  The caller is about to throw the first
            error, which is the one worth having, so a later one is dropped.
            */
            void KeepFinishedPaths()
            {
                try { PostEGAction(); } catch (...) {}
            }

            /**
            \brief Write one completed path's row into the run's paths file (called from
            StoreFullPathResult on the main/manager thread, and by the serial flow; no-op
            while recalling or when not recording).

            The row holds what the path computed by itself, stage by stage: the point at the endgame
            boundary, the endpoint in the solver's coordinates, and the metadata of the track to the
            boundary and of the endgame (records::EncodePathRow).

            \param idx The path's index.
            */
            void RecordCompletedPath(SolnIndT idx)
            {
                if (!records_ || recalling_ || records_run_id_.empty())
                    return;

                // A path we never began has nothing to report.  This happens when a solve is
                // stopped partway: every path after the stop is left NeverStarted.  Their
                // absence is explained once, at the run level, by the record that says the
                // solve was cut short -- which is better than thousands of identical rows
                // saying we did not get to it.  A path we DID begin and then abandoned is a
                // different thing entirely and is recorded, with how far it got.
                auto const& metadata = result_.path_metadata_[idx];
                if (metadata.pre_endgame.success_code == SuccessCode::NeverStarted)
                    return;
                records_->AppendPathRow(records_run_id_,
                    records::EncodePathRow(metadata, result_.points_at_endgame_boundary_[idx], result_.solutions_post_endgame_[idx]));
                ++records_num_path_rows_;
            }


        protected:

        protected:

        ///////
        //  private data members
        ///////

            std::shared_ptr<records::RecordsDirectory> records_;  ///< The attached records directory (null = not recording).
            std::string records_run_id_;      ///< This solve's run id in the records (ask hash prefix).
            std::size_t records_num_path_rows_ = 0;   ///< How many rows the run's paths file has: those the recall read, and those this solve wrote.
            std::vector<std::size_t> records_target_values_place_of_path_;   ///< For each path, the place of its target values among the run's sets of values; empty for a solve that is not of a family's parameter homotopy.
            bool answers_were_recalled_ = false;   ///< Whether this solve took its solutions from the run's answers.
            std::vector<boost::json::object> records_start_refs_;  ///< Per-path start provenance (point_ref/given_ref); empty = canonical start labels.
            std::set<SolnIndT> paths_to_track_;  ///< The paths SetPathsToTrack asked for; empty = all.
            bool recalling_ = false;          ///< True while replaying recorded paths (suppresses re-emission).
            bool records_run_resumed_ = false; ///< True when this ask's run header pre-existed (a re-ask: emit a recall event).

            std::optional<std::chrono::steady_clock::time_point> solve_deadline_;  ///< The whole-solve wall-clock deadline of the current Solve(), when one was asked for.

            /// \brief Whether the whole-solve wall-clock budget has run out.
            bool SolveDeadlinePassed() const
            {
                return solve_deadline_ && std::chrono::steady_clock::now() >= *solve_deadline_;
            }

            /**
            \brief A path the WHOLE-SOLVE budget cut off reads as interrupted, not as over its own budget.

            The tracker cannot tell which deadline it hit; both arrive as WallClockLimitReached.  But
            they mean different things.  A per-path budget is a statement about that path, recorded
            with it and compared on recall.  The solve budget is a statement about the call, like a
            keyboard interrupt: the path was abandoned for a reason that has nothing to do with it,
            so it is ExternallyTerminated -- always re-tracked on recall, and counted by
            WasStoppedEarly().  The solve deadline was the one that bound if it had passed and the
            path's own budget, if any, had not yet.

            \param code The stage's outcome, rewritten in place when the solve budget was what bound.
            \param path_start When this path began, to work out whether its own budget had run out.
            \param path_limit The path's own wall-clock budget in seconds; 0 means none.
            */
            void ReadSolveTimeoutAsAnInterrupt(SuccessCode& code, std::chrono::steady_clock::time_point path_start,
                                               double path_limit) const
            {
                if (code != SuccessCode::WallClockLimitReached || !SolveDeadlinePassed())
                    return;
                if (path_limit > 0)
                {
                    auto const path_deadline = path_start
                        + std::chrono::duration_cast<std::chrono::steady_clock::duration>(std::chrono::duration<double>(path_limit));
                    if (path_deadline <= *solve_deadline_)
                        return;     // the path's own budget ran out first: that is what stopped it
                }
                code = SuccessCode::ExternallyTerminated;
            }

            mutable unsigned long long num_start_points_ = 0;  ///< The number of paths: the start points of the solve in progress or last begun (ZeroDimSolver: of the start system it built last).
            unsigned num_retrack_escalations_ = 0;  ///< How many times this solve has tightened its settings to track crossed paths again (EscalateRetrackSettings).
            SettingsPerPath settings_per_path_;     ///< The settings some paths of the solve in progress run with, without the entries that name no path; empty between solves.
            std::map<SolnIndT, std::vector<std::size_t>> settings_entries_by_path_;  ///< For a path with settings of its own, the entries of settings_per_path_ that name it, in order.
            unsigned start_point_precision_ = DoublePrecision(); ///< precision at which start points are computed; defaults to initial ambient precision (see PreSolveSetup)
            bool start_point_precision_set_by_user_ = false;  ///< Whether the start-point precision was set explicitly by the user.


            /// observers used during tracking
            // i feel like these should be factored out into some policy class which prescribes how they are used, so that the actions taken are customizable.
            tracking::PathPrecisionRecorder<TrackerType> path_prec_;   ///< Records the precision each path used, across all its tracks.
            std::optional<System> member_endgame_homotopy_;            ///< The serial solve's copy of the homotopy for the endgame (MemberEndgameHomotopy).
            System const* member_endgame_homotopy_source_ = nullptr;   ///< The homotopy member_endgame_homotopy_ was cloned from.

            std::vector<PathObserverRequest> path_observer_requests_;  ///< The observers asked for on each path (ObservePaths), in the order asked.
            std::map<std::size_t, std::function<void(typename ResultT::PathView const&)>> on_path_complete_;  ///< For a request, by id, the function to call with each finished path.
            std::size_t next_path_observer_request_id_ = 1;            ///< The id the next request gets.


            /// function objects used during the algorithm
            TrackerType tracker_;    ///< The path tracker.
            EndgameSelectionT endgame_;    ///< The endgame ZeroDimConfig::endgame selects, with the solver's settings for it (PutTheSelectedEndgameInPlace).



            ZeroDimResult<BaseComplexT> result_;  ///< What the solve in progress has computed; empty between solves.
            std::optional<ZeroDimResult<BaseComplexT>> partial_result_;  ///< What an error that ended the last solve left; none when it returned.


        }; // struct HomotopySolver


        // impl namespace deliberately NOT named `detail`: bertini::detail (TypeList, Configured)
        // is referenced unqualified throughout this file, and a bertini::algorithm::detail would
        // shadow it for any code defined after this point (e.g. ApplyParsedConfigs).
        namespace zero_dim_detail {

        /**
        \brief Owns the target, start system and homotopy of a zero-dim solve, and checks the target.

        Constructed as the FIRST base of ZeroDimSolver -- before the HomotopySolver engine base, which
        shares the target and the homotopy -- so the objects exist before the engine reads them.  It
        checks the target as the caller gave it and draws nothing: the target the solve tracks (squared
        up, homogenized, patched), the start system, gamma and the homotopy are built when a solve
        runs, under its seed (ZeroDimSolver::BuildUnderTheSeed), and assigned in place into the objects
        the engine shares.  Until the first build those two objects hold copies of the target as given,
        with which the engine's tracker is set up.  Members carry an `owned_` prefix so they do not
        collide with the engine base's members.
        */
        template<typename SystemType>
        struct OwnedHomotopy
        {
            using StartSystemBaseT = bertini::start_system::StartSystem;                  ///< The start-system base type.
            using FactoryT = bertini::start_system::StartSystemFactory<SystemType>;       ///< The start-system factory type.

            /**
            \brief Keep the target, the factory and the path variable's name, and check the target.
            \param target The system to solve.
            \param factory Builds the start system from the prepared target.
            \param path_variable_name The name the path variable takes, unless a variable of the target has it.
            */
            OwnedHomotopy(SystemType const& target, FactoryT factory, std::string const& path_variable_name)
             : user_target_(Clone(target)),
               owned_target_(std::make_shared<SystemType>(Clone(target))),
               owned_homotopy_(std::make_shared<SystemType>(Clone(target))),
               owned_factory_(std::move(factory)),
               path_variable_name_(path_variable_name),
               stream_before_construction_(records::ThreadDrawStream())
            {
                ConsistencyCheck();     // feasibility (no path var; not under-constrained; polynomial)
                RankCheck();            // can isolated solutions exist at all?
                // an over-determined target is squared up by randomization when the systems are built,
                // and the original is kept to discard the extraneous solutions the squaring brings
                is_over_determined_ = user_target_.NumTotalFunctions()
                                      > user_target_.NumVariables() - user_target_.NumHomVariableGroups();
                if (is_over_determined_)
                    original_natural_target_ = Clone(user_target_);
                user_target_.Seal();    // never changed again, and its digest, which every ask holds, is kept
            }

            /// \return The target exactly as the USER supplied it: pristine -- never
            /// squared, homogenized, or patched.  The records name THIS system as the
            /// ask's target, and everything else is built from it and the seed.
            SystemType const&       UserTarget()    const { return user_target_;    }
            /// \return The target as the solve tracks it, to share with the engine that tracks toward it.
            std::shared_ptr<const SystemType> SharedTarget()   const { return owned_target_;   }
            /// \return The homotopy, to share with the engine that tracks along it.
            std::shared_ptr<const SystemType> SharedHomotopy() const { return owned_homotopy_; }

        protected:
            SystemType                        user_target_;     ///< The target exactly as supplied, sealed: what a solve is asked about.
            std::shared_ptr<SystemType>       owned_target_;    ///< The target as the solve tracks it, shared with the engine and built in place.
            std::shared_ptr<SystemType>       owned_homotopy_;  ///< The homotopy, shared with the engine and built in place.
            FactoryT                          owned_factory_;   ///< Builds the start system from the prepared target.
            std::string                       path_variable_name_;  ///< The name the path variable takes, unless a variable of the target has it.
            records::DrawStream               stream_before_construction_;  ///< The thread's draw stream when construction began, put back when it ends.

            // what is built under a seed, when a solve runs or an accessor asks for it before a solve
            mutable std::shared_ptr<StartSystemBaseT> owned_start_;          ///< The start system, built under built_under_seed_.
            mutable Gamma                             owned_gamma_ = Gamma::None();  ///< The gamma of the homotopy, drawn under built_under_seed_.
            mutable Mat<complex_mp>                   randomization_matrix_; ///< The exact coefficient matrix that squared up an over-determined target, drawn under built_under_seed_.
            mutable std::optional<unsigned long>      built_under_seed_;     ///< The seed the systems were built under; empty before the first build.

            // When the user's system is over-determined, it is randomized down to square for tracking,
            // and the ORIGINAL (natural, un-homogenized) system is kept here so ZeroDimSolver can
            // discard the extraneous solutions the squaring introduces.
            bool                  is_over_determined_ = false;   ///< Whether the target has more functions than its dimension, and is squared up by randomization.
            SystemType            original_natural_target_;      ///< The original (natural, un-homogenized) target, kept to discard extraneous solutions.

            /**
            \brief Reject targets that cannot have isolated solutions for structural reasons.
            */
            void ConsistencyCheck() const
            {
                if (user_target_.HavePathVariable())
                    throw UnsuitableSystem("unable to perform zero dim solve on target system -- has path variable, use a HomotopySolver instead.");

                // A square zero-dim system needs one equation per dimension.  Each projective
                // (homogeneous) variable group of size k spans P^{k-1}: its k coordinates carry only
                // k-1 dimensions because scale is free, so it needs one fewer equation than it has
                // variables.  Subtract that free scale per projective group before comparing.  An
                // UNDER-determined system has a positive-dimensional solution set, so no isolated
                // solutions to compute -- raise a helpful error rather than tracking garbage.
                if (user_target_.NumVariables() - user_target_.NumHomVariableGroups() > user_target_.NumTotalFunctions())
                    throw UnsuitableSystem("unable to perform zero dim solve on target system -- it is under-determined (fewer equations than variables), so its solution set is positive-dimensional, not zero-dimensional.  ZeroDimSolver computes isolated solutions only; add equations, or use a positive-dimensional method.");

                if (!user_target_.IsPolynomial())
                    throw UnsuitableSystem("unable to perform zero dim solve on target system -- system is non-polynomial, use a HomotopySolver instead.");
            }

            /**
            \brief Reject a target with at least as many equations as variables whose solution set is
            still positive-dimensional.

            ConsistencyCheck only counts equations; a system can be square yet positive-dimensional
            (e.g. a repeated equation).  At a generic point the Jacobian of a zero-dimensional system
            has full column rank n, so a smaller rank there means no isolated solutions.  An
            over-determined target is checked as it is, before it is squared up: generic combinations of
            its equations have a Jacobian of the same rank.  Runs only when the (natural, pre-homogenize)
            system has no projective variable group and at least as many equations as variables; other
            inputs are left to ConsistencyCheck.
            */
            void RankCheck() const
            {
                auto const n = static_cast<Eigen::Index>(user_target_.NumVariables());
                if (user_target_.NumHomVariableGroups() != 0 || static_cast<Eigen::Index>(user_target_.NumTotalFunctions()) < n || n == 0)
                    return; // projective, or fewer equations: ConsistencyCheck governs feasibility here

                // a generic complex sample point: a zero-dimensional variety misses it almost surely,
                // where the Jacobian attains its generic (full) rank.  Eigen draws it, from no stream of
                // a solve's.
                Vec<complex_dbl> pt = Vec<complex_dbl>::Random(n);
                Mat<complex_dbl> J  = user_target_.template Jacobian<complex_dbl>(pt);
                Eigen::FullPivLU<Mat<complex_dbl>> lu(J);
                lu.setThreshold(1e-10);
                if (lu.rank() < n)
                    throw UnsuitableSystem("unable to perform zero dim solve on target system -- the Jacobian is rank-deficient at a generic point, so the solution set is positive-dimensional, not zero-dimensional.  ZeroDimSolver computes isolated solutions only.");
            }

            /// \brief Homogenize and auto-patch the (already square) target system in place.
            /// \param target The target system to prepare.
            static void PrepareTarget(SystemType& target)
            {
                target.Homogenize(); // work over projective coordinates
                target.AutoPatch();  // then patch if needed
            }
        };

        } // ns zero_dim_detail


        /**
        \brief The zero-dimensional solve algorithm.

        Owns its systems: it keeps a copy of the user's target, and when it solves it squares the
        target up if it is over-determined, homogenizes and patches it, builds a start system (via the
        injected factory), draws gamma and builds the homotopy, all from streams of the solve's seed
        (ADR-0130), then drives the continuation engine.  It draws nothing when it is constructed.  It
        IS-A HomotopySolver -- the engine machinery (tracking, endgame, crossing resolution,
        classification, reporting) is reused, not duplicated -- with an OwnedHomotopy base holding the
        systems the engine shares.

        What is asked of its solve is the target as the user gave it, the kind of start system and the
        settings, so the same ask under the same master seed is the same run with the same homotopy,
        and its record files nothing that can be made again from them (ADR-0131).  Outside a solve the
        accessors of the systems (TargetSystem, StartSystem, Homotopy, NumPaths, GammaOfTheHomotopy,
        RandomizationMatrix) give those of the solve it would run now, built under the seed that solve
        would derive; what is built is kept, with its seed, and built again only when the seed differs.
        */
        template<typename TrackerType, typename SystemType>
        struct ZeroDimSolver :
            private zero_dim_detail::OwnedHomotopy<SystemType>,
            public  HomotopySolver<TrackerType, SystemType>
        {
            using OwnedT   = zero_dim_detail::OwnedHomotopy<SystemType>;  ///< The system-owning base.
            using EngineT  = HomotopySolver<TrackerType, SystemType>;     ///< The continuation-engine base.
            using FactoryT = typename OwnedT::FactoryT;  ///< The start-system factory type.

            /**
            Keep `target` and the factory, and construct the engine over the objects the systems will be
            built into.  Base initialization order is declaration order: OwnedHomotopy runs before the
            HomotopySolver engine, which shares its objects.  The factory defaults to TotalDegreeBinomial
            (the interim default start system).  Nothing is drawn: the thread's draw stream is where it was.
            */
            ZeroDimSolver(SystemType const& target,
                          FactoryT factory = bertini::start_system::MakeStartFactory<bertini::start_system::TotalDegreeBinomial, SystemType>())
             : OwnedT(target, std::move(factory), ZeroDimConfig{}.path_variable_name),
               EngineT(OwnedT::SharedHomotopy(), OwnedT::SharedTarget())
            {
                this->start_told_.is_known = true;   // the start system it builds has no parameters, and none move
                // the engine's tracker drew a direction when it was given a system, which every path
                // draws again when it starts: a solver draws nothing when it is constructed
                records::ThreadDrawStream() = this->stream_before_construction_;
            }

            /**
            \brief Solve the system: a path from each point of the start system this solver built.

            \return What the solve computed.  The solver keeps none of it.  A solve that was stopped
            (a stop request, the wall-clock budget) returns normally, with WasStoppedEarly() true.
            \throws Whatever ended the solve, when an error does; the paths that had finished are then
            kept in PartialResult(), until the next solve.
            \param settings_per_path Settings that some paths of this solve run with in place of the
            solver's (SettingsForSomePaths); none by default.  They are this solve's only.
            */
            ZeroDimResult<typename EngineT::BaseComplexT> Solve(SettingsPerPath const& settings_per_path = {})
            {
                SolvingForOneSolve const solving{*this};
                return this->SolveFromTheStartSystem(settings_per_path);
            }

            /**
            \brief Solve on a group of processes.  Every rank of \p group must have constructed
            this solver from the same input; rank 0's systems are the ones tracked.

            \param group The processes that run this solve.
            \param settings_per_path Settings that some paths of this solve run with in place of the solver's;
            none by default.  On a group of processes every rank gives the same.
            \return The result on the manager; an empty one on a worker, which has none to give.
            */
            ZeroDimResult<typename EngineT::BaseComplexT> RunParallel(parallel::ProcessGroup& group,
                                                                      SettingsPerPath const& settings_per_path = {})
            {
                SolvingForOneSolve const solving{*this};
                return this->SolveOnGroupFromTheStartSystem(group, settings_per_path);
            }

            /**
            \brief What the command-line program runs: the solve, on every process of the world
            when there are several, and alone otherwise.

            \return The result, as a ZeroDimResult of this solver's number type; on a process that is not the
            manager of a distributed solve, an empty one.
            */
            std::unique_ptr<AnyResult> Run() override
            {
                using ResultT = ZeroDimResult<typename EngineT::BaseComplexT>;
                if (parallel::World().Size() > 1)
                    return std::make_unique<ResultT>(RunParallel(parallel::World()));
                return std::make_unique<ResultT>(Solve());
            }

            /// \brief The records name the PRISTINE user-supplied system as this
            /// solve's target (see HomotopySolver::RecordsTargetSystem).
            SystemType const& RecordsTargetSystem() const override { return OwnedT::UserTarget(); }

            /// \brief The gamma this solver drew for the homotopy it built.
            /// \return The gamma of the solve in progress, or of the solve it would run now.
            std::optional<Gamma> GammaOfTheHomotopy() const override
            {
                BuildTheSystemsOfTheSolveItWouldRunNow();
                return this->owned_gamma_;
            }

            /// \brief Whether the supplied system is over-determined, and squared up by randomization.
            bool IsRandomized() const { return this->is_over_determined_; }
            /// \brief The randomization matrix that squares the target up, of the solve in progress or of the
            /// solve it would run now (empty if the system is already square).
            Mat<complex_mp> const& RandomizationMatrix() const
            {
                BuildTheSystemsOfTheSolveItWouldRunNow();
                return this->randomization_matrix_;
            }

        protected:
            /// \brief Marks the solve in progress, so that the accessors give its systems and build none.
            struct SolvingForOneSolve
            {
                ZeroDimSolver& solver_;   ///< The solver that is solving.
                /// \brief The solve is beginning.
                /// \param solver The solver.
                explicit SolvingForOneSolve(ZeroDimSolver& solver) : solver_(solver) { solver_.is_solving_.value = true; }
                /// \brief The solve is over.
                ~SolvingForOneSolve() { solver_.is_solving_.value = false; }

                SolvingForOneSolve(SolvingForOneSolve const&) = delete;
                SolvingForOneSolve& operator=(SolvingForOneSolve const&) = delete;
            };

            /// \brief Whether a solve is in progress: atomic, since a watcher on another thread may read
            /// the count of paths during a solve.  A solver copied or moved from another is not solving.
            struct IsSolving
            {
                std::atomic<bool> value{false};   ///< Whether a solve is in progress.
                IsSolving() = default;
                /// \brief A copied solver is not solving.
                IsSolving(IsSolving const&) noexcept {}
                /// \brief A copied solver is not solving.
                /// \return This.
                IsSolving& operator=(IsSolving const&) noexcept { value = false; return *this; }
            };
            IsSolving is_solving_;   ///< Whether a solve is in progress.

            /// \return The kind of start system this solver builds, as its ask says it.
            std::optional<std::string> StartSystemItBuilds() const override { return this->owned_factory_.kind; }

            /// \brief Outside a solve, build the systems of the solve it would run now, under the seed
            /// that solve would derive, unless they are built under it already.
            void BuildTheSystemsOfTheSolveItWouldRunNow() const override
            {
                if (is_solving_.value)
                    return;
                BuildUnderTheSeed(this->SeedOfThisSolve());
            }

            /**
            \brief A solve runs under its seed now: build its systems, unless they are built under this
            seed already, and give the engine and its tracker what was built.
            */
            void DrawWhatComesFromTheSeed() override
            {
                BuildUnderTheSeed(GetGlobalSeed());
                this->start_told_.system_digest = this->owned_start_->ContentDigest().Hex();
                this->start_of_this_solve_ = this->start_told_;
                this->tracker_.SetSystem(*this->homotopy_);
            }

            /**
            \brief Build the target the solve tracks, the start system, gamma and the homotopy under
            \p seed, unless they are built under it already (then nothing is done, and nothing compiled).

            Each kind of number is drawn from a stream of its own, keyed by \p seed: the matrix that
            squares up an over-determined target (ReseedThisThreadForTheRandomization), the patch
            (ReseedThisThreadForThePatch), the start system's coefficients
            (ReseedThisThreadForTheStartSystem) and gamma (the stream a random gamma of a parameter
            homotopy is drawn from).  So what is built depends on the target, the kind of start system
            and the seed, and on nothing drawn before.  The target and the homotopy are assigned into
            the objects the engine shares; the start system is a new object.  The thread's random
            state is as it was afterwards.

            \param seed The seed of the solve.
            */
            void BuildUnderTheSeed(unsigned long seed) const
            {
                if (this->built_under_seed_ == seed)
                    return;
                ScopedSolveSeed const under_the_seed(seed);

                SystemType target = Clone(this->user_target_);
                Mat<complex_mp> randomization;
                if (this->is_over_determined_)
                {
                    ReseedThisThreadForTheRandomization();
                    target = target.Randomize();
                    randomization = target.RandomizationMatrix();
                }
                ReseedThisThreadForThePatch();
                OwnedT::PrepareTarget(target);
                ReseedThisThreadForTheStartSystem();
                auto start = this->owned_factory_(target);
                ReseedThisThread(EngineT::stream_key_of_the_gamma_);
                auto const gamma = [] {
                    ScopedThreadPrecision const at_the_ceiling(MaxPrecisionAllowed());
                    return Gamma::Value(ExactNumber(RandomUnit<complex_mp>()));
                }();
                // the configured name is a BASE: mangled only if it would collide with a user variable,
                // so the path variable can never be one of the user's
                auto homotopy = MakeStraightLineHomotopy(target, *start, gamma,
                                                         UniquePathVariableName(target, this->path_variable_name_));

                *this->owned_target_ = std::move(target);
                *this->owned_homotopy_ = std::move(homotopy);
                this->owned_start_ = std::move(start);
                this->owned_gamma_ = gamma;
                this->randomization_matrix_ = std::move(randomization);
                this->built_under_seed_ = seed;
                this->StartFrom(*this->owned_start_);
            }

            /**
            \brief After the engine classifies the endpoints, discard the extraneous solutions that
            squaring an over-determined system introduces.

            Squaring replaces N equations by n generic combinations, so the square system's isolated
            solutions are the genuine ones PLUS spurious points that satisfy the combinations but not
            the original system.  Re-evaluate the ORIGINAL (un-randomized) system at each finite
            endpoint; a residual above a solve-accuracy threshold flags the point `is_nonsolution`
            (it stays geometrically finite, but is not among the result's Solutions() and is among
            its Paths().Nonsolutions()), and the reported function_residual is updated to that
            meaningful value.  A no-op unless the system was squared up.
            */
            void PostEGAction() override
            {
                EngineT::PostEGAction();   // PostProcessEndgame: finite, real, the solutions, multiplicity, singular

                if (!this->is_over_determined_)
                    return;

                // genuine roots satisfy the original system to ~solve accuracy; spurious ones miss it
                // by O(1).  A generous multiple of the endgame tolerance separates the two cleanly.
                const double threshold =
                    1e3 * static_cast<double>(this->template Get<TolerancesConfig>().newton_during_endgame);

                for (decltype(this->num_start_points_) ii{0}; ii < this->num_start_points_; ++ii)
                {
                    auto& smd = this->result_.path_metadata_[ii];
                    if (smd.endgame.success_code != SuccessCode::Success || !smd.endpoint.is_finite)
                        continue;

                    auto user_pt = this->TargetSystem().DehomogenizePoint(this->result_.solutions_post_endgame_[ii]);
                    // Evaluate the original system in DOUBLE precision: the filter only needs to tell a
                    // genuine root (tiny residual) from an extraneous one (O(1)), and a double residual
                    // does that robustly without a precision mismatch between the (possibly AMP/high
                    // precision) solution point and the original system's working precision.
                    Vec<complex_dbl> pt_d(user_pt.size());
                    for (Eigen::Index k = 0; k < user_pt.size(); ++k)
                        pt_d(k) = complex_dbl(user_pt(k));
                    auto residual = static_cast<NumErrorT>(
                        this->original_natural_target_.template Eval<complex_dbl>(pt_d).template lpNorm<Eigen::Infinity>());
                    smd.endgame.function_residual = residual;    // report residual against the ORIGINAL system
                    if (static_cast<double>(residual) > threshold)
                        smd.endpoint.is_nonsolution = true;      // extraneous: finite, but not a solution of the original system
                }
            }

            // Broadcast the systems the manager built to every rank; the caller (the group solve)
            // then gives the tracker the homotopy again.
            /// \brief Before a distributed solve, broadcast the target, start system and homotopy the manager built to every rank of \p group.
            /// \param group The processes that run the solve.
            void DistributeSystems(parallel::ProcessGroup& group) override
            {
                // the target and the homotopy are received into the objects the engine shares
                group.Broadcast(*this->owned_target_);
                // the OWNING shared_ptr<StartSystem> carries the concrete derived type polymorphically
                // (BOOST_CLASS_EXPORT); a base reference would serialize only the System slice.
                group.Broadcast(this->owned_start_);
                group.Broadcast(*this->owned_homotopy_);
                this->StartFrom(*this->owned_start_);   // the broadcast replaced the start system
                if (!group.IsManager())
                {
                    // a worker was given the systems, and built none: its gamma and randomization are
                    // not of them, so an accessor after the solve builds them again under its seed
                    this->built_under_seed_.reset();
                    this->start_told_.system_digest = this->owned_start_->ContentDigest().Hex();
                    this->start_of_this_solve_ = this->start_told_;
                }
            }
        };

    } // ns algo

} // ns bertini

// Include output formatters after ZeroDim is fully defined.
// output.hpp includes zero_dim_solve.hpp, so #pragma once prevents re-inclusion
// and the circular dependency is resolved.  Any TU that gets zero_dim_solve.hpp
// therefore also gets output.hpp, making WriteMainData/WriteRawData instantiable.
#include "bertini2/nag_algorithms/output.hpp"

namespace bertini {
namespace algorithm {

/// \brief The result of this solver's own type, which the writers read; throws if \p result is another kind.
template<typename TrackerType, typename SystemType>
inline ZeroDimResult<typename HomotopySolver<TrackerType,SystemType>::BaseComplexT> const&
AsResultOfThisSolver(AnyZeroDimResult const& result)
{
    using ResultT = ZeroDimResult<typename HomotopySolver<TrackerType,SystemType>::BaseComplexT>;
    auto const* typed = dynamic_cast<ResultT const*>(&result);
    if (!typed)
        throw InvalidArgument("this result is not of this solver's number type, so it cannot be written from this solver: write it with the solver that made it");
    return *typed;
}

template<typename TrackerType, typename SystemType>
inline void
HomotopySolver<TrackerType,SystemType>::WriteMainData(std::ostream& out, AnyZeroDimResult const& result) const
{
    output::Classic<HomotopySolver>::MainData(out, *this, AsResultOfThisSolver<TrackerType,SystemType>(result));
}

template<typename TrackerType, typename SystemType>
inline void
HomotopySolver<TrackerType,SystemType>::WriteRawData(std::ostream& out, AnyZeroDimResult const& result) const
{
    output::Classic<HomotopySolver>::RawData(out, *this, AsResultOfThisSolver<TrackerType,SystemType>(result));
}

template<typename TrackerType, typename SystemType>
inline void
HomotopySolver<TrackerType,SystemType>::WriteFiniteSolutions(std::ostream& out, AnyZeroDimResult const& result) const
{
    output::Classic<HomotopySolver>::FiniteSolutions(out, *this, AsResultOfThisSolver<TrackerType,SystemType>(result));
}

template<typename TrackerType, typename SystemType>
inline void
HomotopySolver<TrackerType,SystemType>::WriteRealFiniteSolutions(std::ostream& out, AnyZeroDimResult const& result) const
{
    output::Classic<HomotopySolver>::RealFiniteSolutions(out, *this, AsResultOfThisSolver<TrackerType,SystemType>(result));
}

template<typename TrackerType, typename SystemType>
inline void
HomotopySolver<TrackerType,SystemType>::WriteNonsingularSolutions(std::ostream& out, AnyZeroDimResult const& result) const
{
    output::Classic<HomotopySolver>::NonsingularSolutions(out, *this, AsResultOfThisSolver<TrackerType,SystemType>(result));
}

template<typename TrackerType, typename SystemType>
inline void
HomotopySolver<TrackerType,SystemType>::WriteSingularSolutions(std::ostream& out, AnyZeroDimResult const& result) const
{
    output::Classic<HomotopySolver>::SingularSolutions(out, *this, AsResultOfThisSolver<TrackerType,SystemType>(result));
}

template<typename TrackerType, typename SystemType>
inline void
HomotopySolver<TrackerType,SystemType>::WriteRawSolutions(std::ostream& out, AnyZeroDimResult const& result) const
{
    output::Classic<HomotopySolver>::RawSolutions(out, *this, AsResultOfThisSolver<TrackerType,SystemType>(result));
}

} // ns algorithm
} // ns bertini

// HomotopySolver::ApplyParsedConfigs is declared above and defined in
// bertini2/nag_algorithms/zero_dim_parsed_configs.hpp, NOT here: its definition needs the classic
// settings parsers (Boost.Spirit Qi), and including those here made every file that includes this
// header pay for them, about 0.8 GB of compiler memory each (ADR-0004).  The library instantiates
// the member for the production solver types (core/src/eti/); a file that instantiates a solver
// over other types, or that must see the definition, includes that header.

// Explicit instantiation declarations — suppress re-instantiation of the production solver types in
// every including TU.  One ZeroDimSolver per tracker covers every clone-owned start system (the
// start system is held polymorphically) and every endgame (a setting, ZeroDimConfig::endgame),
// plus one HomotopySolver per tracker for user homotopies.  Definitions in
// core/src/eti/zero_dim_eti.cpp + zero_dim_blackbox_eti.cpp; see ADR-0014.
#include "bertini2/system/start_systems.hpp"

namespace bertini{ namespace algorithm{

extern template struct ZeroDimSolver<tracking::DoublePrecisionTracker,   System>;
extern template struct ZeroDimSolver<tracking::MultiplePrecisionTracker, System>;
extern template struct ZeroDimSolver<tracking::AMPTracker,               System>;

// user homotopies: the engine over caller-owned systems.  definitions in zero_dim_blackbox_eti.cpp
extern template struct HomotopySolver<tracking::DoublePrecisionTracker,   System>;
extern template struct HomotopySolver<tracking::MultiplePrecisionTracker, System>;
extern template struct HomotopySolver<tracking::AMPTracker,               System>;

}} // namespaces
