//This file is part of Bertini 2.
//
//python/zero_dim_export.hpp is free software: you can redistribute it and/or modify
//it under the terms of the GNU General Public License as published by
//the Free Software Foundation, either version 3 of the License, or
//(at your option) any later version.
//
//python/zero_dim_export.hpp is distributed in the hope that it will be useful,
//but WITHOUT ANY WARRANTY; without even the implied warranty of
//MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
//GNU General Public License for more details.
//
//You should have received a copy of the GNU General Public License
//along with python/zero_dim_export.hpp.  If not, see <http://www.gnu.org/licenses/>.
//
// Copyright(C) Bertini2 Development Team
//
// See <http://www.gnu.org/licenses/> for a copy of the license,
// as well as COPYING.  Bertini2 is provided with permitted
// additional terms in the b2/licenses/ directory.

//  python/zero_dim_export.hpp:  Header file for exposing the zero dim solve algorithm to Python


#ifndef BERTINI2_PYBERTINI_NAG_ALGORITHMS_ZERO_DIM
#define BERTINI2_PYBERTINI_NAG_ALGORITHMS_ZERO_DIM

#pragma once

#include <bertini2/records/output_directory.hpp>

#include "python_common.hpp"
#include "configured_visitor.hpp"
#include "generic_observable.hpp"
#include "generic_observer.hpp"

#include <bertini2/endgames.hpp>
#include <bertini2/nag_algorithms/zero_dim_solve.hpp>
#include <bertini2/records/path_metadata_json.hpp>
#include <bertini2/nag_algorithms/events.hpp>
#include <bertini2/system/start_systems.hpp>
#include <bertini2/blackbox/config.hpp>   // blackbox::type::Start (start-system selector enum)
#include <bertini2/io/classic_writer.hpp>

#include <boost/python/stl_iterator.hpp>

#include "bertini2/parallel/process_group.hpp"





namespace bertini{
    namespace python{

        using namespace bertini;




void ExportZeroDim();

// Registers AnyZeroDim + the nag observers submodule (CustomObserver + lifecycle
// events). Must run before the ZeroDim classes (which declare bases<AnyZeroDim>).
void ExportNagObservers();

// sub-functions (defined in zero_dim_{configs,double,mp,amp}_export.cpp)
void ExportZDConfigs();
void ExportZDDouble();
void ExportZDMP();
void ExportZDAMP();


// Template helpers — in header so zero_dim_configs_export.cpp can instantiate them.
template<typename NumT>
void ExposePathMetaData(std::string const& class_name){
    using namespace bertini::algorithm;
    using MDT = PathMetaData<NumT>;
    class_<MDT>(class_name.c_str(),init<>())
    .def_readwrite("path_index",&MDT::path_index,
        "The path's index: the position of its start point, and of its endpoint in "
        "all_solutions().  The filtered lists (solutions(), finite_solutions(), ...) hold fewer "
        "points, so the index means nothing in them; find a point's metadata with metadata_for.")
    // RETIRED, loudly, like accuracy_estimate below: it was always equal to path_index, and its
    // name invited indexing solutions() with it, which picks the wrong root (b2#543).
    .add_property("solution_index",
        +[](MDT const&) -> std::size_t
        {
            PyErr_SetString(PyExc_RuntimeError,
                "PathMetaData.solution_index was retired in bertini 5.0.  It always equaled "
                "path_index, which is the position of the path's endpoint in all_solutions(); it "
                "was never a position in solutions() or the other filtered lists.  Read "
                "path_index, or use result.paths[i].solution.");
            boost::python::throw_error_already_set();
            return 0;
        },
        "Retired in 5.0: read path_index.")
    .def_readwrite("precision_changed",&MDT::precision_changed,
        "Whether precision was increased while tracking this path (adaptive precision only).")
    .def_readwrite("time_of_first_prec_increase",&MDT::time_of_first_prec_increase,
        "The time value at which precision first increased on this path (adaptive precision only).")
    .def_readwrite("max_precision_used",&MDT::max_precision_used,
        "The highest precision (in digits) used anywhere while tracking this path.  For a "
        "fixed-precision solve this is simply that precision.")
    .def_readwrite("path_time_seconds",&MDT::path_time_seconds,
        "Wall-clock time (seconds) to execute this whole path: pre-endgame tracking plus endgame.")
    .def_readwrite("num_successful_steps",&MDT::num_successful_steps,
        "Predictor-corrector steps that succeeded on this path, pre-endgame tracking and endgame "
        "together.")
    .def_readwrite("num_failed_steps",&MDT::num_failed_steps,
        "Predictor-corrector steps that failed and were retried with a smaller step on this path, "
        "pre-endgame tracking and endgame together.  Many failed steps means the path was hard.")
    .def_readwrite("wall_clock_limit_seconds",&MDT::wall_clock_limit_seconds,
        "The per-path wall-clock budget (seconds) in force when this path ran, from the solver's "
        "max_path_wall_clock_duration; 0 means there was none.  Recorded with the path, so a later run "
        "can tell whether it is asking more patience of an abandoned path than the run that "
        "abandoned it.")
    // by value, for the same reason as singular_values_internal_coords
    .add_property("latest_path_point",
        +[](MDT const& m){ return bertini::Vec<NumT>(m.latest_path_point); },
        "Where the tracker was when it gave up: the last point reached on a path that did NOT "
        "succeed -- whether it failed, was stopped, or ran out of budget, in either stage -- in the "
        "solver's internal coordinates.  Read with final_time_used, which holds the matching time.  "
        "Empty for a successful path (its endpoint is the solution itself) and for a path never "
        "started.  On a Cauchy endgame the point may lie on a sample circle rather than on the real "
        "segment to the target.")
    .add_property("endgame_samples",
        +[](MDT const& m){
            boost::python::list out;
            for (auto const& p : m.endgame_samples)
                out.append(bertini::Vec<NumT>(p));
            return out;
        },
        "The endgame's last samples of the path on its way to the target, oldest first, in the "
        "solver's internal coordinates: a list of points, whose times are endgame_sample_times.  Every "
        "path that reached the endgame has them, whether it converged or not, under any number of "
        "threads.  For the Cauchy endgame they are the points its circles start from.")
    .add_property("endgame_sample_times",
        +[](MDT const& m){
            boost::python::list out;
            for (auto const& t : m.endgame_sample_times)
                out.append(t);
            return out;
        },
        "The time each of endgame_samples was taken at.")
    .def_readwrite("pre_endgame_success_code",&MDT::pre_endgame_success_code,
        "The SuccessCode from tracking this path up to the endgame boundary. 0 means Success.")
    .def_readwrite("condition_number_internal_coords",&MDT::condition_number_internal_coords,
        "The condition number (spectral norm) of the target system's Jacobian at the endpoint, in the "
        "solver's internal coordinates.  For a patched system it is measured on the conjugate patch "
        "at the endpoint, so the random patch does not enter it: max(s_1, 1) / min(s_n, 1), with s "
        "the singular_values_internal_coords.  Used, together with multiplicity, to classify the "
        "endpoint as "
        "singular (compared with PostProcessingConfig.condition_number_threshold).")
    .def_readwrite("condition_number_user_coords",&MDT::condition_number_user_coords,
        "The condition number (spectral norm) of your functions' Jacobian with respect to your own "
        "variables, at the solution as you receive it: the first of singular_values_user_coords over "
        "the last.  It says how distorted that Jacobian is -- how many digits a linear solve with it "
        "loses -- not how near the root is to singular: a Jacobian that shrinks evenly reads well "
        "conditioned, and one equation in one variable always reads 1.  is_singular does not use it.  "
        "NaN for an endpoint at infinity, where your coordinates do not exist, and for a path whose "
        "endgame did not succeed.")
    .add_property("singular_values_user_coords",
        +[](MDT const& m){ return bertini::Vec<double>(m.singular_values_user_coords); },
        "The singular values of your functions' Jacobian with respect to your own variables, at the "
        "solution as you receive it, largest first (a projective variable group is taken at unit "
        "length, with one more row fixing its scale).  The raw material for any measure you choose: "
        "their ratio is condition_number_user_coords, and the last alone bounds the error of the "
        "point per unit of residual, in your units.  Empty for an endpoint at infinity and for a path "
        "whose endgame did not succeed.")
    // by value: a reference to an Eigen vector member has no registered Python class, a value
    // converts through eigenpy to a numpy array
    .add_property("singular_values_internal_coords",
        +[](MDT const& m){ return bertini::Vec<double>(m.singular_values_internal_coords); },
        "The singular values of the target system's functions' Jacobian (homogenized, without the "
        "patch's rows) at the endpoint scaled to unit length in each variable group, largest first, "
        "at the endpoint's own precision: one per function, and independent of the patch.  For an "
        "unpatched system, those of its whole Jacobian at the endpoint.  "
        "condition_number_internal_coords is made "
        "from them.  Read a numerical rank from them at a tolerance of your choosing -- no single "
        "tolerance suits every endpoint, so none is applied here.  Empty for a path whose endgame "
        "did not succeed.")
    .def_readwrite("newton_residual",&MDT::newton_residual,
        "The latest Newton step norm near the endpoint.")
    .def_readwrite("final_time_used",&MDT::final_time_used,
        "The last time value this path reached.  For a successful path, the endgame's latest time "
        "(at or near the target).  For a path that did not succeed, in either stage, the time the "
        "tracker was at when it stopped -- read with latest_path_point, the point it was at.")
    .def_readwrite("accuracy_estimate_internal_coords",&MDT::accuracy_estimate_internal_coords,
        "The distance between the endgame's last two approximations of the root, in the solver's "
        "INTERNAL coordinates (homogenized, on the patch).  This is the quantity the endgame "
        "compares with final_tolerance to decide it has converged.  It does not grow with the "
        "scale of the solution, so it reads as a number of correct digits: see accuracy_digits.  "
        "For the error in your own variables, read accuracy_estimate_user_coords.")
    .def_readwrite("accuracy_estimate_user_coords",&MDT::accuracy_estimate_user_coords,
        "The distance between the endgame's last two approximations of the root, in YOUR "
        "coordinates (dehomogenized): an absolute error, in the units of your variables.  A "
        "solution of order 1000 with six correct digits has about 1e-3 here.  It is measured "
        "in the infinity norm, so the largest coordinate sets it and a small coordinate of the "
        "same point has fewer correct digits of its own.")
    // RETIRED, loudly.  The bare name read as "the accuracy of my solution", in the reader's own
    // coordinates, and it held the INTERNAL estimate.  It is not an alias for either successor:
    // the same name giving a different number is the failure a rename exists to prevent.  The
    // error is not an AttributeError, because getattr(md, 'accuracy_estimate', None) would
    // swallow that and carry on with None.  See ADR-0069.
    .add_property("accuracy_estimate",
        +[](MDT const&) -> double
        {
            PyErr_SetString(PyExc_RuntimeError,
                "PathMetaData.accuracy_estimate was retired in bertini 4.0, because its name "
                "did not say which coordinates it was in.  For the value it held, read "
                "accuracy_estimate_internal_coords (the solver's homogenized, patched "
                "coordinates; what final_tolerance is compared with).  For the absolute error in "
                "your own variables, read accuracy_estimate_user_coords.");
            boost::python::throw_error_already_set();
            return 0.0;
        },
        "Retired in 4.0: read accuracy_estimate_internal_coords or accuracy_estimate_user_coords.")
    // RETIRED, loudly, for the reason accuracy_estimate was (ADR-0069, ADR-0110): beside the
    // user-coordinate measures, a bare name reads as "in my coordinates", and these are internal.
    .add_property("condition_number",
        +[](MDT const&) -> double
        {
            PyErr_SetString(PyExc_RuntimeError,
                "PathMetaData.condition_number was retired in bertini 5.0, because its name did not "
                "say which coordinates it was in.  For the value it held (the solver's homogenized "
                "coordinates; what condition_number_threshold is compared with), read "
                "condition_number_internal_coords.  For the condition of your own Jacobian at your "
                "own point, read condition_number_user_coords and singular_values_user_coords.");
            boost::python::throw_error_already_set();
            return 0.0;
        },
        "Retired in 5.0: read condition_number_internal_coords or condition_number_user_coords.")
    .add_property("singular_values",
        +[](MDT const&) -> bertini::Vec<double>
        {
            PyErr_SetString(PyExc_RuntimeError,
                "PathMetaData.singular_values was retired in bertini 5.0, because its name did not "
                "say which coordinates it was in.  For the values it held (the solver's homogenized "
                "coordinates), read singular_values_internal_coords; for those of your own Jacobian "
                "at your own point, read singular_values_user_coords.");
            boost::python::throw_error_already_set();
            return bertini::Vec<double>();
        },
        "Retired in 5.0: read singular_values_internal_coords or singular_values_user_coords.")
    .add_property("cycle_number",
        +[](MDT const& m) -> boost::python::object
        {
            return m.cycle_number ? boost::python::object(*m.cycle_number) : boost::python::object();
        },
        +[](MDT& m, boost::python::object const& value)
        {
            if (value.is_none())
                m.cycle_number = std::nullopt;
            else
                m.cycle_number = boost::python::extract<unsigned>(value)();
        },
        "The cycle number the endgame estimated at the endpoint: the c for which the path near "
        "its end is a power series in t^(1/c), at least 1.  None when the endgame did not succeed, "
        "so that it estimated none.")
    // RETIRED, loudly: it read 0 for a path with no cycle number, which is not a cycle number (b2#536).
    .add_property("cycle_num",
        +[](MDT const&) -> unsigned
        {
            PyErr_SetString(PyExc_RuntimeError,
                "PathMetaData.cycle_num was retired in bertini 5.0.  Read cycle_number, "
                "which is None (not 0) for a path whose endgame estimated no cycle number.");
            boost::python::throw_error_already_set();
            return 0;
        },
        "Retired in 5.0: read cycle_number.")
    .def_readwrite("precision_digits",&MDT::precision_digits,
        "The working precision (in digits) the endgame finished this solution in.  For an adaptive "
        "solve, this is DoublePrecision (~16) for a path that stayed in the hardware-double fast lane, "
        "and the higher mpfr precision for a path that had to escalate.")
    .def_readwrite("accuracy_digits",&MDT::accuracy_digits,
        "How many digits of this solution are trustworthy (a digit count), from the convergence "
        "agreement: floor(-log10(accuracy_estimate_internal_coords)), clamped to [0, precision_digits].  Read with "
        "precision_digits as 'computed in N digits, good to M of them'.")
    .def_readwrite("endgame_success_code",&MDT::endgame_success_code,
        "The SuccessCode from the endgame. 0 means Success; anything else means the path did not "
        "converge to a finite solution (e.g. GoingToInfinity, SecurityMaxNormReached).")
    .def_readwrite("function_residual",&MDT::function_residual,
        "Infinity norm of the target system evaluated at the endpoint.")
    .def_readwrite("multiplicity",&MDT::multiplicity,
        "How many paths ended at this same point (1 for a simple solution). Computed by comparing "
        "dehomogenized endpoints with the infinity norm against final_tolerance * "
        "same_point_tolerance_multiplier.")
    .def_readwrite("multiplicity_representative",&MDT::multiplicity_representative,
        "For a multiplicity-m solution the solver returns m coincident endpoints; exactly one of "
        "them is the chosen representative (True) and the other m-1 are duplicates (False).  Use it "
        "to collapse a multiple solution to a single row -- which is what SolveResult.to_dataframe() does "
        "by default (merge_multiplicities=True).  Simple solutions and at-infinity/failed endpoints "
        "are each their own representative (True).")
    .def_readwrite("is_real",&MDT::is_real,
        "Whether the (dehomogenized) endpoint is real, i.e. the infinity norm of its coordinates' "
        "imaginary parts is at most PostProcessingConfig.real_threshold times max(1, size of the endpoint). Only meaningful for finite, "
        "successful endpoints.")
    .def_readwrite("is_finite",&MDT::is_finite,
        "Whether the endpoint is finite (not at infinity): the infinity norm of its dehomogenized "
        "coordinates is at most PostProcessingConfig.endpoint_finite_threshold. False also for paths "
        "the endgame flagged as diverging.")
    .def_readwrite("is_singular",&MDT::is_singular,
        "Whether the endpoint is singular: multiplicity > 1, or the condition-number estimate exceeds "
        "PostProcessingConfig.condition_number_threshold. Only meaningful for successful endpoints.")
    .def_readwrite("is_nonsolution",&MDT::is_nonsolution,
        "Whether the endpoint is a NONSOLUTION: a finite, successful point that is not a solution of "
        "the target system -- the extraneous nonsolutions introduced when ZeroDimSolver squares up an "
        "over-determined system.  Orthogonal to is_finite; excluded from the finite/real/singular "
        "solution accessors and surfaced by nonsolutions().  Load-bearing for regeneration cascades.")
    .def_readwrite("crossing_unresolved",&MDT::crossing_unresolved,
        "Whether this path was flagged as crossing another at the endgame boundary and the crossing "
        "was NOT resolved by re-tracking.  Its success codes may still read Success, but the solver "
        "has warned that this endpoint may be wrong; check this before building on the endpoint.  "
        "See endgame_boundary_metadata() for the whole-solve report.")
    .def_readwrite("error_message",&MDT::error_message,
        "The message of the numerical error (an overflow, say) that ended this path.  Empty unless "
        "one of its success codes is NumericalError.")
    .def("to_json", +[](MDT const& m){ return records::PathMetaDataToJson(m); },
        "The metadata as exact JSON text, format b2meta/1: every field, doubles as exact decimals, "
        "multiprecision values at their own precision, success codes by name.  from_json reads it "
        "back equal in every field.")
    .def("from_json", +[](std::string const& text){ return records::PathMetaDataFromJson<NumT>(text); },
        (arg("text")),
        "The metadata a to_json text describes.  Raises ValueError if the text is not b2meta/1 "
        "metadata of this numeric type.")
    .staticmethod("from_json")
    // pickling and copying go through to_json / from_json: bertini/config.py's enhancement of the
    // metadata classes uses them, since they hold every field (the writable ones do not)
    ;
}

template<typename NumT>
void ExposeEndgameBoundaryMetaData(std::string const& class_name){
    using namespace bertini::algorithm;
    using MDT = EGBoundaryMetaData<NumT>;
    class_<MDT>(class_name.c_str(),init<>())
    // by value, as latest_path_point: def_readwrite handed out a reference to the Eigen vector,
    // which has no converter, so reading the point raised TypeError
    .add_property("path_point",
        +[](MDT const& m){ return bertini::Vec<NumT>(m.path_point); },
        +[](MDT& m, bertini::Vec<NumT> const& p){ m.path_point = p; },
        "The path's point at the endgame boundary, in the solver's internal coordinates: where "
        "tracking handed the path to the endgame, and what the path-crossing check compares.")
    .def_readwrite("success_code",&MDT::success_code,
        "How tracking to the endgame boundary ended for this path.")
    .def_readwrite("last_used_stepsize",&MDT::last_used_stepsize,
        "The step size the tracker last used on the way to the boundary; the endgame starts from it.")
    ;
}


template<typename AlgoT>
class ZDVisitor: public def_visitor<ZDVisitor<AlgoT> >
{
    friend class ::boost::python::def_visitor_access;

    public:
        template<class PyClass>
        void visit(PyClass& cl) const;

    private:

        using MutableTrackerGetter = typename AlgoT::TrackerT& (AlgoT::*)();
        static MutableTrackerGetter GetTrackerMutable()
        {
            return &AlgoT::GetTracker;
        };

        using MutableEndgameGetter = typename AlgoT::EndgameT& (AlgoT::*)();
        static MutableEndgameGetter GetEndgameMutable()
        {
            return &AlgoT::GetEndgame;
        };
};


// Visitor body — template member function must be in header so each split TU can instantiate it.
template<typename AlgoT>
template<class PyClass>
void ZDVisitor<AlgoT>::visit(PyClass& cl) const
{
    cl
    .def(ConfiguredVisitor<AlgoT>())
    .def(ObservableVisitor<AlgoT>())
    .def("_solve",
        +[](AlgoT& self, boost::python::object comm) -> boost::python::tuple {
            using ResultT = algorithm::ZeroDimResult<typename AlgoT::BaseComplexT>;
            // The GIL must be HELD while touching Python objects (e.g. extracting the mpi4py
            // communicator), and RELEASED only around the actual C++ solve so the worker threads
            // run truly in parallel on stock CPython (no free-threaded build needed).  Python
            // observer callbacks re-acquire the GIL in the observer trampoline (generic_observer.hpp).
            // No communicator => a purely LOCAL solve (serial or shared-memory threaded).  We call
            // Solve() directly, NOT Run(): Run() auto-promotes to MPI manager-worker whenever the
            // process was launched under mpirun (parallel::Size() > 1), which would make a plain
            // solve() secretly drive MPI_COMM_WORLD.  That breaks the common "MPI at an outer level,
            // independent local solves per rank" pattern (e.g. parameter_sweep across ranks).  MPI is
            // opt-in: you get it only by explicitly passing communicator=.
            //
            // What comes back is the result and whether Ctrl-C stopped the solve.  A stopped solve
            // returns normally from C++, and the caller raises KeyboardInterrupt only once it has kept
            // the result, so that it is not lost with the exception.
            if (comm.is_none()) {
                // Ctrl-C during the solve stops it (see ScopedInterruptWatch) instead of being
                // ignored until the solve finishes.  Read Fired() while the watch is still
                // installed; on leaving the block the GIL comes back, the previous handler is
                // restored, and the stop request is withdrawn.
                bool interrupted = false;
                std::shared_ptr<ResultT> result;
                {
                    bertini::python::ScopedInterruptWatch watch;
                    bertini::python::ScopedGILRelease unlock_gil;
                    result = std::make_shared<ResultT>(self.Solve());
                    interrupted = bertini::python::ScopedInterruptWatch::Fired();
                }
                return boost::python::make_tuple(result, interrupted);
            }
            // The mpi4py communicator's Fortran handle, an integer, with the GIL held; the group
            // comes from bertini2_mpi, if this build has it, and otherwise this throws (#620).
            int const handle = boost::python::extract<int>(comm.attr("py2f")());
            std::shared_ptr<ResultT> result;
            {
                // The GIL goes before the first MPI call and comes back after the last: duplicating
                // the communicator and freeing the duplicate (the group's destructor, which runs
                // first, being declared after) are collectives, and a rank waiting in one for a rank
                // that never comes must leave Python free to report the hang and end the process
                // (pytest-timeout, a signal handler).  Holding the GIL there turned a two-minute
                // test timeout into a CI job's hour.
                bertini::python::ScopedGILRelease unlock_gil;
                auto const group = bertini::parallel::GroupFromFortranHandle(handle);
                result = std::make_shared<ResultT>(self.RunParallel(*group));
            }
            return boost::python::make_tuple(result, false);
        },
        (boost::python::arg("self"), boost::python::arg("communicator")),
        "What solve is built on, which returns a SolveResult; use that.  Returns the pair (result, "
        "was_interrupted).")
    .def("_has_partial_result",
        +[](AlgoT const& self){ return self.HasPartialResult(); },
        (boost::python::arg("self")),
        "Whether an error ended the last solve and what its paths had computed is kept.")
    .def("_partial_result",
        +[](AlgoT const& self) {
            return std::make_shared<algorithm::ZeroDimResult<typename AlgoT::BaseComplexT>>(self.PartialResult());
        },
        (boost::python::arg("self")),
        "A copy of what the paths that finished computed, when an error ended the last solve.")
    .def("record_to",
        +[](AlgoT& self, std::string const& directory){
            self.RecordTo(bertini::records::OutputDirectory::Shared(directory));
        },
        (boost::python::arg("self"), boost::python::arg("directory")),
        "Attach a structured output directory at the given path: this solve records every "
        "path as it completes (durable, plain-text, see the directory's README.txt) and "
        "consults the records before computing -- an identical ask (same system, settings, "
        "seed) recalls from the records instead of re-tracking, so a crashed solve resumes "
        "by simply calling solve() again.  Recording is opt-in: a solver nobody attached "
        "records only when bertini.recording(True), bertini.records_dir(path) or the "
        "BERTINI_RECORDS_DIR environment variable turned recording on for the process.  "
        "record_to chooses the directory for this solver and always wins over those.")
    .def("records_path",
        +[](AlgoT const& self) -> boost::python::object {
            if (!self.Records())
                return boost::python::object();
            return boost::python::object(self.Records()->Root().string());
        },
        (boost::python::arg("self")),
        "The attached output directory's path, or None when not recording.")
    .def("settings_digest",
        +[](AlgoT const& self){ return self.SettingsDigestHex(); },
        (boost::python::arg("self")),
        "The digest of this solver's settings -- its own, its tracker's and its endgame's -- as "
        "the ask of a recorded run carries it (``ask['config']``).")
    .def("set_paths_to_track",
        +[](AlgoT& self, boost::python::list const& indices){
            std::vector<typename AlgoT::SolnIndT> which;
            for (boost::python::ssize_t ii = 0; ii < boost::python::len(indices); ++ii)
                which.push_back(boost::python::extract<typename AlgoT::SolnIndT>(indices[ii]));
            self.SetPathsToTrack(std::move(which));
        },
        (boost::python::arg("self"), boost::python::arg("indices")),
        "Track only these paths in the solves that follow; an empty list means all of them.  "
        "Each is tracked as it would be in a full solve.  The crossing check, which compares "
        "every path with every other, does not run, and the other paths read SuccessCode.NotSelected.")
    .def("num_paths",
        +[](AlgoT const& self){ return self.NumPaths(); },
        (boost::python::arg("self")),
        "How many paths this solve has to answer -- the start system's start point count.  "
        "Known once a solve has begun its setup, which is before the first path event, and 0 "
        "before that.")
    .def("set_recorded_start_provenance",
        +[](AlgoT& self, std::string const& refs_json, std::string const& start_identity){
            auto const parsed = boost::json::parse(refs_json).as_array();
            std::vector<boost::json::object> refs;
            refs.reserve(parsed.size());
            for (auto const& r : parsed)
                refs.push_back(r.as_object());
            self.SetRecordedStartProvenance(std::move(refs), start_identity);
        },
        (boost::python::arg("self"), boost::python::arg("refs_json"), boost::python::arg("start_identity")),
        "Declare where this solve's start points came from, for the records: a JSON array "
        "with one reference object per path ({'kind':'point_ref','run':...,'index':...} for "
        "a chain from a prior run, {'kind':'given_ref','given':...,'index':...} for external "
        "data), plus an identity string for the start data (it joins the ask: same homotopy, "
        "different starts = different computation).  Call before solve().")
    .def("_observe_paths",
        +[](AlgoT& self, boost::python::object make, std::string const& name, boost::python::object paths,
            bool store, boost::python::object on_path_complete, boost::python::object write, boost::python::object read) -> void
        {
            using namespace bertini::python;
            typename AlgoT::PathObserverOptions options;
            options.store = store;
            if (!paths.is_none())
            {
                if (PyCallable_Check(paths.ptr()))
                {
                    auto const chooses = HeldPythonObject(paths);
                    options.paths = [chooses](std::size_t path_index)
                    {
                        return WithPython([&]() -> bool { return boost::python::extract<bool>((*chooses)(path_index)); });
                    };
                }
                else
                {
                    std::set<std::size_t> chosen;
                    for (boost::python::stl_input_iterator<std::size_t> it(paths), end; it != end; ++it)
                        chosen.insert(*it);
                    options.paths = [chosen](std::size_t path_index){ return chosen.count(path_index) > 0; };
                }
            }
            if (!on_path_complete.is_none())
            {
                auto const call = HeldPythonObject(on_path_complete);
                // The function is given the result the path belongs to -- the one still being filled
                // in, which only lives for this call -- and the path's index.
                options.on_path_complete = [call](typename AlgoT::ResultT::PathView const& path)
                {
                    WithPython([&]() -> int
                    {
                        typename boost::python::reference_existing_object::apply<typename AlgoT::ResultT const&>::type to_python;
                        boost::python::object const result{boost::python::handle<>(to_python(path.Result()))};
                        (*call)(result, static_cast<std::size_t>(path.Index()));
                        return 0;
                    });
                };
            }

            auto const makes = HeldPythonObject(make);
            self.AddPathObserverRequest(name, typeid(bertini::AnyObserver),
                [makes]() { return WithPython([&]() { return ObserverOwnedByPython((*makes)()); }); },
                std::move(options));

            // between ranks, an observer made in Python travels as bytes that Python makes of it;
            // without the two functions it cannot be sent, and an MPI solve that stores it says so
            if (write.is_none() || read.is_none())
                return;
            auto const writes = HeldPythonObject(write);
            auto const reads = HeldPythonObject(read);
            self.SetHowToSendPathObservers(name,
                [writes](std::shared_ptr<bertini::AnyObserver> const& observer)
                {
                    return WithPython([&]() -> std::string
                    {
                        boost::python::object const written = (*writes)(PythonObjectOfObserver(observer));
                        char* bytes = nullptr;
                        Py_ssize_t size = 0;
                        if (PyBytes_AsStringAndSize(written.ptr(), &bytes, &size) != 0)
                            boost::python::throw_error_already_set();
                        return std::string(bytes, static_cast<std::size_t>(size));
                    });
                },
                [reads](std::shared_ptr<bertini::AnyObserver> const& observer, std::string const& written)
                {
                    WithPython([&]() -> int
                    {
                        boost::python::object const bytes(boost::python::handle<>(
                            PyBytes_FromStringAndSize(written.data(), static_cast<Py_ssize_t>(written.size()))));
                        (*reads)(PythonObjectOfObserver(observer), bytes);
                        return 0;
                    });
                });
        },
        (boost::python::arg("self"), boost::python::arg("make"), boost::python::arg("name"), boost::python::arg("paths"),
         boost::python::arg("store"), boost::python::arg("on_path_complete"), boost::python::arg("write"), boost::python::arg("read")),
        "What observe_paths is built on; use that.")
    .def("_stop_observing_paths", &AlgoT::StopObservingPaths, (boost::python::arg("self"), boost::python::arg("name")),
        "What stop_observing_paths is built on; use that.")
    .def("get_tracker", GetTrackerMutable(), return_internal_reference<>(), "get a mutable reference to the Tracker being used")
    .def("get_endgame", GetEndgameMutable(), return_internal_reference<>(), "get a mutable reference to the Endgame being used")
    .def("target_system",
        +[](AlgoT& self) -> decltype(self.TargetSystem()) { return self.TargetSystem(); },
        return_internal_reference<>(),
        "get the prepared target system: the homogenized, auto-patched clone of the system you supplied.  its patch is the one internal-coordinate solutions lie on; use its dehomogenize_point/homogenize_point/variable_ordering to move between representations.")
    .def("default_point_match_tolerance", &AlgoT::DefaultPointMatchTolerance,
        "the default infinity-norm tolerance metadata_for() uses when you omit `tol`: the solver's "
        "final_tolerance (the accuracy each endpoint is computed to).  Since metadata_for matches against "
        "representatives -- which are at least the same-point clustering tolerance apart -- this tight default "
        "still resolves a fed-back solution to itself while making an ambiguous match structurally impossible.")
    .def("same_point_tolerance", &AlgoT::SamePointTolerance,
        "the same-point (clustering) tolerance, final_tolerance * same_point_tolerance_multiplier: the looser "
        "tolerance the solver uses to decide two endpoints are the SAME solution and cluster them into one "
        "multiplicity (and that metadata_for(coincident=True) uses to gather a cluster's copies).")
    .def("to_classic_input",
        +[](AlgoT const& self, System const& sys) -> std::string {
            using namespace bertini::tracking;
            classic::ClassicWriteOptions opt;

            // mptype: how THIS solver tracks precision -- 2 adaptive, 0 fixed-double, 1 fixed-multiple.
            using TrackerTraitsT = TrackerTraits<typename AlgoT::TrackerT>;
            if (TrackerTraitsT::IsAdaptivePrec)
                opt.mptype = 2;
            else if (std::is_same<typename TrackerTraitsT::BaseComplexT, complex_dbl>::value)
                opt.mptype = 0;
            else
                opt.mptype = 1;

            // predictor + step-size cadence + Newton: read off the live tracker.
            auto const& tracker  = self.GetTracker();
            auto const& stepping = tracker.template Get<SteppingConfig>();
            auto const& newton   = tracker.template Get<NewtonConfig>();
            opt.odepredictor      = classic::PredictorToClassic(tracker.GetPredictor());
            opt.maxstepsize       = static_cast<double>(stepping.max_step_size);
            opt.stepsuccessfactor = static_cast<double>(stepping.step_size_success_factor);
            opt.stepfailfactor    = static_cast<double>(stepping.step_size_fail_factor);
            opt.stepsforincrease  = stepping.consecutive_successful_steps_before_stepsize_increase;
            opt.maxnumbersteps    = stepping.max_num_steps;
            opt.maxnewtonits      = newton.max_num_newton_iterations;

            // tolerances + crossed-path resolve cap: read off the algorithm's own configs.
            auto const& tol = self.template Get<algorithm::TolerancesConfig>();
            opt.tracktolbeforeeg = static_cast<double>(tol.newton_before_endgame);
            opt.tracktolduringeg = static_cast<double>(tol.newton_during_endgame);
            opt.finaltol         = static_cast<double>(self.DefaultPointMatchTolerance());
            opt.maxcrossedpathresolves =
                self.template Get<typename AlgoT::ZeroDimConf>().max_num_crossed_path_resolve_attempts;

            return classic::SystemToClassicFile(sys, opt);
        },
        (boost::python::arg("self"), boost::python::arg("system")),
        "emit a complete Bertini 1 classic input file (CONFIG + INPUT) for the given natural system, "
        "using THIS solver's tracking settings for the CONFIG: precision mode (mptype), ODE predictor, "
        "tolerances (before/during endgame, final), the full step-size cadence, max Newton iterations, "
        "and the crossed-path resolve cap.  The system you pass supplies INPUT -- pass the natural "
        "(un-homogenized) system you constructed the solver from, since the solver homogenizes and "
        "patches its internal copy.  Use this to re-run the exact same problem with the exact same knobs "
        "in Bertini 1 for cross-validation (the random start system aside).  For sweeping settings without "
        "a solver, see ``system.to_classic_input(**kwargs)``.")
    ;
}


// What a zero-dimensional solve computed, bound for the Python layer to wrap.  The classes are an
// implementation detail, so their names begin with an underscore: bertini.records.SolveResult is
// what a person holds, and it forwards to these.  The part that does not depend on the number type
// is bound once, on AnyZeroDimResult; the typed accessors on each ZeroDimResult<ComplexT>.
void ExportZeroDimResultBases();

template<typename ComplexT>
void ExposeZeroDimResult(std::string const& class_name)
{
    using ResultT = algorithm::ZeroDimResult<ComplexT>;
    class_<ResultT, std::shared_ptr<ResultT>, bases<algorithm::AnyZeroDimResult>>(class_name.c_str(), no_init)
    .def("all_solutions",
        +[](ResultT const& self, bool user_coords) -> decltype(self.SolutionsInternalCoords()) {
            return user_coords ? self.SolutionsUserCoords() : self.SolutionsInternalCoords();
        },
        (boost::python::arg("self"), boost::python::arg("user_coords") = true),
        return_internal_reference<>(),
        "get ALL the computed solutions, one per tracked path (finite, at-infinity, and failed alike).  by default they are in the coordinates of YOUR variables (dehomogenized, depatched).  pass user_coords=False to decline, getting the solver's internal coordinates instead: homogenized, lying on the target system's patch -- the representation to use for continuing work.  the container is computed at most once; repeated calls and indexing do not recompute it.  for the filtered view see solutions(); for the at-infinity ones see infinite_solutions.")
    .def("solutions",
        +[](ResultT const& self, bool singular, bool real, bool nonreal, bool nonsingular,
            bool infinite, bool nonsolution, bool user_coords, bool merge_multiplicities){
            boost::python::list out;
            // Each category flag toggles inclusion of one kind of endpoint.  A genuine finite
            // solution is returned iff its singular-class AND its real-class are both enabled; the
            // at-infinity and nonsolution endpoints are opt-in.  Default = every finite genuine
            // solution (real + complex, simple + multiple), no at-infinity, no nonsolutions.
            auto pred = [=](auto const& m) -> bool {
                if (m.is_nonsolution) return nonsolution;   // finite, but not a solution of the target
                if (!m.is_finite)     return infinite;      // at infinity (or a failed path's placeholder)
                bool sing_ok = m.is_singular ? singular : nonsingular;
                bool real_ok = m.is_real    ? real     : nonreal;
                return sing_ok && real_ok;
            };
            for (auto const& p : self.SolutionsWhere(pred, user_coords, merge_multiplicities)) out.append(p);
            return out;
        },
        (boost::python::arg("self"),
         boost::python::arg("singular") = true, boost::python::arg("real") = true,
         boost::python::arg("nonreal") = true, boost::python::arg("nonsingular") = true,
         boost::python::arg("infinite") = false, boost::python::arg("nonsolution") = false,
         boost::python::arg("user_coords") = true, boost::python::arg("merge_multiplicities") = true),
        "the solutions, filtered by category (returns points, not metadata).  By DEFAULT every finite "
        "genuine solution -- real and complex, simple and multiple -- and nothing else.  Each keyword "
        "toggles a category: singular / nonsingular select by conditioning, real / nonreal by realness "
        "(a finite solution is returned only if BOTH its conditioning class and its realness class are "
        "enabled), infinite=True also returns the at-infinity endpoints, and nonsolution=True also "
        "returns the nonsolutions.  E.g. solutions(real=False) -> complex finite solutions only; "
        "solutions(singular=False) -> nonsingular finite solutions; solutions(infinite=True) adds the "
        "divergent paths.  merge_multiplicities=True (the DEFAULT) collapses a multiplicity-m solution "
        "to its single representative (pass False to get all m coincident copies).  user_coords=False "
        "gives the solver's internal coordinates.  See also real_solutions / nonsingular_solutions / "
        "singular_solutions / infinite_solutions / nonsolutions for the common single-category views, "
        "and all_solutions for the raw per-path list.")
    .def("finite_solutions",
        +[](ResultT const& self, bool user_coords, bool merge_multiplicities){
            boost::python::list out;
            for (auto const& p : self.FiniteSolutions(user_coords, merge_multiplicities)) out.append(p);
            return out;
        },
        (boost::python::arg("self"), boost::python::arg("user_coords") = true, boost::python::arg("merge_multiplicities") = true),
        "the FINITE solutions: successful endpoints the solver calls finite (is_finite applies endpoint_finite_threshold).  includes singular, nonsingular, and real solutions alike.  merge_multiplicities=True (default) collapses each multiple solution to one representative.  user coordinates by default; user_coords=False for internal coordinates.")
    .def("real_solutions",
        +[](ResultT const& self, bool user_coords, bool merge_multiplicities){
            boost::python::list out;
            for (auto const& p : self.RealSolutions(user_coords, merge_multiplicities)) out.append(p);
            return out;
        },
        (boost::python::arg("self"), boost::python::arg("user_coords") = true, boost::python::arg("merge_multiplicities") = true),
        "the REAL finite solutions (is_real applies the configured tolerance).  merge_multiplicities=True (default) collapses each multiple solution to one representative.")
    .def("nonsingular_solutions",
        +[](ResultT const& self, bool user_coords, bool merge_multiplicities){
            boost::python::list out;
            for (auto const& p : self.NonsingularSolutions(user_coords, merge_multiplicities)) out.append(p);
            return out;
        },
        (boost::python::arg("self"), boost::python::arg("user_coords") = true, boost::python::arg("merge_multiplicities") = true),
        "the NONSINGULAR finite solutions (simple, well-conditioned roots).  (Nonsingular solutions are simple, so merge_multiplicities is a no-op; kept for a uniform signature.)")
    .def("singular_solutions",
        +[](ResultT const& self, bool user_coords, bool merge_multiplicities){
            boost::python::list out;
            for (auto const& p : self.SingularSolutions(user_coords, merge_multiplicities)) out.append(p);
            return out;
        },
        (boost::python::arg("self"), boost::python::arg("user_coords") = true, boost::python::arg("merge_multiplicities") = true),
        "the SINGULAR finite solutions (multiple or ill-conditioned roots).  merge_multiplicities=True (default) collapses each multiple solution to one representative.")
    .def("nonsolutions",
        +[](ResultT const& self, bool user_coords){
            boost::python::list out;
            for (auto const& p : self.Nonsolutions(user_coords)) out.append(p);
            return out;
        },
        (boost::python::arg("self"), boost::python::arg("user_coords") = true),
        "the NONSOLUTIONS: finite, successful endpoints that are NOT solutions of the target system "
        "-- the extraneous nonsolutions a squared-up over-determined system introduces (empty otherwise).  "
        "Excluded from finite_solutions/real/singular; a regeneration cascade reads these to discard them.")
    .def("infinite_solutions",
        +[](ResultT const& self, bool user_coords){
            boost::python::list out;
            for (auto const& p : self.InfiniteSolutions(user_coords)) out.append(p);
            return out;
        },
        (boost::python::arg("self"), boost::python::arg("user_coords") = true),
        "the solutions AT INFINITY: endpoints not classified finite (is_finite is False).  these are the paths the endgame resolved as diverging -- its GoingToInfinity / SecurityMaxNormReached verdict, or a successful endpoint whose dehomogenized infinity norm exceeds endpoint_finite_threshold.  the complement of finite_solutions within all_solutions.  NOTE a path that FAILED before the endgame also has is_finite False (its point is not a real solution at infinity); inspect path_metadata()/report() to tell a true divergence from a tracking failure.")
    .def("target_system",
        +[](ResultT const& self) -> System const& { return self.TargetSystem(); },
        return_internal_reference<>(),
        "get the prepared target system the paths ended on: the homogenized, auto-patched clone of the system you supplied.  its patch is the one internal-coordinate solutions lie on; use its dehomogenize_point/homogenize_point/variable_ordering to move between representations.")
    .def("path_metadata", &ResultT::PathMetadata, return_internal_reference<>(),
        "The metadata of every path of the solve, one entry per path in path order: where the "
        "path got to, how its endgame ended, and what is known about its endpoint.  Entry i is "
        "paths[i].metadata, and its endpoint is all_solutions()[i].  Its fields are listed in "
        "bertini.nag_algorithm.PATH_METADATA_FIELDS.")
    .def("metadata_for",
        // point taken BY VALUE (a copy from numpy) -- no writable Eigen::Ref, so the ADR-0001
        // adjacent-scalar hazard does not apply.  tol defaults to a sentinel (<= 0): when the caller
        // omits it, use the result's own point-match tolerance (final_tolerance) so metadata_for(pt)
        // Just Works on a point taken from the result's own solution lists (the common case, issue's
        // motivation).  Matching is against the multiplicity REPRESENTATIVES by default, so a fed-back
        // solution point resolves to its representative and can never be reported ambiguous.
        +[](ResultT const& self,
            Vec<ComplexT> point,
            NumErrorT tol, bool coincident, bool user_coords, bool representatives_only) -> boost::python::object {
            if (tol <= 0.0)
                tol = self.DefaultPointMatchTolerance();
            if (coincident) {
                boost::python::list out;
                for (auto const& m : self.CoincidentMetadataForPoint(point, tol, user_coords)) out.append(m);
                return out;
            }
            return boost::python::object(self.MetadataForPoint(point, tol, user_coords, representatives_only));
        },
        (boost::python::arg("self"), boost::python::arg("point"), boost::python::arg("tol") = -1.0,
         boost::python::arg("coincident") = false, boost::python::arg("user_coords") = true,
         boost::python::arg("representatives_only") = true),
        "the PathMetaData for the solution matching `point` (issue #302).  Matches by the infinity-norm "
        "tolerance `tol` (see is_distinct_up_to) against the multiplicity REPRESENTATIVES -- one candidate per "
        "distinct solution.  tol is OPTIONAL: omit it (or pass a non-positive value) to use "
        "default_point_match_tolerance() (the solver's final_tolerance).  Because representatives are at least "
        "the same-point tolerance apart and the default window is smaller, a `pt` taken straight from "
        "solutions() / real_solutions() / etc. (which return representatives) matches its own representative "
        "back and is NEVER reported ambiguous -- feed a result straight back in and it Just Works.  The "
        "return type NEVER depends on the point's multiplicity: by default returns exactly ONE record -- the "
        "multiplicity-cluster representative (it carries .multiplicity, so you still learn m).  coincident=True "
        "instead ALWAYS returns a LIST of every coincident copy's record (their per-path condition number / "
        "residual / precision), length 1 for a simple root.  representatives_only=False matches against EVERY "
        "endpoint including non-representative multiplicity copies -- a debugging view, rarely what you want.  "
        "Raises if no solution matches within tol, or (only for a deliberately coarse tol) if the point matches "
        "more than one distinct cluster.  `point` is in user coordinates unless user_coords=False.  Accepts any "
        "numpy array of the solver's complex type -- which is exactly what the solution lists return.")
    .def("default_point_match_tolerance", &ResultT::DefaultPointMatchTolerance,
        "the default infinity-norm tolerance metadata_for() uses when you omit `tol`: the solver's "
        "final_tolerance (the accuracy each endpoint is computed to).  Since metadata_for matches against "
        "representatives -- which are at least the same-point clustering tolerance apart -- this tight default "
        "still resolves a fed-back solution to itself while making an ambiguous match structurally impossible.")
    .def("same_point_tolerance", &ResultT::SamePointTolerance,
        "the same-point (clustering) tolerance, final_tolerance * same_point_tolerance_multiplier: the looser "
        "tolerance the solver used to decide two endpoints are the SAME solution and cluster them into one "
        "multiplicity (and that metadata_for(coincident=True) uses to gather a cluster's copies).")
    .def("endgame_boundary_solutions", &ResultT::EndgameBoundarySolutions, return_internal_reference<>(),
        "get the solutions (per-path point data) at the endgame boundary, where regular tracking switches to the endgame")
    .def("ended_at_solution",
        +[](ResultT const& self, std::size_t path_index) -> boost::python::object {
            auto const place = self.EndedAtSolution(path_index);
            return place ? boost::python::object(*place) : boost::python::object();
        },
        (boost::python::arg("self"), boost::python::arg("path_index")),
        "The place, among the distinct finite solutions finite_solutions() lists, of the solution this path "
        "ended at; None if the path did not end at a finite solution.  A path of a multiple solution that is "
        "not its representative ended at the representative's solution.")
    .def("paths_ending_at_solution",
        +[](ResultT const& self, std::size_t solution_index) -> boost::python::list {
            boost::python::list out;
            for (auto const path_index : self.PathsEndingAtSolution(solution_index))
                out.append(path_index);
            return out;
        },
        (boost::python::arg("self"), boost::python::arg("solution_index")),
        "The indices of the paths that ended at the solution with this place in finite_solutions(): the "
        "representative of its multiplicity cluster first, then the others in path order.")
    .def("_representative_paths",
        +[](ResultT const& self) -> boost::python::list {
            boost::python::list out;
            for (auto const path_index : self.RepresentativePathsOfFiniteSolutions())
                out.append(path_index);
            return out;
        },
        (boost::python::arg("self")),
        "The index of the path that stands for each of the distinct finite solutions finite_solutions() "
        "lists, in that order: the representative of its multiplicity cluster.")
    .def("_path_observer_names",
        +[](ResultT const& self) -> boost::python::list
        {
            boost::python::list names;
            for (auto const& request : self.PathObserverRequests())
                names.append(request.name);
            return names;
        },
        "The names of the observers asked for on each path, in the order asked.")
    .def("_path_observer",
        +[](ResultT const& self, std::size_t path_index, std::string const& name, boost::python::object attempt) -> boost::python::object
        {
            auto path = self.Path(path_index);
            if (!attempt.is_none())
                path = path.Attempt(boost::python::extract<std::size_t>(attempt));
            return bertini::python::PythonObjectOfObserver(path.Get(name));
        },
        (boost::python::arg("self"), boost::python::arg("path_index"), boost::python::arg("name"), boost::python::arg("attempt") = boost::python::object()),
        "The observer with this name that watched this path; what paths[i].observers is built on.")
    .def("_num_path_attempts",
        +[](ResultT const& self, std::size_t path_index) -> std::size_t { return self.Path(path_index).NumAttempts(); },
        (boost::python::arg("self"), boost::python::arg("path_index")),
        "How many attempts at this path have observers stored.")
    .def("_num_paths",
        +[](ResultT const& self) -> std::size_t { return self.PathMetadata().size(); },
        "How many paths the solve had.")
    .def("_path_solution",
        +[](ResultT const& self, std::size_t path_index, bool user_coords)
        {
            auto const path = self.Path(path_index);
            return user_coords ? path.SolutionUserCoords() : path.SolutionInternalCoords();
        },
        (boost::python::arg("self"), boost::python::arg("path_index"), boost::python::arg("user_coords") = true),
        "One path's endpoint; empty if it reached none.")
    ;
}


// Map a Start enum choice to a clone factory -- the one place a concrete start-system type is named
// on the binding side.  User is rejected: it needs the user_homotopy path (RefToGiven).
inline start_system::StartSystemFactory<System> StartFactoryFor(blackbox::type::Start which)
{
    switch (which)
    {
        case blackbox::type::Start::MHom:
            return start_system::MakeStartFactory<start_system::MHomogeneous>();
        case blackbox::type::Start::TotalDegreeBinomial:
            return start_system::MakeStartFactory<start_system::TotalDegreeBinomial>();
        case blackbox::type::Start::User:
            throw InvalidArgument("the User start system is not a clone-owned start; build the "
                                     "homotopy with nag_algorithm.user_homotopy(...) instead");
        case blackbox::type::Start::TotalDegreeLinearProduct:
        default:
            return start_system::MakeStartFactory<start_system::TotalDegreeLinearProduct>();
    }
}

// Expose the blackbox start-system selector enum to Python (call once).
inline void ExportStartSystemEnum()
{
    boost::python::enum_<blackbox::type::Start>("StartSystemType",
        "Which start system a ZeroDim solver builds: total_degree_binomial (the default for "
        "1-homogeneous systems), total_degree_linear_product, or mhomogeneous. "
        "User homotopies use nag_algorithm.user_homotopy(...) instead.")
        .value("total_degree_linear_product", blackbox::type::Start::TotalDegreeLinearProduct)
        .value("total_degree_binomial", blackbox::type::Start::TotalDegreeBinomial)
        .value("mhomogeneous", blackbox::type::Start::MHom)
        ;
}

// Register the opaque start-system factory type + a producer function (call once).  ZeroDim no
// longer bakes the start system into its type; a non-default start is selected by passing one of
// these factories as the solver constructor's second argument.
inline void ExportStartSystemFactory()
{
    class_<start_system::StartSystemFactory<System>>("StartSystemFactory",
        "Opaque factory that builds a start system for a ZeroDim solver.  Get one from "
        "start_system_factory(StartSystemType.X) and pass it as the solver's second constructor arg.",
        no_init);
    def("start_system_factory", &StartFactoryFor,
        (boost::python::arg("which")),
        "start_system_factory(which): the start-system factory for a StartSystemType, to pass as the "
        "second argument of a ZeroDim solver constructor (the default constructor uses total_degree_linear_product).");
}

// Helper template — defined here so all split TUs can use it without duplication.  ZeroDim is no
// longer templated on the start system; the concrete start system is chosen at construction (default
// TotalDegreeLinearProduct, or an explicit factory) and held polymorphically.
template<typename TrackerT, typename EndgameT>
void ExportZeroDimSpecific(std::string const& class_name){
    using ZeroDimT = algorithm::ZeroDimSolver<TrackerT, EndgameT, System>;
    // with_custodian_and_ward<1,2>: keep the Python System (ctor arg, index 2) alive as long as the
    // solver (self, index 1).  The solver's internal system is a SHALLOW copy that shares the
    // function-tree nodes' shared_ptrs with the user's System; those shared_ptrs carry boost.python
    // deleters tied to the Python node wrappers, so if the user passes a temporary System and lets it
    // die, the endgame's Differentiate() drops a node and the deleter touches an already-freed Python
    // object -> crash.  Tying the System's lifetime to the solver makes the documented `ZeroDim(sys)`
    // usage safe even when the caller keeps no reference to `sys`.
    //
    // Two constructors: (system) defaults to the TotalDegreeLinearProduct start; (system, start_factory) selects
    // a non-default start (e.g. MHomogeneous) -- the factory is a value, copied into the solver.
    class_<ZeroDimT, std::shared_ptr<ZeroDimT>, bases<algorithm::AnyZeroDim> >(class_name.c_str(),
        init<System const&>()[with_custodian_and_ward<1, 2>()])
    .def(init<System const&, start_system::StartSystemFactory<System> const&>(
            (boost::python::arg("system"), boost::python::arg("start_factory")))
            [with_custodian_and_ward<1, 2>()])
    .def(ZDVisitor<ZeroDimT>())
    // ZeroDimSolver-specific (the engine HomotopySolver has no system to square up):
    .def("was_randomized", &ZeroDimT::WasRandomized,
        "True if the supplied system was over-determined and was squared up by randomization "
        "(so the extraneous solutions the squaring introduces have been filtered out of "
        "finite_solutions).  False for a square system.")
    .def("randomization_matrix", &ZeroDimT::RandomizationMatrix, return_value_policy<copy_const_reference>(),
        "The exact n x N coefficient matrix used to square up an over-determined system "
        "(empty if the system was already square).")
    ;
}


// --- user-homotopy ZeroDim: run a homotopy YOU built from a list of start points YOU have ---
//
// This is the SAME ZeroDim template (same Solve / pre-endgame / midpath / endgame /
// post-processing), instantiated with start_system::User (start points come from the supplied
// list) and a user-supplied homotopy (taken as-is, not formed).  Nothing about the
// solve loop is re-implemented here -- this only registers the class + a constructor.

// Build a start_system::User from a target system + a Python list of start-point vectors
// (each element an complex_mp vector via eigenpy).  The returned User references `target`, and
// RefToGiven references all three systems, so the friendly Python wrapper keeps them all alive.
inline std::shared_ptr<start_system::User>
MakeUserStartSystem(System const& target, boost::python::list const& start_points)
{
    SampCont<complex_mp> solns{
        boost::python::stl_input_iterator<Vec<complex_mp>>(start_points),
        boost::python::stl_input_iterator<Vec<complex_mp>>() };
    return std::make_shared<start_system::User>(target, solns);
}

// __init__ for a User start system: build it, and keep the Python target alive as long as it (#510).
// By hand, because with_custodian_and_ward does not work with make_constructor, whose arguments are offset.
inline void InitUserStartSystem(boost::python::object self, boost::python::object target,
                                boost::python::list start_points)
{
    boost::python::make_constructor(&MakeUserStartSystem)(self, target, start_points);
    if (!boost::python::objects::make_nurse_and_patient(self.ptr(), target.ptr()))
        boost::python::throw_error_already_set();
}

// Register the User start system once (it is not tracker-specific).
inline void ExportUserStartSystem(){
    class_<start_system::User, std::shared_ptr<start_system::User>, boost::noncopyable>(
        "UserStartSystem",
        "A start system that is simply a list of start points you already have (e.g. solutions "
        "from an earlier solve), to be tracked through a homotopy you constructed.  Built for you "
        "by nag_algorithm.user_homotopy(...).",
        no_init)
        .def("__init__", &InitUserStartSystem, (arg("self"), arg("target_system"), arg("start_points")),
            "UserStartSystem(target_system, start_points): start_points is a list of vectors.")
        .def("num_start_points", &start_system::User::NumStartPoints)
        ;
}

// Bind one ZeroDim<...,User,RefToGiven> variant.  Ctor takes (target, start, homotopy) by
// reference (RefToGiven); the Python wrapper retains all three so the references stay valid.
template<typename TrackerT, typename EndgameT>
void ExportZeroDimUserHomotopy(std::string const& class_name){
    using ZeroDimT = algorithm::HomotopySolver<TrackerT, EndgameT, System>;
    // RefToGiven: this solver holds REFERENCES to all three given systems, so each must outlive the
    // solver.  Chain with_custodian_and_ward to keep target (arg 2), start (arg 3) and homotopy
    // (arg 4) alive as long as the solver (self, arg 1).
    class_<ZeroDimT, std::shared_ptr<ZeroDimT>, bases<algorithm::AnyZeroDim> >(class_name.c_str(),
        init<System const&, start_system::User const&, System const&>(
            (boost::python::arg("target"), boost::python::arg("start"), boost::python::arg("homotopy")))
            [with_custodian_and_ward<1, 2, with_custodian_and_ward<1, 3, with_custodian_and_ward<1, 4> > >()])
    .def(ZDVisitor<ZeroDimT>())
    ;
}






}} // namespaces




#endif // the include guards
