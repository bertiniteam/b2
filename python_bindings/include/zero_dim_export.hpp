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

#include <bertini2/records/records_directory.hpp>

#include "python_common.hpp"
#include "configured_visitor.hpp"
#include "generic_observable.hpp"
#include "generic_observer.hpp"

#include <bertini2/endgames.hpp>
#include <bertini2/nag_algorithms/zero_dim_solve.hpp>
#include <bertini2/nag_algorithms/solve_as_recorded.hpp>
#include <bertini2/records/load_system.hpp>
#include "parameter_values_from_python.hpp"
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

// A stage of a path's metadata has the exact text form the whole path's metadata has, to_json and
// from_json, so that a stage held alone pickles and copies through it as the whole does: its
// writable fields leave out the read-only ones (the samples, the singular values, the point a
// failed run stopped at), and a pickle through them would silently drop those.
constexpr char const* kStageToJsonDoc =
    "The stage as exact JSON text: the object it has in the to_json text of the whole path's "
    "metadata, every field, doubles as exact decimals, multiprecision values at their own precision.  "
    "from_json reads it back equal in every field.";
constexpr char const* kStageFromJsonDoc =
    "The stage a to_json text of this class describes.  Raises ValueError if the text is not such a "
    "stage.";

/// \brief Bind TrackMetaData<NumT>: what one run of a tracker did.
template<typename NumT>
void ExposeTrackMetaData(std::string const& class_name){
    using namespace bertini::algorithm;
    using MDT = TrackMetaData<NumT>;
    class_<MDT>(class_name.c_str(),
        "What one run of a tracker did: in a zero-dimensional solve, the track of a path from its start "
        "to the endgame boundary.  The step counts, the precision facts and the time are this run's own.",
        init<>())
    .def_readwrite("success_code",&MDT::success_code,
        "How the run ended, a SuccessCode.  0 means Success.")
    .def_readwrite("num_successful_steps",&MDT::num_successful_steps,
        "Predictor-corrector steps that succeeded in this run.")
    .def_readwrite("num_failed_steps",&MDT::num_failed_steps,
        "Predictor-corrector steps that failed and were retried with a smaller step in this run.")
    .def_readwrite("precision_changed",&MDT::precision_changed,
        "Whether precision was increased during this run (adaptive precision only).")
    .def_readwrite("time_of_first_prec_increase",&MDT::time_of_first_prec_increase,
        "The time value at which precision first increased during this run (adaptive precision only).")
    .def_readwrite("max_precision_used",&MDT::max_precision_used,
        "The highest precision (in digits) used in this run.  For a fixed-precision solve, that precision.")
    .def_readwrite("final_precision",&MDT::final_precision,
        "The precision (in digits) the tracker was using when the run ended.  An endgame that continues "
        "from this run resumes at it.")
    .def_readwrite("last_used_stepsize",&MDT::last_used_stepsize,
        "The last step size the run used.  An endgame that continues from this run begins with it.")
    .def_readwrite("latest_time_used",&MDT::latest_time_used,
        "The latest time the run reached: its end time when it succeeded, the tracker's time when it stopped "
        "otherwise -- read with latest_path_point, the point it was at.")
    // by value: a reference to an Eigen vector member has no registered Python class, a value
    // converts through eigenpy to a numpy array
    .add_property("latest_path_point",
        +[](MDT const& m){ return bertini::Vec<NumT>(m.latest_path_point); },
        "Where the tracker was when the run gave up, in the solver's internal coordinates, for a run "
        "that did not succeed -- whether it failed, was stopped, or ran out of budget.  Read with "
        "latest_time_used.  Empty for a run that succeeded and for one never started.")
    .def_readwrite("time_seconds",&MDT::time_seconds,
        "Wall-clock time (seconds) of this run.")
    .def_readwrite("wall_clock_limit_seconds",&MDT::wall_clock_limit_seconds,
        "The wall-clock budget (seconds) the run was under, from the solver's "
        "max_path_wall_clock_duration; 0 means there was none.  In a zero-dimensional solve it is the "
        "whole path's budget, which the endgame shares.  Kept with the run, so a later run can tell "
        "whether it is asking more patience of an abandoned path than the run that abandoned it.")
    .def("to_json", +[](MDT const& m){ return boost::json::serialize(records::EncodeTrackMetaData(m)); },
        kStageToJsonDoc)
    .def("from_json",
        +[](std::string const& text){ return records::StageMetaDataFromJson(text, "pre_endgame", records::DecodeTrackMetaData<NumT>); },
        (arg("text")), kStageFromJsonDoc)
    .staticmethod("from_json")
    // == is the struct's own: every fact about what was computed, and no wall-clock time, which
    // differs between two runs of one computation
    .def(boost::python::self == boost::python::self)
    .setattr("_equality_is_its_own", true)
    ;
}

/// \brief Bind MidpathMetaData: what the midpath check found about one track to the endgame boundary.
inline void ExposeMidpathMetaData(std::string const& class_name){
    using namespace bertini::algorithm;
    using MDT = MidpathMetaData;
    class_<MDT>(class_name.c_str(),
        "What the midpath check found about one track to the endgame boundary.  Two distinct paths at "
        "the same point at the boundary means a path crossed onto another; the solve tracks such paths "
        "again, with tighter settings, and checks again.",
        init<>())
    .def_readwrite("crossing_detected",&MDT::crossing_detected,
        "Whether some check of this solve found this track at the same point as another.")
    .def_readwrite("num_times_tracked_again",&MDT::num_times_tracked_again,
        "How many times the path was tracked again because of a crossing.")
    .def_readwrite("crossing_unresolved",&MDT::crossing_unresolved,
        "Whether the last check still found this track at the same point as another, so the crossing "
        "was NOT resolved by tracking again.  The path's success codes may still read Success, but the "
        "solver has warned that its endpoint may be wrong; check this before building on the endpoint.  "
        "See midpath_check() for the whole solve's report.")
    .def("to_json", +[](MDT const& m){ return boost::json::serialize(records::EncodeMidpathMetaData(m)); },
        kStageToJsonDoc)
    .def("from_json",
        +[](std::string const& text){ return records::StageMetaDataFromJson(text, "midpath", records::DecodeMidpathMetaData); },
        (arg("text")), kStageFromJsonDoc)
    .staticmethod("from_json")
    // == is the struct's own: every fact about what was computed, and no wall-clock time, which
    // differs between two runs of one computation
    .def(boost::python::self == boost::python::self)
    .setattr("_equality_is_its_own", true)
    ;
}

/// \brief Bind EndgameMetaData<NumT>: what one run of an endgame computed, and what was measured at its endpoint.
template<typename NumT>
void ExposeEndgameMetaData(std::string const& class_name){
    using namespace bertini::algorithm;
    using MDT = EndgameMetaData<NumT>;
    class_<MDT>(class_name.c_str(),
        "What one run of an endgame computed, from the endgame boundary to the target time, and what "
        "was measured at its endpoint.  One for each path, whatever the endgame did inside: the step "
        "counts are totals over every call it made of the tracker.",
        init<>())
    .def_readwrite("success_code",&MDT::success_code,
        "The SuccessCode from the endgame. 0 means Success; anything else means the path did not "
        "converge to a finite solution (e.g. GoingToInfinity, SecurityMaxNormReached).")
    .def_readwrite("condition_number_internal_coords",&MDT::condition_number_internal_coords,
        "The condition number (spectral norm) of the target system's Jacobian at the endpoint, in the "
        "solver's internal coordinates.  For a patched system it is measured on the conjugate patch "
        "at the endpoint, so the random patch does not enter it: max(s_1, 1) / min(s_n, 1), with s "
        "the singular_values_internal_coords.  Used, together with the multiplicity, to judge the "
        "solution singular (compared with PostProcessingConfig.condition_number_threshold).")
    .def_readwrite("condition_number_user_coords",&MDT::condition_number_user_coords,
        "The condition number (spectral norm) of your functions' Jacobian with respect to your own "
        "variables, at the solution as you receive it: the first of singular_values_user_coords over "
        "the last.  It says how distorted that Jacobian is -- how many digits a linear solve with it "
        "loses -- not how near the root is to singular: a Jacobian that shrinks evenly reads well "
        "conditioned, and one equation in one variable always reads 1.  Whether a solution is "
        "singular is not decided from it.  NaN for an endpoint at infinity, where your coordinates do "
        "not exist, and for a path whose endgame did not succeed.")
    .add_property("singular_values_user_coords",
        +[](MDT const& m){ return bertini::Vec<double>(m.singular_values_user_coords); },
        "The singular values of your functions' Jacobian with respect to your own variables, at the "
        "solution as you receive it, largest first (a projective variable group is taken at unit "
        "length, with one more row fixing its scale).  The raw material for any measure you choose: "
        "their ratio is condition_number_user_coords, and the last alone bounds the error of the "
        "point per unit of residual, in your units.  Empty for an endpoint at infinity and for a path "
        "whose endgame did not succeed.")
    // by value, as latest_path_point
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
    .def_readwrite("function_residual",&MDT::function_residual,
        "Infinity norm of the target system evaluated at the endpoint.")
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
        "so that it estimated none, and for the endgame that is off.")
    .def_readwrite("precision_digits",&MDT::precision_digits,
        "The working precision (in digits) the endgame finished this endpoint in.  For an adaptive "
        "solve, this is DoublePrecision (~16) for a path that stayed in the hardware-double fast lane, "
        "and the higher mpfr precision for a path that had to escalate.")
    .def_readwrite("accuracy_digits",&MDT::accuracy_digits,
        "How many digits of this endpoint are trustworthy (a digit count), from the convergence "
        "agreement: floor(-log10(accuracy_estimate_internal_coords)), clamped to [0, precision_digits].  Read with "
        "precision_digits as 'computed in N digits, good to M of them'.")
    .add_property("samples",
        +[](MDT const& m){
            boost::python::list out;
            for (auto const& p : m.samples)
                out.append(bertini::Vec<NumT>(p));
            return out;
        },
        "The endgame's last samples of the path on its way to the target, oldest first, in the "
        "solver's internal coordinates: a list of points, whose times are sample_times.  Every "
        "path that reached the endgame has them, whether it converged or not, under any number of "
        "threads.  For the Cauchy endgame they are the points its circles start from.")
    .add_property("sample_times",
        +[](MDT const& m){
            boost::python::list out;
            for (auto const& t : m.sample_times)
                out.append(t);
            return out;
        },
        "The time each of the samples was taken at.")
    .def_readwrite("latest_time_used",&MDT::latest_time_used,
        "The latest time the endgame reached: its end time when it succeeded (at or near the target), "
        "the tracker's time when it stopped otherwise -- read with latest_path_point.")
    .add_property("latest_path_point",
        +[](MDT const& m){ return bertini::Vec<NumT>(m.latest_path_point); },
        "Where the tracker was when the endgame gave up, in the solver's internal coordinates.  Empty "
        "for an endgame that succeeded and for one never begun.  On a Cauchy endgame the point may lie "
        "on a sample circle rather than on the real segment to the target.")
    .def_readwrite("num_successful_steps",&MDT::num_successful_steps,
        "Predictor-corrector steps that succeeded, over every tracker call the endgame made.")
    .def_readwrite("num_failed_steps",&MDT::num_failed_steps,
        "Predictor-corrector steps that failed and were retried smaller, over every tracker call the "
        "endgame made.")
    .def_readwrite("precision_changed",&MDT::precision_changed,
        "Whether precision was increased during the endgame (adaptive precision only).")
    .def_readwrite("time_of_first_prec_increase",&MDT::time_of_first_prec_increase,
        "The time value at which precision first increased during the endgame (adaptive precision only).")
    .def_readwrite("max_precision_used",&MDT::max_precision_used,
        "The highest precision (in digits) used during the endgame.")
    .def_readwrite("time_seconds",&MDT::time_seconds,
        "Wall-clock time (seconds) of the endgame.")
    .def("to_json", +[](MDT const& m){ return boost::json::serialize(records::EncodeEndgameMetaData(m)); },
        kStageToJsonDoc)
    .def("from_json",
        +[](std::string const& text){ return records::StageMetaDataFromJson(text, "endgame", records::DecodeEndgameMetaData<NumT>); },
        (arg("text")), kStageFromJsonDoc)
    .staticmethod("from_json")
    // == is the struct's own: every fact about what was computed, and no wall-clock time, which
    // differs between two runs of one computation
    .def(boost::python::self == boost::python::self)
    .setattr("_equality_is_its_own", true)
    ;
}

/// \brief Bind EndpointMetaData: what one path's endpoint says about itself.
inline void ExposeEndpointMetaData(std::string const& class_name){
    using namespace bertini::algorithm;
    using MDT = EndpointMetaData;
    class_<MDT>(class_name.c_str(),
        "What one path's endpoint says about itself, judged against PostProcessingConfig's "
        "thresholds: whether it is finite, whether it is real, and whether it is a nonsolution.  "
        "Each is decided from this path's endpoint alone and needs no other path.",
        init<>())
    .def_readwrite("is_finite",&MDT::is_finite,
        "Whether the endpoint is finite (not at infinity): the infinity norm of its dehomogenized "
        "coordinates is at most PostProcessingConfig.endpoint_finite_threshold. False also for paths "
        "the endgame flagged as diverging.")
    .def_readwrite("is_real",&MDT::is_real,
        "Whether the (dehomogenized) endpoint is real, i.e. the infinity norm of its coordinates' "
        "imaginary parts is at most PostProcessingConfig.real_threshold times max(1, size of the endpoint). Only meaningful for finite, "
        "successful endpoints.")
    .def_readwrite("is_nonsolution",&MDT::is_nonsolution,
        "Whether the endpoint is a NONSOLUTION: a finite, successful point that is not a solution of "
        "the target system -- the extraneous nonsolutions introduced when ZeroDimSolver squares up an "
        "over-determined system.  Orthogonal to is_finite; excluded from the finite/real/singular "
        "solution accessors and surfaced by nonsolutions().  Load-bearing for regeneration cascades.")
    .def("to_json", +[](MDT const& m){ return boost::json::serialize(records::EncodeEndpointMetaData(m)); },
        kStageToJsonDoc)
    .def("from_json",
        +[](std::string const& text){ return records::StageMetaDataFromJson(text, "endpoint", records::DecodeEndpointMetaData); },
        (arg("text")), kStageFromJsonDoc)
    .staticmethod("from_json")
    // == is the struct's own: every fact about what was computed, and no wall-clock time, which
    // differs between two runs of one computation
    .def(boost::python::self == boost::python::self)
    .setattr("_equality_is_its_own", true)
    ;
}

/// \brief Bind SolutionMetaData: what grouping the endpoints found about the solution a path ended at.
inline void ExposeSolutionMetaData(std::string const& class_name){
    using namespace bertini::algorithm;
    using MDT = SolutionMetaData;
    class_<MDT>(class_name.c_str(),
        "What grouping the endpoints of every path found about the solution a path ended at: its "
        "multiplicity, whether this path stands for it, and whether it is singular.  A solution is a "
        "distinct point, which one or more paths end at.",
        init<>())
    .def_readwrite("multiplicity",&MDT::multiplicity,
        "How many paths ended at this same point (1 for a simple solution). Computed by comparing "
        "dehomogenized endpoints with the infinity norm against final_tolerance * "
        "same_point_tolerance_multiplier.")
    .def_readwrite("is_solution_representative",&MDT::is_solution_representative,
        "Whether this path is the one that stands for its solution: of the paths that ended there, the "
        "one whose endpoint is given as the solution's point.  Exactly one of them is.  Simple "
        "solutions and at-infinity/failed endpoints are each their own representative.")
    .def_readwrite("is_singular",&MDT::is_singular,
        "Whether the solution is singular: multiplicity > 1, or the condition number at the endpoint "
        "exceeds PostProcessingConfig.condition_number_threshold. Only meaningful for successful endpoints.")
    .def("to_json", +[](MDT const& m){ return boost::json::serialize(records::EncodeSolutionMetaData(m)); },
        kStageToJsonDoc)
    .def("from_json",
        +[](std::string const& text){ return records::StageMetaDataFromJson(text, "solution", records::DecodeSolutionMetaData); },
        (arg("text")), kStageFromJsonDoc)
    .staticmethod("from_json")
    // == is the struct's own: every fact about what was computed, and no wall-clock time, which
    // differs between two runs of one computation
    .def(boost::python::self == boost::python::self)
    .setattr("_equality_is_its_own", true)
    ;
}

/// \brief Bind ZeroDimMetaData<NumT>: one path of a zero-dimensional solve, stage by stage.
template<typename NumT>
void ExposeZeroDimMetaData(std::string const& class_name){
    using namespace bertini::algorithm;
    using MDT = ZeroDimMetaData<NumT>;
    class_<MDT>(class_name.c_str(),
        "One path of a zero-dimensional solve, stage by stage in the order the stages happen: "
        "pre_endgame (the track to the endgame boundary), midpath (what the crossing check found), "
        "endgame, endpoint (what the endpoint says about itself) and solution (what grouping the "
        "endpoints found about the solution the path ended at).",
        init<>())
    .def_readwrite("path_index",&MDT::path_index,
        "The path's index: the position of its start point, and of its endpoint in "
        "all_solutions().  The filtered lists (solutions(), finite_solutions(), ...) hold fewer "
        "points, so the index means nothing in them; find a point's solution with result.solution_at_point.")
    .def_readwrite("pre_endgame",&MDT::pre_endgame,
        "The track from the path's start to the endgame boundary: how it ended, its steps, its "
        "precision, its time.")
    .def_readwrite("midpath",&MDT::midpath,
        "What the midpath check found about the track to the endgame boundary.")
    .def_readwrite("endgame",&MDT::endgame,
        "The endgame, from the boundary to the target time, and what was measured at its endpoint.")
    .def_readwrite("endpoint",&MDT::endpoint,
        "What the path's endpoint says about itself: finite, real, nonsolution.")
    .def_readwrite("solution",&MDT::solution,
        "What grouping the endpoints found about the solution the path ended at: its multiplicity, "
        "whether this path is its representative, singular.")
    .def_readwrite("time_seconds",&MDT::time_seconds,
        "Wall-clock time (seconds) to execute this whole path: the track to the endgame boundary "
        "and the endgame.")
    .def_readwrite("error_message",&MDT::error_message,
        "The message of the numerical error (an overflow, say) that ended this path.  Empty unless "
        "one of its success codes is NumericalError.")
    .add_property("num_successful_steps", &MDT::NumSuccessfulSteps,
        "Predictor-corrector steps that succeeded on this path: the track to the endgame boundary's "
        "and the endgame's together.")
    .add_property("num_failed_steps", &MDT::NumFailedSteps,
        "Predictor-corrector steps that failed and were retried with a smaller step on this path, "
        "the track to the endgame boundary's and the endgame's together.  Many failed steps means "
        "the path was hard.")
    .add_property("precision_changed", &MDT::PrecisionChanged,
        "Whether precision was increased anywhere on this path (adaptive precision only).")
    .add_property("time_of_first_prec_increase",
        +[](MDT const& m){ return m.TimeOfFirstPrecIncrease(); },
        "The time value at which precision first increased on this path; meaningful when "
        "precision_changed is True.")
    .add_property("max_precision_used", &MDT::MaxPrecisionUsed,
        "The highest precision (in digits) used anywhere on this path.  For a fixed-precision solve "
        "this is simply that precision.")
    .add_property("latest_time_used",
        +[](MDT const& m){ return m.LatestTimeUsed(); },
        "The latest time the path reached: the endgame's latest_time_used once the track to the "
        "endgame boundary succeeded, that track's otherwise.  For a path that succeeded it is the "
        "endgame's end time; read with latest_path_point.")
    // by value, as the stages' latest_path_point
    .add_property("latest_path_point",
        +[](MDT const& m){ return bertini::Vec<NumT>(m.LatestPathPoint()); },
        "Where the tracker was when the path was given up, in the solver's internal coordinates: the "
        "endgame's latest_path_point once the track to the endgame boundary succeeded, that track's "
        "otherwise.  Read with latest_time_used.  Empty for a path that succeeded and for one never "
        "started.")
    // RETIRED, loudly: it was always equal to path_index, and its name invited indexing solutions()
    // with it, which picks the wrong root (b2#543).
    .add_property("solution_index",
        +[](MDT const&) -> std::size_t
        {
            PyErr_SetString(PyExc_RuntimeError,
                "solution_index was retired in bertini 5.0.  It always equaled "
                "path_index, which is the position of the path's endpoint in all_solutions(); it "
                "was never a position in solutions() or the other filtered lists.  Read "
                "path_index, or use result.paths[i].solution.");
            boost::python::throw_error_already_set();
            return 0;
        },
        "Retired in 5.0: read path_index.")
    // RETIRED, loudly.  The bare name read as "the accuracy of my solution", in the reader's own
    // coordinates, and it held the INTERNAL estimate.  It is not an alias for either successor:
    // the same name giving a different number is the failure a rename exists to prevent.  The
    // error is not an AttributeError, because getattr(md, 'accuracy_estimate', None) would
    // swallow that and carry on with None.  See ADR-0069.
    .add_property("accuracy_estimate",
        +[](MDT const&) -> double
        {
            PyErr_SetString(PyExc_RuntimeError,
                "accuracy_estimate was retired in bertini 4.0, because its name "
                "did not say which coordinates it was in.  For the value it held, read "
                "endgame.accuracy_estimate_internal_coords (the solver's homogenized, patched "
                "coordinates; what final_tolerance is compared with).  For the absolute error in "
                "your own variables, read endgame.accuracy_estimate_user_coords.");
            boost::python::throw_error_already_set();
            return 0.0;
        },
        "Retired in 4.0: read endgame.accuracy_estimate_internal_coords or endgame.accuracy_estimate_user_coords.")
    // RETIRED, loudly, for the reason accuracy_estimate was (ADR-0069, ADR-0110): beside the
    // user-coordinate measures, a bare name reads as "in my coordinates", and these are internal.
    .add_property("condition_number",
        +[](MDT const&) -> double
        {
            PyErr_SetString(PyExc_RuntimeError,
                "condition_number was retired in bertini 5.0, because its name did not "
                "say which coordinates it was in.  For the value it held (the solver's homogenized "
                "coordinates; what condition_number_threshold is compared with), read "
                "endgame.condition_number_internal_coords.  For the condition of your own Jacobian at "
                "your own point, read endgame.condition_number_user_coords and "
                "endgame.singular_values_user_coords.");
            boost::python::throw_error_already_set();
            return 0.0;
        },
        "Retired in 5.0: read endgame.condition_number_internal_coords or endgame.condition_number_user_coords.")
    .add_property("singular_values",
        +[](MDT const&) -> bertini::Vec<double>
        {
            PyErr_SetString(PyExc_RuntimeError,
                "singular_values was retired in bertini 5.0, because its name did not "
                "say which coordinates it was in.  For the values it held (the solver's homogenized "
                "coordinates), read endgame.singular_values_internal_coords; for those of your own "
                "Jacobian at your own point, read endgame.singular_values_user_coords.");
            boost::python::throw_error_already_set();
            return bertini::Vec<double>();
        },
        "Retired in 5.0: read endgame.singular_values_internal_coords or endgame.singular_values_user_coords.")
    // RETIRED, loudly: it read 0 for a path with no cycle number, which is not a cycle number (b2#536).
    .add_property("cycle_num",
        +[](MDT const&) -> unsigned
        {
            PyErr_SetString(PyExc_RuntimeError,
                "cycle_num was retired in bertini 5.0.  Read endgame.cycle_number, "
                "which is None (not 0) for a path whose endgame estimated no cycle number.");
            boost::python::throw_error_already_set();
            return 0;
        },
        "Retired in 5.0: read endgame.cycle_number.")
    .def("to_json", +[](MDT const& m){ return records::ZeroDimMetaDataToJson(m); },
        "The metadata as exact JSON text, format b2meta/2: every field of every stage, doubles as "
        "exact decimals, multiprecision values at their own precision, success codes by name.  "
        "from_json reads it back equal in every field.")
    .def("from_json", +[](std::string const& text){ return records::ZeroDimMetaDataFromJson<NumT>(text); },
        (arg("text")),
        "The metadata a to_json text describes.  Raises ValueError if the text is not b2meta/2 "
        "metadata of this numeric type.")
    .staticmethod("from_json")
    // == is the struct's own: every fact about what was computed, and no wall-clock time, which
    // differs between two runs of one computation
    .def(boost::python::self == boost::python::self)
    .setattr("_equality_is_its_own", true)
    // pickling and copying go through to_json / from_json: bertini/config.py's enhancement of the
    // metadata classes uses them, since they hold every field (the writable ones do not)
    ;
}



/**
\brief The start of a solve, from Python: the points, each one's index in the set it came from,
that set's run id, and each point's random stream key.
\param points A list of vectors of multiprecision numbers.
\param indices A list of indices, one per point, or an empty list.
\param run_id The run id of the set, or the empty string for points given bare.
\param random_stream_keys A list of the keys of the points' paths' random streams, one per point, or an empty list.
\return The start set, with no parameter values.
*/
inline algorithm::StartSet<complex_mp> StartSetFromPython(boost::python::list const& points, boost::python::list const& indices,
                                                         std::string const& run_id, boost::python::list const& random_stream_keys)
{
    algorithm::StartSet<complex_mp> start;
    for (boost::python::ssize_t ii = 0; ii < boost::python::len(random_stream_keys); ++ii)
        start.random_stream_keys.push_back(boost::python::extract<std::uint64_t>(random_stream_keys[ii]));
    start.points = SampCont<complex_mp>{
        boost::python::stl_input_iterator<Vec<complex_mp>>(points),
        boost::python::stl_input_iterator<Vec<complex_mp>>() };
    start.indices = std::vector<std::size_t>{
        boost::python::stl_input_iterator<std::size_t>(indices),
        boost::python::stl_input_iterator<std::size_t>() };
    start.run_id = run_id;
    return start;
}


/**
The settings some paths of a solve run with, from Python.
\param entries A list of the bound `_SettingsForSomePaths`, which bertini's `solve` makes from its
`settings_per_path`.
\return The settings.
*/
inline algorithm::SettingsPerPath SettingsPerPathFromPython(boost::python::list const& entries)
{
    return algorithm::SettingsPerPath{
        boost::python::stl_input_iterator<algorithm::SettingsForSomePaths>(entries),
        boost::python::stl_input_iterator<algorithm::SettingsForSomePaths>() };
}


/**
The solve as Python calls it, for every solver: what happens around the C++ solve.

`solve_alone()` solves in this process and `solve_on_group(group)` on a group of processes; each
returns the solver's ZeroDimResult.  What comes back is the pair (result, whether Ctrl-C stopped
the solve).
*/
template<typename ResultT, typename SolveAlone, typename SolveOnGroup>
boost::python::tuple SolveFromPython(boost::python::object comm, SolveAlone solve_alone, SolveOnGroup solve_on_group)
{
    // The GIL must be HELD while touching Python objects (e.g. extracting the mpi4py
    // communicator), and RELEASED only around the actual C++ solve so the worker threads
    // run truly in parallel on stock CPython (no free-threaded build needed).  Python
    // observer callbacks re-acquire the GIL in the observer trampoline (generic_observer.hpp).
    // No communicator => a purely LOCAL solve (serial or shared-memory threaded), never Run():
    // Run() auto-promotes to MPI manager-worker whenever the process was launched under mpirun
    // (parallel::Size() > 1), which would make a plain solve() secretly drive MPI_COMM_WORLD.
    // That breaks the common "MPI at an outer level, independent local solves per rank"
    // pattern.  MPI is opt-in: you get it only by explicitly passing communicator=.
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
            result = std::make_shared<ResultT>(solve_alone());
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
        result = std::make_shared<ResultT>(solve_on_group(*group));
    }
    return boost::python::make_tuple(result, false);
}


template<typename AlgoT>
class ZDVisitor: public def_visitor<ZDVisitor<AlgoT> >
{
    friend class ::boost::python::def_visitor_access;

    public:
        template<class PyClass>
        void visit(PyClass& cl) const;
};


// Visitor body — template member function must be in header so each split TU can instantiate it.
template<typename AlgoT>
template<class PyClass>
void ZDVisitor<AlgoT>::visit(PyClass& cl) const
{
    cl
    .def(ConfiguredVisitor<AlgoT>())
    .def(ObservableVisitor<AlgoT>())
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
            self.RecordTo(bertini::records::RecordsDirectory::Shared(directory));
        },
        (boost::python::arg("self"), boost::python::arg("directory")),
        "Attach a structured records directory at the given path: this solve records every "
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
        "The attached records directory's path, or None when not recording.")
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
        +[](AlgoT& self, std::string const& refs_json){
            auto const parsed = boost::json::parse(refs_json).as_array();
            std::vector<boost::json::object> refs;
            refs.reserve(parsed.size());
            for (auto const& r : parsed)
                refs.push_back(r.as_object());
            self.SetRecordedStartProvenance(std::move(refs));
        },
        (boost::python::arg("self"), boost::python::arg("refs_json")),
        "Declare where this solve's start points came from, for the records: a JSON array "
        "with one reference object per path ({'kind':'point_ref','run':...,'index':...} for "
        "a chain from a prior run, {'kind':'given_ref','given':...,'index':...} for external "
        "data).  They are written in the paths' records; the ask names the start points from "
        "the start set itself, recorded or not.  Call before solve(): the declaration is for the "
        "next solve alone, which refuses a number of references other than its number of paths.")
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
    .def("target_system",
        +[](AlgoT& self) -> decltype(self.TargetSystem()) { return self.TargetSystem(); },
        return_internal_reference<>(),
        "get the prepared target system: the homogenized, auto-patched clone of the system you supplied.  its patch is the one internal-coordinate solutions lie on; use its dehomogenize_point/homogenize_point/variable_ordering to move between representations.")
    .def("default_point_match_tolerance", &AlgoT::DefaultPointMatchTolerance,
        "the default relative tolerance a result's solution_at_point uses when it is given none: the solver's "
        "final_tolerance (the accuracy each endpoint is computed to).  Since it matches against the "
        "solutions -- which are at least the same-point clustering tolerance apart -- this tight default "
        "still resolves a fed-back solution to itself while making an ambiguous match structurally impossible.")
    .def("same_point_tolerance", &AlgoT::SamePointTolerance,
        "the same-point (clustering) tolerance, final_tolerance * same_point_tolerance_multiplier: the looser "
        "tolerance the solver uses to decide two endpoints are the SAME solution and cluster them into one "
        "multiplicity.")
    .def("to_classic_config",
        +[](AlgoT const& self) -> std::string { return classic::SolverToClassicConfig(self); },
        (boost::python::arg("self")),
        "This solver's settings as the body of a Bertini 1 CONFIG section, one `name: value;` to a line: "
        "every setting it holds that has a classic name (its own, its tracker's and every endgame's, the "
        "endgame setting among them as endgamenum), and the choices its kind of tracker makes (tracktype, "
        "mptype).  A rational setting with no finite decimal is written to 40 significant digits, with a "
        "comment giving the exact value.  Settings with no classic name are not written.  "
        "bertini.classic.input_file(system, solver) puts these and a system into a whole file, to run the same "
        "problem with the same settings in Bertini 1 or in the bertini2 command (the random start system aside).")
    ;
}


// What a zero-dimensional solve computed, bound for the Python layer to wrap.  The classes are an
// implementation detail, so their names begin with an underscore: bertini.records.ZeroDimResult is
// what a person holds, and it reads these.  The part that does not depend on the number type
// is bound once, on AnyZeroDimResult; the typed accessors on each ZeroDimResult<ComplexT>.
void ExportZeroDimResultBases();

template<typename ComplexT>
void ExposeZeroDimResult(std::string const& class_name)
{
    using ResultT = algorithm::ZeroDimResult<ComplexT>;
    class_<ResultT, std::shared_ptr<ResultT>, bases<algorithm::AnyZeroDimResult>>(class_name.c_str(), no_init)
    .def("endpoints",
        +[](ResultT const& self, bool user_coordinates) -> decltype(self.SolutionsInternalCoords()) {
            return user_coordinates ? self.SolutionsUserCoords() : self.SolutionsInternalCoords();
        },
        (boost::python::arg("self"), boost::python::arg("user_coordinates") = true),
        return_internal_reference<>(),
        "Every path's endpoint, in path order: in the user's coordinates by default, or in the solver's "
        "homogenized internal coordinates with user_coordinates=False.  A path that reached no endpoint has an "
        "empty one.  The container is computed at most once.")
    .def("how_path_ended",
        +[](ResultT const& self, std::size_t path_index) { return self.Paths()[path_index].HowItEnded(); },
        (boost::python::arg("self"), boost::python::arg("path_index")),
        "How this path ended, as the report counts it: a _PathEnding.")
    .def("how_paths_ended",
        +[](ResultT const& self) -> boost::python::list {
            boost::python::list out;
            for (auto const& path : self.Paths())
                out.append(path.HowItEnded());
            return out;
        },
        (boost::python::arg("self")),
        "How each path ended, as the report counts it, in path order: a list of _PathEnding.")
    .def("target_system",
        +[](ResultT const& self) -> System const& { return self.TargetSystem(); },
        return_internal_reference<>(),
        "get the prepared target system the paths ended on: the homogenized, auto-patched clone of the system you supplied.  its patch is the one internal-coordinate solutions lie on; use its dehomogenize_point/homogenize_point/variable_ordering to move between representations.")
    .def("_parameters",
        +[](ResultT const& self) { return ParameterValuesAsDict(self.Parameters()); },
        (boost::python::arg("self")),
        "The values of the parameters these solutions go with, as a dict.  Use parameters.")
    .def("_corresponding_system",
        +[](ResultT const& self) -> System const& { return self.CorrespondingSystem(); },
        return_internal_reference<>(),
        "The system that corresponds to the endpoints: they are in its coordinates, and it takes a point between "
        "the user's coordinates and the internal ones.  The target, for a result with one; otherwise the family "
        "with no values.")
    .def("_has_one_target", &ResultT::HasOneTarget, (boost::python::arg("self")),
        "Whether every path had the same target values.  Use has_one_target.")
    .def("_has_one_start", &ResultT::HasOneStart, (boost::python::arg("self")),
        "Whether every path had the same start values.  Use has_one_start.")
    .def("_path_parameters",
        +[](ResultT const& self, std::size_t path_index)
        {
            if (path_index >= self.Paths().size())
                throw std::out_of_range("there is no path " + std::to_string(path_index));
            return ParameterValuesAsDict(self.Paths()[path_index].Parameters());
        },
        (boost::python::arg("self"), boost::python::arg("path_index")),
        "The values of the parameters at the end of one path, as a dict.  What path.parameters is built on.")
    .def("_path_start_parameters",
        +[](ResultT const& self, std::size_t path_index)
        {
            if (path_index >= self.Paths().size())
                throw std::out_of_range("there is no path " + std::to_string(path_index));
            return ParameterValuesAsDict(self.Paths()[path_index].StartParameters());
        },
        (boost::python::arg("self"), boost::python::arg("path_index")),
        "The values of the parameters at the start of one path, as a dict.  What path.start_parameters is built on.")
    .def("_knows_its_start", &ResultT::KnowsItsStart, (boost::python::arg("self")),
        "Whether the result can say what its homotopy started from: false only for a homotopy built as a system.")
    .def("_start_parameters",
        +[](ResultT const& self) { return ParameterValuesAsDict(self.StartParameters()); },
        (boost::python::arg("self")),
        "The values of the parameters at the start, as a dict.  Use start_parameters.")
    .def("_moved_parameters",
        +[](ResultT const& self) {
            auto const& moved = self.MovedParameters();
            boost::python::list symbols;
            for (auto const& symbol : moved.symbols)
                symbols.append(symbol);
            boost::python::list rows_of_slices;
            for (auto const& entry : moved.rows_of_slices)
            {
                boost::python::list rows;
                for (auto const row : entry.second)
                    rows.append(row);
                rows_of_slices.append(boost::python::make_tuple(entry.first, rows));
            }
            std::ostringstream in_words;
            in_words << moved;
            return boost::python::make_tuple(symbols, rows_of_slices, in_words.str());
        },
        (boost::python::arg("self")),
        "What moved: the symbols, the rows of each slice, and both in words.  Use moved_parameters.")
    .def("_start_system_digest",
        +[](ResultT const& self) { return self.StartSystemDigest(); },
        (boost::python::arg("self")),
        "The content digest of the homotopy's start system, as hex.  Use start_system_digest.")
    .def("_path_start",
        +[](ResultT const& self, std::size_t path_index) {
            auto const start = self.Paths()[path_index].Start();
            return boost::python::make_tuple(start.index, start.run_id);
        },
        (boost::python::arg("self"), boost::python::arg("path_index")),
        "Where a path started: its start point's index in its set, and that set's run id (empty for points given "
        "bare).  Use path.start.")
    .def("_path_random_stream_key",
        +[](ResultT const& self, std::size_t path_index) -> std::uint64_t {
            return self.Paths()[path_index].RandomStreamKey();
        },
        (boost::python::arg("self"), boost::python::arg("path_index")),
        "The key of the random streams a path drew from: its index, unless the solve was given keys with its start "
        "points.  Use path.random_stream_key.")
    .def("_knows_its_gamma", &ResultT::KnowsItsGamma, (boost::python::arg("self")),
        "Whether the result can say which gamma its homotopy had: false only for a homotopy the caller built as a system.")
    .def("_gamma_used",
        +[](ResultT const& self) { return self.GammaUsed(); },
        (boost::python::arg("self")),
        "The gamma of the homotopy, as a Gamma.  Use gamma.")
    .def("adaptive_precision_bounds",
        +[](ResultT const& self) -> boost::python::object {
            auto const& used = self.AdaptivePrecisionBoundsUsed();
            if (!used)
                return boost::python::object();   // None: a solve at fixed precision has no such bounds
            auto as_python = [](tracking::AdaptivePrecisionBound const& bound) -> boost::python::object {
                if (bound.IsAuto())
                    return boost::python::str("auto");
                return boost::python::object(bound.StatedValue());
            };
            boost::python::dict bounds;
            bounds["coefficient_bound"]         = as_python(used->coefficient_bound);
            bounds["degree_bound"]              = as_python(used->degree_bound);
            bounds["linear_solve_error_bound"]  = as_python(used->linear_solve_error_bound);
            bounds["jacobian_eval_error_bound"] = as_python(used->jacobian_eval_error_bound);
            bounds["function_eval_error_bound"] = as_python(used->function_eval_error_bound);
            return bounds;
        },
        (boost::python::arg("self")),
        "The five bounds of the adaptive-precision criteria that the paths were tracked with, by the "
        "names AMPConfig gives them; None for a solve at fixed precision.")
    .def("path_metadata", &ResultT::PathMetadata, return_internal_reference<>(),
        "The metadata of every path of the solve, one entry per path in path order: where the "
        "path got to, how its endgame ended, and what is known about its endpoint.  Entry i is "
        "result.paths[i].metadata, and its endpoint is endpoints()[i].  Each entry is kept stage by "
        "stage: pre_endgame, midpath, endgame and solution.")
    .def("_solution_at_point",
        // point taken BY VALUE (a copy from numpy): no writable Eigen::Ref, so the ADR-0001
        // adjacent-scalar hazard does not apply
        +[](ResultT const& self, Vec<ComplexT> point, NumErrorT tolerance) -> std::size_t {
            return self.SolutionAtPoint(point, tolerance).Index();
        },
        (boost::python::arg("self"), boost::python::arg("point"), boost::python::arg("tolerance")),
        "What ZeroDimResult.solution_at_point is built on; use that.  The index, among the distinct finite "
        "solutions, of the one the point is within the relative tolerance.")
    .def("default_point_match_tolerance", &ResultT::DefaultPointMatchTolerance,
        "The tolerance solution_at_point uses when it is given none: the solver's final_tolerance when the solve "
        "began.")
    .def("same_point_tolerance", &ResultT::SamePointTolerance,
        "The tolerance within which two endpoints were taken to be the same solution: final_tolerance * the "
        "same_point_tolerance_multiplier of post_processing_thresholds().")
    .def("post_processing_thresholds",
        +[](ResultT const& self) { return self.PostProcessingThresholds(); },
        (boost::python::arg("self")),
        "A copy of the thresholds the solutions were found with, a PostProcessingConfig: the solver's when "
        "the solve began, or those this result was postprocessed again under.  Use post_processing.")
    .def("endgame_boundary_points", &ResultT::EndgameBoundaryPoints, return_internal_reference<>(),
        "Every path's point at the endgame boundary, where tracking hands the path to the endgame, in the "
        "solver's internal coordinates and in path order; empty for a path that did not get there.  How the "
        "track there ended is in the path's metadata, under pre_endgame.")
    .def("_endgame_boundary_point",
        +[](ResultT const& self, std::size_t path_index, bool user_coords) -> Vec<ComplexT>
        {
            auto const& point = self.EndgameBoundaryPoints().at(path_index);
            if (!user_coords || point.size() == 0)
                return point;
            // dehomogenized as an endpoint is
            return self.CorrespondingSystem().DehomogenizePoint(point);
        },
        (boost::python::arg("self"), boost::python::arg("path_index"), boost::python::arg("user_coords") = true),
        "One path's point at the endgame boundary, in the user's coordinates or the solver's internal ones; "
        "empty if it did not get there.  What path.tracks.pre_endgame.endpoint is built on.")
    .def("ended_at_solution",
        +[](ResultT const& self, std::size_t path_index) -> boost::python::object {
            auto const path = self.Paths()[path_index];
            if (!path.EndedAtASolution())
                return boost::python::object();
            return boost::python::object(path.Solution().Index());
        },
        (boost::python::arg("self"), boost::python::arg("path_index")),
        "The index in result.solutions of the solution this path ended at; None if the path did not end at "
        "a finite solution.  A path of a multiple solution that is not its representative ended at the "
        "representative's solution.")
    .def("paths_ending_at_solution",
        +[](ResultT const& self, std::size_t solution_index) -> boost::python::list {
            boost::python::list out;
            for (auto const& path : self.Solutions()[solution_index].Paths())
                out.append(path.Index());
            return out;
        },
        (boost::python::arg("self"), boost::python::arg("solution_index")),
        "The indices of the paths that ended at the solution with this index in result.solutions: the "
        "representative of its multiplicity cluster first, then the others in path order.")
    .def("_representative_paths",
        +[](ResultT const& self) -> boost::python::list {
            boost::python::list out;
            for (auto const& solution : self.Solutions())
                out.append(solution.RepresentativePath().Index());
            return out;
        },
        (boost::python::arg("self")),
        "The index of the path that stands for each entry of result.solutions, in that order: the "
        "representative of its multiplicity cluster.")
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
            auto path = self.Paths()[path_index];
            if (!attempt.is_none())
                path = path.Attempt(boost::python::extract<std::size_t>(attempt));
            return bertini::python::PythonObjectOfObserver(path.Get(name));
        },
        (boost::python::arg("self"), boost::python::arg("path_index"), boost::python::arg("name"), boost::python::arg("attempt") = boost::python::object()),
        "The observer with this name that watched this path; what paths[i].observers is built on.")
    .def("_num_path_attempts",
        +[](ResultT const& self, std::size_t path_index) -> std::size_t { return self.Paths()[path_index].NumAttempts(); },
        (boost::python::arg("self"), boost::python::arg("path_index")),
        "How many attempts at this path have observers stored.")
    .def("_num_paths",
        +[](ResultT const& self) -> std::size_t { return self.NumPaths(); },
        "How many paths the solve had.")
    .def("_path_solution",
        +[](ResultT const& self, std::size_t path_index, bool user_coords) -> Vec<ComplexT>
        {
            auto const path = self.Paths()[path_index];
            if (!user_coords)
                return path.EndpointInternalCoordinates();
            if (!path.HasEndpoint())
                return Vec<ComplexT>();   // a path with no endpoint in the user's coordinates gives an empty one
            return path.Endpoint();
        },
        (boost::python::arg("self"), boost::python::arg("path_index"), boost::python::arg("user_coords") = true),
        "One path's endpoint; empty if it reached none.")
    ;

    // A free function, defined once for each number type, so the one name takes a result of either.
    // The postprocessor changes the result it is given, and a result a person holds must not change
    // under them, so it is given a copy.
    boost::python::def("_postprocess_endgame",
        +[](ResultT const& result_zd, algorithm::PostProcessingConfig const& thresholds) -> std::shared_ptr<ResultT> {
            auto postprocessed = std::make_shared<ResultT>(result_zd);
            algorithm::PostProcessEndgame(*postprocessed, thresholds);
            return postprocessed;
        },
        (boost::python::arg("result_zd"), boost::python::arg("thresholds")),
        "What bertini.postprocess_endgame is built on; use that.  A copy of result_zd whose endpoints have "
        "been postprocessed again under thresholds, a PostProcessingConfig: each judged finite or not and real "
        "or not, the finite ones grouped into solutions, and each solution's multiplicity and whether it is "
        "singular decided anew.  result_zd is left as it was.");
}


// Map a Start enum choice to a clone factory -- the one place a concrete start-system type is named
// on the binding side.
inline start_system::StartSystemFactory<System> StartFactoryFor(blackbox::type::Start which)
{
    switch (which)
    {
        case blackbox::type::Start::MHom:
            return start_system::MakeStartFactory<start_system::MHomogeneous>();
        case blackbox::type::Start::TotalDegreeBinomial:
            return start_system::MakeStartFactory<start_system::TotalDegreeBinomial>();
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
        "1-homogeneous systems), total_degree_linear_product, or mhomogeneous.  A homotopy "
        "you built, or a family's parameter homotopy, is solved by bertini.HomotopySolver.")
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
template<typename TrackerT>
void ExportZeroDimSpecific(std::string const& class_name){
    using ZeroDimT = algorithm::ZeroDimSolver<TrackerT, System>;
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
    .def("_solve",
        +[](ZeroDimT& self, boost::python::object comm, boost::python::list const& settings_per_path) -> boost::python::tuple {
            using ResultT = algorithm::ZeroDimResult<typename ZeroDimT::BaseComplexT>;
            auto const per_path = SettingsPerPathFromPython(settings_per_path);
            return SolveFromPython<ResultT>(comm,
                [&self, &per_path]{ return self.Solve(per_path); },
                [&self, &per_path](bertini::parallel::ProcessGroup& group){ return self.RunParallel(group, per_path); });
        },
        (boost::python::arg("self"), boost::python::arg("communicator"), boost::python::arg("settings_per_path")),
        "What solve is built on, which returns a ZeroDimResult; use that.  Returns the pair (result, "
        "was_interrupted).")
    .def("_num_start_points",
        +[](ZeroDimT const& self) { return self.StartSystem().NumStartPoints(); },
        "The number of start points of the start system this solver built: the number of paths of its solves.")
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
// post-processing), instantiated with start_system::UserStartSystem (start points come from the supplied
// list) and a user-supplied homotopy (taken as-is, not formed).  Nothing about the
// solve loop is re-implemented here -- this only registers the class + a constructor.

// Build a start_system::UserStartSystem from a target system + a Python list of start-point vectors
// (each element an complex_mp vector via eigenpy).  The UserStartSystem keeps a copy of `target`, which shares
// its function-tree nodes, so the Python target is kept alive with it (#510).
inline std::shared_ptr<start_system::UserStartSystem>
MakeUserStartSystem(System const& target, boost::python::list const& start_points)
{
    SampCont<complex_mp> solns{
        boost::python::stl_input_iterator<Vec<complex_mp>>(start_points),
        boost::python::stl_input_iterator<Vec<complex_mp>>() };
    return std::make_shared<start_system::UserStartSystem>(target, solns);
}

// __init__ for a UserStartSystem: build it, and keep the Python target alive as long as it (#510).
// By hand, because with_custodian_and_ward does not work with make_constructor, whose arguments are offset.
inline void InitUserStartSystem(boost::python::object self, boost::python::object target,
                                boost::python::list start_points)
{
    boost::python::make_constructor(&MakeUserStartSystem)(self, target, start_points);
    if (!boost::python::objects::make_nurse_and_patient(self.ptr(), target.ptr()))
        boost::python::throw_error_already_set();
}

// Register the UserStartSystem once (it is not tracker-specific).
inline void ExportUserStartSystem(){
    class_<start_system::UserStartSystem, std::shared_ptr<start_system::UserStartSystem>, boost::noncopyable>(
        "UserStartSystem",
        "A start system that is simply a list of start points you already have (e.g. solutions "
        "from an earlier solve), to be tracked through a homotopy you constructed.  Built for you "
        "by nag_algorithm.user_homotopy(...).",
        no_init)
        .def("__init__", &InitUserStartSystem, (arg("self"), arg("target_system"), arg("start_points")),
            "UserStartSystem(target_system, start_points): start_points is a list of vectors.")
        .def("num_start_points", &start_system::UserStartSystem::NumStartPoints)
        ;
}

// Bind one HomotopySolver variant.  It is made from (homotopy, target), of which it keeps its own
// copies, and each solve is given its start points.
template<typename TrackerT>
void ExportZeroDimUserHomotopy(std::string const& class_name){
    using ZeroDimT = algorithm::HomotopySolver<TrackerT, System>;
    // with_custodian_and_ward: the solver's copies share function-tree nodes with the Python
    // systems they were made from (see ExportZeroDimSpecific), so both systems are kept alive
    // as long as the solver (self, arg 1).
    class_<ZeroDimT, std::shared_ptr<ZeroDimT>, bases<algorithm::AnyZeroDim> >(class_name.c_str(),
        init<System const&, System const&>(
            (boost::python::arg("homotopy"), boost::python::arg("target")))
            [with_custodian_and_ward<1, 2, with_custodian_and_ward<1, 3> >()])
    .def(init<System const&, System const&, System const&, Gamma const&>(
            (boost::python::arg("homotopy"), boost::python::arg("target"), boost::python::arg("start"), boost::python::arg("gamma")))
            [with_custodian_and_ward<1, 2, with_custodian_and_ward<1, 3> >()])
    .def(init<ParameterHomotopy const&>((boost::python::arg("homotopy")))[with_custodian_and_ward<1, 2>()])
    .def(ZDVisitor<ZeroDimT>())
    .def("_solve_the_recorded_run",
        +[](ZeroDimT& self, records::RecordsDirectory const& directory, std::string const& run_id,
            boost::python::list const& settings_per_path) -> boost::python::tuple {
            using ResultT = algorithm::ZeroDimResult<typename ZeroDimT::BaseComplexT>;
            auto const run_file = directory.RunFile(run_id);
            auto const table = records::ReadPathTable(run_file);
            std::optional<records::RecordedParameterHomotopy> recorded;
            if (self.IsForAParameterHomotopy())
                recorded.emplace(records::ReadRecordedParameterHomotopy(directory, run_file));
            auto const start_points = records::LoadStartPoints(directory, table.start_points, self.TargetSystem());
            auto const per_path = SettingsPerPathFromPython(settings_per_path);
            // on threads only, as retrack runs
            return SolveFromPython<ResultT>(boost::python::object(),
                [&]{ return algorithm::SolveAsRecorded(self, recorded ? &*recorded : nullptr, table, *start_points, per_path); },
                [](bertini::parallel::ProcessGroup&) -> ResultT { throw InvalidOperation("a solve as recorded runs on threads"); });
        },
        (boost::python::arg("self"), boost::python::arg("directory"), boost::python::arg("run_id"),
         boost::python::arg("settings_per_path")),
        "A recorded run tracked again as its run's file says each path runs with: its start point, its values and its "
        "random stream key (SolveAsRecorded), with the settings some paths were recorded with.  The solver is one of "
        "the run's parameter homotopy, or of its homotopy and target, with the run's settings; call it under the "
        "recorded seed.  Returns the pair (result, was_interrupted).")
    .def("_solve_from",
        +[](ZeroDimT& self, boost::python::list const& points, boost::python::list const& indices,
            std::string const& run_id, boost::python::list const& random_stream_keys, boost::python::object comm,
            boost::python::list const& settings_per_path) -> boost::python::tuple {
            using ResultT = algorithm::ZeroDimResult<typename ZeroDimT::BaseComplexT>;
            auto const start = StartSetFromPython(points, indices, run_id, random_stream_keys);
            auto const per_path = SettingsPerPathFromPython(settings_per_path);
            return SolveFromPython<ResultT>(comm,
                [&self, &start, &per_path]{ return self.Solve(start, per_path); },
                [&self, &start, &per_path](bertini::parallel::ProcessGroup& group){ return self.RunParallel(group, start, per_path); });
        },
        (boost::python::arg("self"), boost::python::arg("points"), boost::python::arg("indices"),
         boost::python::arg("run_id"), boost::python::arg("random_stream_keys"), boost::python::arg("communicator"),
         boost::python::arg("settings_per_path")),
        "What solve is built on for a homotopy given as a system: the points, each one's index in the set it "
        "came from (or an empty list), that set's run id (or the empty string), each point's random stream key "
        "(or an empty list), and the settings some paths run with.  Returns the pair (result, was_interrupted).")
    .def("_solve_parameter_homotopy",
        +[](ZeroDimT& self, boost::python::list const& points, boost::python::list const& indices, std::string const& run_id,
            boost::python::list const& random_stream_keys,
            boost::python::list const& start_parameters, boost::python::list const& start_values,
            boost::python::list const& start_slices_of_the_system, boost::python::list const& start_slices,
            boost::python::list const& target_parameters, boost::python::list const& target_values,
            boost::python::list const& target_slices_of_the_system, boost::python::list const& target_slices,
            boost::python::object comm, boost::python::list const& settings_per_path) -> boost::python::tuple {
            using ResultT = algorithm::ZeroDimResult<typename ZeroDimT::BaseComplexT>;
            auto start = StartSetFromPython(points, indices, run_id, random_stream_keys);
            start.parameters = ParameterValuesFromLists(start_parameters, start_values, start_slices_of_the_system, start_slices);
            auto const target = ParameterValuesFromLists(target_parameters, target_values, target_slices_of_the_system, target_slices);
            auto const per_path = SettingsPerPathFromPython(settings_per_path);
            return SolveFromPython<ResultT>(comm,
                [&self, &start, &target, &per_path]{ return self.Solve(start, target, per_path); },
                [&self, &start, &target, &per_path](bertini::parallel::ProcessGroup& group){ return self.RunParallel(group, start, target, per_path); });
        },
        (boost::python::arg("self"), boost::python::arg("points"), boost::python::arg("indices"), boost::python::arg("run_id"),
         boost::python::arg("random_stream_keys"),
         boost::python::arg("start_parameters"), boost::python::arg("start_values"),
         boost::python::arg("start_slices_of_the_system"), boost::python::arg("start_slices"),
         boost::python::arg("target_parameters"), boost::python::arg("target_values"),
         boost::python::arg("target_slices_of_the_system"), boost::python::arg("target_slices"),
         boost::python::arg("communicator"), boost::python::arg("settings_per_path")),
        "What solve is built on for a family's parameter homotopy: the points, each one's index and its set's run "
        "id, each point's random stream key (or an empty list), the start and the target, each as four lists, and "
        "the settings some paths run with.  Returns the pair (result, was_interrupted).")
    .def("_solve_parameter_homotopy_with_values_per_path",
        +[](ZeroDimT& self, boost::python::list const& points, boost::python::list const& indices, std::string const& run_id,
            boost::python::list const& random_stream_keys,
            boost::python::list const& start_of_each_path, boost::python::list const& target_of_each_path,
            boost::python::list const& settings_per_path) -> boost::python::tuple {
            using ResultT = algorithm::ZeroDimResult<typename ZeroDimT::BaseComplexT>;
            auto const start = StartSetFromPython(points, indices, run_id, random_stream_keys);
            // each entry is the four lists that say one set of values
            auto const values_per_path = [](boost::python::list const& of_each_path)
            {
                ParameterValuesPerPath values;
                for (boost::python::ssize_t path = 0; path < boost::python::len(of_each_path); ++path)
                {
                    boost::python::object const four = of_each_path[path];
                    values.push_back(ParameterValuesFromLists(boost::python::extract<boost::python::list>(four[0]),
                                                              boost::python::extract<boost::python::list>(four[1]),
                                                              boost::python::extract<boost::python::list>(four[2]),
                                                              boost::python::extract<boost::python::list>(four[3])));
                }
                return values;
            };
            auto const start_values = values_per_path(start_of_each_path);
            auto const target_values = values_per_path(target_of_each_path);
            auto const per_path = SettingsPerPathFromPython(settings_per_path);
            // on threads only: there is no solve of this kind on a group of processes
            return SolveFromPython<ResultT>(boost::python::object(),
                [&]{ return self.Solve(start, start_values, target_values, per_path); },
                [](bertini::parallel::ProcessGroup&) -> ResultT { throw InvalidOperation("a solve with values for each path does not run on a group of processes"); });
        },
        (boost::python::arg("self"), boost::python::arg("points"), boost::python::arg("indices"), boost::python::arg("run_id"),
         boost::python::arg("random_stream_keys"),
         boost::python::arg("start_of_each_path"), boost::python::arg("target_of_each_path"),
         boost::python::arg("settings_per_path")),
        "What solve is built on when each path has its own start and target: the points, each one's index and "
        "its set's run id, each point's random stream key (or an empty list), for each path its start and its "
        "target, each as a tuple of four lists, and the settings some paths run with.  Returns the pair "
        "(result, was_interrupted).")
    .def("_is_for_a_parameter_homotopy",
        +[](ZeroDimT const& self) { return self.IsForAParameterHomotopy(); },
        (boost::python::arg("self")),
        "Whether this solver tracks a family's parameter homotopy, whose solves give values.")
    ;
}






}} // namespaces




#endif // the include guards
