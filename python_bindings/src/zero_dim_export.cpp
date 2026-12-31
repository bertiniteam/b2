//This file is part of Bertini 2.
//
//python/zero_dim_export.cpp is free software: you can redistribute it and/or modify
//it under the terms of the GNU General Public License as published by
//the Free Software Foundation, either version 3 of the License, or
//(at your option) any later version.
//
//python/zero_dim_export.cpp is distributed in the hope that it will be useful,
//but WITHOUT ANY WARRANTY; without even the implied warranty of
//MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
//GNU General Public License for more details.
//
//You should have received a copy of the GNU General Public License
//along with python/zero_dim_export.cpp.  If not, see <http://www.gnu.org/licenses/>.
//
// Copyright(C) Bertini2 Development Team
//
// See <http://www.gnu.org/licenses/> for a copy of the license,
// as well as COPYING.  Bertini2 is provided with permitted
// additional terms in the b2/licenses/ directory.

//  python/zero_dim_export.cpp:  Coordinator — sets up the nag_algorithms submodule and
//  calls per-tracker-family registration functions (defined in split files).  It also
//  registers AnyZeroDim + the nag observers (the one TU here that needs the heavy headers).

#include "zero_dim_export.hpp"

namespace bertini{
    namespace python{

        // Forward declarations — defined in zero_dim_{configs,double,mp,amp}_export.cpp.
        void ExportZDConfigs();
        void ExportZDDouble();
        void ExportZDMP();
        void ExportZDAMP();

        // Registers AnyZeroDim (the lifecycle-event emitter base + RTTI/bases anchor) and the
        // nag observers submodule: a single CustomObserver + event set serving every ZeroDim
        // variant.  Must run before the ZeroDim classes, which declare bases<AnyZeroDim>.
        void ExportNagObservers(){
            using namespace bertini::algorithm;
            using AZ = AnyZeroDim;

            // the abstract emitter base, in the nag_algorithms scope
            class_<AZ, boost::noncopyable>("AnyZeroDim", no_init);

            // observers submodule
            scope current_scope;
            std::string obs_name(extract<const char*>(current_scope.attr("__name__")));
            obs_name.append(".observers");
            object obs_module(borrowed(PyImport_AddModule(obs_name.c_str())));
            current_scope.attr("observers") = obs_module;
            scope obs_scope = obs_module;
            obs_scope.attr("__doc__") = "Observers for the zero-dim solve.  Subclass CustomObserver "
                "(or use it directly), then attach with the solver's add_observer.";

            // the subclassable observer base; shared_ptr holder so an attached observer is
            // co-owned (it can outlive the python reference without dangling)
            class_<ObserverWrapper<Observer<AZ>>, std::shared_ptr<ObserverWrapper<Observer<AZ>>>,
                   bases<AnyObserver>, boost::noncopyable>("CustomObserver", init< >())
                ;

            // .solver() returns the emitting solver; RTTI resolves it to the concrete ZeroDim
            // (registered with bases<AnyZeroDim>), so python sees the full solver API.
            auto solver_getter = +[](const AlgorithmEvent<AZ>& e) -> const AZ& { return e.Get(); };
            class_<AlgorithmEvent<AZ>, bases<AnyEvent>, boost::noncopyable>("AlgorithmEvent", no_init)
                .def("solver", solver_getter, return_value_policy<reference_existing_object>());

            class_<AlgorithmStarted<AZ>,  bases<AlgorithmEvent<AZ>>, boost::noncopyable>("AlgorithmStarted",  no_init);
            // ._result() is a copy of what the algorithm computed, as the concrete result class, or None
            // when the algorithm is ending on an error.  The algorithm's own result lives only while the
            // event is handled, and an observer may keep what it is given, so it is given a copy.  The
            // Python layer wraps it (AlgorithmComplete.result, in bertini.nag_algorithm).
            auto copy_of_result = +[](const AlgorithmComplete<AZ>& e) -> boost::python::object {
                AnyResult const* const result = e.Result();
                if (!result)
                    return boost::python::object();
                if (auto const* in_double = dynamic_cast<ZeroDimResult<complex_dbl> const*>(result))
                    return boost::python::object(std::make_shared<ZeroDimResult<complex_dbl>>(*in_double));
                if (auto const* in_multiple = dynamic_cast<ZeroDimResult<complex_mp> const*>(result))
                    return boost::python::object(std::make_shared<ZeroDimResult<complex_mp>>(*in_multiple));
                throw std::logic_error("AlgorithmComplete carries a result of a kind the Python bindings do not know");
            };
            class_<AlgorithmComplete<AZ>, bases<AlgorithmEvent<AZ>>, boost::noncopyable>("AlgorithmComplete", no_init)
                .def("_result", copy_of_result,
                     "What AlgorithmComplete.result is built on; use that.  A copy of what the algorithm "
                     "computed, or None when the algorithm is ending on an error.");

            // .tracker() returns the tracker that actually executed this path; RTTI resolves the
            // Observable base pointer to the concrete tracker (registered with bases<Observable>),
            // so python gets the full tracker API (.add_observer, .observers, ...).  In a serial
            // solve this is the solver's member tracker; in a threaded solve it is the thread-local
            // clone -- so a meta-observer attaches its per-path sub-observer here (the solver hands
            // out no tracker).
            auto started_tracker = +[](const PathStarted<AZ>& e) -> bertini::Observable* {
                return const_cast<bertini::Observable*>(e.Tracker()); };
            auto complete_tracker = +[](const PathComplete<AZ>& e) -> bertini::Observable* {
                return const_cast<bertini::Observable*>(e.Tracker()); };

            class_<PathsRecalled<AZ>, bases<AlgorithmEvent<AZ>>, boost::noncopyable>("PathsRecalled", no_init)
                .def("num_recalled", &PathsRecalled<AZ>::NumRecalled,
                     "how many paths the solve took from the records instead of tracking them.  Emitted "
                     "once, before the first path begins, and only when at least one path was recalled");

            class_<PathStarted<AZ>, bases<AlgorithmEvent<AZ>>, boost::noncopyable>("PathStarted", no_init)
                .def("path_index", &PathStarted<AZ>::PathIndex, "index of the solution path that is starting")
                .def("tracker", started_tracker, return_value_policy<reference_existing_object>(),
                     "the tracker that runs this path -- attach a per-path observer here (a thread-local "
                     "clone when threaded, the member tracker when serial)");
            class_<PathComplete<AZ>, bases<AlgorithmEvent<AZ>>, boost::noncopyable>("PathComplete", no_init)
                .def("path_index", &PathComplete<AZ>::PathIndex, "index of the solution path that finished")
                .def("tracker", complete_tracker, return_value_policy<reference_existing_object>(),
                     "the tracker that ran this path -- detach the per-path observer from it here")
                .def("outcome", &PathComplete<AZ>::Outcome,
                     "how this path ended, as a SuccessCode.  Tally these as they arrive rather than "
                     "reading metadata a worker thread is still writing.  Success is not the same as "
                     "a finite solution: whether an endpoint is finite, at infinity or singular is "
                     "settled after every path is done.");
        }

        // Registers the bases of the bound results: what any algorithm produces, and what any
        // zero-dimensional solve computed whatever its number type.  Must run before the typed
        // results (ExposeZeroDimResult), which declare bases<AnyZeroDimResult>.
        void ExportZeroDimResultBases(){
            using namespace bertini::algorithm;

            class_<AnyResult, boost::noncopyable>("_AnyResult", no_init);

            // What ZeroDimResult's attributes read; bertini.records.ZeroDimResult documents each.
            class_<AnyZeroDimResult, bases<AnyResult>, boost::noncopyable>("_AnyZeroDimResult", no_init)
                .def("num_paths", &AnyZeroDimResult::NumPaths,
                    "How many paths the solve had: one for each start point.")
                .def("num_paths_recalled", &AnyZeroDimResult::NumPathsRecalled,
                    "How many paths the solve recalled from the records instead of tracking them.")
                .def("was_stopped_early", &AnyZeroDimResult::WasStoppedEarly,
                    "Whether the solve was stopped before every path had finished.")
                .def("num_paths_never_started", &AnyZeroDimResult::NumPathsNeverStarted,
                    "How many paths the solve never began, because it was stopped first.")
                .def("_is_complete", &AnyZeroDimResult::IsComplete,
                    "Whether every path was run and none failed, and no crossing was left unresolved.  Use is_complete.")
                .def("was_recorded", &AnyZeroDimResult::WasRecorded,
                     "Whether the solve was recorded, so that its run is in a records directory.")
                .def("run_id", &AnyZeroDimResult::RunId, return_value_policy<copy_const_reference>(),
                    "The solve's run id in the records; empty when the solve did not record.")
                .def("report", &AnyZeroDimResult::Report,
                    "The SolveReport: how every path ended, by category, and whether any path was lost.")
                .def("midpath_check", &AnyZeroDimResult::MidpathReport, return_internal_reference<>(),
                    "The MidpathCheckReport of the path-crossing check at the endgame boundary.")
                ;

            // How a path ended, for the Python layer's views of the paths (result.paths.infinite, ...).
            enum_<PathEnding>("_PathEnding",
                    "How a path of a zero-dimensional solve ended, as SolveReport counts it.")
                .value("solution", PathEnding::Solution)
                .value("nonsolution", PathEnding::Nonsolution)
                .value("infinite", PathEnding::Infinite)
                .value("failed", PathEnding::Failed)
                .value("not_selected", PathEnding::NotSelected)
                ;
        }

        void ExportZeroDim(){
            scope current_scope;
            std::string new_submodule_name(extract<const char*>(current_scope.attr("__name__")));
            new_submodule_name.append(".nag_algorithms");
            object new_submodule(borrowed(PyImport_AddModule(new_submodule_name.c_str())));
            current_scope.attr("nag_algorithms") = new_submodule;

            scope new_submodule_scope = new_submodule;
            new_submodule_scope.attr("__doc__") = "Algorithms for computing things, like point solutions to square systems (zerodim algorithm).";

            ExportNagObservers();    // registers AnyZeroDim before the ZeroDim classes below
            ExportZeroDimResultBases();   // and the result bases before the typed results

            ExportZDConfigs();
            ExportZDDouble();
            ExportZDMP();
            ExportZDAMP();
        }

    }
}
