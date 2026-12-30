//This file is part of Bertini 2.
//
//python/endgame_observers.cpp is free software: you can redistribute it and/or modify
//it under the terms of the GNU General Public License as published by
//the Free Software Foundation, either version 3 of the License, or
//(at your option) any later version.
//
//python/endgame_observers.cpp is distributed in the hope that it will be useful,
//but WITHOUT ANY WARRANTY; without even the implied warranty of
//MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
//GNU General Public License for more details.
//
//You should have received a copy of the GNU General Public License
//along with python/endgame_observers.cpp.  If not, see <http://www.gnu.org/licenses/>.
//
// Copyright(C) Bertini2 Development Team
//
// See <http://www.gnu.org/licenses/> for a copy of the license,
// as well as COPYING.  Bertini2 is provided with permitted
// additional terms in the b2/licenses/ directory.

//  python/endgame_observers.cpp:  source file for exposing endgames to python.


#include "endgame_observers.hpp"
#include "generic_observer.hpp"

namespace bertini{
    namespace python{




// Every event an endgame emits has a class here.  One that has none reaches a Python observer as a
// bare AnyEvent, which it cannot tell from any other; event_audit_test.py checks that none does.
template <typename EndgameT>
void ExportEndgameEvents()
{
    using BCT = typename EndgameT::BaseComplexT;
    using BRT = typename EndgameT::BaseRealT;
    using EEv = endgame::EndgameEvent<EndgameT>;

    // endgame() gives the endgame that emitted the event, for its cycle_number(),
    // final_approximation(), approximate_error() and the rest.  Like the event, it is good only
    // for the length of the call to Observe.
    class_<EEv, bases<AnyEvent>, boost::noncopyable>("EndgameEvent", no_init)
        .def("endgame", +[](EEv const& e) -> EndgameT const& { return e.Get(); },
             return_value_policy<reference_existing_object>());

    class_<endgame::Initializing<EndgameT>,                       bases<EEv>, boost::noncopyable>("Initializing",                       no_init);
    class_<endgame::SamplesRecomputedAtHigherPrecision<EndgameT>, bases<EEv>, boost::noncopyable>("SamplesRecomputedAtHigherPrecision", no_init);
    class_<endgame::TimeAdvanced<EndgameT>,                       bases<EEv>, boost::noncopyable>("TimeAdvanced",                       no_init);
    class_<endgame::ClosedLoop<EndgameT>,                         bases<EEv>, boost::noncopyable>("ClosedLoop",                         no_init);
    class_<endgame::ApproximatedRoot<EndgameT>,                   bases<EEv>, boost::noncopyable>("ApproximatedRoot",                   no_init);
    class_<endgame::SampleRefined<EndgameT>,                      bases<EEv>, boost::noncopyable>("SampleRefined",                      no_init);
    class_<endgame::InEGOperatingZone<EndgameT>,                  bases<EEv>, boost::noncopyable>("InEGOperatingZone",                  no_init);

    using Sample = endgame::ComputedSamplePoint<EndgameT>;
    class_<Sample, bases<EEv>, boost::noncopyable>("ComputedSamplePoint", no_init)
        .def("new_sample", +[](Sample const& e) -> Vec<BCT> { return e.NewSample(); }, "the new point on the path, copied")
        .def("new_time",   +[](Sample const& e) -> BCT { return e.NewTime(); },        "the time of the new point");
    using Circle = endgame::CircleAdvanced<EndgameT>;
    class_<Circle, bases<EEv>, boost::noncopyable>("CircleAdvanced", no_init)
        .def("new_sample", +[](Circle const& e) -> Vec<BCT> { return e.NewSample(); }, "the point reached around the circle, copied")
        .def("new_time",   +[](Circle const& e) -> BCT { return e.NewTime(); },        "the time reached around the circle");

    using Arc = endgame::CircleArcStarted<EndgameT>;
    class_<Arc, bases<EEv>, boost::noncopyable>("CircleArcStarted", no_init)
        .def("ring",     +[](Arc const& e) -> unsigned { return e.Ring(); },   "the circle's number in this run of the endgame, from 0 (a circle re-tracked at a higher precision is a new one)")
        .def("arc",      +[](Arc const& e) -> unsigned { return e.Arc(); },    "the arc's number within the circle, from 0")
        .def("num_arcs", +[](Arc const& e) -> unsigned { return e.NumArcs(); }, "how many arcs the circle has: the number of sample points")
        .def("radius",   +[](Arc const& e) -> BRT { return e.Radius(); },      "the circle's radius")
        .def("center",   +[](Arc const& e) -> BCT { return e.Center(); },      "the circle's center, the target time");

    using Precision = endgame::PrecisionChanged<EndgameT>;
    class_<Precision, bases<EEv>, boost::noncopyable>("PrecisionChanged", no_init)
        .def("previous", +[](Precision const& e) -> unsigned { return e.Previous(); })
        .def("next",     +[](Precision const& e) -> unsigned { return e.Next(); });

    // The outcomes are not EndgameEvents in C++, so each family has its own way to the endgame.
    using Failure = endgame::EndgameFailure<EndgameT>;
    class_<Failure, bases<AnyEvent>, boost::noncopyable>("EndgameFailure", no_init)
        .def("endgame", +[](Failure const& e) -> EndgameT const& { return e.Get(); },
             return_value_policy<reference_existing_object>());
    class_<endgame::MinTrackTimeReached<EndgameT>,    bases<Failure>, boost::noncopyable>("MinTrackTimeReached",    no_init);
    class_<endgame::RefiningFailed<EndgameT>,         bases<Failure>, boost::noncopyable>("RefiningFailed",         no_init);
    class_<endgame::CycleNumTooHigh<EndgameT>,        bases<Failure>, boost::noncopyable>("CycleNumTooHigh",        no_init);
    class_<endgame::SecurityMaxNormReached<EndgameT>, bases<Failure>, boost::noncopyable>("SecurityMaxNormReached", no_init);

    using Success = endgame::EndgameSuccess<EndgameT>;
    class_<Success, bases<AnyEvent>, boost::noncopyable>("EndgameSuccess", no_init)
        .def("endgame", +[](Success const& e) -> EndgameT const& { return e.Get(); },
             return_value_policy<reference_existing_object>());
    class_<endgame::Converged<EndgameT>, bases<Success>, boost::noncopyable>("Converged", no_init);
}

template <typename EndgameT>
void ExportSpecificObservers(std::string scope_name)
{
    scope scope_C;
    std::string submodule_name_C(extract<const char*>(scope_C.attr("__name__")));
    submodule_name_C.append("." + scope_name);
    object submodule_C(borrowed(PyImport_AddModule(submodule_name_C.c_str())));
    scope_C.attr(scope_name.c_str()) = submodule_C;
    scope new_submodule_scope_C = submodule_C;

    class_<ObserverWrapper<Observer<EndgameT>>, std::shared_ptr<ObserverWrapper<Observer<EndgameT>>>, bases<AnyObserver>, boost::noncopyable>("CustomObserver", init< >())
    ;

    class_<GoryDetailLogger<EndgameT>, bases<Observer<EndgameT>> >("GoryDetailLogger", init< >())
    .def(EndgameObserverVisitor<GoryDetailLogger<EndgameT>>())
    ;

    class_<SampleSequenceCollector<EndgameT>, bases<Observer<EndgameT>> >("SampleSequenceCollector",
        "Collects an endgame's approach to the root as a time-indexed sequence.\n\n"
        "Attach one per path (endgame.add_observer), run, then read the buckets.  A single spectrum "
        "cannot separate a genuinely tiny singular value from a perturbation artifact; the trend across "
        "the approach can, because a truly-zero value tracks the distance to the root down while a "
        "genuinely nonzero one plateaus.\n\n"
        "Three buckets, deliberately kept apart: path_samples (the sequence), circle_samples (Cauchy loop "
        "points, at constant |t|, not part of the sequence), and approximations (estimates of the root).",
        init< >())
    .def(SampleSequenceVisitor<SampleSequenceCollector<EndgameT>>())
    .def(SendableObserverVisitor<SampleSequenceCollector<EndgameT>>())
    ;

    ExportEndgameEvents<EndgameT>();
}

void ExportEndgameObservers()
{

    scope current_scope;
    std::string new_submodule_name(extract<const char*>(current_scope.attr("__name__")));
    new_submodule_name.append(".endgame");
    object new_submodule(borrowed(PyImport_AddModule(new_submodule_name.c_str())));
    current_scope.attr("endgame") = new_submodule;

    scope new_submodule_scope = new_submodule;


    {
        scope scope_B;
        std::string submodule_name_B(extract<const char*>(scope_B.attr("__name__")));
        submodule_name_B.append(".observers");
        object submodule_B(borrowed(PyImport_AddModule(submodule_name_B.c_str())));
        scope_B.attr("observers") = submodule_B;
        scope new_submodule_scope_B = submodule_B;
        new_submodule_scope_B.attr("__doc__") = "Endgame observers.  Make one, and then attach it to an endgame to observe it.  See endgame functions `add_observer` and `remove_observer`";

        ExportSpecificObservers<endgame::EndgameSelector<AMPTracker>::Cauchy>("amp_cauchy");
        ExportSpecificObservers<endgame::EndgameSelector<AMPTracker>::PSEG>("amp_pseg");
        ExportSpecificObservers<endgame::EndgameSelector<AMPTracker>::NoEndgame>("amp_none");

        // An adaptive endgame also raises precision while refining one sample, and announces that
        // from the part of it that manages precision, which every flavor shares.  It is one C++
        // type, so it is one Python class, named in every adaptive module.
        {
            using WhileRefining = endgame::PrecisionChanged<endgame::AMPEndgame>;
            object const amp_cauchy = submodule_B.attr("amp_cauchy");
            object the_class;
            {
                scope in_amp_cauchy = amp_cauchy;
                the_class = class_<WhileRefining, bases<AnyEvent>, boost::noncopyable>("PrecisionChangedWhileRefining", no_init)
                    .def("previous", +[](WhileRefining const& e) -> unsigned { return e.Previous(); })
                    .def("next",     +[](WhileRefining const& e) -> unsigned { return e.Next(); });
            }
            submodule_B.attr("amp_pseg").attr("PrecisionChangedWhileRefining") = the_class;
            submodule_B.attr("amp_none").attr("PrecisionChangedWhileRefining") = the_class;
        }

        ExportSpecificObservers<endgame::EndgameSelector<DoublePrecisionTracker>::Cauchy>("double_cauchy");
        ExportSpecificObservers<endgame::EndgameSelector<DoublePrecisionTracker>::PSEG>("double_pseg");
        ExportSpecificObservers<endgame::EndgameSelector<DoublePrecisionTracker>::NoEndgame>("double_none");

        ExportSpecificObservers<endgame::EndgameSelector<MultiplePrecisionTracker>::Cauchy>("multiple_cauchy");
        ExportSpecificObservers<endgame::EndgameSelector<MultiplePrecisionTracker>::PSEG>("multiple_pseg");
        ExportSpecificObservers<endgame::EndgameSelector<MultiplePrecisionTracker>::NoEndgame>("multiple_none");


    }
}

}} // namespaces
