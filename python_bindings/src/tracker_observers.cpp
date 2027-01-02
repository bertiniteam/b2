//This file is part of Bertini 2.
//
//python/tracker_observers.cpp is free software: you can redistribute it and/or modify
//it under the terms of the GNU General Public License as published by
//the Free Software Foundation, either version 3 of the License, or
//(at your option) any later version.
//
//python/tracker_observers.cpp is distributed in the hope that it will be useful,
//but WITHOUT ANY WARRANTY; without even the implied warranty of
//MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
//GNU General Public License for more details.
//
//You should have received a copy of the GNU General Public License
//along with python/tracker_observers.cpp.  If not, see <http://www.gnu.org/licenses/>.
//
// Copyright(C) Bertini2 Development Team
//
// See <http://www.gnu.org/licenses/> for a copy of the license,
// as well as COPYING.  Bertini2 is provided with permitted
// additional terms in the b2/licenses/ directory.

//  python/tracker_observers.cpp:  source file for exposing trackers to python.


#include "tracker_observers.hpp"
#include "generic_observer.hpp"
#include "matrix_to_numpy.hpp"

namespace bertini{
    namespace python{




// The events that carry a point come in one C++ type for each number type.  Each is its own
// Python class, under a name of its own, derived from the class that names the event: so
// isinstance(event, SuccessfulPredict) holds whichever number type the step was taken in, and the
// event's own methods give the point in that type.
template<typename EmitterT, typename NumT>
void ExportTrackingEventsWithPoints(std::string const& number_type)
{
    using Predict = SuccessfulPredict<EmitterT, NumT>;
    using Correct = SuccessfulCorrect<EmitterT, NumT>;
    using Init    = Initializing<EmitterT, NumT>;

    class_<Predict, bases<AnySuccessfulPredict<EmitterT>>, boost::noncopyable>(("_SuccessfulPredict" + number_type).c_str(), no_init)
        .def("resulting_point", +[](Predict const& e) -> Vec<NumT> { return e.ResultingPoint(); },
             "the point the predictor gave, copied");
    class_<Correct, bases<AnySuccessfulCorrect<EmitterT>>, boost::noncopyable>(("_SuccessfulCorrect" + number_type).c_str(), no_init)
        .def("resulting_point", +[](Correct const& e) -> Vec<NumT> { return e.ResultingPoint(); },
             "the point the corrector gave, copied");
    class_<Init, bases<AnyInitializing<EmitterT>>, boost::noncopyable>(("_Initializing" + number_type).c_str(), no_init)
        .def("start_time",  +[](Init const& e) -> NumT { return e.StartTime(); }, "the time tracking starts from")
        .def("end_time",    +[](Init const& e) -> NumT { return e.EndTime(); },   "the time tracking is to reach")
        .def("start_time_on_path", +[](Init const& e) -> NumT { return e.StartTimeOnPath(); },
             "the start time as a time on the path, t (differs from start_time for a tracker in log-polar time)")
        .def("end_time_on_path", +[](Init const& e) -> NumT { return e.EndTimeOnPath(); },
             "the end time as a time on the path, t (differs from end_time for a tracker in log-polar time)")
        .def("start_point", +[](Init const& e) -> Vec<NumT> { return e.StartPoint(); }, "the point tracking starts from, copied");
}

template<typename TrackerT>
void ExportTrackingEvents()
{
    using EmitterT = typename TrackerTraits<TrackerT>::EventEmitterType;
    using TEv = TrackingEvent<EmitterT>;

    // tracker() downcasts from EmitterT to TrackerT.
    // Safe: TrackerT IS-A EmitterT (direct single inheritance) and the emitting
    // object is always the concrete TrackerT (*this in NotifyObservers calls).
    auto tracker_getter = +[](const TEv& e) -> const TrackerT& {
        return static_cast<const TrackerT&>(e.Get());
    };

    class_<TEv, bases<AnyEvent>, boost::noncopyable>("TrackingEvent", no_init)
        .def("tracker", tracker_getter, return_value_policy<reference_existing_object>());

    // Every event a tracker emits has a class here.  One that has none reaches a Python observer
    // as a bare AnyEvent, which it cannot tell from any other; event_audit_test.py checks that
    // none does.
    class_<TrackingStarted<EmitterT>,        bases<TEv>, boost::noncopyable>("TrackingStarted",        no_init);
    class_<TrackingEnded<EmitterT>,          bases<TEv>, boost::noncopyable>("TrackingEnded",          no_init);
    class_<NewStep<EmitterT>,                bases<TEv>, boost::noncopyable>("NewStep",                no_init);
    class_<SuccessfulStep<EmitterT>,         bases<TEv>, boost::noncopyable>("SuccessfulStep",         no_init);
    class_<FailedStep<EmitterT>,             bases<TEv>, boost::noncopyable>("FailedStep",             no_init);
    class_<SingularStartPoint<EmitterT>,     bases<TEv>, boost::noncopyable>("SingularStartPoint",     no_init);
    class_<InfinitePathTruncation<EmitterT>, bases<TEv>, boost::noncopyable>("InfinitePathTruncation", no_init);

    class_<StepsizeEvent<EmitterT>,          bases<TEv>, boost::noncopyable>("StepsizeEvent",          no_init);
    class_<StepsizeDecreased<EmitterT>,      bases<StepsizeEvent<EmitterT>>, boost::noncopyable>("StepsizeDecreased", no_init);
    class_<StepsizeIncreased<EmitterT>,      bases<StepsizeEvent<EmitterT>>, boost::noncopyable>("StepsizeIncreased", no_init);

    class_<PrecisionEvent<EmitterT>,         bases<TEv>, boost::noncopyable>("PrecisionEvent",         no_init);
    class_<PrecisionChanged<EmitterT>, bases<PrecisionEvent<EmitterT>>, boost::noncopyable>("PrecisionChanged", no_init)
        .def("previous", &PrecisionChanged<EmitterT>::Previous)
        .def("next",     &PrecisionChanged<EmitterT>::Next);
    class_<PrecisionIncreased<EmitterT>, bases<PrecisionChanged<EmitterT>>, boost::noncopyable>("PrecisionIncreased", no_init);
    class_<PrecisionDecreased<EmitterT>, bases<PrecisionChanged<EmitterT>>, boost::noncopyable>("PrecisionDecreased", no_init);

    class_<HigherPrecisionNecessary<EmitterT>, bases<PrecisionEvent<EmitterT>>, boost::noncopyable>("HigherPrecisionNecessary", no_init);
    class_<PredictorHigherPrecisionNecessary<EmitterT>, bases<HigherPrecisionNecessary<EmitterT>>, boost::noncopyable>("PredictorHigherPrecisionNecessary", no_init);
    class_<CorrectorHigherPrecisionNecessary<EmitterT>, bases<HigherPrecisionNecessary<EmitterT>>, boost::noncopyable>("CorrectorHigherPrecisionNecessary", no_init);

    class_<MatrixSolveFailure<EmitterT>, bases<PrecisionEvent<EmitterT>>, boost::noncopyable>("MatrixSolveFailure", no_init);
    class_<PredictorMatrixSolveFailure<EmitterT>,          bases<MatrixSolveFailure<EmitterT>>, boost::noncopyable>("PredictorMatrixSolveFailure",          no_init);
    class_<FirstStepPredictorMatrixSolveFailure<EmitterT>, bases<MatrixSolveFailure<EmitterT>>, boost::noncopyable>("FirstStepPredictorMatrixSolveFailure", no_init);
    class_<CorrectorMatrixSolveFailure<EmitterT>,          bases<MatrixSolveFailure<EmitterT>>, boost::noncopyable>("CorrectorMatrixSolveFailure",          no_init);
    class_<CorrectorFailedToConverge<EmitterT>,            bases<TEv>, boost::noncopyable>("CorrectorFailedToConverge", no_init);

    class_<AnySuccessfulPredict<EmitterT>, bases<TEv>, boost::noncopyable>("SuccessfulPredict", no_init);
    class_<AnySuccessfulCorrect<EmitterT>, bases<TEv>, boost::noncopyable>("SuccessfulCorrect", no_init);
    class_<AnyInitializing<EmitterT>,      bases<TEv>, boost::noncopyable>("Initializing",      no_init);
    if constexpr (TrackerTraits<TrackerT>::IsAdaptivePrec)
    {
        ExportTrackingEventsWithPoints<EmitterT, complex_dbl>("Double");
        ExportTrackingEventsWithPoints<EmitterT, complex_mp>("Multiple");
    }
    else
        ExportTrackingEventsWithPoints<EmitterT, typename TrackerTraits<TrackerT>::BaseComplexT>("");
}


template <typename TrackerT>
void ExportSpecificObservers(std::string scope_name)
{
    scope scope_C;
    std::string submodule_name_C(extract<const char*>(scope_C.attr("__name__")));
    submodule_name_C.append("." + scope_name);
    object submodule_C(borrowed(PyImport_AddModule(submodule_name_C.c_str())));
    scope_C.attr(scope_name.c_str()) = submodule_C;
    scope new_submodule_scope_C = submodule_C;

    class_<ObserverWrapper<Observer<TrackerT>>, std::shared_ptr<ObserverWrapper<Observer<TrackerT>>>, bases<AnyObserver>, boost::noncopyable>("CustomObserver", init< >())
    ;

    class_< FirstPrecisionRecorder<TrackerT>, bases<Observer<TrackerT>> >("FirstPrecisionRecorder", init< >())
    .def(TrackingObserverVisitor<FirstPrecisionRecorder<TrackerT>>())
    ;

    class_<GoryDetailLogger<TrackerT>, bases<Observer<TrackerT>> >("GoryDetailLogger", init< >())
    .def(TrackingObserverVisitor<GoryDetailLogger<TrackerT>>())
    ;

    // The collector itself: it records in C++, so a solve never enters Python for it.  The class
    // people use, PathDataCollector, is a Python class derived from this one (bertini.tracking),
    // which adds what is about Python: the column names, len(), a DataFrame.
    using Collector = PathDataCollector<TrackerT>;
    using ComplexMatrix = Eigen::Matrix<std::complex<double>, Eigen::Dynamic, Eigen::Dynamic>;
    using RealMatrix = Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic>;
    class_<Collector, std::shared_ptr<Collector>, bases<Observer<TrackerT>>, boost::noncopyable>("_PathDataCollector", no_init)
    .def("__init__", make_constructor(+[](bool user_coordinates, bool tangents)
        {
            return std::make_shared<Collector>(user_coordinates ? Coordinates::User : Coordinates::Internal, tangents);
        }, default_call_policies(), (arg("user_coordinates") = false, arg("tangents") = false)))
    .def("records_tangents", &Collector::RecordsTangents, "whether the tangent at each point is recorded")
    .def("tangents", +[](Collector const& c) -> ComplexMatrix
        {
            auto const n = static_cast<Eigen::Index>(c.Tangents().size());
            auto const num_coordinates = n ? c.Tangents().front().size() : Eigen::Index(0);
            ComplexMatrix tangents(n, num_coordinates);
            for (Eigen::Index i = 0; i < n; ++i)
                tangents.row(i) = c.Tangents()[static_cast<std::size_t>(i)].transpose();
            return tangents;
        }, return_value_policy<MatrixAsArray>(), "the tangent dx/d(path variable) at each recorded point, a row, in internal coordinates and the tracker's own variable (t, or w where log_polar_centers is not NaN): complex, shape (num_points, number of coordinates).  Empty unless the collector was made with tangents=True.")
    .def("num_points", &Collector::NumPoints, "how many points are recorded: the start, and one for each successful step")
    .def("in_user_coordinates", +[](Collector const& c) -> bool { return c.PointCoordinates() == Coordinates::User; },
         "whether the points are in your coordinates (else the tracker's internal ones)")
    .def("clear", &Collector::Clear, "forget everything recorded")
    .def("times", +[](Collector const& c) -> Vec<std::complex<double>>
        {
            Vec<std::complex<double>> times(static_cast<Eigen::Index>(c.NumPoints()));
            for (std::size_t i = 0; i < c.NumPoints(); ++i)
                times(static_cast<Eigen::Index>(i)) = c.Times()[i];
            return times;
        }, "the time on the path at each recorded point, t, whatever variable the tracker tracked in: complex, shape (num_points,)")
    .def("tracker_times", +[](Collector const& c) -> Vec<std::complex<double>>
        {
            Vec<std::complex<double>> times(static_cast<Eigen::Index>(c.NumPoints()));
            for (std::size_t i = 0; i < c.NumPoints(); ++i)
                times(static_cast<Eigen::Index>(i)) = c.TrackerTimes()[i];
            return times;
        }, "the tracker's own time at each recorded point: t, or w = log(t - c) where it tracked in log-polar time (the Cauchy endgame's circles).  Step sizes are in this variable.  complex, shape (num_points,)")
    .def("log_polar_centers", +[](Collector const& c) -> Vec<std::complex<double>>
        {
            Vec<std::complex<double>> centers(static_cast<Eigen::Index>(c.NumPoints()));
            for (std::size_t i = 0; i < c.NumPoints(); ++i)
                centers(static_cast<Eigen::Index>(i)) = c.LogPolarCenters()[i];
            return centers;
        }, "the center c where the tracker tracked in log-polar time w = log(t - c), else NaN: says what variable tracker_times and the step sizes are in.  complex, shape (num_points,)")
    .def("points", +[](Collector const& c) -> ComplexMatrix
        {
            auto const num_coordinates = c.NumPoints() ? c.Points().front().size() : Eigen::Index(0);
            ComplexMatrix points(static_cast<Eigen::Index>(c.NumPoints()), num_coordinates);
            for (std::size_t i = 0; i < c.NumPoints(); ++i)
                points.row(static_cast<Eigen::Index>(i)) = c.Points()[i].transpose();
            return points;
        }, return_value_policy<MatrixAsArray>(), "each recorded point, a row: complex, shape (num_points, number of coordinates)")
    .def("diagnostics", +[](Collector const& c) -> RealMatrix
        {
            RealMatrix diagnostics(static_cast<Eigen::Index>(c.NumPoints()), 4);
            for (std::size_t i = 0; i < c.NumPoints(); ++i)
            {
                auto const row = static_cast<Eigen::Index>(i);
                diagnostics(row, 0) = std::abs(c.Times()[i]);
                diagnostics(row, 1) = c.ConditionNumbers()[i];
                diagnostics(row, 2) = static_cast<double>(c.Precisions()[i]);
                diagnostics(row, 3) = c.Stepsizes()[i];
            }
            return diagnostics;
        }, return_value_policy<MatrixAsArray>(), "|t|, condition number, precision and step size at each recorded point: float, shape (num_points, 4).  The step size is in the tracker's own variable (see log_polar_centers).  The condition number is NaN where the track had computed none: at the start of each track of a fixed-precision tracker.")
    .def(SendableObserverVisitor<Collector>())
    ;

    ExportTrackingEvents<TrackerT>();
}

void ExportTrackerObservers()
{

    scope current_scope;
    std::string new_submodule_name(extract<const char*>(current_scope.attr("__name__")));
    new_submodule_name.append(".tracking");
    object new_submodule(borrowed(PyImport_AddModule(new_submodule_name.c_str())));
    current_scope.attr("tracking") = new_submodule;

    scope new_submodule_scope = new_submodule;
    new_submodule_scope.attr("__doc__") = "Observers for trackers.";

    {
    // this should be called in the tracking module namespace
        scope scope_B;
        std::string submodule_name_B(extract<const char*>(scope_B.attr("__name__")));
        submodule_name_B.append(".observers");
        object submodule_B(borrowed(PyImport_AddModule(submodule_name_B.c_str())));
        scope_B.attr("observers") = submodule_B;
        scope new_submodule_scope_B = submodule_B;

        ExportSpecificObservers<AMPTracker>("amp");
        ExportSpecificObservers<DoublePrecisionTracker>("double");
        ExportSpecificObservers<MultiplePrecisionTracker>("multiple");
    }
}

}} // namespaces
