//This file is part of Bertini 2.
//
//trackers/observers.hpp is free software: you can redistribute it and/or modify
//it under the terms of the GNU General Public License as published by
//the Free Software Foundation, either version 3 of the License, or
//(at your option) any later version.
//
//trackers/observers.hpp is distributed in the hope that it will be useful,
//but WITHOUT ANY WARRANTY; without even the implied warranty of
//MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
//GNU General Public License for more details.
//
//You should have received a copy of the GNU General Public License
//along with trackers/observers.hpp.  If not, see <http://www.gnu.org/licenses/>.
//
// Copyright(C) Bertini2 Development Team
//
// See <http://www.gnu.org/licenses/> for a copy of the license,
// as well as COPYING.  Bertini2 is provided with permitted
// additional terms in the b2/licenses/ directory.

/**
\file include/bertini2/trackers/observers.hpp

\brief Contains the trackers/observers base types
*/

#pragma once

#include <limits>

#include "bertini2/trackers/events.hpp"

#include "bertini2/detail/observer.hpp"

#include "bertini2/trackers/base_tracker.hpp"
#include "bertini2/logging.hpp"
#include <boost/type_index.hpp>
#include <boost/serialization/complex.hpp>
#include <boost/serialization/vector.hpp>

#include <complex>
#include <cstddef>
#include <utility>
#include <vector>

namespace bertini {

    namespace tracking{


        /**
        \brief Observer that records the starting precision and the first precision increase of
        each track: each call to TrackPath, from its start.

        A track begins with the tracker's Initializing event, which comes before the start point
        is refined, so an increase that the refinement needs counts as the track's first.  The
        record starts afresh with each track, and the observer stays attached: attach it once and
        it reports every track, including one whose initialization fails.

        For a whole path, which the endgame tracks in many calls, see PathPrecisionRecorder.
        */
        // Reset on Initializing, never on TrackingStarted, and never unsubscribe: a reset at
        // TrackingStarted comes after the refinement and misses its increases, and an observer
        // that unsubscribes reports one track forever after (#378).
        template<class TrackerT>
        class FirstPrecisionRecorder
            : public TypedObserver< FirstPrecisionRecorder<TrackerT>, TrackerT,
                    Initializing<typename TrackerTraits<TrackerT>::EventEmitterType,
                                 typename TrackerTraits<TrackerT>::BaseComplexT>,
                    TrackingStarted<typename TrackerTraits<TrackerT>::EventEmitterType>,
                    PrecisionChanged<typename TrackerTraits<TrackerT>::EventEmitterType> >
        { BOOST_TYPE_INDEX_REGISTER_CLASS

            using EmitterT = typename TrackerTraits<TrackerT>::EventEmitterType;
            using BCT = typename TrackerTraits<TrackerT>::BaseComplexT;

        public:

            /// \brief A track begins: the record starts afresh.
            ObserveResult OnEvent(Initializing<EmitterT, BCT> const&)
            {
                have_start_ = false;
                precision_increased_ = false;
                starting_precision_ = 0;
                next_precision_ = 0;
                time_of_first_increase_ = typename TrackerTraits<TrackerT>::BaseComplexT{};
                return ObserveResult::KeepObserving;
            }

            /// \brief Tracking starts after the start point is refined: the start precision, unless a refinement change already gave it.
            ObserveResult OnEvent(TrackingStarted<EmitterT> const& e)
            {
                if (!have_start_)
                {
                    starting_precision_ = e.Get().Precision();
                    have_start_ = true;
                }
                return ObserveResult::KeepObserving;
            }

            /// \brief A change of precision: the first one gives the start precision, and the first increase is recorded.
            ObserveResult OnEvent(PrecisionChanged<EmitterT> const& e)
            {
                if (!have_start_)
                {
                    starting_precision_ = e.Previous();
                    have_start_ = true;
                }
                if (!precision_increased_ && e.Next() > e.Previous())
                {
                    precision_increased_ = true;
                    next_precision_ = e.Next();
                    time_of_first_increase_ = e.Get().CurrentTime();
                }
                return ObserveResult::KeepObserving;
            }

            /// \brief Get the precision tracking started at.
            unsigned  StartPrecision() const
            {
                return starting_precision_;
            }

            /// \brief Get the precision after the first increase.
            unsigned NextPrecision() const
            {
                return next_precision_;
            }

            /// \brief Query whether precision increased at all during the track.
            bool DidPrecisionIncrease() const
            {
                return precision_increased_;
            }

            /// \brief Get the time value at which precision first increased.
            typename TrackerTraits<TrackerT>::BaseComplexT TimeOfIncrease() const
            {
                return time_of_first_increase_;
            }

            virtual ~FirstPrecisionRecorder() = default;

        private:

            bool have_start_ = false;          ///< Whether this track's start precision is known yet.
            unsigned starting_precision_ = 0;  ///< The precision this track started at.
            unsigned next_precision_ = 0;      ///< The precision after this track's first increase.
            bool precision_increased_ = false; ///< Whether precision increased during this track.
            typename TrackerTraits<TrackerT>::BaseComplexT time_of_first_increase_{};  ///< The time of this track's first increase.
        };


        /**
        \brief Observer that records the minimum and maximum precision of each track: each call
        to TrackPath, from its start.

        A track begins with the tracker's Initializing event, before the start point is refined,
        so the precision the track started at, and any the refinement moved through, count.

        For a whole path, which the endgame tracks in many calls, see PathPrecisionRecorder.
        */
        template<class TrackerT>
        class MinMaxPrecisionRecorder
            : public TypedObserver< MinMaxPrecisionRecorder<TrackerT>, TrackerT,
                    Initializing<typename TrackerTraits<TrackerT>::EventEmitterType,
                                 typename TrackerTraits<TrackerT>::BaseComplexT>,
                    TrackingStarted<typename TrackerTraits<TrackerT>::EventEmitterType>,
                    PrecisionChanged<typename TrackerTraits<TrackerT>::EventEmitterType> >
        { BOOST_TYPE_INDEX_REGISTER_CLASS

            using EmitterT = typename TrackerTraits<TrackerT>::EventEmitterType;
            using BCT = typename TrackerTraits<TrackerT>::BaseComplexT;

            void Include(unsigned p)
            {
                if (p < min_precision_)
                    min_precision_ = p;
                if (p > max_precision_)
                    max_precision_ = p;
            }

        public:

            /// \brief A track begins: the record starts afresh.
            ObserveResult OnEvent(Initializing<EmitterT, BCT> const&)
            {
                min_precision_ = std::numeric_limits<unsigned>::max();
                max_precision_ = 0;
                return ObserveResult::KeepObserving;
            }

            /// \brief Tracking starts: include the precision it starts at.
            ObserveResult OnEvent(TrackingStarted<EmitterT> const& e)
            {
                Include(e.Get().Precision());
                return ObserveResult::KeepObserving;
            }

            /// \brief A change of precision: include both ends of it.
            ObserveResult OnEvent(PrecisionChanged<EmitterT> const& e)
            {
                Include(e.Previous());
                Include(e.Next());
                return ObserveResult::KeepObserving;
            }

            /// \brief Get the minimum precision observed.
            unsigned MinPrecision() const
            {
                return min_precision_;
            }

            /// \brief Get the maximum precision observed.
            unsigned MaxPrecision() const
            {
                return max_precision_;
            }

            /// \brief Set the recorded minimum precision.
            void MinPrecision(unsigned m)
            { min_precision_ = m;}

            /// \brief Set the recorded maximum precision.
            void MaxPrecision(unsigned m)
            { max_precision_ = m;}

            virtual ~MinMaxPrecisionRecorder() = default;

        private:

            unsigned min_precision_ = std::numeric_limits<unsigned>::max();
            unsigned max_precision_ = 0;
        };


        /**
        \brief Observer that records the precision a whole path used, across every call to
        TrackPath that tracks it: the track to the endgame boundary and every endgame sub-track.

        Unlike the per-track recorders, it never starts afresh on its own: its owner calls Reset
        when a path begins, BeginNextStage when the path moves from one stage to the next, and reads
        it at the end of each stage.  The zero-dim solver uses it for the precision_changed,
        time_of_first_prec_increase and max_precision_used of each stage of a path: the track to
        the endgame boundary, and the endgame.
        */
        // A per-track recorder starts afresh at every endgame sub-track, so a precision raised in
        // an earlier sub-track and lowered before the last would go unreported (#378).
        template<class TrackerT>
        class PathPrecisionRecorder
            : public TypedObserver< PathPrecisionRecorder<TrackerT>, TrackerT,
                    TrackingStarted<typename TrackerTraits<TrackerT>::EventEmitterType>,
                    PrecisionChanged<typename TrackerTraits<TrackerT>::EventEmitterType> >
        { BOOST_TYPE_INDEX_REGISTER_CLASS

            using EmitterT = typename TrackerTraits<TrackerT>::EventEmitterType;

            // The path is now at precision p, seen while the given tracker is at its current time.
            // An increase is judged against the last precision seen on the path, not only by a
            // PrecisionChanged event: between two tracks the endgame may raise the precision
            // itself, and the tracker then starts its next track there without announcing a
            // change (#577).
            void See(unsigned p, EmitterT const& tracker)
            {
                if (last_precision_ != 0 && p > last_precision_ && !precision_increased_)
                {
                    precision_increased_ = true;
                    time_of_first_increase_ = tracker.CurrentTime();
                }
                last_precision_ = p;

                if (p < min_precision_)
                    min_precision_ = p;
                if (p > max_precision_)
                    max_precision_ = p;
            }

        public:

            /// \brief Start the record of a new path.
            void Reset()
            {
                precision_increased_ = false;
                time_of_first_increase_ = typename TrackerTraits<TrackerT>::BaseComplexT{};
                min_precision_ = std::numeric_limits<unsigned>::max();
                max_precision_ = 0;
                last_precision_ = 0;
            }

            /**
            \brief Start the record of the path's next stage: forget what was seen, but keep the
            precision the path was last at.

            So a stage whose first track starts higher than the last stage ended counts that as an
            increase of its own, exactly as Reset followed by one record for the whole path would
            have: the increases seen, stage by stage, are the increases of the whole path.
            */
            void BeginNextStage()
            {
                precision_increased_ = false;
                time_of_first_increase_ = typename TrackerTraits<TrackerT>::BaseComplexT{};
                min_precision_ = std::numeric_limits<unsigned>::max();
                max_precision_ = 0;
            }

            /// \brief A track of the path starts: include the precision it starts at, which is an
            /// increase if it is higher than the precision the path was last at.
            ObserveResult OnEvent(TrackingStarted<EmitterT> const& e)
            {
                See(e.Get().Precision(), e.Get());
                return ObserveResult::KeepObserving;
            }

            /// \brief A change of precision: include both ends, and record the path's first increase.
            ObserveResult OnEvent(PrecisionChanged<EmitterT> const& e)
            {
                See(e.Previous(), e.Get());
                See(e.Next(), e.Get());
                return ObserveResult::KeepObserving;
            }

            /// \brief Whether precision increased in the stage being recorded (the whole path, if it has one stage).
            bool DidPrecisionIncrease() const { return precision_increased_; }

            /// \brief The time of the stage's first precision increase.
            typename TrackerTraits<TrackerT>::BaseComplexT TimeOfIncrease() const { return time_of_first_increase_; }

            /// \brief The lowest precision the stage used; the maximum unsigned value if it saw none.
            unsigned MinPrecision() const { return min_precision_; }

            /// \brief The highest precision the stage used; 0 if it saw none.
            unsigned MaxPrecision() const { return max_precision_; }

            virtual ~PathPrecisionRecorder() = default;

        private:

            bool precision_increased_ = false;  ///< Whether precision increased in the stage being recorded.
            typename TrackerTraits<TrackerT>::BaseComplexT time_of_first_increase_{};  ///< The time of the stage's first increase.
            unsigned min_precision_ = std::numeric_limits<unsigned>::max();  ///< The lowest precision seen.
            unsigned max_precision_ = 0;  ///< The highest precision seen.
            unsigned last_precision_ = 0;  ///< The precision seen most recently; 0 if none yet.
        };


        /// \brief Observer that collects the precision at every tracking event into a vector.
        template<class TrackerT>
        class PrecisionAccumulator : public Observer<TrackerT>
        { BOOST_TYPE_INDEX_REGISTER_CLASS

            using EmitterT = typename TrackerTraits<TrackerT>::EventEmitterType;

            virtual ObserveResult Observe(AnyEvent const& e) override
            {
                const TrackingEvent<EmitterT>* p = dynamic_cast<const TrackingEvent<EmitterT>*>(&e);
                if (p)
                {
                    precisions_.push_back(p->Get().Precision());
                }
                return ObserveResult::KeepObserving;
            }


        public:
            /// \brief Get the recorded sequence of precisions.
            const std::vector<unsigned>& Precisions() const
            {
                return precisions_;
            }

            virtual ~PrecisionAccumulator() = default;

        private:
            std::vector<unsigned> precisions_;
        };

        /// \brief The coordinates a collector gives a path's points in.
        enum class Coordinates
        {
            Internal,  ///< As the tracker has them: homogenized, on the patch.  What the observer sees.
            User       ///< As the user wrote the variables: dehomogenized.
        };

        /**
        \brief Collects one path, step by step, in double precision: for plotting and for looking
        at what the tracker did.

        At every successful step it records the time, the point, and four diagnostics: |t|, the
        tracker's latest condition number estimate, the precision, and the step size.  It records
        the first start point it sees too, so the series begins where the path does.  Attached for
        the length of a solver's path (see ObservePaths), it holds the whole path: the track to the
        endgame boundary and every track the endgame makes.

        Everything is converted to double as it is recorded, whatever precision the tracker is at.
        That is enough for a picture and for diagnostics, and it is what makes a path of a million
        steps affordable.  It is not the path to full precision; an observer that needs that keeps
        the tracker's own numbers.

        Points are recorded as the tracker has them, in its internal coordinates, unless User
        coordinates are asked for.  Those come from the observed tracker's own system, which
        dehomogenizes exactly as the target system does.

        \ingroup observer
        */
        template<class TrackerT>
        class PathDataCollector
            : public TypedObserver< PathDataCollector<TrackerT>, TrackerT,
                    TrackingStarted<typename TrackerTraits<TrackerT>::EventEmitterType>,
                    SuccessfulStep<typename TrackerTraits<TrackerT>::EventEmitterType> >
        { BOOST_TYPE_INDEX_REGISTER_CLASS

            using EmitterT = typename TrackerTraits<TrackerT>::EventEmitterType;

            void Record(EmitterT const& tracker)
            {
                // the time on the path, whatever variable the tracker tracks in (ADR-0098); and
                // the tracker's own time, in which its steps and tangents are measured
                auto const time = complex_dbl(tracker.TimeOnPath());
                tracker_times_.push_back(complex_dbl(tracker.CurrentTime()));
                auto const& center = tracker.LogPolarCenter();
                log_polar_centers_.push_back(center ? complex_dbl(*center)
                                                    : complex_dbl(std::numeric_limits<double>::quiet_NaN(),
                                                                  std::numeric_limits<double>::quiet_NaN()));
                auto const tracked = tracker.CurrentPoint();
                Vec<complex_dbl> point(tracked.size());
                for (Eigen::Index i = 0; i < tracked.size(); ++i)
                    point(i) = complex_dbl(tracked(i));
                if (coordinates_ == Coordinates::User)
                    point = tracker.GetSystem().DehomogenizePoint(point);

                if (record_tangents_)
                {
                    auto const tracked_tangent = tracker.CurrentTangent();
                    Vec<complex_dbl> tangent(tracked_tangent.size());
                    for (Eigen::Index i = 0; i < tracked_tangent.size(); ++i)
                        tangent(i) = complex_dbl(tracked_tangent(i));
                    tangents_.push_back(std::move(tangent));
                }
                times_.push_back(time);
                points_.push_back(std::move(point));
                condition_numbers_.push_back(static_cast<double>(tracker.LatestConditionNumber()));
                precisions_.push_back(tracker.Precision());
                stepsizes_.push_back(static_cast<double>(tracker.CurrentStepsize()));
            }

        public:

            /**
            \brief A collector that gives points in the given coordinates, and the tangents if asked.
            \param coordinates The coordinates of the recorded points.
            \param record_tangents Whether to record the tangent at each point too (Tracker::CurrentTangent):
            one linear solve per point.  Tangents are in the tracker's internal coordinates and its
            own path variable, so they need internal coordinates.
            \throws InvalidArgument if tangents are asked for in user coordinates.
            */
            explicit PathDataCollector(Coordinates coordinates = Coordinates::Internal, bool record_tangents = false)
                : coordinates_(coordinates), record_tangents_(record_tangents)
            {
                if (record_tangents && coordinates == Coordinates::User)
                    throw InvalidArgument("PathDataCollector: tangents are recorded in the tracker's internal coordinates; "
                        "record the points in internal coordinates too, interpolate there, and dehomogenize what you draw");
            }

            /// \brief A track starts: record where, if nothing is recorded yet.  Later tracks of the same path start where the last one ended.
            ObserveResult OnEvent(TrackingStarted<EmitterT> const& e)
            {
                if (times_.empty())
                    Record(e.Get());
                return ObserveResult::KeepObserving;
            }

            /// \brief A step succeeded: record where it got to.
            ObserveResult OnEvent(SuccessfulStep<EmitterT> const& e)
            {
                Record(e.Get());
                return ObserveResult::KeepObserving;
            }

            /// \brief How many points are recorded: the start, and one for each successful step.
            std::size_t NumPoints() const { return times_.size(); }

            /// \brief The time on the path at each recorded point, t, whatever variable the tracker tracked in.
            std::vector<complex_dbl> const& Times() const { return times_; }

            /// \brief The tracker's own time at each recorded point: t, or w = log(t - c) where it tracked in log-polar time.
            std::vector<complex_dbl> const& TrackerTimes() const { return tracker_times_; }

            /// \brief The center c at each recorded point where the tracker tracked in log-polar time, else NaN.
            ///
            /// It says what variable the step size and the tracker's time are in: t where it is NaN,
            /// w = log(t - c) where it is a center.
            std::vector<complex_dbl> const& LogPolarCenters() const { return log_polar_centers_; }

            /// \brief Each recorded point, in the coordinates asked for.
            std::vector<Vec<complex_dbl>> const& Points() const { return points_; }

            /// \brief The tracker's latest condition number estimate at each recorded point.
            ///
            /// NaN where the track had computed none: at the start of a track of a fixed-precision
            /// tracker, which computes its first in its first step.  The adaptive tracker computes
            /// one when it refines the start point, before the track starts.
            std::vector<double> const& ConditionNumbers() const { return condition_numbers_; }

            /// \brief The tracker's precision at each recorded point, in digits.
            std::vector<unsigned> const& Precisions() const { return precisions_; }

            /// \brief The tracker's step size at each recorded point, in the tracker's own variable (see LogPolarCenters).
            std::vector<double> const& Stepsizes() const { return stepsizes_; }

            /// \brief The tangent dx/d(path variable) at each recorded point, in internal coordinates and the
            /// tracker's own variable (see LogPolarCenters); empty unless asked for.
            std::vector<Vec<complex_dbl>> const& Tangents() const { return tangents_; }

            /// \brief Whether tangents are recorded.
            bool RecordsTangents() const { return record_tangents_; }

            /// \brief The coordinates the points are in.
            Coordinates PointCoordinates() const { return coordinates_; }

            /// \brief Forget everything recorded.
            void Clear()
            {
                times_.clear();
                tracker_times_.clear();
                log_polar_centers_.clear();
                points_.clear();
                tangents_.clear();
                condition_numbers_.clear();
                precisions_.clear();
                stepsizes_.clear();
            }

            /// \cond
            // What an MPI solve sends from the rank that ran the path (ADR-0095).
            template<class Archive>
            void serialize(Archive& ar, unsigned const)
            {
                ar & coordinates_;
                ar & record_tangents_;
                ar & tangents_;
                ar & times_;
                ar & tracker_times_;
                ar & log_polar_centers_;
                ar & points_;
                ar & condition_numbers_;
                ar & precisions_;
                ar & stepsizes_;
            }
            /// \endcond

            virtual ~PathDataCollector() = default;

        private:
            Coordinates coordinates_;                 ///< The coordinates the points are recorded in.
            bool record_tangents_ = false;            ///< Whether the tangent at each point is recorded.
            std::vector<Vec<complex_dbl>> tangents_;  ///< The tangent at each recorded point, if recorded.
            std::vector<complex_dbl> times_;          ///< The time on the path at each recorded point.
            std::vector<complex_dbl> tracker_times_;  ///< The tracker's own time at each recorded point.
            std::vector<complex_dbl> log_polar_centers_; ///< The log-polar center at each recorded point, NaN where the tracker's time is t.
            std::vector<Vec<complex_dbl>> points_;    ///< Each recorded point.
            std::vector<double> condition_numbers_;   ///< The condition number estimate at each recorded point, NaN where the track had computed none.
            std::vector<unsigned> precisions_;        ///< The precision at each recorded point.
            std::vector<double> stepsizes_;           ///< The step size at each recorded point.
        };

        /**
        Example usage:
        PathAccumulator<AMPTracker> path_accumulator;
        */
        /// \brief Observer that accumulates the current space point at each event of type EventT.
        template<class TrackerT, template<class> class EventT = SuccessfulStep>
        class AMPPathAccumulator
            : public TypedObserver< AMPPathAccumulator<TrackerT,EventT>, TrackerT,
                    EventT<typename TrackerTraits<TrackerT>::EventEmitterType> >
        { BOOST_TYPE_INDEX_REGISTER_CLASS

            using EmitterT = typename TrackerTraits<TrackerT>::EventEmitterType;

        public:

            /// \brief On each observed event, append the tracker's current point to the path.
            ObserveResult OnEvent(EventT<EmitterT> const& e)
            {
                path_.push_back(e.Get().CurrentPoint());
                return ObserveResult::KeepObserving;
            }

            /// \brief Get the accumulated path of space points.
            const std::vector<Vec<complex_mp> >& Path() const
            {
                return path_;
            }

            virtual ~AMPPathAccumulator() = default;

        private:
            std::vector<Vec<complex_mp> > path_;
        };



        /// \brief Observer that logs verbose ("gory detail") diagnostics for every tracking event.
        template<class TrackerT>
        class GoryDetailLogger : public Observer<TrackerT>
        { BOOST_TYPE_INDEX_REGISTER_CLASS
        public:

            using EmitterT = typename TrackerTraits<TrackerT>::EventEmitterType;  ///< The event-emitter type.

            virtual ~GoryDetailLogger() = default;

            /// \brief Log a human-readable description of the event, dispatching on its dynamic type.
            virtual ObserveResult Observe(AnyEvent const& e) override
            {


                if (auto p = dynamic_cast<const Initializing<EmitterT,complex_dbl>*>(&e))
                {
                    // digits to print come from the VALUES being printed -- not from the ambient
                    // default, which need not be the precision anything here was computed at, and
                    // not from the System, which no longer carries one (ADR-0057)
                    BOOST_LOG_TRIVIAL(severity_level::debug) << std::setprecision(static_cast<int>(DoublePrecision()))
                        << "initializing in double, tracking path\nfrom\tt = "
                        << p->StartTime() << "\nto\tt = " << p->EndTime()
                        << "\n from\tx = \n" << p->StartPoint()
                        << "\n tracking system " << p->Get().GetSystem() << "\n\n";
                }
                else if (auto p = dynamic_cast<const Initializing<EmitterT,complex_mp>*>(&e))
                {
                    // ditto: ask the point being logged
                    BOOST_LOG_TRIVIAL(severity_level::debug) << std::setprecision(static_cast<int>(Precision(p->StartPoint())))
                         << "initializing in multiprecision, tracking path\nfrom\tt = " << p->StartTime() << "\nto\tt = " << p->EndTime() << "\n from\tx = \n" << p->StartPoint()
                        << "\n tracking system " << p->Get().GetSystem() << "\n\n";
                }

                else if(auto p = dynamic_cast<const TrackingEnded<EmitterT>*>(&e))
                    BOOST_LOG_TRIVIAL(severity_level::trace) << "tracking ended";

                else if (auto p = dynamic_cast<const NewStep<EmitterT>*>(&e))
                {
                    auto& t = p->Get();
                    BOOST_LOG_TRIVIAL(severity_level::trace) << "Tracker iteration " << t.NumTotalStepsTaken() << "\ncurrent precision: " << t.Precision();


                    BOOST_LOG_TRIVIAL(severity_level::trace) << std::setprecision(static_cast<int>(t.Precision()))
                        << "t = " << t.CurrentTime()
                        << "\ncurrent stepsize: " << t.CurrentStepsize()
                        << "\ndelta_t = " << t.DeltaT()
                        << "\ncurrent x size = " << t.CurrentPoint().size()
                        << "\ncurrent x = " << t.CurrentPoint();
                }



                else if (auto p = dynamic_cast<const SingularStartPoint<EmitterT>*>(&e))
                    BOOST_LOG_TRIVIAL(severity_level::trace) << "singular start point";
                else if (auto p = dynamic_cast<const InfinitePathTruncation<EmitterT>*>(&e))
                    BOOST_LOG_TRIVIAL(severity_level::trace) << "tracker iteration indicated going to infinity, truncated path";




                else if (auto p = dynamic_cast<const SuccessfulStep<EmitterT>*>(&e))
                {
                    BOOST_LOG_TRIVIAL(severity_level::trace) << "tracker iteration successful\n\n\n";
                }

                else if (auto p = dynamic_cast<const FailedStep<EmitterT>*>(&e))
                {
                    BOOST_LOG_TRIVIAL(severity_level::trace) << "tracker iteration unsuccessful\n\n\n";
                }






                else if (auto p = dynamic_cast<const SuccessfulPredict<EmitterT,complex_mp>*>(&e))
                {
                    BOOST_LOG_TRIVIAL(severity_level::trace) << std::setprecision(static_cast<int>(Precision(p->ResultingPoint()))) << "prediction successful (complex_mp), result:\n" << p->ResultingPoint();
                }
                else if (auto p = dynamic_cast<const SuccessfulPredict<EmitterT,complex_dbl>*>(&e))
                {
                    BOOST_LOG_TRIVIAL(severity_level::trace) << std::setprecision(static_cast<int>(Precision(p->ResultingPoint()))) << "prediction successful (complex_dbl), result:\n" << p->ResultingPoint();
                }

                else if (auto p = dynamic_cast<const SuccessfulCorrect<EmitterT,complex_mp>*>(&e))
                {
                    BOOST_LOG_TRIVIAL(severity_level::trace) << std::setprecision(static_cast<int>(Precision(p->ResultingPoint()))) << "correction successful (complex_mp), result:\n" << p->ResultingPoint();
                }
                else if (auto p = dynamic_cast<const SuccessfulCorrect<EmitterT,complex_dbl>*>(&e))
                {
                    BOOST_LOG_TRIVIAL(severity_level::trace) << std::setprecision(static_cast<int>(Precision(p->ResultingPoint()))) << "correction successful (complex_dbl), result:\n" << p->ResultingPoint();
                }


                else if (auto p = dynamic_cast<const PredictorHigherPrecisionNecessary<EmitterT>*>(&e))
                    BOOST_LOG_TRIVIAL(severity_level::trace) << "Predictor, higher precision necessary";
                else if (auto p = dynamic_cast<const CorrectorHigherPrecisionNecessary<EmitterT>*>(&e))
                    BOOST_LOG_TRIVIAL(severity_level::trace) << "corrector, higher precision necessary";



                else if (auto p = dynamic_cast<const CorrectorMatrixSolveFailure<EmitterT>*>(&e))
                    BOOST_LOG_TRIVIAL(severity_level::trace) << "corrector, matrix solve failure";
                else if (auto p = dynamic_cast<const CorrectorFailedToConverge<EmitterT>*>(&e))
                    BOOST_LOG_TRIVIAL(severity_level::trace) << "corrector, failure to converge";
                else if (auto p = dynamic_cast<const PredictorMatrixSolveFailure<EmitterT>*>(&e))
                    BOOST_LOG_TRIVIAL(severity_level::trace) << "predictor, matrix solve failure";
                else if (auto p = dynamic_cast<const FirstStepPredictorMatrixSolveFailure<EmitterT>*>(&e))
                    BOOST_LOG_TRIVIAL(severity_level::trace) << "Predictor, matrix solve failure in initial solve of prediction";


                else if (auto p = dynamic_cast<const PrecisionChanged<EmitterT>*>(&e))
                    BOOST_LOG_TRIVIAL(severity_level::debug) << "changing precision from " << p->Previous() << " to " << p->Next();

                else
                    BOOST_LOG_TRIVIAL(severity_level::debug) << "unlogged event, of type: " << boost::typeindex::type_id_runtime(e).pretty_name();

                return ObserveResult::KeepObserving;
            }

        };



        /// \brief Observer that prints a message to standard out whenever a step fails.
        template<class TrackerT>
        class StepFailScreenPrinter
            : public TypedObserver< StepFailScreenPrinter<TrackerT>, TrackerT,
                    FailedStep<typename TrackerTraits<TrackerT>::EventEmitterType> >
        { BOOST_TYPE_INDEX_REGISTER_CLASS
        public:

            using EmitterT = typename TrackerTraits<TrackerT>::EventEmitterType;  ///< The event-emitter type.

            /// \brief On a failed step, print a notice to standard out.
            ObserveResult OnEvent(FailedStep<EmitterT> const& /*e*/)
            {
                std::cout << "observed step failure" << std::endl;
                return ObserveResult::KeepObserving;
            }

            virtual ~StepFailScreenPrinter() = default;
        };

    } //re: namespace tracking

}// re: namespace bertini
