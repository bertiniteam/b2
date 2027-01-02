//This file is part of Bertini 2.
//
//base_tracker.hpp is free software: you can redistribute it and/or modify
//it under the terms of the GNU General Public License as published by
//the Free Software Foundation, either version 3 of the License, or
//(at your option) any later version.
//
//base_tracker.hpp is distributed in the hope that it will be useful,
//but WITHOUT ANY WARRANTY; without even the implied warranty of
//MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
//GNU General Public License for more details.
//
//You should have received a copy of the GNU General Public License
//along with base_tracker.hpp.  If not, see <http://www.gnu.org/licenses/>.
//
// Copyright(C) Bertini2 Development Team
//
// See <http://www.gnu.org/licenses/> for a copy of the license,
// as well as COPYING.  Bertini2 is provided with permitted
// additional terms in the b2/licenses/ directory.

/**
\file base_tracker.hpp

\brief Contains the abstract base Tracker type, from which all other Trackers inherit.
*/

#ifndef BERTINI_BASE_TRACKER_HPP
#define BERTINI_BASE_TRACKER_HPP

#include <algorithm>
#include <chrono>
#include <optional>
//#include "bertini2/tracking/step.hpp"
#include "bertini2/trackers/ode_predictors.hpp"
#include "bertini2/common/error.hpp"
#include "bertini2/trackers/newton_corrector.hpp"
#include "bertini2/logging.hpp"

#include "bertini2/detail/observable.hpp"

// Must be at the end of the include list
#include "bertini2/trackers/events.hpp"

#include "bertini2/detail/is_template_parameter.hpp"
#include "bertini2/detail/configured.hpp"
#include "bertini2/common/stop_request.hpp"

namespace bertini{

    namespace tracking{

        /**
        \brief How many digits above the precision's resolution of a time a step must be, to be a
        step the tracker can take: the smallest step at P digits is \f$10^{s-P}\f$ times the size of
        the time, with s this number.

        Section 4 of \cite AMP1 found minimum steps of \f$10^{a-P}\f$ with \f$2 \le a \le 4\f$ to work well;
        b2 uses 3.  It is AMP's minimum step (MinTimeForCurrentPrecision) and the bound under which
        a track's last remainder is rounding (Tracker::NextStepReachesEnd).
        */
        constexpr int TimeSafetyDigits = 3;

        /**
        \brief Whether a failed step leaves the tracker with no corrective action taken.

        The stepping loop answers an ordinary failed step by adjusting precision and/or
        stepsize and trying again, so the retry differs from the attempt that failed.  A
        few outcomes admit no such adjustment: the tracker's state is left exactly as it
        was, and retrying would repeat the identical step forever.  Those outcomes are
        terminal -- the path must fail with that code instead of being retried.

        Currently the sole member is \c FailedToSelectPrecisionAndStepsize, which the AMP
        adjusters report when MinimizeTrackingCost finds no valid (precision, stepsize)
        pair anywhere in the allowed window.  It assigns neither, so \c current_precision_
        and \c current_stepsize_ survive the failure unchanged.

        \param c The code returned by a tracker iteration.
        \return True if the tracking loop must stop rather than retry.

        \see Tracker::TrackPath
        */
        inline
        bool StepFailureIsTerminal(SuccessCode c)
        {
            return c == SuccessCode::FailedToSelectPrecisionAndStepsize;
        }


        /**
        \class Tracker

        \brief Base tracker class for trackers offered in Bertini2.

        \see AMPTracker

        ## Using a tracker

        Trackers in Bertini2 are the engine for tracking a path from one space-time pair to another.  The path is implicitly described by the system being tracked.

        1. Create a system.
        2. Create a tracker, associating it to the system.
        3. Set the config for the track.
        4. Track from your start point and time, to the target time.
        5. Profit.

        Specific examples are given with the implemented tracker types.  So far, these types are avaiable:

        * AMPTracker

        Please see their detailed documentation for description of how to use them correctly.


        ## Purpose

        Since the Bertini trackers have common functionality, and we want to be able to call arbitrary algorithms using and tracker type, we use inheritance.  That is, there is common functionality in all trackers, such as

        * Setup
        * TrackPath
        * NewtonCorrect

        which we want all Trackers to be able to do.  However, the internal behaviour of a particular tracker varies -- which is why it is a different type.  In particular, the fixed precision trackers produce and work in a fixed precision, whereas the AMPTracker varies precision to get around or near branch points while tracking.

        Hence, the use of trackers in Bertini2 is through pointers or references to Trackers, enabling the use of any kind of tracking in any algorithm, and further allowing the development of new tracker types as the theory and practice advance.


        ## Creating a new tracker type

        To create a new Tracker type, inherit from this, and override the following functions:

        \code

        public:
        SuccessCode NewtonCorrect(Vec<mpfr> & new_space,
                            Vec<mpfr> const& start_point, mpfr const& current_time) override
        {}

        private:

        void TrackerLoopInitialization(mpfr const& start_time, Vec<mpfr> const& start_point) override
        {}

        SuccessCode InitialRefinement() override
        {}

        SuccessCode PreIterationCheck() const override
        {}

        SuccessCode TrackerIteration() override
        {}

        void CopySolution(Vec<mpfr> & solution_at_endtime) const override
        {}

        \endcode

        and optionally override the following functions

        \code
        void ResetCounters() override
        {}

        void PostTrackCleanup() override
        {}
        \endcode
        where you probably want to call this base function, which is why it is protected, not private.



        */
        template<class D>
        class Tracker :
            public Observable,
            public detail::Configured<
                typename TrackerTraits< D >::NeededConfigs
                    >
        {
            using NeededTypes = typename TrackerTraits< D >::NeededTypes;
            using BaseComplexT = typename TrackerTraits<D>::BaseComplexT;
            using BaseRealT = typename TrackerTraits<D>::BaseRealT;

            using ComplexT = BaseComplexT;
            using RealT = BaseRealT;


        public:
            using Config = detail::Configured< typename TrackerTraits< D >::NeededConfigs >;  ///< The configuration-holding base, carrying the config types this tracker needs.
            using Stepping = SteppingConfig;  ///< The stepping (step-size adjustment) configuration type.
            using Newton = NewtonConfig;  ///< The Newton corrector configuration type.
            using PrecConf = typename TrackerTraits< D >::PrecisionConfig;  ///< The precision configuration type for this tracker.

            /// \brief Construct a tracker associated to a system to be tracked.
            Tracker(System const& sys) : tracked_system_(std::ref(sys)),
                predictor_(predict::DefaultPredictor(), sys),
                corrector_(sys)
            {
                SetPredictor(predict::DefaultPredictor());
                // the step sizes a fresh tracker holds, as Setup gives them: for the double-precision
                // tracker they are doubles, which nothing else writes before they are read (b2#699)
                current_stepsize_ = BaseRealT(FirstStepSize());
                next_stepsize_ = current_stepsize_;
            }




            /**
            \brief Get the tracker set up for tracking.

            Pass the tracker the configuration for tracking, to get it set up.
            */
            void Setup(Predictor new_predictor_choice,
                       NumErrorT const& tracking_tolerance,
                        SteppingConfig const& stepping,
                        NewtonConfig const& newton)
            {
                SetPredictor(new_predictor_choice);
                corrector_.Settings(newton);

                SetTrackingTolerance(tracking_tolerance);

                this->template Set<SteppingConfig>(stepping);
                this->template Set<NewtonConfig>(newton);

                current_stepsize_ = BaseRealT(FirstStepSize());
            }


            /**
            \brief Get the tracker set up for tracking, and set its truncation threshold too.

            The four-argument form leaves the truncation threshold alone, which is what a caller
            that does not own it should do -- it is the tracker's own setting
            (tracking::TruncationConfig), reachable by `Set` like any other, and the solver no
            longer hands one over (b2#457).  This form is the convenience for a caller configuring
            a bare tracker from scratch.

            \param new_predictor_choice The predictor to use.
            \param tracking_tolerance How tightly Newton must correct onto the path.
            \param path_truncation_threshold The size at which a path is abandoned as divergent.
            \param stepping The stepping settings.
            \param newton The Newton corrector settings.
            */
            void Setup(Predictor new_predictor_choice,
                       NumErrorT const& tracking_tolerance,
                        NumErrorT const& path_truncation_threshold,
                        SteppingConfig const& stepping,
                        NewtonConfig const& newton)
            {
                Setup(new_predictor_choice, tracking_tolerance, stepping, newton);
                SetInfiniteTruncationTolerance(path_truncation_threshold);
            }


            /// \brief Bring the configuration getter into scope, for querying config settings.
            using Config::Get;



            /**
            \brief Set how tightly to track the path.

            Smaller values tracks the path more tightly, at the expense of higher computational time.

            \param tracking_tolerance The new value.  Newton iterations are performed until the step length is less than this number, or the max number of iterations has been reached, in which case the overall predict-correct step is viewed as a failure, and the step is undone.  This number must be positive.
            */
            void SetTrackingTolerance(NumErrorT const& tracking_tolerance)
            {
                if (tracking_tolerance <= 0)
                    throw InvalidArgument("tracking tolerance must be strictly positive");

                auto settings = this->template Get<TrackerConfig>();
                settings.tracking_tolerance = tracking_tolerance;
                this->Set(settings);
            }


            /// \brief Set the threshold beyond which a path is judged to be going to infinity (and truncated).
            /// \param tol The new (strictly positive) truncation threshold.
            void SetInfiniteTruncationTolerance(NumErrorT const& tol)
            {
                if (tol <= 0)
                    throw InvalidArgument("truncation threshold must be strictly positive");

                auto settings = this->template Get<TrackerConfig>();
                settings.path_truncation_threshold = tol;
                this->Set(settings);
            }


            /**
            \brief (Re)draw the random probe direction used for condition-number estimation.

            Call this once, from the algorithm, at the start of tracking a point -- after any per-path
            RNG reseed and before TrackPath -- so the direction is fixed for that whole point's track
            (pre-endgame tracking and the endgame both) and is reproducible across runs/ranks.  Do NOT
            call it per TrackPath: the endgame issues many TrackPath calls per point, and refreshing
            the direction mid-track perturbs condition estimates and churns the RNG.
            */
            void RefreshConditionDirection()
            {
                corrector_.RefreshRandomDirection();
                // Share the SAME per-path probe with the predictor, so the predictor's and
                // corrector's ||J^{-1}|| estimates use one consistent direction (ADR-0024).
                predictor_.SetConditionProbe(corrector_.ConditionProbe());
            }


            /**
            \brief Track a start point through time, from a start time to a target time.

            \param[out] solution_at_endtime The value of the solution at the end time.
            \param start_time The time at which to start tracking.
            \param endtime The time to track to.
            \param start_point The intial space values for tracking.
            \return A success code indicating whether tracking was successful.  Will be SuccessCode::Success if was successful, and something else otherwise.

            The is the fundamental method for the tracker.  First, you create and set up the tracker, telling it what system you will solve, and the settings to use.  Then, you actually do the tracking.
            */
            SuccessCode TrackPath(Vec<ComplexT> & solution_at_endtime,
                                    ComplexT const& start_time, ComplexT const& endtime,
                                    Vec<ComplexT> const& start_point
                                    ) const
            {
                if (start_point.size()!=static_cast<Eigen::Index>(GetSystem().NumVariables()))
                    throw InvalidArgument("start point size must match the number of variables in the system to be tracked");

                // The track changes this thread's precision as it goes (an adaptive tracker escalates);
                // the caller gets it back as it was, however the track ends (#119).
                const ScopedThreadPrecision restore_thread_precision;

                // whatever route the settings were set by, they take effect here
                SyncSettings();

                SuccessCode initialization_code = TrackerLoopInitialization(start_time, endtime, start_point);
                if (initialization_code!=SuccessCode::Success)
                {
                    PostTrackCleanup();
                    return initialization_code;
                }

                NotifyObservers(TrackingStarted<typename TrackerTraits<D>::EventEmitterType>(static_cast<typename TrackerTraits<D>::EventEmitterType const&>(*this)));

                // as precondition to this while loop, the correct container, either complex_dbl or mpfr, must have the correct data.
                // The last step lands on endtime_ itself (NextStepReachesEnd), so the track is over
                // exactly when the time is the end time.
                while (current_time_ != endtime_)
                {
                    // Has somebody outside asked us to stop?  Checked FIRST, before the
                    // tracker's own budgets, because it is the only one whose answer is not
                    // about this path: a keyboard interrupt is a statement about the process.
                    // Between steps is the only place we can honour it without threads, so a
                    // stop overruns by at most the step in flight -- which at high precision
                    // is not free, and is the price of not preempting mid-step.
                    if (StopRequested())
                    {
                        PostTrackCleanup();
                        return SuccessCode::ExternallyTerminated;
                    }

                    // Has our wall-clock deadline passed?  A deadline rather than a duration,
                    // because it must survive across TrackPath calls: an endgame issues hundreds
                    // of them for one path, and a per-call budget would restart with each.
                    // Same overrun as the stop above: at most the step in flight.
                    if (wall_clock_deadline_ && std::chrono::steady_clock::now() >= *wall_clock_deadline_)
                    {
                        PostTrackCleanup();
                        return SuccessCode::WallClockLimitReached;
                    }

                    SuccessCode pre_iteration_code = PreIterationCheck();
                    if (pre_iteration_code!=SuccessCode::Success)
                    {
                        PostTrackCleanup();
                        return pre_iteration_code;
                    }

                    using std::abs;
                    // compute the next delta_t
                    step_lands_on_end_ = NextStepReachesEnd();
                    if (step_lands_on_end_)
                        delta_t_ = endtime_-current_time_;
                    else
                        delta_t_ = current_stepsize_ * (endtime_ - current_time_)/abs(endtime_ - current_time_);

                    step_success_code_ = TrackerIteration();

                    if (infinite_path_truncation_ && (CheckGoingToInfinity()==SuccessCode::GoingToInfinity))
                    {
                        OnInfiniteTruncation();
                        PostTrackCleanup();
                        return SuccessCode::GoingToInfinity;
                    }
                    else if (step_success_code_==SuccessCode::Success)
                        OnStepSuccess();
                    else
                    {
                        OnStepFail();
                        // A terminal failure adjusted nothing, so the next iteration would be
                        // bit-identical to the one that just failed -- an infinite loop that
                        // burns a core forever instead of failing the path.
                        if (StepFailureIsTerminal(step_success_code_))
                        {
                            PostTrackCleanup();
                            return step_success_code_;
                        }
                    }

                }// re: while


                CopySolution(solution_at_endtime);
                PostTrackCleanup();
                return SuccessCode::Success;
            }




            /**
            \brief Correct a point by Newton's method at a fixed time, as tracking corrects it, to the tracking tolerance.

            This is the tracker's corrector, not standalone refinement: steps are measured as tracking
            measures them, and the adaptive tracker may change precision and answer
            HigherPrecisionNecessary.  To refine a point on the path to a tolerance, use RefineAtTime; to refine a point by its own rules, use algorithm::NewtonRefine
            (`newton_refine` in Python).

            Runs Newton's method using the current settings for tracking, including the min and max number of iterations allowed, the tracking tolerance, precision, etc.  YOU must ensure that the input point has the correct precision.

            \return The SuccessCode indicating whether the refinement completed.

            \param[out] new_space The result of refinement.
            \param start_point The seed for Newton's method for refinement.
            \param current_time The current time value for refinement.
            */
            template<typename C>
            SuccessCode NewtonCorrect(Vec<C> & new_space,
                                Vec<C> const& start_point, C const& current_time) const
            {

                static_assert(detail::IsTemplateParameter<C,NeededTypes>::value,"complex type for refinement must be a used type for the tracker");
                return this->AsDerived().NewtonCorrectImpl(new_space, start_point, current_time);
            }




            /**
            \brief Refine a point on the path at a fixed time by Newton's method, to a tolerance:
            convergence decides, and no AMP criterion is consulted.

            This is how an endgame sharpens its samples.  It takes Newton steps on the tracker's
            system at \p current_time, at the point's precision, until a step is smaller than
            \p tolerance (Success) or \p max_iterations have been taken (FailedToConverge), or a
            linear solve fails (MatrixSolveFailure).  It never changes precision and never answers
            HigherPrecisionNecessary: whether this precision can reach the tolerance is measured, by
            trying, not predicted.  A caller that gets a failure and can raise precision may do so.

            AMP criteria B and C (\cite AMP1) predict, before a step, whether a precision can carry
            Newton to a tolerance; with their safety digits they refuse to iterate in double toward
            tolerances that double reaches (b2#580, b2#617).  Tracking keeps them; refinement at a
            fixed time does not need them, since a converged step is itself the evidence.

            \return The SuccessCode indicating whether the refinement reached the tolerance.

            \param[out] new_space The last iterate, whether or not it reached the tolerance.
            \param start_point The point to refine, at the precision to refine in.
            \param current_time The time to refine at, at the same precision.
            \param tolerance The size of step at which to stop, in the tracker's coordinates.
            \param max_iterations The most Newton steps to take.
            */
            template<typename C>
            SuccessCode RefineAtTime(Vec<C> & new_space,
                                Vec<C> const& start_point, C const& current_time, NumErrorT const& tolerance, unsigned max_iterations) const
            {
                static_assert(detail::IsTemplateParameter<C,NeededTypes>::value,"complex type for refinement must be a used type for the tracker");

                return this->AsDerived().RefineAtTimeImpl(new_space, start_point, current_time, tolerance, max_iterations);
            }


            /**
            \brief Change tracker to use a predictor

            \param new_predictor_choice The new predictor to be used.

            \see Predictor
            */
            void SetPredictor(Predictor new_predictor_choice)
            {
                auto settings = this->template Get<TrackerConfig>();
                settings.predictor = new_predictor_choice;
                this->Set(settings);
                SyncSettings();
            }


            /**
            \brief Query the currently set predictor
            */
            Predictor GetPredictor() const
            {
                return this->template Get<TrackerConfig>().predictor;
            }


            /**
            \brief Bring state derived from the settings in line with the settings.

            The configs are the truth; anything computed from them is derived state, rebuilt when
            the two disagree rather than at the moment somebody writes a config.  That ordering is
            the point: a setting written through the ordinary config surface never passes through
            a bespoke setter, so state cached at set-time goes stale silently, and the bespoke
            setters that avoided this are exactly why these settings were not configs in the first
            place (b2#457).

            Called at the top of every path -- late enough to catch a setting written by any
            route, and cheap enough not to matter, since each check is a comparison and the
            rebuild happens only on a real change.  The predictor object is the one piece of
            derived state left.  The digit count and the predictor's order that the AMP precision
            rule wants are read where they are used, never copied into a member here: the
            predictor of a tracker built with the default choice is never rebuilt, so such a
            member would never be written and would hold whatever its memory held.
            */
            void SyncSettings() const
            {
                auto const wanted = this->template Get<TrackerConfig>().predictor;
                if (predictor_.PredictorMethod() == wanted)
                    return;
                predictor_.PredictorMethod(wanted);
            }


            /**
            \brief get a const reference to the system.
            */
            void SetSystem(const System & new_sys)
            {
                tracked_system_ = std::ref(new_sys);
                predictor_.ChangeSystem(tracked_system_);
                corrector_.ChangeSystem(tracked_system_);
            }

            /**
            \brief get a const reference to the system.
            */
            const System& GetSystem() const
            {
                return tracked_system_.get();
            }

            /**
            \brief See how many steps have been taken.

            \return The total number of steps taken, including successes and fails.
            */
            unsigned NumTotalStepsTaken () const
            {
                return num_failed_steps_taken_ + num_successful_steps_taken_;
            }

            /**
            \brief Zero the cumulative step counts.

            The per-call counters (NumTotalStepsTaken and friends) start over at every call to
            TrackPath.  The cumulative counts start over only here, so a caller that issues many
            TrackPath calls for one logical path -- an endgame issues hundreds for its sample
            circles -- can read the total work of the whole path afterwards.  The solver zeroes
            them at the start of each path and stamps them into that path's metadata.
            */
            void ResetCumulativeStepCounts() const
            {
                num_successful_steps_cumulative_ = 0;
                num_failed_steps_cumulative_ = 0;
            }

            /// \brief Successful steps since the last ResetCumulativeStepCounts, across every TrackPath call in between.
            unsigned CumulativeSuccessfulSteps() const
            {
                return num_successful_steps_cumulative_;
            }

            /// \brief Failed steps since the last ResetCumulativeStepCounts, across every TrackPath call in between.
            unsigned CumulativeFailedSteps() const
            {
                return num_failed_steps_cumulative_;
            }

            /**
            \brief Count another tracker's cumulative steps as this tracker's, and zero its counts.

            The Cauchy endgame goes around its circles on a tracker of its own (ADR-0098); the
            steps it takes there are steps of this tracker's path, and the solver reads a path's
            work from this tracker.
            \param other The tracker whose cumulative steps move to this one.
            */
            void AbsorbCumulativeStepCounts(Tracker const& other) const
            {
                num_successful_steps_cumulative_ += other.num_successful_steps_cumulative_;
                num_failed_steps_cumulative_ += other.num_failed_steps_cumulative_;
                other.ResetCumulativeStepCounts();
            }

            /**
            \brief Give the tracker a wall-clock deadline: a point in time after which any track
            in progress is abandoned between steps with SuccessCode::WallClockLimitReached.

            The primitive is a point in time, not a length of time, because it has to hold across
            calls: an endgame issues hundreds of TrackPath calls for one path, and a per-call
            budget would start over with each.  The deadline stays armed until cleared or
            replaced, so a caller limiting one path at a time sets it before the path and clears
            it after.  "Time" here is the clock on the wall; the path variable t is unaffected.

            \param deadline The steady-clock time point to give up at.
            */
            void SetMaxWallClockTime(std::chrono::steady_clock::time_point deadline) const
            {
                wall_clock_deadline_ = deadline;
            }

            /**
            \brief Give the tracker a wall-clock budget counted from now: SetMaxWallClockTime(now + duration).

            \param duration How long from now to give up, e.g. std::chrono::seconds(30) or std::chrono::duration<double>(0.5).
            */
            template <typename Rep, typename Period>
            void SetMaxWallClockDuration(std::chrono::duration<Rep, Period> duration) const
            {
                using clock = std::chrono::steady_clock;
                wall_clock_deadline_ = clock::now() + std::chrono::duration_cast<clock::duration>(duration);
            }

            /// \brief Remove the wall-clock deadline; tracking is unlimited again.
            void ClearMaxWallClockTime() const
            {
                wall_clock_deadline_.reset();
            }

            /// \brief The wall-clock deadline in force, if any.
            std::optional<std::chrono::steady_clock::time_point> MaxWallClockTime() const
            {
                return wall_clock_deadline_;
            }

            /**
            \brief Set how large the stepsize should be.

            \param new_stepsize The new value.
            */
            void SetStepSize(RealT const& new_stepsize) const
            {
                current_stepsize_ = new_stepsize;
            }


            /**
            \brief The length of a track's first step, before any limit from the length of the track.

            The stepping settings' initial_step_size, but never more than their max_step_size: every
            step a track takes is at most max_step_size, the first one included (#508).
            */
            auto FirstStepSize() const
            {
                auto const& stepping = this->template Get<Stepping>();
                return stepping.max_step_size < stepping.initial_step_size ? stepping.max_step_size
                                                                           : stepping.initial_step_size;
            }


            /**
            \brief Switch resetting of initial step size to that of the stepping settings.

            By default, initial step size is retrieved from the stepping settings at the start of each path track.  To turn this off, and re-use the previous step size from the previously tracked path, turn off by calling this function with false.
            */
            void ReinitializeInitialStepSize(bool should_reinitialize_stepsize)
            {
                reinitialize_stepsize_ = should_reinitialize_stepsize;
            }

            virtual ~Tracker() = default;

            /// \brief Get the currently set tracking tolerance.
            auto TrackingTolerance() const
            {
                return this->template Get<TrackerConfig>().tracking_tolerance;
            }

            /// \brief The number of digits tracking to the current tolerance demands, condition
            /// number notwithstanding.  Derived on demand rather than cached at set time, so it
            /// cannot go stale behind a setting written through the ordinary config surface.
            unsigned DigitsTrackingTolerance() const
            {
                return NumTraits<double>::TolToDigits(TrackingTolerance());
            }

            /// \brief Get the currently set infinite-truncation (path) threshold.
            auto InfiniteTruncationTolerance() const
            {
                return this->template Get<TrackerConfig>().path_truncation_threshold;
            }

        private:

            // convert the base tracker into the derived type.
            const D& AsDerived() const
            {
                return static_cast<const D&>(*this);
            }

            /**
            \brief Set up initialization of the internals for tracking a path.

            \param start_time The time at which to start tracking.
            \param end_time The time to which to track.
            \param start_point The point from which to start tracking.
            */
            virtual
            SuccessCode TrackerLoopInitialization(ComplexT const& start_time, ComplexT const& end_time, Vec<ComplexT> const& start_point) const = 0;


            /**
            \brief Check internal state for whether tracking should continue.

            \return Code for whether to go on.  Tracking will terminate if the returned value is not Success.
            */
            virtual
            SuccessCode PreIterationCheck() const = 0;

            /**
            \brief A single iteration of the tracker loop.

            \return Whether the tracker loop was successful or not.  Incrementing of counters for the base class happens automatically.
            */
            virtual
            SuccessCode TrackerIteration() const = 0;

            /**
            \brief Copy the solution from whatever internal variable it is stored in, into the output variable.

            \param solution_at_endtime The output variable into which to copy the final solution.
            */
            virtual
            void CopySolution(Vec<ComplexT> & solution_at_endtime) const = 0;

            // virtual
            // void CopySolution(Vec<complex_dbl> & solution_at_endtime) const = 0;


        protected:





            /// \brief Check, at a given complex type, whether the current space value exceeds the truncation threshold.
            /// \tparam ComplexT The complex number type at which to perform the check.
            /// \return SuccessCode::GoingToInfinity if the infinity norm of the dehomogenized point exceeds the threshold, else SuccessCode::Success.
            ///
            /// The system renders the verdict, so that this threshold, the endgame's
            /// `Security::max_norm` and the post-processing `endpoint_finite_threshold` are the same
            /// question asked with three different amounts of patience -- and so that a system which
            /// has declared some of its coordinates auxiliary is not truncated on one of them (b2#403).
            /// The measurement is the infinity norm, the largest coordinate, as Bertini 1 does: with
            /// the 2-norm a point of n coordinates each just under the threshold was truncated once
            /// sqrt(n) carried the norm over it (b2#404).
            template <typename ComplexT>
            SuccessCode CheckGoingToInfinity() const
            {
                if (!GetSystem().IsFinite(std::get<Vec<ComplexT> >(current_space_), InfiniteTruncationTolerance()))
                    return SuccessCode::GoingToInfinity;
                else
                    return SuccessCode::Success;
            }



            /**
            \brief Function to be called before exiting the tracker loop.
            */
            virtual
            void PostTrackCleanup() const
            {}

            /**
            \brief Reset counters used during tracking.

            Your custom tracker type should almost certainly call this function.
            */
            virtual
            void ResetCounters() const = 0;




            /// \brief Reset the base-class step counters (successes, failures, consecutive runs, total) to zero.
            void ResetCountersBase() const
            {
                // reset a bunch of counters to 0.
                num_consecutive_successful_steps_ = 0;
                num_successful_steps_taken_ = 0;
                num_failed_steps_taken_ = 0;
                num_consecutive_failed_steps_ = 0;
            }

            /**
            \brief Forget the latest step of the track before: a track that has taken no step has no
            step increment and no step metadata.

            Every TrackerLoopInitialization calls this before it sends Initializing, so that what an
            observer reads at the start of a track is the track's own (ADR-0071): each field of the
            step metadata is NaN (NotComputed) and the step increment has a NaN part, as values no
            step of this track has computed.
            */
            void ForgetTheLatestStep() const
            {
                last_step_ = StepMetadata{};
                delta_t_ = StepIncrementNotComputed();
            }

            /// \brief The step increment before a step has computed one: a complex number with a NaN
            /// part.  Made from two NaNs; a multiprecision complex keeps the real part's NaN and
            /// sets the imaginary part to 0, so a reader asks whether either part is NaN.
            static ComplexT StepIncrementNotComputed()
            {
                return ComplexT(NotComputed<RealT>(), NotComputed<RealT>());
            }


            /**
            \brief Increment and reset counters after a successful TrackerIteration()

            Your custom override, if provided, should almost certainly call this function.
            */
            void IncrementBaseCountersSuccess() const
            {
                num_successful_steps_taken_++;
                num_successful_steps_cumulative_++;
                num_consecutive_successful_steps_++;
                if (step_lands_on_end_)
                    current_time_ = endtime_;   // the end time as given, not the sum of the steps
                else
                    current_time_ += delta_t_;
                num_consecutive_failed_steps_ = 0;
            }


            /**
            \brief Whether the next step goes all the way to the end time.

            It does when what is left is at most a step, which then lands exactly on the end time (section 2.3 of \cite AMP2).  It does too when a full step would leave
            less than the smallest step the tracker can resolve: a remainder that small is what
            rounding leaves after steps that divide the interval, and as a step of its own it is
            smaller than the precision can tell apart from the time it starts at.  That smallest
            step is TimeSafetyDigits digits above the precision's resolution of the times involved,
            \f$10^{s-P} \max(|t|, |t_{end}|)\f$ at P digits with s = TimeSafetyDigits.  It is judged
            by the size of the times, not by the time left to go: the two agree for a track ending
            at 0, where it is AMP's minimum step (section 4 of \cite AMP1), and only the size of the times says
            what rounding can do to a track that ends anywhere else (b2#617).

            The landing step is longer than the step size by at most that remainder.
            */
            bool NextStepReachesEnd() const
            {
                using std::abs;
                BaseRealT const remaining = abs(endtime_ - current_time_);
                BaseRealT const step = abs(current_stepsize_);
                if (remaining <= step)
                    return true;
                BaseRealT const left_after_step = remaining - step;
                if (left_after_step >= step)   // more than a step would be left: a real remainder
                    return false;
                BaseRealT scale = abs(current_time_);
                BaseRealT const end_size = abs(endtime_);
                if (end_size > scale)
                    scale = end_size;
                using std::pow;
                return left_after_step <= scale * pow(BaseRealT(10), TimeSafetyDigits - static_cast<int>(Precision()));
            }


            /**
            \brief The time a step from \p current_time by \p delta_t reaches: the end time itself
            on the step that lands there (NextStepReachesEnd), so the corrector solves at the end
            time as given rather than at a sum that rounding may leave short of it.

            \tparam C The complex type the step is computed in.
            \param current_time The time the step starts at.
            \param delta_t The step.
            \return The time to correct at.
            */
            template<typename C>
            C TimeAfterStep(C const& current_time, C const& delta_t) const
            {
                if (step_lands_on_end_)
                    return C(endtime_);
                return current_time + delta_t;
            }

            /// \brief Hook invoked after a successful tracker iteration; derived types update their own state here.
            virtual
            void OnStepSuccess() const = 0;


            /**
            \brief Increment and reset counters after a failed TrackerIteration()

            Your custom override, if provided, should almost certainly call this function.
            */
            void IncrementBaseCountersFail() const
            {
                num_consecutive_successful_steps_=0;
                num_failed_steps_taken_++;
                num_failed_steps_cumulative_++;
                num_consecutive_failed_steps_++;
            }


            /// \brief Hook invoked after a failed tracker iteration; derived types update their own state here.
            virtual
            void OnStepFail() const = 0;

            /**
            \brief Check whether the path is going to infinity, as it tracks.

            This check is necessary because a homotopy may be malformed, or may have encountered a probability-0 event.  That it is a 0 probability event is why this check is disable-able via a toggle.
            */
            virtual
            SuccessCode CheckGoingToInfinity() const = 0;

            /// \brief Hook invoked when a path is truncated for going to infinity; derived types react here.
            virtual
            void OnInfiniteTruncation() const = 0;


            std::reference_wrapper<const System> tracked_system_; ///< Reference to the system being tracked.

            bool infinite_path_truncation_ = true; ///< Whether should check if the path is going to infinity while tracking.  On by default.
            bool reinitialize_stepsize_ = true; ///< Whether should re-initialize the stepsize with each call to Trackpath.  On by default.
            std::optional<complex_mp> log_polar_center_; ///< If set, the path variable is w = log(t - c) about this c.  \see SetLogPolarCenter

            // tracking the numbers of things
            // zeroed here as well as in ResetCountersBase: that reset runs at the top of
            // TrackPath, so until a path has been tracked these would otherwise be read
            // uninitialized -- NumTotalStepsTaken() on a fresh tracker returned whatever
            // was in the memory
            mutable unsigned num_successful_steps_taken_ = 0;  ///< The number of successful steps taken so far.
            mutable unsigned num_consecutive_successful_steps_ = 0; ///< The number of CONSECUTIVE successful steps taken in a row.
            mutable unsigned num_consecutive_failed_steps_ = 0; ///< The number of CONSECUTIVE failed steps taken in a row.
            mutable unsigned num_failed_steps_taken_ = 0; ///< The total number of failed steps taken.
            mutable unsigned num_successful_steps_cumulative_ = 0; ///< Successful steps since ResetCumulativeStepCounts, across TrackPath calls.
            mutable unsigned num_failed_steps_cumulative_ = 0; ///< Failed steps since ResetCumulativeStepCounts, across TrackPath calls.
            mutable std::optional<std::chrono::steady_clock::time_point> wall_clock_deadline_; ///< Give up between steps once this passes; none by default.


            // configuration for tracking
            //
            // predictor and corrector are held BY VALUE so that copying a tracker
            // deep-copies them.  (They were previously shared_ptr, which made every
            // tracker copy share one predictor/corrector with its source — unusable
            // from multiple threads.)  Both hold only work buffers and settings; they
            // store no reference to the System, so plain memberwise copy is correct.
            // They are mutable for the same reason as the state members above: they
            // hold scratch space mutated during the logically-const TrackPath.
            mutable predict::ExplicitRKPredictor predictor_; ///< The predictor to use while tracking.

            mutable correct::NewtonCorrector corrector_;  ///< The Newton corrector used to refine predicted points.



            unsigned digits_final_ = 0; ///< The number of digits to track to, due to being in endgame zone.

            mutable ComplexT endtime_; ///< The time we are tracking to.
            mutable ComplexT current_time_; ///< The current time.
            mutable ComplexT delta_t_ = StepIncrementNotComputed(); ///< The increment in time of the step being taken or the latest step.  It has a NaN part until a step of this track computes it.
            mutable bool step_lands_on_end_ = false; ///< Whether the step being taken lands on endtime_; TrackPath sets it before every step (NextStepReachesEnd).
            mutable RealT current_stepsize_; ///< The current stepsize.


            // permanent temporaries
            mutable RealT next_stepsize_; ///< The next stepsize.
            mutable SuccessCode step_success_code_; ///< The code for step success.



            mutable unsigned num_steps_since_last_condition_number_computation_; ///< How many steps have passed since the most recent condition number estimate.
            mutable unsigned num_successful_steps_since_stepsize_increase_; ///< How many successful steps have been taken since increased stepsize.

            using TupOfVec = typename NeededTypes::ToTupleOfVec;  ///< A tuple of complex vectors, one per numeric type the tracker uses.
            using TupOfReal = typename NeededTypes::ToTupleOfReal;  ///< A tuple of real vectors, one per numeric type the tracker uses.

            mutable TupOfVec current_space_; ///< The current space value.
            mutable TupOfVec tentative_space_; ///< After correction, the tentative next space value
            mutable TupOfVec temporary_space_; ///< After prediction, the tentative next space value.


            /// Metadata from the most recent predict or correct step (norms, condition number,
            /// size proportion, error estimate, norm of the Newton step).  Filled by the
            /// predictor/corrector via their StepMetadata out-parameter.  Each field is NaN until
            /// a step of this track computes it (ForgetTheLatestStep).
            mutable StepMetadata last_step_;




            public:


            /// \brief Get the condition-number estimate from the most recent predict/correct step.
            /// NaN until a step of this track has computed it.
            NumErrorT LatestConditionNumber() const
            {
                return this->last_step_.condition_number_estimate;
            }


            /// \brief Get the error estimate from the most recent predict/correct step.
            /// NaN until an adaptive-precision prediction by an embedded method has computed it in
            /// this track, so always NaN for a fixed-precision tracker, which computes none.
            NumErrorT LatestErrorEstimate() const
            {
                return this->last_step_.error_estimate;
            }


            /// \brief Get the norm of the Newton step from the most recent predict/correct step.
            /// NaN until a corrector has computed it in this track.
            NumErrorT LatestNormOfStep() const
            {
                return this->last_step_.norm_delta_z;
            }

            /// \brief Turn the going-to-infinity path truncation check on or off.
            void SetInfiniteTruncation(bool b)
            {
                infinite_path_truncation_ = b;
            }

            /// \brief Query whether the going-to-infinity path truncation check is enabled.
            auto InfiniteTruncation()
            {
                return infinite_path_truncation_;
            }

            /// \brief Get the number of variables in the system being tracked.
            unsigned NumVariables() const
            {
                return static_cast<unsigned>(GetSystem().NumVariables());
            }

            /// \brief Get the current time value of the track, in the tracker's own path variable.  \see TimeOnPath
            auto CurrentTime() const
            {
                return current_time_;
            }

            /**
            \brief Say that this tracker's path variable is log-polar time about a center c.

            The tracker tracks in w = log(t - c), on a homotopy H(x, c + e^w) (the Cauchy endgame
            goes around its circles this way, ADR-0098).  Tracking is unchanged; what changes is how
            the tracker reports time to the path: TimeOnPath and ToPathTime give t = c + e^w.
            \param center The center c.
            */
            void SetLogPolarCenter(complex_mp const& center)
            {
                log_polar_center_ = center;
            }

            /// \brief Say that this tracker's path variable is the path's own time t (the default).
            void ClearLogPolarCenter()
            {
                log_polar_center_.reset();
            }

            /// \brief The center c if this tracker's path variable is log-polar time w = log(t - c), else nothing.
            std::optional<complex_mp> const& LogPolarCenter() const
            {
                return log_polar_center_;
            }

            /**
            \brief A time in this tracker's path variable, as a time on the path.

            The time itself, unless the path variable is log-polar time about c, in which case
            c + e^w.  Observers recording a path read time through this (or TimeOnPath), so a path
            tracked partly in w reads as one path in t.
            \param tracker_time A time in the tracker's path variable.
            \return The same moment as a time on the path.
            */
            template<typename T>
            T ToPathTime(T const& tracker_time) const
            {
                if (!log_polar_center_)
                    return tracker_time;
                using std::exp;
                if constexpr (std::is_same<T, complex_dbl>::value)
                    return complex_dbl(*log_polar_center_) + exp(tracker_time);
                else
                {
                    T center(*log_polar_center_);
                    bertini::Precision(center, bertini::Precision(tracker_time));
                    return center + exp(tracker_time);
                }
            }

            /// \brief The current time on the path: CurrentTime, mapped by ToPathTime.
            ComplexT TimeOnPath() const
            {
                return ToPathTime(current_time_);
            }

            /// \brief Get the current time-step increment (delta t).  It has a NaN part until a step
            /// of this track has computed it.
            auto DeltaT() const
            {
                return delta_t_;
            }

            /// \brief Get the current step size.
            auto CurrentStepsize() const
            {
                return current_stepsize_;
            }


            /// \brief Get the current space point of the track (in the derived tracker's working type).
            virtual Vec<ComplexT> CurrentPoint() const = 0;

            /**
            \brief The tangent to the path at the current point: dx/d(path variable), in the tracker's own variable.

            The solution of J dx = -H_s at the current point and time, s being the tracker's path
            variable (t, or w for a tracker in log-polar time).  A drawing joins recorded points by
            the cubic that matches the points and these tangents (dense output); a tangent in w is
            converted to t by dx/dt = (dx/dw) / (t - c).

            Computed when asked, at the tracker's current precision: one evaluation of the homotopy
            and one linear solve.  It evaluates at the point and time the tracker's next prediction
            starts from, at its precision, so asking does not change what the tracker computes.
            */
            virtual Vec<ComplexT> CurrentTangent() const = 0;

            /// \brief The tangent at a point and time of the tracked homotopy, at the numbers' own type.  \see CurrentTangent
            /// \param point The space point.
            /// \param time The time, in the tracker's path variable.
            /// \return dx/d(path variable) at (point, time).
            template<typename T>
            Vec<T> TangentAt(Vec<T> const& point, T const& time) const
            {
                Mat<T> const J = GetSystem().Jacobian(point, time);
                Vec<T> const ds = GetSystem().TimeDerivative(point, time);
                return -(J.partialPivLu().solve(ds));
            }


            /// \brief Get the working precision of the tracker, in digits.
            virtual unsigned Precision() const = 0;
        };



    } // re: namespace tracking
} // re: namespace bertini


#endif
