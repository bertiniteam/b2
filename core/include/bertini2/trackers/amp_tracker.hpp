//This file is part of Bertini 2.
//
//amp_tracker.hpp is free software: you can redistribute it and/or modify
//it under the terms of the GNU General Public License as published by
//the Free Software Foundation, either version 3 of the License, or
//(at your option) any later version.
//
//amp_tracker.hpp is distributed in the hope that it will be useful,
//but WITHOUT ANY WARRANTY; without even the implied warranty of
//MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
//GNU General Public License for more details.
//
//You should have received a copy of the GNU General Public License
//along with amp_tracker.hpp.  If not, see <http://www.gnu.org/licenses/>.
//
// Copyright(C) Bertini2 Development Team
//
// See <http://www.gnu.org/licenses/> for a copy of the license,
// as well as COPYING.  Bertini2 is provided with permitted
// additional terms in the b2/licenses/ directory.

/**
\file amp_tracker.hpp

\brief

\brief Contains the AMPTracker type, and necessary functions.
*/

#ifndef BERTINI_AMP_TRACKER_HPP
#define BERTINI_AMP_TRACKER_HPP

#include <algorithm>
#include <assert.h>
#include <cmath>
#include <optional>

#pragma once

#include "bertini2/trackers/base_tracker.hpp"
#include "bertini2/common/numerical_error.hpp"


namespace bertini{

    namespace tracking{


        using std::max;
        using std::min;
        using std::pow;

        using bertini::max;

        /**
        The minimum time that can be represented effectively using a given precision

        \param precision The number of digits you want to use
        \param time_to_go The duration of remaining time to track
        \param safety_digits A buffer of extra digits to use

        \return The smallest permissible stepsize

        \todo This function has a hardcoded value which should be replaced
        */
        inline
        real_mp MinTimeForCurrentPrecision(unsigned precision, real_mp const& time_to_go, int safety_digits = TimeSafetyDigits)
        {
            real_mp t = pow( real_mp(10), safety_digits-long(precision)) * time_to_go;
            if (precision==DoublePrecision() && t<1e-150)
                return real_mp("1e-150");
            else
                return t;
        }

        /**
        \brief Just another name for MinTimeForCurrentPrecision

        \param precision The number of digits you want to use
        \param time_to_go The duration of remaining time to track
        \param safety_digits A buffer of extra digits to use

        \return The smallest permissible stepsize
        */
        inline
        real_mp MinStepSizeForPrecision(unsigned precision, real_mp const& time_to_go, int safety_digits = TimeSafetyDigits)
        {
            return MinTimeForCurrentPrecision(precision, time_to_go, safety_digits);
        }


        /**
         \brief Compute the cost function for arithmetic versus precision.

         From \cite AMP2, \f$C(P)\f$.  As currently implemented, this is
         \f$ 101.47 + 1.59 P \f$, where P is the precision in decimal digits.

         This function tells you the relative cost of arithmetic at a given precision,
         relative to \c std::complex<double> (the double-precision tracker's scalar type).

         Calibrated by benchmarking three operations representative of path tracking
         (dot product / SLP evaluation, dense matvec, LU factorization+solve) using
         GNU MPC (\c complex_mp) vs \c std::complex<double> on modern hardware.
         See \c tuning/arithmetic_cost.cpp for the methodology and compile instructions.

         The paper \cite AMP2 reports \f$C(P) = 10.35 + 0.04 P_\mathrm{bits}\f$ (measured on
         a 2009 Opteron 250).  Converting to decimal digits gives \f$10.35 + 0.13 P\f$, which
         was the previous value here.  The ~12x increase in the intercept on modern hardware
         reflects AVX2 vectorization of double-precision arithmetic that MPC cannot exploit.

         \param precision An integral number of decimal digits
         \return A double indicating how expensive arithmetic at a given precision is.  1 is the base-line for double-precision.
        */
        inline
        double ArithmeticCost(unsigned precision)
        {
            if (precision==DoublePrecision())
                return 1;
            else
                return 101.47 + 1.59 * precision;
        }




        /**
         \brief Compute a stepsize satisfying AMP Criterion B with a given precision

         \param precision The current working precision
         \param digits_B The number of digits from Criterion B
         \param num_newton_iterations The number of remaining newton iterations allowed in the correction
         \param predictor_order The order of the predictor

         \return The stepsize

         \todo Remove the default value of the predictor order, as that seems weird to have
        */
        template<typename RealT>
        inline RealT StepsizeSatisfyingCriterionB(unsigned precision,
                                        unsigned digits_B,
                                        unsigned num_newton_iterations,
                                        unsigned predictor_order = 0)
        {
            return pow(RealT(10), -(static_cast<int>(digits_B) - static_cast<int>(precision))
                                   * static_cast<int>(num_newton_iterations) / (predictor_order+1.0));
        }


        /**
        \brief ceil(log10(x)), or ceil(-log10(x)) if negate, for positive x: the same integer MPFR's log10 at
        x's precision gives, computed in double whenever that integer is certain.

        A digit count is an integer, so the logarithm matters only through its ceiling.  The double
        log10 of x rounded to double, and MPFR's log10 of x at x's precision (at least DoublePrecision()
        digits), differ by less than 1e-12 for every normal double x (|log10 x| <= 308; rounding x to
        double moves its log by 5e-17, a double log10 is within a few units of roundoff of the result,
        and so is MPFR's at 53 bits or more).  So when the double value is
        farther than 1e-9 from an integer, its ceiling is the one MPFR's would give, and that is almost
        always.  Within 1e-9 of an integer -- x within about 2e-9 of a power of ten -- the ceiling can
        turn on the last bits of the computation, and it is computed by MPFR, as before.  The values
        that land there recur bit for bit: the default largest step, 1/10 at the working precision, is
        one of the candidates on most steps (MPFR's log10 of it is exactly -1 at every precision, since
        rounding 1/10 to p bits moves its logarithm by less than half a unit in the last place of 1).  So the last such value and its ceiling are remembered per thread, and
        reused when the same value comes again at the same thread precision and precision options.

        \param x The positive number.
        \param negate Whether to take ceil(-log10(x)) rather than ceil(log10(x)).
        \return The ceiling, or nothing if x is not positive or not a finite double (the caller then
        computes the whole expression as before).
        */
        inline
        std::optional<long> CeilOfLog10(real_mp const& x, bool negate)
        {
            const double x_double = static_cast<double>(x);
            if (!(x_double > 0) || !std::isfinite(x_double) || !std::isnormal(x_double))
                return std::nullopt;
            const double log_double = negate ? -std::log10(x_double) : std::log10(x_double);
            if (std::abs(log_double - std::nearbyint(log_double)) > 1e-9)
                return static_cast<long>(std::ceil(log_double));

            struct Remembered
            {
                real_mp x;                     ///< The last value computed by MPFR.
                bool negate = false;           ///< Whether that was ceil(-log10) rather than ceil(log10).
                unsigned thread_precision = 0; ///< The thread precision it was computed at (0: none yet).
                boost::multiprecision::variable_precision_options options{}; ///< The thread's precision options then.
                long ceiling = 0;              ///< Its ceiling.
            };
            thread_local Remembered last;
            const unsigned thread_precision = real_mp::thread_default_precision();
            const auto options = real_mp::thread_default_variable_precision_options();
            auto const* a = last.x.backend().data();
            auto const* b = x.backend().data();
            if (last.thread_precision == thread_precision && last.options == options && last.negate == negate
                && mpfr_get_prec(a) == mpfr_get_prec(b) && mpfr_equal_p(a, b))
                return last.ceiling;

            const long ceiling = negate ? ceil(-log10(x)).convert_to<long>() : ceil(log10(x)).convert_to<long>();
            mpfr_set_prec(last.x.backend().data(), mpfr_get_prec(b));
            mpfr_set(last.x.backend().data(), b, MPFR_RNDN);
            last.negate = negate;
            last.thread_precision = thread_precision;
            last.options = options;
            last.ceiling = ceiling;
            return ceiling;
        }

        /**
        \brief Rule B's precision floor credited with the smallest allowed step,
        ceil(base - p_plus_1 * (-log10(min_stepsize)) / N): the same integer as with MPFR's log10, computed in
        double whenever that integer is certain (as CeilOfLog10: the argument moves by less than
        p_plus_1 / N times 1e-12 between the two, so a value farther than p_plus_1 / N times 1e-9 from an
        integer has the same ceiling either way; otherwise the expression is computed as before).

        \param base Rule B's requirement, before the credit.
        \param p_plus_1 The predictor's order plus one.
        \param N The maximum number of Newton iterations.
        \param min_stepsize The smallest step allowed.
        \return The floor, in digits.
        */
        inline
        int StepCreditedDigitsB(double base, double p_plus_1, unsigned N, real_mp const& min_stepsize)
        {
            const double x = static_cast<double>(min_stepsize);
            if (x > 0 && std::isnormal(x))
            {
                const double argument = base - p_plus_1 * (-std::log10(x)) / N;
                if (std::isfinite(argument)
                    && std::abs(argument - std::nearbyint(argument)) > 1e-9 * std::max(1.0, p_plus_1 / N))
                    return static_cast<int>(std::ceil(argument));
            }
            return static_cast<int>(ceil( base - p_plus_1 * double(-log10(min_stepsize)) / N ));
        }

        /**
        \brief The minimum number of digits based on a log10 of a stepsize.

        \param log_of_stepsize log10 of a stepsize
        \param time_to_go How much time you have left to track.
        \param safety_digits A buffer of extra digits to use, over the computed min.  Yes, this is added in, in this function.

        \return An integral number of necessary digits to use
        */
        inline
        unsigned MinDigitsForLogOfStepsize(real_mp const& log_of_stepsize, real_mp const& time_to_go, unsigned safety_digits = 3)
        {
            return (ceil(log_of_stepsize) + ceil(log10(abs(time_to_go))) + safety_digits).convert_to<unsigned>();
        }

        /**
         \brief For a given range of stepsizes under consideration, gives the minimum number of digits

         \param min_stepsize The smallest stepsize under consideration
         \param max_stepsize The largest stepsize under consideration
         \param time_to_go How much time is left to track.
         \return The min number of digits.

        This function assumes you are going to time=0, or that you have taken care of that difference.  That is, time_to_go should be a duration, not the current time, unless you are tracking to t=0, in which case current time is the duration left to go.  Dig it?
        */
        inline
        unsigned MinDigitsForStepsizeInterval(real_mp const& min_stepsize, real_mp const& max_stepsize, real_mp const& time_to_go)
        {
            // The same integers as the MPFR expression below, found without MPFR's log10 almost always
            // (it was 14% of tracking time in double precision; see CeilOfLog10).
            const auto time_part = CeilOfLog10(time_to_go, false);   // log10(|t|) = log10(t) for t > 0; else the fallback
            const auto min_part = CeilOfLog10(min_stepsize, true);
            const auto max_part = CeilOfLog10(max_stepsize, true);
            if (time_part && min_part && max_part)
            {
                const long digits = std::max(*min_part, *max_part) + *time_part + 3;
                if (digits >= 0)
                    return static_cast<unsigned>(digits);
            }
            return max(MinDigitsForLogOfStepsize(-log10(min_stepsize),time_to_go),
                       MinDigitsForLogOfStepsize(-log10(max_stepsize),time_to_go));
        }

        /**
         \brief Bertini 1's precision-decrease hysteresis margin (from B1's \c AMP2_update).

         The number of EXTRA digits a criterion must clear below the current precision before it is
         allowed to actually lower the working precision.  This prevents precision thrashing and
         replaces a consecutive-successful-steps counter with a stateless, precision-derived margin.

         B1 uses <tt>(currPrec_bits/32)*2</tt> ~ 2 digits per 32-bit precision packet (~20% slack).  In
         b2 precision is carried in decimal digits with packet size \c PrecisionIncrement(), so the
         faithful analog is <tt>(digits/PrecisionIncrement())*2</tt>.  Double precision gets no margin.
        */
        inline
        unsigned ExtraDigitsBeforePrecisionDecrease(unsigned current_precision)
        {
            if (current_precision <= DoublePrecision())
                return 0;
            return (current_precision / PrecisionIncrement()) * 2;
        }

        /**
         \brief Apply B1's precision-decrease hysteresis to one digits requirement (B1 \c AMP2_update).

         If \p digits_required would permit precision to drop below the current precision, demand \p extra
         additional digits before allowing the drop, and never raise the requirement above \p current_digits
         (a requirement that suggests a decrease must not be turned into a request for an increase).
        */
        inline
        void ApplyPrecisionDecreaseMargin(int & digits_required, unsigned current_digits, unsigned extra)
        {
            if (digits_required < static_cast<int>(current_digits))
            {
                digits_required += static_cast<int>(extra);
                if (digits_required > static_cast<int>(current_digits))
                    digits_required = static_cast<int>(current_digits);
            }
        }


        /**
         \brief Compute precision and stepsize minimizing the ArithmeticCost() of tracking.

         For a given range of precisions, an old stepsize, and a maximum stepsize, the Cost of tracking is computed, and a minimizer found.

         This function is used in the AMPTracker tracking loop, both in case of successful steps and in Criterion errors.


         \param[out] new_precision The minimizing precision.
         \param[out] new_stepsize The minimizing stepsize.
         \param[in] min_precision The minimum considered precision.
         \param[in] min_stepsize The minimum permitted stepsize.
         \param[in] max_precision The maximum considered precision.
         \param[in] max_stepsize The maximum permitted stepsize.
         \param[in] digits_B The number of digits required, according to CriterionB from \cite AMP1, \cite AMP2
         \param[in] num_newton_iterations The number of allowed Newton corrector iterations.
         \param[in] predictor_order The order of the predictor being used.  This is the order itself, not the order of the error estimate.

         \see ArithmeticCost
        */
        template<typename RealT>
        void MinimizeTrackingCost(unsigned & new_precision, RealT & new_stepsize,
                          unsigned min_precision, RealT const& min_stepsize,
                          unsigned max_precision, RealT const& max_stepsize,
                          unsigned digits_B,
                          unsigned num_newton_iterations,
                          unsigned predictor_order = 0)
        {
            double min_cost = Eigen::NumTraits<double>::highest();

            unsigned minimizing_precision = 0; // initialize to an impossible value.

            // a few casts so that we can work in double precision, because doing this in multiprec sucks
            double min_stepsize_lowprec = static_cast<double>(min_stepsize);
            double max_stepsize_lowprec = static_cast<double>(max_stepsize);

            auto minimizer_routine =
                [&min_cost, &minimizing_precision, digits_B, num_newton_iterations, predictor_order, min_stepsize_lowprec, max_stepsize_lowprec](unsigned p)
                {
                    double criterion_b_stepsize = StepsizeSatisfyingCriterionB<double>(p, digits_B, num_newton_iterations, predictor_order);
                    if (criterion_b_stepsize < min_stepsize_lowprec)
                        return; // precision too low to satisfy min_stepsize constraint
                    double candidate_stepsize = min(criterion_b_stepsize, max_stepsize_lowprec);
                    using std::abs;
                    double current_cost = ArithmeticCost(p) / abs(candidate_stepsize);

                    if (current_cost < min_cost)
                    {
                        min_cost = current_cost;
                        minimizing_precision = p;
                    }
                };

            unsigned lowest_mp_precision_to_test = min_precision;

            if (min_precision<=DoublePrecision())
                minimizer_routine(DoublePrecision());


            if (lowest_mp_precision_to_test < LowestMultiplePrecision())
                lowest_mp_precision_to_test = LowestMultiplePrecision();
            else
                lowest_mp_precision_to_test = (lowest_mp_precision_to_test/PrecisionIncrement()) * PrecisionIncrement(); // use integer arithmetic to round.


            if (max_precision < LowestMultiplePrecision())
                max_precision = LowestMultiplePrecision();
            else
                max_precision = (max_precision/PrecisionIncrement()) * PrecisionIncrement(); // use integer arithmetic to round.

            for (unsigned p = lowest_mp_precision_to_test; p <= max_precision; p+=PrecisionIncrement())
                minimizer_routine(p);

            if (minimizing_precision==0){
                throw NumericalError("MinimizeTrackingCost failed to find a suitable stepsize and precision");
            }

            new_precision = minimizing_precision; // copy the computed value
            // next, because the above computed the new stepsize in double precision, which may be lowprec, we compute in full precision
            new_stepsize = max(
                               min(
                                    StepsizeSatisfyingCriterionB<RealT>(new_precision, digits_B, num_newton_iterations, predictor_order),
                                    max_stepsize
                                ),
                               min_stepsize
                               );
        }








        /**
        \class AMPTracker

        \brief Functor-like class for tracking paths on a system


        ## Explanation

        The bertini::AMPTracker class enables tracking using Adaptive Multiple Precision on an arbitrary square homotopy.

        The intended usage is to:

        1. Create a system, and instantiate some settings.
        2. Create an AMPTracker, associating it to the system you are going to solve or track on.
        3. Run AMPTracker::Setup and AMPTracker::PrecisionSetup, getting the settings in line for tracking.
        4. Repeatedly, or as needed, call the AMPTracker::TrackPath function, feeding it a start point, and start and end times.  The initial precision is that of the start point.

        Working precision and stepsize are adjusted automatically to get around nearby singularities to the path.  If the endpoint is singular, this may very well fail, as prediction and correction get more and more difficult with proximity to singularities.

        The TrackPath method is intended to allow the user to track to nonsingular endpoints, or to an endgame boundary, from which an appropriate endgame will be called.

        ## Some notes

        The AMPTracker has internal state.  That is, it stores the current state of the path being tracked as data members.  After tracking has concluded, these statistics may be extracted.  If you need additional accessors for these data, contact the software authors.

        The class additionally uses the Boost.Log library for logging.  At time of this writing, the trivial logger is being used.  As development continues we will move toward using a more sophisticated logging model.  Suggestions are welcome.

        This class, like the other Tracker classes, uses mutable members to store the current state of the tracker.  The tracking tolerances, settings, etc, remain constant throughout a track, but the internal state such as the current time or space values, will change.  You can also expect the precision of the tracker to differ after a certain calls, too.

        ## Example Usage

        Below we demonstrate a basic usage of the AMPTracker class to track a single path.

        The pattern is as described above: create an instance of the class, feeding it the system to be tracked, and some configuration.  Then, use the tracker to track paths of the system.

        \code{.cpp}
        DefaultPrecision(30); // set initial precision.  This is not strictly necessary.

        using namespace bertini::tracking;

        // 1. Create the system
        Var x = Variable::Make("x");
        Var y = Variable::Make("y");
        Var t = Variable::Make("t");

        System sys;

        VariableGroup v{x,y};

        sys.AddFunction(pow(x,2) + (1-t)*x - 1);
        sys.AddFunction(pow(y,2) + (1-t)*x*y - 2);
        sys.AddPathVariable(t);
        sys.AddVariableGroup(v);

        auto AMP = bertini::tracking::AMPConfigFrom(sys);

        //  2. Create the Tracker object, associating the system to it.
        bertini::tracking::AMPTracker tracker(sys);

        SteppingConfig stepping_preferences;
        NewtonConfig newton_preferences;

        // 3. Get the settings into the tracker
        tracker.Setup(Predictor::Euler,
                        real_mp("1e-5"),
                        real_mp("1e5"),
                        stepping_preferences,
                        newton_preferences);

        tracker.PrecisionSetup(AMP);

        //  4. Create a start and end time.  These are complex numbers.
        complex_mp t_start("1.0");
        complex_mp t_end("0");

        //  5. Create a start point, and container for the end point.
        Vec<complex_mp> start_point(2);
        start_point << complex_mp("1"), complex_mp("1.414");  // set the value of the start point.  This is Eigen syntax.

        Vec<complex_mp> end_point;

        // 6. actually do the tracking
        SuccessCode tracking_success = tracker.TrackPath(end_point,
                          t_start, t_end, start_point);

        // 7. and then onto whatever processing you are doing to the computed point.
        \endcode

        If this documentation is insufficient, please contact the authors with suggestions, or get involved!  Pull requests welcomed.

        ## Testing

        * Test suite driving this class: AMP_tracker_basics.
        * File: test/tracking_basics/tracker_test.cpp
        * Functionality tested: Can use an AMPTracker to track in various situations, including tracking on nonsingular paths.  Also track to a singularity on the square root function.  Furthermore test that tracking fails to start from a singular start point, and tracking fails if a singularity is directly on the path being tracked.

        */
        class AMPTracker : public Tracker<AMPTracker>
        {
            friend class Tracker<AMPTracker>;
        public:

            typedef Tracker<AMPTracker> Base;  ///< The base tracker type.
            typedef typename TrackerTraits<AMPTracker>::EventEmitterType EmitterType;  ///< The event-emitter type.


            /**
            \brief Construct an Adaptive Precision tracker, associating to it a System.
            */
            AMPTracker(class System const& sys) : Tracker(sys), current_precision_(DefaultPrecision())
            {
                WorkOutAutoBoundsIfTheSystemAllows();
            }


            /**
            \brief Give the tracker its config for adaptive precision.

            The config is kept as it is given, and that is what its identity in the records is
            made from.  The bounds it leaves auto are worked out from the tracker's system now, if
            that system allows it; see WorkOutAutoBounds.

            \param AMP_config The config.
            */
            void PrecisionSetup(AdaptiveMultiplePrecisionConfig const& AMP_config)
            {
                Base::template Set<PrecConf>(AMP_config);
                WorkOutAutoBoundsIfTheSystemAllows();
            }


            /**
            \brief Store one of the tracker's configs.  The config for adaptive precision is stored
            as PrecisionSetup stores it, so that its auto bounds are worked out and it is in force.

            \param config The config.
            */
            template<typename T>
            void Set(T const& config)
            {
                if constexpr (std::is_same<T, PrecConf>::value)
                    PrecisionSetup(config);
                else
                    Base::template Set<T>(config);
            }


            /**
            \brief Work out, from the system the tracker has now, the bounds its config leaves auto.

            A solver calls this when each solve starts, since the coefficient bound depends on
            the values the homotopy's parameters have for that solve.  The estimate evaluates the
            system at a random point, drawn from this thread's stream.

            SetSystem does not call it: a solver gives each thread a copy of this tracker and of
            its homotopy, and the copies must track with the bounds the solve worked out, not
            with bounds each thread drew for itself (ADR-0071).  A caller who gives a tracker
            another system calls this, or PrecisionSetup, afterwards.

            \throws UnsuitableSystem if an evaluation bound is auto and the system has no degree to
            work it out from.
            */
            void WorkOutAutoBounds()
            {
                adaptive_precision_in_force_ = Get<PrecConf>().WithAutoBoundsWorkedOutFrom(this->GetSystem());
            }


            /**
            \brief The config the tracker tracks with: the one it was given, with the bounds that
            were auto worked out from its system.

            \return The config, in which the three bounds the criteria read are numbers.
            \throws InvalidOperation if the auto bounds have not been worked out, because the
            system could not be evaluated when the tracker was given it or its config: call
            WorkOutAutoBounds once the system has its values, or choose the bounds.
            */
            AdaptiveMultiplePrecisionConfig const& AdaptivePrecisionInForce() const
            {
                if (!adaptive_precision_in_force_)
                    throw InvalidOperation("this adaptive-precision tracker's config leaves bounds auto, and they "
                        "have not been worked out from its system: an analytic system has no degree, and a "
                        "system with a parameter that has no value cannot be evaluated.  Call WorkOutAutoBounds "
                        "once the system has its values, or choose the bounds in the config");
                return *adaptive_precision_in_force_;
            }


            /**
            \brief Track with a config whose auto bounds were worked out elsewhere: by a solver,
            once for the paths along one homotopy, before this tracker is given that homotopy's values.

            \param with_bounds The tracker's config with every bound the criteria read a number
            (AdaptiveMultiplePrecisionConfig::WithAutoBoundsWorkedOutFrom).
            */
            void SetAdaptivePrecisionInForce(AdaptiveMultiplePrecisionConfig const& with_bounds)
            {
                adaptive_precision_in_force_ = with_bounds;
            }


            /**
            \brief Switch preservation of precision after tracking on / off

            When on, the tracker changes back to the precision it started the path at once tracking is done.  Off by default: the tracker ends at the precision the path ended at.
            */
            void PrecisionPreservation(bool should_preseve_precision)
            {
                preserve_precision_ = should_preseve_precision;
            }

            /**
            \brief Override the precision at which tracking starts.

            Pass a value to start tracking at that precision regardless of the start point's precision.
            Pass std::nullopt (or call with no argument) to use the start point's precision (default).
            The override holds for every later track until it is changed or cleared.

            \param p The precision, in digits, at which each track starts; DoublePrecision() starts in
                     double.  std::nullopt starts each track at its start point's precision.
            \throws InvalidArgument If \p p is below DoublePrecision(), which is the lowest
                    precision the tracker works at.
            */
            void SetStartPrecision(std::optional<unsigned> p = std::nullopt)
            {
                if (p && *p < DoublePrecision())
                    throw InvalidArgument("SetStartPrecision: " + std::to_string(*p)
                                          + " digits is below double precision ("
                                          + std::to_string(DoublePrecision())
                                          + " digits), the lowest precision the tracker works at");
                override_start_precision_ = p;
            }

            /**
            \brief The precision at which each track starts, if it overrides the start point's.

            \return The override set by SetStartPrecision, or std::nullopt when each track starts at
                    its start point's precision.
            */
            std::optional<unsigned> StartPrecision() const
            {
                return override_start_precision_;
            }


            virtual ~AMPTracker() = default;


            /// \brief Get the current space point, returned in multiprecision regardless of the working type.
            Vec<complex_mp> CurrentPoint() const override
            {
                if (this->Precision()==DoublePrecision())
                {
                    const auto& curr_vector = std::get<Vec<complex_dbl>>(this->current_space_);
                    Vec<complex_mp> returnme(NumVariables());
                    for (unsigned ii = 0; ii < NumVariables(); ++ii)
                    {
                        returnme(ii) = complex_mp(curr_vector(ii));
                    }
                    return returnme;
                }
                else
                    return std::get<Vec<complex_mp>>(this->current_space_);
            }

            /// \brief The tangent at the current point, computed in the precision the tracker is at.  \see Tracker::CurrentTangent
            Vec<complex_mp> CurrentTangent() const override
            {
                if (this->Precision()==DoublePrecision())
                {
                    auto const tangent = this->TangentAt(std::get<Vec<complex_dbl>>(this->current_space_),
                                                         complex_dbl(this->current_time_));
                    Vec<complex_mp> returnme(tangent.size());
                    for (Eigen::Index ii = 0; ii < tangent.size(); ++ii)
                        returnme(ii) = complex_mp(tangent(ii));
                    return returnme;
                }
                return this->TangentAt(std::get<Vec<complex_mp>>(this->current_space_), this->current_time_);
            }



        private:

            /**
            \brief Set up the internals of the tracker for a fresh start.

            Copies the start time, current stepsize, and start point.  Adjusts the current precision to match the precision of the start point.  Zeros counters.

            \param start_time The time at which to start tracking.
            \param end_time The time to which to track.
            \param start_point The space values from which to start tracking.
            */
            SuccessCode TrackerLoopInitialization(complex_mp const& start_time,
                                           complex_mp const& end_time,
                                           Vec<complex_mp> const& start_point) const override
            {
                initial_precision_ = override_start_precision_.value_or(bertini::Precision(start_point(0)));

                #ifndef BERTINI_DISABLE_ASSERTS
                assert(
                        (!preserve_precision_
                         ||
                         -log10(this->TrackingTolerance()) <= initial_precision_)
                         && "when tracking a path, either preservation of precision must be turned off (so precision can be higher at the end of tracking), or the initial precision must be high enough to support the resulting points to the desired tolerance"
                         );
                #endif

                this->ForgetTheLatestStep();
                ThreadPrecision(initial_precision_);
                // set up the master current time and the current step size

                current_time_ = start_time;
                current_time_.precision(initial_precision_);


                endtime_highest_precision_ = end_time;
                endtime_highest_precision_.precision(initial_precision_);

                endtime_ = end_time;
                endtime_.precision(initial_precision_);

                // The first step is built at THIS track's start precision, and the precision is set
                // after the assignment, never before it.  current_precision_ still holds wherever the
                // previous track ended, and an assignment takes its source's precision
                // (preserve_related_precision), so building it at current_precision_ rounded the
                // exact initial_step_size at the previous track's precision.  A track that starts in
                // double then rounded that a second time, to a double, and the last bit of its first
                // step -- and so its whole step sequence -- depended on which path the tracker had
                // tracked before: thread scheduling made the threaded solve irreproducible, and path
                // order made a serial solve depend on it (#378).
                if (reinitialize_stepsize_)
                {
                    real_mp segment_length = abs(start_time-end_time)/Get<Stepping>().min_num_steps;
                    SetStepSize(min(real_mp(FirstStepSize(), initial_precision_),segment_length));
                }
                current_stepsize_.precision(initial_precision_);

                // populate the current space value with the start point, in appropriate precision
                if (initial_precision_==DoublePrecision())
                    MultipleToDouble(start_point);
                else
                    MultipleToMultiple(initial_precision_, start_point);

                Precision(initial_precision_);

                ResetCounters();

                // sent once the tracker holds this track's start, so an observer reads nothing of the
                // track before, and before the refinement, whose changes of precision are the track's
                NotifyObservers(Initializing<AMPTracker,complex_mp>(*this,start_time, end_time, start_point));

                auto initial_refinement_code = InitialRefinement();

                #ifndef BERTINI_DISABLE_ASSERTS
                if (initial_precision_==DoublePrecision()){
                    PrecisionSanityCheck<complex_dbl>();
                }
                else{
                    PrecisionSanityCheck<complex_mp>();
                }
                #endif

                return initial_refinement_code;
            }





            void ResetCounters() const override
            {
                Tracker::ResetCountersBase();
                num_precision_decreases_ = 0;
                num_successful_steps_since_stepsize_increase_ = 0;
                num_successful_steps_since_precision_decrease_ = 0;
                // initialize to the frequency so guaranteed to compute it the first try
                num_steps_since_last_condition_number_computation_ = this->Get<Stepping>().frequency_of_CN_estimation;
            }

            /**
            \brief Run an initial refinement of the start point, to ensure in high enough precision to start.

            \return Whether initial refinement was successful.
            */
            SuccessCode InitialRefinement() const
            {
                SuccessCode initial_refinement_code = NewtonCorrectStoredPoint();
                if (initial_refinement_code!=SuccessCode::Success)
                {
                    do {
                        if (current_precision_ > Get<PrecConf>().maximum_precision)
                        {
                            NotifyObservers(SingularStartPoint<EmitterType>(*this));
                            return SuccessCode::SingularStartPoint;
                        }

                        if (current_precision_==DoublePrecision())
                            initial_refinement_code = RaisePrecisionAndRefine(LowestMultiplePrecision());
                        else
                            initial_refinement_code = RaisePrecisionAndRefine(current_precision_+PrecisionIncrement());
                    }
                    while (initial_refinement_code!=SuccessCode::Success);
                }
                return SuccessCode::Success;
            }




            /**
            \brief Ensure that number of steps, stepsize, and precision still ok.

            \return Success if ok to keep going, and a different code otherwise.
            */
            SuccessCode PreIterationCheck() const override
            {
                // The budget counts EVERY step, not only the successful ones -- see the
                // same check in FixedPrecisionTracker and issue #410.  This is the guard
                // that bounds a path whose steps fail without ever advancing.
                if (NumTotalStepsTaken() >= Get<Stepping>().max_num_steps)
                    return SuccessCode::MaxNumStepsTaken;
                if (current_stepsize_ < Get<Stepping>().min_step_size)
                    return SuccessCode::MinStepSizeReached;
                if (current_precision_ > Get<PrecConf>().maximum_precision)
                    return SuccessCode::MaxPrecisionReached;

                return SuccessCode::Success;
            }







            void PostTrackCleanup() const override
            {
                if (preserve_precision_)
                    Precision(initial_precision_);
                NotifyObservers(TrackingEnded<EmitterType>(*this));
            }

            /**
            \brief Copy from the internally stored current solution into a final solution.

            If preservation of precision is on, this function first returns to the initial precision.

            \param[out] solution_at_endtime The solution at the end time
            */
            void CopySolution(Vec<complex_mp> & solution_at_endtime) const override
            {

                // the current precision is the precision of the output solution point.
                if (current_precision_==DoublePrecision())
                {
                    unsigned num_vars = static_cast<unsigned>(GetSystem().NumVariables());
                    solution_at_endtime.resize(num_vars);
                    for (unsigned ii=0; ii<num_vars; ii++)
                        solution_at_endtime(ii) = complex_mp(std::get<Vec<complex_dbl> >(current_space_)(ii));
                }
                else
                {
                    unsigned num_vars = static_cast<unsigned>(GetSystem().NumVariables());
                    solution_at_endtime.resize(num_vars);
                    for (unsigned ii=0; ii<num_vars; ii++)
                    {
                        solution_at_endtime(ii) = std::get<Vec<complex_mp> >(current_space_)(ii);
                        solution_at_endtime(ii).precision(current_precision_);
                    }
                }
            }




            /**
            \brief Run an iteration of the tracker loop.

            Predict and correct, adjusting precision and stepsize as necessary.

            \return Success if the step was successful, and a non-success code if something went wrong, such as a linear algebra failure or AMP Criterion violation.
            */
            SuccessCode TrackerIteration() const override
            {
                if (current_precision_==DoublePrecision())
                    return TrackerIteration<complex_dbl>();
                else
                    return TrackerIteration<complex_mp>();
            }


            /**
            \brief Run an iteration of AMP tracking.

            \return SuccessCode indicating whether the iteration was successful.
            \tparam ComplexT The complex number type.
            \tparam RealT The real number type.
            */
            template <typename ComplexT>
            SuccessCode TrackerIteration() const // not an override, because it is templated
            {

                using RealT = typename Eigen::NumTraits<ComplexT>::Real;

                #ifndef BERTINI_DISABLE_ASSERTS
                assert(PrecisionSanityCheck<ComplexT>() && "precision sanity check failed.  some internal variable is not in correct precision");
                #endif

                NotifyObservers(NewStep<EmitterType>(*this));

                Vec<ComplexT>& predicted_space = std::get<Vec<ComplexT> >(temporary_space_); // this will be populated in the Predict step
                Vec<ComplexT>& current_space = std::get<Vec<ComplexT> >(current_space_); // the thing we ultimately wish to update
                ComplexT current_time = ComplexT(current_time_);
                ComplexT delta_t = ComplexT(delta_t_);

                #ifndef BERTINI_DISABLE_ASSERTS
                PrecisionSanityCheck<ComplexT>();
                #endif

                SuccessCode predictor_code = Predict<ComplexT, RealT>(predicted_space, current_space, current_time, delta_t);
                if (predictor_code==SuccessCode::MatrixSolveFailureFirstPartOfPrediction)
                {
                    NotifyObservers(FirstStepPredictorMatrixSolveFailure<EmitterType>(*this));
                    InitialMatrixSolveError();
                    return predictor_code;
                }
                else if (predictor_code==SuccessCode::MatrixSolveFailure)
                {
                    NotifyObservers(PredictorMatrixSolveFailure<EmitterType>(*this));
                    NewtonConvergenceError();// decrease stepsize, and adjust precision as necessary
                    return predictor_code;
                }
                else if (predictor_code==SuccessCode::HigherPrecisionNecessary)
                {
                    NotifyObservers(PredictorHigherPrecisionNecessary<EmitterType>(*this));
                    auto adj_code = AMPCriterionError<ComplexT>();
                    if (adj_code != SuccessCode::Success)
                        return adj_code;
                    return predictor_code;
                }


                NotifyObservers(SuccessfulPredict<AMPTracker, ComplexT>(*this, predicted_space));

                Vec<ComplexT>& tentative_next_space = std::get<Vec<ComplexT> >(tentative_space_); // this will be populated in the Correct step

                ComplexT tentative_next_time = this->TimeAfterStep(current_time, delta_t);

                SuccessCode corrector_code = Correct<ComplexT, RealT>(tentative_next_space,
                                                     predicted_space,
                                                     tentative_next_time);

                #ifndef BERTINI_DISABLE_ASSERTS
                assert(PrecisionSanityCheck<ComplexT>() && "precision sanity check failed.  some internal variable is not in correct precision");
                #endif

                if (corrector_code==SuccessCode::MatrixSolveFailure || corrector_code==SuccessCode::FailedToConverge)
                {
                    // handled alike, but the event says which failure it was (b2#647)
                    if (corrector_code==SuccessCode::MatrixSolveFailure)
                        NotifyObservers(CorrectorMatrixSolveFailure<EmitterType>(*this));
                    else
                        NotifyObservers(CorrectorFailedToConverge<EmitterType>(*this));
                    NewtonConvergenceError();
                    return corrector_code;
                }
                else if (corrector_code == SuccessCode::HigherPrecisionNecessary)
                {
                    NotifyObservers(CorrectorHigherPrecisionNecessary<EmitterType>(*this));
                    auto adj_code = AMPCriterionError<ComplexT>();
                    if (adj_code != SuccessCode::Success)
                        return adj_code;
                    return corrector_code;
                }
                else if (corrector_code == SuccessCode::GoingToInfinity)
                {
                    // there is no corrective action possible...
                    return corrector_code;
                }

                NotifyObservers(SuccessfulCorrect<AMPTracker, ComplexT>(*this, tentative_next_space));

                // copy the tentative vector into the current space vector;
                current_space = tentative_next_space;
                return AdjustAMPStepSuccess<ComplexT>();
            }


            /**
            Check whether the path is going to infinity.
            */
            SuccessCode CheckGoingToInfinity() const override
            {
                if (current_precision_ == DoublePrecision())
                    return Base::CheckGoingToInfinity<complex_dbl>();
                else
                    return Base::CheckGoingToInfinity<complex_mp>();
            }

            /**
            \brief Commit the next precision and stepsize, and adjust internals.
            */
            void UpdatePrecisionAndStepsize() const
            {
                SetStepSize(next_stepsize_);
                Precision(next_precision_);
            }







            /**
            \brief Increase stepsize or decrease precision, because of consecutive successful steps.

            \tparam ComplexT The complex number type.
            \tparam RealT The real number type.

            If the most recent step was successful, maybe adjust down precision and up stepsize.

            The number of consecutive successful steps is recorded as state in this class, and if this number exceeds a user-determined threshold, the precision or stepsize are allowed to favorably change.  If not, then precision can only go up or remain the same.  Stepsize can only decrease.  These changes depend on the AMP criteria and current tracking tolerance.

            \par Implementation note on the precision scan window

            The upper bound passed to MinimizeTrackingCost is \c maximum_precision (from
            AdaptiveMultiplePrecisionConfig), not \c current_precision_.  This is intentional
            and faithful to the paper (Bates, Hauenstein, Sommese, Wampler 2009, p. 8).

            MinimizeTrackingCost is a cost minimiser: it always returns the cheapest valid
            \f$(p, h)\f$ pair.  For well-conditioned paths it still selects double precision
            with a large stepsize, so widening the ceiling has no effect on the common case.

            The ceiling matters only when the path enters a harder region immediately after a
            successful step — for example, a condition-number spike at the new point pushes
            \c digits_B above \c current_precision_.  In that situation the minimum required
            precision for the <em>next</em> step genuinely exceeds the precision that was
            sufficient for the <em>last</em> step, and a ceiling of \c current_precision_
            would collapse the scan to a single candidate that fails criterion B, causing
            MinimizeTrackingCost to throw even though valid pairs exist at higher precision.

            The throw inside MinimizeTrackingCost remains semantically correct: it fires only
            when no valid pair exists anywhere in \f$[p_{\min}, p_{\max}]\f$, indicating that
            the path has entered a region that cannot be tracked at any supported precision.
            That is a genuine path failure, and is reported via
            SuccessCode::FailedToSelectPrecisionAndStepsize.
            */
            template <typename ComplexT>
            SuccessCode AdjustAMPStepSuccess() const
            {
                // This mirrors Bertini 1's AMP2_update: pick the cost-minimizing (precision, stepsize)
                // after a successful step.  Faithful-to-B1 points, two of which were previously wrong:
                //  (1) The rule-B precision requirement CREDITS THE STEP.  digits_B is the right-hand side
                //      of  P + (p+1)*xi/N > digits_B  (xi = -log10(stepsize)); the floor is therefore
                //      digits_B - (p+1)*(-log10(min_stepsize))/N, crediting the smallest allowed step, NOT
                //      the raw digits_B.  Without this credit a tiny step (large size_proportion in the
                //      roundoff regime) spuriously forced precision up.  B1: digits_B2 = ceil(P0 - eta_minSS/N).
                //  (2) Precision decrease (and stepsize increase) is gated by BOTH B1's StepsForIncrease
                //      consecutive-successful-steps counter AND the digits-margin hysteresis
                //      (ExtraDigitsBeforePrecisionDecrease).  The single StepsForIncrease setting
                //      (SteppingConfig::consecutive_successful_steps_before_stepsize_increase) governs both
                //      gates -- the old, duplicate AMP-config precision-decrease setting was removed.
                real_mp min_stepsize = current_stepsize_ * real_mp(Get<Stepping>().step_size_fail_factor, current_precision_);
                real_mp max_stepsize = min( current_stepsize_ * real_mp(Get<Stepping>().step_size_success_factor, current_precision_),  real_mp(Get<Stepping>().max_step_size, current_precision_));

                const unsigned steps_for_increase = Get<Stepping>().consecutive_successful_steps_before_stepsize_increase; // B1 StepsForIncrease

                if (num_successful_steps_since_stepsize_increase_ < steps_for_increase)
                    max_stepsize = current_stepsize_; // not enough successes in a row: disallow stepsize increase

                const unsigned N = Get<NewtonConfig>().max_num_newton_iterations;
                const unsigned predictor_order = predictor_.Order();
                const unsigned curr_digits = current_precision_;
                const unsigned extra = ExtraDigitsBeforePrecisionDecrease(curr_digits);

                // rule B, step-credited (credit the smallest allowed step = the most credit)
                int digits_B = StepCreditedDigitsB(double(B_RHS<ComplexT>()), predictor_order + 1.0, N, min_stepsize);
                int digits_C = static_cast<int>(DigitsC<ComplexT>());
                int digits_stepsize = static_cast<int>(MinDigitsForStepsizeInterval(min_stepsize, max_stepsize, abs(current_time_ - endtime_)));

                // each requirement may only lower precision if it clears the hysteresis margin
                ApplyPrecisionDecreaseMargin(digits_B, curr_digits, extra);
                ApplyPrecisionDecreaseMargin(digits_C, curr_digits, extra);
                ApplyPrecisionDecreaseMargin(digits_stepsize, curr_digits, extra);

                int min_digits = std::max({ static_cast<int>(this->DigitsTrackingTolerance()),
                                            static_cast<int>(digits_final_),
                                            digits_B, digits_C, digits_stepsize,
                                            static_cast<int>(DoublePrecision()) });
                unsigned min_precision = static_cast<unsigned>(min_digits); // >= DoublePrecision(), so non-negative

                // StepsForIncrease gate + safety cap: precision may only be lowered after enough successful
                // steps in a row and while under the decrease budget; otherwise hold the current precision.
                const bool decrease_allowed =
                    (num_successful_steps_since_precision_decrease_ >= steps_for_increase)
                    &&
                    (num_precision_decreases_ < Get<PrecConf>().max_num_precision_decreases);
                if (!decrease_allowed)
                    min_precision = max(min_precision, current_precision_);

                unsigned max_precision = Get<PrecConf>().maximum_precision;

                try {
                    MinimizeTrackingCost(next_precision_, next_stepsize_,
                                min_precision, min_stepsize,
                                max_precision, max_stepsize,
                                DigitsB<ComplexT>(), // RAW digits_B (=P0) for the stepsize relation, per B1 minimize_cost
                                N,
                                predictor_order);
                } catch (std::exception const& e) {
                    if (!IsNumericalError(e))
                        throw;
                    return SuccessCode::FailedToSelectPrecisionAndStepsize;
                }

                if ( (next_stepsize_ > current_stepsize_) || (next_precision_ < current_precision_) )
                    num_successful_steps_since_stepsize_increase_ = 0;
                else
                    ++num_successful_steps_since_stepsize_increase_;

                if (next_precision_ < current_precision_)
                {
                    ++num_precision_decreases_;
                    num_successful_steps_since_precision_decrease_ = 0;
                }
                else
                    ++num_successful_steps_since_precision_decrease_;

                UpdatePrecisionAndStepsize();
                return SuccessCode::Success;
            }



            void InitialMatrixSolveError() const
            {
                next_stepsize_ = current_stepsize_;

                if (current_precision_==DoublePrecision())
                    next_precision_ = LowestMultiplePrecision();
                else
                    next_precision_ = current_precision_+(1+num_consecutive_failed_steps_) * PrecisionIncrement();

                UpdatePrecisionAndStepsize();
            }

            /**
            \brief The convergence_error function from \cite AMP2.

            Adjust precision and stepsize due to Newton's method failure to converge in the maximum number of steps.

            Decrease stepsize, then increase precision until the new stepsize is greater than a precision-dependent minimum stepsize.

            This function is used in the AMPTracker loop, when Newton's method fails to converge.

            \see MinStepSizeForPrecision
            */
            void NewtonConvergenceError() const
            {
                next_precision_ = current_precision_;

                next_stepsize_ = real_mp(Get<Stepping>().step_size_fail_factor, Precision())*current_stepsize_;
                while (next_stepsize_ < MinStepSizeForPrecision(next_precision_, abs(current_time_ - endtime_)))
                {
                    if (next_precision_==DoublePrecision())
                        next_precision_=LowestMultiplePrecision();
                    else
                        next_precision_+=PrecisionIncrement();
                }

                UpdatePrecisionAndStepsize();
            }







            /**
            \brief Adjust step size and precision due to AMP Criterion violation

            This function adjusts internals to the tracker object.

            Precision is REQUIRED to increase at least one increment.  Stepsize is REQUIRED to decrease.

            \tparam ComplexT The complex number type.
            */
            template<typename ComplexT>
            SuccessCode AMPCriterionError() const
            {

                unsigned min_next_precision; // sure, i could use a trigraph here, but it'd be terrible
                if (current_precision_==DoublePrecision())
                    min_next_precision = LowestMultiplePrecision(); // precision increases
                else
                    min_next_precision = current_precision_ + (1+num_consecutive_failed_steps_)*PrecisionIncrement(); // precision increases


                real_mp min_stepsize = MinStepSizeForPrecision(current_precision_, abs(current_time_ - endtime_));
                real_mp max_stepsize = current_stepsize_ * real_mp(Get<Stepping>().step_size_fail_factor, current_precision_);  // Stepsize decreases.

                if (min_stepsize > max_stepsize)
                {
                    // stepsizes are incompatible, must increase precision
                    next_precision_ = min_next_precision;
                    // decrease stepsize somewhat less than the fail factor
                    next_stepsize_ = max(current_stepsize_ * (1+real_mp(Get<Stepping>().step_size_fail_factor, current_precision_))/2, min_stepsize);
                }
                else
                {
                    unsigned digits_B = DigitsB<ComplexT>(); // RAW digits_B (=P0); the stepsize relation in MinimizeTrackingCost needs it raw

                    // rule-B precision floor CREDITS THE STEP (B1 AMP2_update: digits_B2 = ceil(P0 - eta_minSS/N)):
                    // floor = digits_B - (p+1)*(-log10(min_stepsize))/N, crediting the smallest allowed step.
                    // This keeps a small step (large size_proportion in the roundoff regime) from forcing
                    // precision up by itself; genuine ill-conditioning still escalates via D / rules A,C.
                    const unsigned N = Get<NewtonConfig>().max_num_newton_iterations;
                    const unsigned predictor_order = predictor_.Order();
                    int digits_B_credited = StepCreditedDigitsB(double(digits_B), predictor_order + 1.0, N, min_stepsize);
                    if (digits_B_credited < 0)
                        digits_B_credited = 0;

                    unsigned min_precision = max(min_next_precision,
                                                 static_cast<unsigned>(digits_B_credited),
                                                 DigitsC<ComplexT>(),
                                                 MinDigitsForStepsizeInterval(min_stepsize, max_stepsize, abs(current_time_ - endtime_)),
                                                 digits_final_
                                                 );

                    try {
                        MinimizeTrackingCost(next_precision_, next_stepsize_,
                                min_precision, min_stepsize,
                                Get<PrecConf>().maximum_precision, max_stepsize,
                                digits_B,
                                N,
                                predictor_order);
                    } catch (std::exception const& e) {
                        if (!IsNumericalError(e))
                            throw;
                        return SuccessCode::FailedToSelectPrecisionAndStepsize;
                    }

                }

                UpdatePrecisionAndStepsize();
                return SuccessCode::Success;
            }





            /**
            \brief Get the raw right-hand side of Criterion B based on current state.
            */
            template<typename ComplexT>
            NumErrorT B_RHS() const
            {
                return max(amp::CriterionBRHS(this->last_step_.norm_J,
                                              this->last_step_.norm_J_inverse,
                                              Get<NewtonConfig>().max_num_newton_iterations,
                                              this->TrackingTolerance(),
                                              this->last_step_.norm_delta_z,
                                              AdaptivePrecisionInForce()), NumErrorT(0));
            }




            /**
            \brief Get the right hand side of Criterion B based on current state.

            Returns the larger of the right hand side of B, or 1.

            Uses:

            * the most recent estimate on the norm of \f$J\f$,
            * the most recent estimate of the norm of \f$J^{-1}\f$,
            * the number of allowed newton iterations,
            * the tracking tolerance,
            * the norm of the latest Newton residual (norm_delta_z),
            * the AMP configuration.

            */
            template<typename ComplexT>
            unsigned DigitsB() const
            {
                unsigned d = unsigned(B_RHS<ComplexT>());
                return d;
            }





            /**
            \brief Get the raw right-hand side of Criterion B based on current state.
            */
            template<typename ComplexT>
            NumErrorT C_RHS() const
            {
                return max(amp::CriterionCRHS(this->last_step_.norm_J_inverse,
                                              NumErrorT(std::get<Vec<ComplexT> > (current_space_).norm()),
                                              this->TrackingTolerance(),
                                              AdaptivePrecisionInForce()), NumErrorT(0));
            }



            /**
            \brief Get the right hand side of Criterion C based on current state.

            Returns the larger of the right hand side of C, or 1.

            Uses:

            * the most recent estimate of the norm of \f$J^{-1}\f$,
            * the most recent current space point,
            * the current tracking tolerance,
            * the AMP configuration.

            */
            template<typename ComplexT>
            unsigned DigitsC() const
            {
                return unsigned(C_RHS<ComplexT>());
            }





            // (MinRequiredPrecision_BCTol was removed: it returned the UNCREDITED rule-B floor
            //  max(DigitsB, DigitsC, tol, double), which is what spuriously escalated precision on
            //  small steps.  AdjustAMPStepSuccess now computes the step-credited, margin-gated floor
            //  directly, faithful to Bertini 1's AMP2_update.)





            ///////////
            //
            //  overrides for counter adjustment after a TrackerIteration()
            //
            ////////////////

            /**
            \brief Increment and reset counters after a successful TrackerIteration()
            */
            void OnStepSuccess() const override
            {
                Tracker::IncrementBaseCountersSuccess();
                NotifyObservers(SuccessfulStep<EmitterType>(*this));
            }

            /**
            \brief Increment and reset counters after a failed TrackerIteration()
            */
            void OnStepFail() const override
            {
                Tracker::IncrementBaseCountersFail();
                num_successful_steps_since_stepsize_increase_ = 0;
                num_successful_steps_since_precision_decrease_ = 0;
                NotifyObservers(FailedStep<EmitterType>(*this));
            }



            void OnInfiniteTruncation() const override
            {
                NotifyObservers(InfinitePathTruncation<EmitterType>(*this));
            }


            ////////////////
            //
            //       Predict and Correct functions
            //
            /////////////////





/**
            \brief Wrapper function for calling the correct predictor.

            This function computes the next predicted space value, and sets some internals based on the prediction, such as the norm of the Jacobian.

            The real type and complex type must be commensurate.

            \param[out] predicted_space The result of the prediction
            \param current_space The current space point.
            \param current_time The current time value.
            \param delta_t The time differential for this step.  Allowed to be complex.

            \tparam ComplexT The complex number type.
            \tparam RealT The real number type.
            */
            template<typename ComplexT, typename RealT>
            SuccessCode Predict(Vec<ComplexT> & predicted_space,
                                const Vec<ComplexT>& current_space,
                                ComplexT const& current_time, ComplexT const& delta_t) const
            {




                static_assert(std::is_same< typename Eigen::NumTraits<RealT>::Real,
                                        typename Eigen::NumTraits<ComplexT>::Real>::value,
                                        "underlying complex type and the type for comparisons must match");


                return predictor_.Predict(predicted_space,
                                this->last_step_,
                                tracked_system_,
                                current_space, current_time,
                                delta_t,
                                num_steps_since_last_condition_number_computation_,
                                Get<Stepping>().frequency_of_CN_estimation,
                                this->TrackingTolerance(),
                                &AdaptivePrecisionInForce());
            }



            /**
            \brief Run Newton's method.

            Wrapper function for calling Correct and getting the error estimates etc directly into the tracker object.

            \tparam ComplexT The complex number type.
            \tparam RealT The real number type.

            \param corrected_space[out] The spatial result of the correction loop.
            \param current_space The start point in space for running the corrector loop.
            \param current_time The current time value.

            \return A SuccessCode indicating whether the loop was successful in converging in the max number of allowable newton steps, to the current path tolerance.
            */
            template<typename ComplexT, typename RealT>
            SuccessCode Correct(Vec<ComplexT> & corrected_space,
                                Vec<ComplexT> const& current_space,
                                ComplexT const& current_time) const
            {
                static_assert(std::is_same< typename Eigen::NumTraits<RealT>::Real,
                                        typename Eigen::NumTraits<ComplexT>::Real>::value,
                                        "underlying complex type and the type for comparisons must match");




                return corrector_.Correct(corrected_space,
                                    this->last_step_,
                                    tracked_system_,
                                    current_space,
                                    current_time,
                                    this->TrackingTolerance(),
                                    Get<NewtonConfig>().min_num_newton_iterations,
                                    Get<NewtonConfig>().max_num_newton_iterations,
                                    &AdaptivePrecisionInForce());
            }



            /**
            \brief Run Newton's method from the currently stored time and space value, in current precision.

            This overwrites the value of the current space, if successful, with the refined value.

            \return Whether the refinement was successful.
            */
            SuccessCode NewtonCorrectStoredPoint() const
            {
                SuccessCode code;
                if (current_precision_==DoublePrecision())
                {
                    code = NewtonCorrectImpl<complex_dbl>(std::get<Vec<complex_dbl> >(temporary_space_),std::get<Vec<complex_dbl> >(current_space_), complex_dbl(current_time_));
                    if (code == SuccessCode::Success)
                        std::get<Vec<complex_dbl> >(current_space_) = std::get<Vec<complex_dbl> >(temporary_space_);
                }
                else
                {
                    code = NewtonCorrectImpl<complex_mp>(std::get<Vec<complex_mp> >(temporary_space_),std::get<Vec<complex_mp> >(current_space_), current_time_);
                    if (code == SuccessCode::Success)
                        std::get<Vec<complex_mp> >(current_space_) = std::get<Vec<complex_mp> >(temporary_space_);
                }
                return code;
            }



            /**
            \brief Run Newton's method from a start point with a current time.

            Returns new space point by reference, as new_space.  Operates at current precision.  The tolerance is the tracking tolerance specified during Setup(...).

            \tparam ComplexT The complex number type.
            \tparam RealT The real number type.

            \param[out] new_space The result of running the refinement.
            \param start_point The base point for running Newton's method.
            \param current_time The current time value.

            \return Code indicating whether was successful or not.  Regardless, the value of new_space is overwritten with the correction result.
            */
            template <typename ComplexT>
            SuccessCode NewtonCorrectImpl(Vec<ComplexT> & new_space,
                                Vec<ComplexT> const& start_point, ComplexT const& current_time) const
            {
                using RealT = typename Eigen::NumTraits<ComplexT>::Real;

                static_assert(std::is_same< typename Eigen::NumTraits<RealT>::Real,
                                        typename Eigen::NumTraits<ComplexT>::Real>::value,
                                        "underlying complex type and the type for comparisons must match");

                auto target_precision = bertini::Precision(current_time);
                assert(bertini::Precision(start_point)==target_precision);
                Precision(target_precision);
                bertini::Precision(new_space,target_precision);




                return corrector_.Correct(new_space,
                                           this->last_step_,
                                           tracked_system_,
                                           start_point,
                                           current_time,
                                           this->TrackingTolerance(),
                                           Get<NewtonConfig>().min_num_newton_iterations,
                                           Get<NewtonConfig>().max_num_newton_iterations,
                                           &AdaptivePrecisionInForce());
            }






            /**
            \brief Refine a point at a fixed time by Newton's method to a tolerance, at the point's
            precision, consulting no AMP criterion (Tracker::RefineAtTime).

            The corrector runs without the AMP configuration, so convergence alone decides: a step
            within \p tolerance is Success, and running out of iterations is FailedToConverge.
            With criteria B and C it answered HigherPrecisionNecessary in double, before a second
            step, toward the endgames' sample tolerance of about 1e-13 at condition numbers as low as
            25, while Newton in double reaches it (b2#580, b2#617).

            \tparam ComplexT The complex number type.

            \param[out] new_space The last iterate.
            \param start_point The point to refine, at the precision to refine in.
            \param current_time The time to refine at, at the same precision.
            \param tolerance The size of step at which to stop.  This is a tolerance on \f$\Delta x\f$, not on function residuals.
            \param max_iterations The maximum allowable number of iterations to perform.
            \return Success if a step came within the tolerance; FailedToConverge or MatrixSolveFailure otherwise.
            */
            template <typename ComplexT>
            SuccessCode RefineAtTimeImpl(Vec<ComplexT> & new_space,
                                Vec<ComplexT> const& start_point, ComplexT const& current_time,
                                NumErrorT const& tolerance, unsigned max_iterations) const
            {
                auto target_precision = bertini::Precision(current_time);
                assert(bertini::Precision(start_point)==target_precision);
                Precision(target_precision);
                bertini::Precision(new_space,target_precision);

                return corrector_.Correct(new_space,
                                        this->last_step_,
                                        tracked_system_,
                                        start_point,
                                        current_time,
                                        tolerance,
                                        1,
                                        max_iterations);   // no AMP configuration: convergence decides
            }














            /////////////////
            //
            //  Functions for converting between precision types
            //
            ///////////////////////

        public:
            /**
            \brief Set the tracker's working precision: convert its state (the current point, time and
            stepsize, the predictor and corrector) to it, and set the thread's precision to it.

            Raising the precision pads the current point with digits that are not yet known; to
            compute them, use RaisePrecisionAndRefine.  Emits PrecisionChanged.

            \param new_precision The precision to change to, in digits.
            */
            void Precision(unsigned new_precision) const
            {
                if (new_precision==current_precision_)
                {
                    // nothing to convert, but the thread's precision may have moved since (a track
                    // puts the caller's back when it ends)
                    ThreadPrecision(new_precision);
                    return;
                }


                NotifyObservers(PrecisionChanged<EmitterType>(*this,current_precision_,new_precision));

                // reset the counter for estimating the condition number.
                num_steps_since_last_condition_number_computation_ = this->Get<Stepping>().frequency_of_CN_estimation;

                if (new_precision==DoublePrecision() && current_precision_>DoublePrecision())
                {
                    // convert from multiple precision to double precision
                    MultipleToDouble();
                }
                else if(new_precision > DoublePrecision() && current_precision_ == DoublePrecision())
                {
                    // convert from double to multiple precision
                    DoubleToMultiple(new_precision);
                    #ifndef BERTINI_DISABLE_ASSERTS
                    assert(PrecisionSanityCheck<complex_mp>() && "precision sanity check failed.  some internal variable is not in correct precision");
                    #endif
                }
                else
                {
                    MultipleToMultiple(new_precision);
                    #ifndef BERTINI_DISABLE_ASSERTS
                    assert(PrecisionSanityCheck<complex_mp>() && "precision sanity check failed.  some internal variable is not in correct precision");
                    #endif
                }
            }

            /**
            \brief Raise the tracker's working precision and refine the current point there, with Newton's
            method, so that the new digits are computed rather than padded.

            The refinement may fail; the tracker is then at the higher precision, and its current point
            has no more correct digits than before.

            \param new_precision The precision to raise to, in digits: higher than the current one.
            \return Success, or the failure of the refinement.
            */
            SuccessCode RaisePrecisionAndRefine(unsigned new_precision) const
            {
                assert(new_precision > current_precision_ && "RaisePrecisionAndRefine lowers no precision");
                Precision(new_precision);
                return NewtonCorrectStoredPoint();
            }





            private:

            /**
            \brief Converts from double to double

            Copies a multiple-precision into the double storage vector, and changes precision of the time and delta_t.

            \param source_point The point into which to copy to the internally stored current space point.
            */
            void DoubleToDouble(Vec<complex_dbl> const& source_point) const
            {
                #ifndef BERTINI_DISABLE_ASSERTS
                assert(source_point.size() == GetSystem().NumVariables() && "source point for converting to multiple precision is not the same size as the number of variables in the system being solved.");
                #endif

                current_precision_ = DoublePrecision();
                ThreadPrecision(DoublePrecision());


                std::get<Vec<complex_dbl> >(current_space_) = source_point;
            }

            /**
            \brief Converts from multiple to double

            Changes the precision of the internal temporaries to double precision
            */
            void DoubleToDouble() const
            {
                DoubleToDouble(std::get<Vec<complex_dbl> >(current_space_));
            }



            /**
            \brief Converts from multiple to double

            Copies a multiple-precision into the double storage vector, and changes precision of the time and delta_t.

            \param source_point The point into which to copy to the internally stored current space point.
            */
            void MultipleToDouble(Vec<complex_mp> const& source_point) const
            {
                #ifndef BERTINI_DISABLE_ASSERTS
                assert(source_point.size() == GetSystem().NumVariables() && "source point for converting to multiple precision is not the same size as the number of variables in the system being solved.");
                #endif

                AdjustCurrentPrecision(DoublePrecision());


                // copy the current space in.
                if (std::get<Vec<complex_dbl> >(current_space_).size()!=source_point.size())
                    std::get<Vec<complex_dbl> >(current_space_).resize(source_point.size());

                for (unsigned ii=0; ii<source_point.size(); ii++)
                    std::get<Vec<complex_dbl> >(current_space_)(ii) = complex_dbl(source_point(ii));

                // The same internals every other conversion re-precisions: the step size, the
                // time, its increment, the end time, and the predictor's and corrector's work
                // space.  Re-precisioning only the end time here left the rest at whatever
                // multiple precision the track came down from, so a track's double-precision
                // steps depended on the precision history before them (#378).
                AdjustInternalsPrecision(DoublePrecision());
            }

            /**
            \brief Converts from multiple to double

            Changes the precision of the internal temporaries to double precision
            */
            void MultipleToDouble() const
            {
                MultipleToDouble(std::get<Vec<complex_mp> >(current_space_));
            }



            /**
            \brief Converts from double to multiple

            Copies a double-precision into the multiple-precision storage vector.

            You should call NewtonCorrect after this to populate the new digits with non-garbage data.

            \param new_precision The new precision.
            \param source_point The point into which to copy to the internally stored current space point.
            */
            void DoubleToMultiple(unsigned new_precision, Vec<complex_dbl> const& source_point) const
            {
                #ifndef BERTINI_DISABLE_ASSERTS
                assert(source_point.size() == GetSystem().NumVariables() && "source point for converting to multiple precision is not the same size as the number of variables in the system being solved.");
                assert(new_precision > DoublePrecision() && "must convert to precision higher than DoublePrecision when converting to multiple precision");
                #endif

                AdjustCurrentPrecision(new_precision);
                CopyToCurrentSpace(source_point);
                AdjustInternalsPrecision(new_precision);
                AdjustTemporariesPrecision(new_precision);

                #ifndef BERTINI_DISABLE_ASSERTS
                PrecisionSanityCheck<complex_mp>();
                #endif
            }



            /**
            \brief Converts from double to multiple

            Copies the double-precision temporaries into the multiple-precision temporaries.  You should call Newton after this to populate the new digits with non-garbage data.

            \param new_precision The new precision.
            */
            void DoubleToMultiple(unsigned new_precision) const
            {
                DoubleToMultiple( new_precision, std::get<Vec<complex_dbl> >(current_space_));
            }





            /**
            \brief Converts from multiple to different precision multiple precision

            Copies a multiple-precision into the multiple-precision storage vector, and changes precision of the time and delta_t.
            Also resets counter so have to re-compute the condition number on next step attempt.

            \param new_precision The new precision.
            \param source_point The point into which to copy to the internally stored current space point.
            */
            void MultipleToMultiple(unsigned new_precision, Vec<complex_mp> const& source_point) const
            {
                #ifndef BERTINI_DISABLE_ASSERTS
                assert(source_point.size() == GetSystem().NumVariables() && "source point for converting to multiple precision is not the same size as the number of variables in the system being solved.");
                assert(new_precision > DoublePrecision() && "must convert to precision higher than DoublePrecision when converting to multiple precision");
                #endif

                AdjustCurrentPrecision(new_precision);
                CopyToCurrentSpace(source_point);
                AdjustInternalsPrecision(new_precision);
                AdjustTemporariesPrecision(new_precision);

                #ifndef BERTINI_DISABLE_ASSERTS
                PrecisionSanityCheck<complex_mp>();
                #endif
            }


            /**
            \brief Converts from multiple to different precision multiple precision

            Changes the precision of the internal temporaries to desired precision

            \param new_precision The new precision.
            */
            void MultipleToMultiple(unsigned new_precision) const
            {
                MultipleToMultiple( new_precision, std::get<Vec<complex_mp> >(current_space_));
            }





            void AdjustCurrentPrecision(unsigned new_precision) const
            {
                previous_precision_ = current_precision_;
                current_precision_ = new_precision;
                ThreadPrecision(new_precision);
            }


            void CopyToCurrentSpace(Vec<complex_dbl> const& source_point) const
            {
                auto& space = std::get<Vec<complex_mp> >(current_space_);
                if (space.size()!=source_point.size())
                    space.resize(source_point.size());
                for (unsigned ii=0; ii<source_point.size(); ii++)
                    space(ii) = complex_mp(source_point(ii));
            }

            void CopyToCurrentSpace(Vec<complex_mp> const& source_point) const
            {
                auto& space = std::get<Vec<complex_mp> >(current_space_);
                if (space.size()!=source_point.size())
                    space.resize(source_point.size());
                space = source_point;
            }

            void AdjustInternalsPrecision(unsigned new_precision) const
            {
                predictor_.Precision(new_precision);
                corrector_.Precision(new_precision);

                endtime_ = endtime_highest_precision_;

                endtime_.precision(new_precision);
                current_stepsize_.precision(new_precision);
                delta_t_.precision(new_precision);
                current_time_.precision(new_precision);

                bertini::Precision(std::get<Vec<complex_mp> >(current_space_),new_precision);
            }

            /**
            \brief Change precision of all temporary internal state variables.

            This excludes those which cannot be re-written without copying -- the current space point most notably.

            \brief new_precision The new precision to adjust to.
            */
            void AdjustTemporariesPrecision(unsigned new_precision) const
            {
                const auto num_vars = GetSystem().NumVariables();

                //  the current_space value is adjusted in the appropriate conversion (MultipleToDouble, DoubleToMultiple, MultipleToMultiple)
                std::get<Vec<complex_mp> >(tentative_space_).resize(static_cast<Eigen::Index>(num_vars));
                bertini::Precision(std::get<Vec<complex_mp> >(tentative_space_), new_precision);

                std::get<Vec<complex_mp> >(temporary_space_).resize(static_cast<Eigen::Index>(num_vars));
                bertini::Precision(std::get<Vec<complex_mp> >(temporary_space_), new_precision);
            }




            /**
            \brief Ensure that all internal state is in uniform precision.

            \return True if all internal state variables are in the same precision as current_precision_, will fail on assertion otherwise.
            */
            template<typename ComplexT>
            bool PrecisionSanityCheck() const
            {

                if constexpr (std::is_same<ComplexT, complex_dbl>::value){
                    return true;
                }

                if constexpr (std::is_same<ComplexT, complex_mp>::value){
                    assert(ThreadPrecision()==current_precision_ && "current precision differs from the thread-local default precision");

                    assert(std::get<Vec<complex_mp> >(current_space_)(0).precision() == current_precision_ && "current space out of precision");
                    assert(std::get<Vec<complex_mp> >(tentative_space_)(0).precision() == current_precision_ && "tentative space out of precision");
                    assert(std::get<Vec<complex_mp> >(temporary_space_)(0).precision() == current_precision_ && "temporary space out of precision");
                    assert(bertini::Precision(current_stepsize_) == current_precision_ && "current_stepsize_ out of precision");
                    assert(bertini::Precision(delta_t_) == current_precision_ && "delta_t_ out of precision");
                    assert(bertini::Precision(endtime_) == current_precision_ && "endtime_ out of precision");
                    assert(bertini::Precision(current_time_) == current_precision_ && "current_time_ out of precision");
                    assert(current_precision_ <= MaxPrecisionAllowed() && "current_precision_ exceeds max precision");
                    assert(predictor_.Precision() == current_precision_ && "predictor_ out of precision");
                    return  true;
                }

            }




            /////////////////////////////////////////////
            //////////////////////////////////////
            /////////////////////////////
            ////////////////////  data members stored in this class
            ////////////
            //////
            //





            ////////////
            // state variables
            /////////////
            /**
            \brief Work the auto bounds out now if nothing stands in the way, and otherwise leave
            the tracker with none in force until WorkOutAutoBounds is called.

            A config with no auto bound among those the criteria read is in force as it is, and
            nothing is evaluated.  Otherwise the system is needed: it must be polynomial, unless
            the caller chose a degree bound, and every parameter must have a value.
            */
            void WorkOutAutoBoundsIfTheSystemAllows()
            {
                auto const& as_given = Get<PrecConf>();
                auto const& sys = this->GetSystem();
                if (as_given.HasTheBoundsTheCriteriaRead())
                    adaptive_precision_in_force_ = as_given;
                else if ((sys.IsPolynomial() || !as_given.degree_bound.IsAuto()) && sys.HasEveryParameterValue())
                    WorkOutAutoBounds();
                else
                    adaptive_precision_in_force_.reset();
            }

            std::optional<AdaptiveMultiplePrecisionConfig> adaptive_precision_in_force_; ///< The config the tracker tracks with: every bound the criteria read is a number.  Empty until the auto bounds can be worked out.
            bool preserve_precision_ = false; ///< Whether the tracker should change back to the initial precision after tracking paths.
            std::optional<unsigned> override_start_precision_; ///< If set, tracking starts at this precision instead of the start point's precision.

            mutable unsigned previous_precision_; ///< The previous precision of the tracker.
            mutable unsigned current_precision_; ///< The current precision of the tracker, the system, and all temporaries.
            mutable unsigned next_precision_; ///< The next precision
            mutable unsigned num_precision_decreases_; ///< The number of times precision has decreased this track.
            mutable unsigned initial_precision_; ///< The precision at the start of tracking.
            mutable unsigned num_successful_steps_since_precision_decrease_; ///< Consecutive successful steps since precision last decreased; gated by B1's StepsForIncrease.

            mutable complex_mp endtime_highest_precision_;  ///< The target time, held at the highest precision used.

        public:

            /// \brief Get the current working precision of the tracker.
            unsigned Precision() const override
            {
                return current_precision_;
            }
        }; // re: class Tracker

    } // namespace tracking
} // namespace bertini


#endif
