//This file is part of Bertini 2.
//
//trackers/include/bertini2/trackers/config.hpp is free software: you can redistribute it and/or modify
//it under the terms of the GNU General Public License as published by
//the Free Software Foundation, either version 3 of the License, or
//(at your option) any later version.
//
//trackers/include/bertini2/trackers/config.hpp is distributed in the hope that it will be useful,
//but WITHOUT ANY WARRANTY; without even the implied warranty of
//MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
//GNU General Public License for more details.
//
//You should have received a copy of the GNU General Public License
//along with tracking/include/bertini2/trackers/config.hpp.  If not, see <http://www.gnu.org/licenses/>.
//
// Copyright(C) Bertini2 Development Team
//
// See <http://www.gnu.org/licenses/> for a copy of the license,
// as well as COPYING.  Bertini2 is provided with permitted
// additional terms in the b2/licenses/ directory.

#ifndef BERTINI_TRACKING_CONFIG_HPP
#define BERTINI_TRACKING_CONFIG_HPP

/**
\file include/bertini2/trackers/config.hpp

\brief Configs and settings for tracking.
*/
#include <optional>

#include "bertini2/mpfr_extensions.hpp"
#include "bertini2/num_traits.hpp"
#include "bertini2/common/error.hpp"
#include "bertini2/eigen_extensions.hpp"
#include "bertini2/system/system.hpp"
#include "bertini2/detail/typelist.hpp"
#include "bertini2/detail/observer.hpp"   // EventEmitterOf

#include "bertini2/common/config.hpp"


namespace bertini
{

namespace tracking{


    /// \brief The precision regime a tracker operates in: fixed double, fixed multiple, or adaptive.
    enum class PrecisionType //E.2.1
    {
        Fixed,
        FixedMultiple,
        Adaptive
    };


    /// \brief The predictor (ODE integration) method used during path tracking.
    enum class Predictor //E.4.3
    {
        Constant,
        Euler,
        Heun,
        RK4,
        HeunEuler,
        RKNorsett34,
        RKF45,
        RKCashKarp45,
        RKDormandPrince56,
        RKVerner67
    };







    /**
    \brief Metadata produced by a single predict or correct step.

    Collapses the formerly hand-threaded out-parameters (norm_J, norm_J_inverse,
    condition_number_estimate, size_proportion, error_estimate, norm_delta_z) into one
    struct.  Not every field is written by every step: size_proportion/error_estimate are
    predictor-only (and error_estimate only for embedded methods); norm_delta_z is
    corrector-only.  A field no step has written is NaN (NotComputed), never 0, which would read
    as a perfectly conditioned Jacobian or a converged Newton step.
    */
    struct StepMetadata
    {
        NumErrorT norm_J = NotComputed<NumErrorT>();                    ///< ||J|| (Frobenius) at the step.  NaN until a predictor or corrector computes it.
        NumErrorT norm_J_inverse = NotComputed<NumErrorT>();            ///< estimate of ||J^{-1}|| via the condition probe.  NaN until a predictor or corrector computes it.
        NumErrorT condition_number_estimate = NotComputed<NumErrorT>(); ///< norm_J * norm_J_inverse (refreshed per frequency_of_CN_estimation).  NaN until a predictor or corrector computes it.
        NumErrorT size_proportion = NotComputed<NumErrorT>();           ///< AMP "a" (predictor only).  NaN until an adaptive-precision prediction computes it.
        NumErrorT error_estimate = NotComputed<NumErrorT>();            ///< embedded-method error estimate (predictor, embedded only).  NaN until an adaptive-precision prediction by an embedded method computes it.
        NumErrorT norm_delta_z = NotComputed<NumErrorT>();              ///< ||latest Newton step|| (corrector only).  NaN until a corrector computes it.
    };


    /// \brief Settings governing step-size adjustment during tracking.
    struct SteppingConfig
    {
        // mpq_rational: exact rationals with no MPFR precision state — safe in DefaultConstruct<T>::value statics.
        // real_mp fields here would be initialized at BMP's startup precision (20) and contaminate
        // tracker arithmetic when target precision < 20 via preserve_related_precision.
        mpq_rational initial_step_size{1, 10}; ///< The length of the first time step when calling TrackPath.  StepInitSize
        mpq_rational max_step_size{1, 10};     ///<  The largest allowed step size.  MaxStepSize
        double       min_step_size = 1e-100;   ///< The minimum allowed step size (threshold only, double precision is sufficient).  MinStepSize

        mpq_rational step_size_success_factor{2, 1}; ///< Factor by which to dilate the time step when triggered.  StepSuccessFactor
        mpq_rational step_size_fail_factor{1, 2};    ///< Factor by which to contract the time step when triggered.  StepFailFactor

        unsigned consecutive_successful_steps_before_stepsize_increase = 5; ///< What it says.  If you can come up with a better name, please suggest it.  StepsForIncrease

        unsigned min_num_steps = 1; ///< The minimum number of steps allowed during tracking.
        unsigned max_num_steps = 1e5; ///< The maximum number of steps allowed during tracking, counting FAILED steps as well as successful ones.  This is per call to TrackPath.  MaxNumberSteps

        unsigned frequency_of_CN_estimation = 1; ///< Estimate the condition number every so many steps.  Eh.
    };


    /**
    \brief Whether these step settings cannot carry one call to TrackPath a distance in time.

    A step moves the time by at most `max_step_size`, and a call takes at most `max_num_steps`
    steps, failed ones counted, so it covers at most their product.  A product smaller than the
    distance cannot reach it.  A product as large may still fall short, when steps fail or
    shrink, so this can tell only that a budget is insufficient, never that it is enough.
    Compared exactly, as rationals.

    \param stepping The step settings.
    \param distance How far in time the call is to go.
    \return True when the budget cannot reach the distance.
    */
    inline bool IsStepBudgetInsufficient(SteppingConfig const& stepping, mpq_rational const& distance)
    {
        return mpq_rational(stepping.max_num_steps) * stepping.max_step_size < distance;
    }



    /// \brief Settings governing the Newton corrector's iteration bounds.
    struct NewtonConfig
    {
        unsigned max_num_newton_iterations = 2; ///< The maximum number of Newton iterations per correction.  MaxNewtonIts
        unsigned min_num_newton_iterations = 1; ///< The minimum number of Newton iterations per correction.
    };


    /**
    \brief The thresholds a tracker judges a path against: close enough, and too big.

    The tracker's own, because the tracker is what acts on them -- it accepts a step or abandons
    a path mid-flight, and no later stage can undo either.  Held in a config, like everything
    else a tracker is configured by, so they are set and read the one way and appear in the
    configuration reference (b2#457).

    `path_truncation_threshold` is distinct from the two later questions of the same shape,
    deliberately, as in Bertini 1: the endgame's `Security::max_norm` bails out during the
    endgame, and the solver's `endpoint_finite_threshold` classifies a finished endpoint.

    A solver drives `tracking_tolerance` per phase -- loose to the endgame boundary, tight
    through the endgame -- so expect it to change under you mid-solve.  That is the algorithm
    doing its job, not a setting being ignored.
    */
    struct TrackerConfig
    {
        Predictor predictor = Predictor::RKF45; ///< The ODE method used to predict the next point along the path.  RKF45 -- order 4 with an embedded error estimate -- is the default; a lower-order choice is how a path crossing is usually provoked.
        NumErrorT tracking_tolerance = NumErrorT(1e-5); ///< How tightly Newton must correct onto the path for a step to be accepted.
        NumErrorT path_truncation_threshold = NumErrorT(1e5); ///< The tracker abandons a path once the largest coordinate of its dehomogenized point exceeds this.  Bertini 1's `PathTruncationThreshold`; B1 default 1e5.

        /// The wall-clock budget of one path, in seconds; 0 (the default) means none.  A solver gives
        /// it to each path it tracks: a zero-dimensional solve counts it from the path's start
        /// through its endgame.  A path that has not finished when it runs out is abandoned between
        /// steps with SuccessCode::WallClockLimitReached, stamped with where it got to, and recorded
        /// with this limit.
        ///
        /// A tracker made alone does not read it.  One path is many calls of TrackPath, and only the
        /// caller knows where a path begins and ends, so the caller arms the tracker with a deadline
        /// (Tracker::SetMaxWallClockDuration) and clears it.
        ///
        /// Not part of a solve's identity: a budget says how long to wait for an answer and not what
        /// the answer is, so a 60 s and a 61 s run are the same ask.  How a later run treats a path
        /// abandoned under a budget is RecallPolicy's business.  Wall-clock time depends on the
        /// machine; the recorded stamp (steps, precision, time reached) does not.
        double max_path_wall_clock_duration = 0;
    };








    /// \brief Settings for a fixed-precision tracker (carries the single working precision in effect).
    struct FixedPrecisionConfig
    {
        using RealT = double;  ///< The real number type.

        /**
        \brief The number of digits to always work at.

        For a double-precision tracker this is DoublePrecision() (16) and cannot be changed.  For a
        fixed-multiple tracker it is the precision the whole solve runs at -- the tracker, the system,
        the start points, and the working precision all sit at this one value.  A tracker keeps this
        field in sync with its actual precision, so reading it tells you the precision in effect; set it
        to choose a different fixed precision (the algorithm then lifts the system and start points to
        match).  A solver's always holds the precision in effect, and refuses 0.  A default-constructed
        config holds 0, which a bare tracker's PrecisionSetup takes as "leave the precision as it is".
        */
        unsigned precision = 0;

        /**
        \brief Construct a ready-to-go set of fixed precision settings from a system.
        */
        explicit
        FixedPrecisionConfig(System const& /*sys*/)
        { }

        FixedPrecisionConfig() = default;
    };


    /// \brief Stream-insertion for FixedPrecisionConfig (a no-op; the config carries no printable state).
    inline
    std::ostream& operator<<(std::ostream & out, FixedPrecisionConfig const& /*fpc*/)
    {
        return out;
    }


    /**
    \brief One bound of the adaptive-precision criteria: a number the caller chose, or `Auto()`,
    which is worked out from the system that is tracked.

    A bound is `Auto()` unless it is given a number, and it is given one by assignment:
    `config.coefficient_bound = 1000`.  A bound that is a number reads as that number wherever a
    number is wanted.  One that is `Auto()` has no number to give, and reading it throws.
    */
    class AdaptivePrecisionBound
    {
    public:
        /// \brief A bound to be worked out from the system that is tracked.
        AdaptivePrecisionBound() = default;

        /// \brief A bound the caller chose.  Not explicit, so that a bound is assigned like a number.
        /// \param value The number.
        AdaptivePrecisionBound(NumErrorT value) : value_(value) {}

        /// \brief A bound to be worked out from the system that is tracked.
        /// \return The bound.
        static AdaptivePrecisionBound Auto() { return AdaptivePrecisionBound(); }

        /// \brief A bound the caller chose.
        /// \param value The number.
        /// \return The bound.
        static AdaptivePrecisionBound Value(NumErrorT value) { return AdaptivePrecisionBound(value); }

        /// \brief Whether the bound is left to be worked out.
        /// \return Whether it has no number.
        bool IsAuto() const { return !value_.has_value(); }

        /// \brief The number of a bound that has one.
        /// \return The number.
        /// \throws InvalidOperation if the bound is `Auto()`.
        NumErrorT StatedValue() const
        {
            if (!value_)
                throw InvalidOperation("this adaptive-precision bound is auto, so it has no number until it is "
                                       "worked out from a system: AdaptiveMultiplePrecisionConfig::WithAutoBoundsWorkedOutFrom");
            return *value_;
        }

        /// \brief The number, where a number is wanted: the criteria read a bound in their formulas.
        /// \throws InvalidOperation if the bound is `Auto()`.
        operator NumErrorT() const { return StatedValue(); }

    private:
        std::optional<NumErrorT> value_;  ///< The number; empty for `Auto()`.
    };

    /// \brief Print a bound: its number, or `auto`.
    /// \param out The stream.
    /// \param bound The bound.
    /// \return The stream.
    inline
    std::ostream& operator<<(std::ostream & out, AdaptivePrecisionBound const& bound)
    {
        if (bound.IsAuto())
            return out << "auto";
        return out << bound.StatedValue();
    }


    /**
    \brief The five bounds of the adaptive-precision criteria, by themselves.

    A solve's result reports the bounds its paths were tracked with in this form.  There every
    bound the criteria read is a number; the degree bound is still auto for a homotopy that has
    no degree and was given its two evaluation bounds.
    */
    struct AdaptivePrecisionBounds
    {
        AdaptivePrecisionBound coefficient_bound;          ///< \f$B\f$, the bound on the coefficients.
        AdaptivePrecisionBound degree_bound;               ///< \f$D\f$, the bound on the degrees.
        AdaptivePrecisionBound linear_solve_error_bound;   ///< \f$\epsilon\f$, the bound on the growth in error from a linear solve.
        AdaptivePrecisionBound jacobian_eval_error_bound;  ///< \f$\Phi\f$, the bound on the error of evaluating the Jacobian.
        AdaptivePrecisionBound function_eval_error_bound;  ///< \f$\Psi\f$, the bound on the error of evaluating the functions.
    };


    /**
    Holds the program parameters with respect to Adaptive Multiple Precision.

    Each of its five bounds is a number the caller chose or `Auto()`, the default.  An auto bound
    is worked out from the homotopy that is tracked, with its parameters' values in place, when
    a solve starts (WithAutoBoundsWorkedOutFrom); a tracker tracks with the config that results,
    in which every bound the criteria read is a number.  A config's identity in the records holds
    `auto` for an auto bound, and the numbers a solve used are reported by its result.

    These criteria are developed in \cite AMP1, \cite AMP2.

    Let:
    \f$J\f$ be the Jacobian matrix of the square system being solved.
    \f$d\f$ is the latest Newton residual.
    \f$N\f$ is the maximum number of Newton iterations to perform.

    Criterion A:
    \f$ P > \sigma_1 + \log_{10} [ ||J^{-1}|| \epsilon (||J|| + \Phi)   ]  \f$

    Criterion B:
    \f$ P > \sigma_1 + D + (\tau + \log_{10} ||d||) / (N-i)  \f$
    where
    \f$ D = \log_{10} [||J^{-1}||((2 + \epsilon)||J|| + \epsilon \Phi) | 1] \f$

    Criterion C:
    \f$ P > \sigma_2 + \tau + \log_{10}(||J^{-1}|| \Psi + ||z||)  \f$

    */
    struct AdaptiveMultiplePrecisionConfig
    {
        AdaptivePrecisionBound coefficient_bound;  ///< Bound on the sum of the abs vals of the coeffs for any polynomial in the system, \f$B\f$.  Auto: estimated by System::CoefficientBound.
        AdaptivePrecisionBound degree_bound; ///< Bound on the degrees of the polynomials in the system, \f$D\f$.  Auto: System::DegreeBound, which only a polynomial system has.

        /// \brief Bound on the growth in error from a linear solve.  Used for AMP criteria A and
        /// B, where it is called \f$\epsilon\f$ in \cite AMP1 and \cite AMP2; see the top of page
        /// 13 of the former.  A pessimistic bound is \f$2^n\f$; we use \f$n^2\f$ in the number of
        /// variables, and that is what auto gives.
        AdaptivePrecisionBound linear_solve_error_bound;

        /// \brief Bound on the error of evaluating the Jacobian, divided by the unit roundoff
        /// error \f$10^{-P}\f$.  Used for AMP criteria A and B, where it is called \f$\Phi\f$
        /// in \cite AMP1 and \cite AMP2.
        ///
        /// For a polynomial system this is \f$D(D-1)B\f$ in the degree and coefficient bounds
        /// below; that recipe is what SetErrorBoundsFromDegreeAndCoefficient applies.  The
        /// quantity itself is more general than the recipe, which is why it is spelled out
        /// rather than named after a Greek letter: a caller with a system that has no degree
        /// can set this directly.  Auto: \f$D(D-1)B\f$.
        AdaptivePrecisionBound jacobian_eval_error_bound;

        /// \brief Bound on the error of evaluating the functions, divided by the unit roundoff
        /// error.  Used for AMP criterion C, where it is called \f$\Psi\f$ in \cite AMP1 and
        /// \cite AMP2.
        ///
        /// For a polynomial system this is \f$DB\f$, and that is what auto gives; see the note above.
        AdaptivePrecisionBound function_eval_error_bound;

        int safety_digits_1 = 1; ///< User-chosen setting for the number of safety digits used during Criteria A & B.
        int safety_digits_2 = 1; ///< User-chosen setting for the number of safety digits used during Criterion C.
        unsigned int maximum_precision = 300; ///< User-chosed setting for the maximum allowable precision.  Paths will die if their precision is requested to be set higher than this threshold.

        // Note: a single setting -- Bertini 1's StepsForIncrease, i.e.
        // SteppingConfig::consecutive_successful_steps_before_stepsize_increase -- gates BOTH stepsize
        // increase AND precision decrease (the required number of consecutive successful steps).
        // Precision decrease is additionally subject to B1's digits-margin hysteresis (see
        // ExtraDigitsBeforePrecisionDecrease in amp_tracker.hpp).  The old, duplicate AMP-config setting
        // `consecutive_successful_steps_before_precision_decrease` (a B2 deviation) was removed.

        unsigned max_num_precision_decreases = 10; ///< The maximum number of times precision can be lowered during tracking of a segment of path.


        /**
         \brief Set the linear-solve error bound, the degree bound and the coefficient bound from
         a system.

         * The linear-solve error bound is the square of the number of variables.
         * Bound on degree is set from a call to System class.  Let this be \f$D\f$  \see System::DegreeBound().
         * Bound on absolute values of coeffs is set from a call to System class.  Let this be \f$B\f$.  \see System::CoefficientBound().
        */
        void SetBoundsFrom(System const& sys)
        {
            using std::pow;

            // Refuse before DegreeBound() does, so the message is about what the caller was
            // trying to do rather than about degrees.  The two bounds are on the error of
            // evaluating the Jacobian and the functions; the degree and coefficient bounds are
            // merely the recipe for them that holds for polynomials.  There is no accepted
            // recipe for an analytic system -- see issue #439 -- so we do not invent one.
            if (!sys.IsPolynomial())
                throw UnsuitableSystem("adaptive precision derives its error bounds from the "
                    "degree of the system, and this system is not a polynomial one, so it has no "
                    "degree.  Two ways on: track with a fixed-precision tracker, at double or at "
                    "multiple precision, which needs no such bound; or set this config's "
                    "jacobian_eval_error_bound and function_eval_error_bound yourself and hand it "
                    "to the tracker, choosing values you can defend for your system.");

            linear_solve_error_bound = pow(NumErrorT(sys.NumVariables()),2);
            degree_bound = sys.DegreeBound();
            coefficient_bound = sys.CoefficientBound<complex_dbl>();
        }


        /// \brief Set the two evaluation error bounds from the degree and coefficient bounds.
        ///
        /// The polynomial recipe from \cite AMP1: with \f$D\f$ the degree bound and \f$B\f$ the
        /// coefficient bound, the Jacobian evaluation error is bounded by \f$D(D-1)B\f$ and the
        /// function evaluation error by \f$DB\f$.  It applies only to polynomial systems, which
        /// is the only kind that has a \f$D\f$; a caller with an analytic system sets the two
        /// bounds directly instead.
        void SetErrorBoundsFromDegreeAndCoefficient()
        {
            jacobian_eval_error_bound = degree_bound*(degree_bound-NumErrorT(1))*coefficient_bound;
            function_eval_error_bound = degree_bound*coefficient_bound;
        }

        /// \brief Set every system-derived AMP setting from a system: the degree, coefficient and
        /// linear-solve bounds, and the two evaluation error bounds derived from them.
        void SetAMPConfigFrom(System const& sys)
        {
            SetBoundsFrom(sys);
            SetErrorBoundsFromDegreeAndCoefficient();
        }

        /**
        \brief A copy of this config in which the bounds that were auto are numbers, worked out
        from a system: what a tracker of that system tracks with.

        A bound the caller chose is kept.  The linear-solve bound is the square of the number of
        variables.  The coefficient bound is estimated by evaluating the system
        (System::CoefficientBound), so the system must have a value for every parameter.  The
        degree bound is the system's, if it is polynomial.  The two evaluation bounds follow from
        the degree and coefficient bounds, as in SetErrorBoundsFromDegreeAndCoefficient.

        \param sys The system that will be tracked.
        \return The copy.  Its degree bound is still auto if \p sys is not polynomial and both
        evaluation bounds were chosen: nothing reads it then.
        \throws UnsuitableSystem if an evaluation bound is auto and there is no degree bound to
        work it out from: \p sys is not polynomial, and the caller chose none.
        */
        AdaptiveMultiplePrecisionConfig WithAutoBoundsWorkedOutFrom(System const& sys) const
        {
            using std::pow;
            AdaptiveMultiplePrecisionConfig worked_out = *this;

            if (worked_out.linear_solve_error_bound.IsAuto())
                worked_out.linear_solve_error_bound = pow(NumErrorT(sys.NumVariables()),2);
            if (worked_out.degree_bound.IsAuto() && sys.IsPolynomial())
                worked_out.degree_bound = NumErrorT(sys.DegreeBound());
            if (worked_out.coefficient_bound.IsAuto())
                worked_out.coefficient_bound = sys.CoefficientBound<complex_dbl>();

            if (worked_out.jacobian_eval_error_bound.IsAuto() || worked_out.function_eval_error_bound.IsAuto())
            {
                // There is no accepted way to bound these for an analytic system (issue #439), so
                // none is invented: the caller chooses them, or a degree bound to derive them from.
                if (worked_out.degree_bound.IsAuto())
                    throw UnsuitableSystem("adaptive precision works its error bounds out from the "
                        "degree of the system, and this system is not a polynomial one, so it has no "
                        "degree.  Two ways on: track with a fixed-precision tracker, at double or at "
                        "multiple precision, which needs no such bound; or set this config's "
                        "jacobian_eval_error_bound and function_eval_error_bound yourself and hand it "
                        "to the tracker, choosing values you can defend for your system.");
                NumErrorT const D = worked_out.degree_bound, B = worked_out.coefficient_bound;
                if (worked_out.jacobian_eval_error_bound.IsAuto())
                    worked_out.jacobian_eval_error_bound = D*(D-NumErrorT(1))*B;
                if (worked_out.function_eval_error_bound.IsAuto())
                    worked_out.function_eval_error_bound = D*B;
            }
            return worked_out;
        }

        /// \brief Whether a tracker can track with this config as it is: the three bounds the
        /// criteria read are numbers.
        /// \return Whether the linear-solve bound and the two evaluation bounds are numbers.
        bool HasTheBoundsTheCriteriaRead() const
        {
            return !linear_solve_error_bound.IsAuto()
                && !jacobian_eval_error_bound.IsAuto()
                && !function_eval_error_bound.IsAuto();
        }

        /// \brief The five bounds by themselves: what a solve's result reports of the config it tracked with.
        /// \return The bounds, each as it is in this config.
        AdaptivePrecisionBounds Bounds() const
        {
            return AdaptivePrecisionBounds{ coefficient_bound, degree_bound, linear_solve_error_bound,
                                            jacobian_eval_error_bound, function_eval_error_bound };
        }

        /// \brief A config whose five bounds are auto, with the default safety digits.
        AdaptiveMultiplePrecisionConfig() = default;

        /// \brief A config whose five bounds are auto, as the default one: they are worked out
        /// from the system a tracker tracks when a solve starts, not here.  The parameter is there
        /// so that every tracker's precision config can be made the same way.
        explicit
        AdaptiveMultiplePrecisionConfig(System const& /*sys*/) : AdaptiveMultiplePrecisionConfig()
        {}
    }; // re: AdaptiveMultiplePrecisionConfig

    /// \brief Stream-insertion for AdaptiveMultiplePrecisionConfig, printing its bounds and safety digits.
    inline
    std::ostream& operator<<(std::ostream & out, AdaptiveMultiplePrecisionConfig const& AMP)
    {
        out << "coefficient_bound: " << AMP.coefficient_bound << "\n";
        out << "degree_bound: " << AMP.degree_bound << "\n";
        out << "linear_solve_error_bound: " << AMP.linear_solve_error_bound << "\n";
        out << "jacobian_eval_error_bound: " << AMP.jacobian_eval_error_bound << "\n";
        out << "function_eval_error_bound: " << AMP.function_eval_error_bound << "\n";
        out << "safety_digits_1: " << AMP.safety_digits_1 << "\n";
        out << "safety_digits_2: " << AMP.safety_digits_2 << "\n";
        out << "max_num_precision_decreases: " << AMP.max_num_precision_decreases << "\n";
        return out;
    }


    /**
    \brief Construct a ready-to-go set of AMP settings from a system.



    \see AdaptiveMultiplePrecisionConfig::SetBoundsFrom
    \see AdaptiveMultiplePrecisionConfig::SetErrorBoundsFromDegreeAndCoefficient
    \see AdaptiveMultiplePrecisionConfig::SetAMPConfigFrom
    */
    inline
    static
    AdaptiveMultiplePrecisionConfig AMPConfigFrom(System const& sys)
    {
        AdaptiveMultiplePrecisionConfig AMP;
        AMP.SetAMPConfigFrom(sys);
        return AMP;
    }

    // forward declarations
    template<class D>
    class Tracker;
    template<class D>
    class FixedPrecisionTracker;
    class MultiplePrecisionTracker;
    class DoublePrecisionTracker;


// now for the TrackerTraits structs, which enable lookup of correct settings objects and types, etc.
    /// \brief Trait lookup mapping a tracker type to its numeric types, event-emitter type, precision
    ///        config, and the type/config lists it needs.  Specialized per concrete tracker type.
    template<class T>
    struct TrackerTraits
    {};


    /// \cond TRACKER_TRAITS_SPECIALIZATIONS

    template<>
    struct TrackerTraits<DoublePrecisionTracker>
    {
        static constexpr char const* kRecordName = "double";  ///< Stable tracker name for records (b2rec ask identity; never typeid).
        using BaseComplexT = complex_dbl;
        using BaseRealT = double;
        using EventEmitterType = FixedPrecisionTracker<DoublePrecisionTracker>;
        using PrecisionConfig = FixedPrecisionConfig;
        enum {
            IsFixedPrec = 1,
            IsAdaptivePrec = 0
        };

        using NeededTypes = detail::TypeList<complex_dbl>;
        using NeededConfigs = detail::TypeList<
            SteppingConfig,
            NewtonConfig,
            TrackerConfig,
            PrecisionConfig
            >;
    };


    template<>
    struct TrackerTraits<MultiplePrecisionTracker>
    {
        static constexpr char const* kRecordName = "multiple";  ///< Stable tracker name for records (b2rec ask identity; never typeid).
        using BaseComplexT = complex_mp;
        using BaseRealT = real_mp;
        using EventEmitterType = FixedPrecisionTracker<MultiplePrecisionTracker>;
        using PrecisionConfig = FixedPrecisionConfig;

        enum {
            IsFixedPrec = 1,
            IsAdaptivePrec = 0
        };

        using NeededTypes = detail::TypeList<complex_mp>;

        using NeededConfigs = detail::TypeList<
            SteppingConfig,
            NewtonConfig,
            TrackerConfig,
            PrecisionConfig
            >;
    };


    class AMPTracker; // forward declare
    template<>
    struct TrackerTraits<AMPTracker>
    {
        static constexpr char const* kRecordName = "adaptive";  ///< Stable tracker name for records (b2rec ask identity; never typeid).
        using BaseComplexT = complex_mp;
        using BaseRealT = real_mp;
        using EventEmitterType = AMPTracker;
        using PrecisionConfig = AdaptiveMultiplePrecisionConfig;

        enum {
            IsFixedPrec = 0,
            IsAdaptivePrec = 1
        };

        using NeededTypes = detail::TypeList<complex_dbl, complex_mp>;

        using NeededConfigs = detail::TypeList<
            SteppingConfig,
            NewtonConfig,
            TrackerConfig,
            PrecisionConfig
            >;
    };




    template<class D>
    struct TrackerTraits<FixedPrecisionTracker<D> > : public TrackerTraits<D>
    {
        using BaseComplexT = typename TrackerTraits<D>::BaseComplexT;
        using BaseRealT = typename TrackerTraits<D>::BaseRealT;
        using EventEmitterType = typename TrackerTraits<D>::EventEmitterType;
        using PrecisionConfig = typename TrackerTraits<D>::PrecisionConfig;

        enum {
            IsFixedPrec = 0,
            IsAdaptivePrec = 1
        };

        using NeededTypes = typename TrackerTraits<D>::NeededTypes;
        using NeededConfigs = typename TrackerTraits<D>::NeededConfigs;
    };

    /// \endcond

} // re: namespace tracking

    /// \brief A double-precision tracker emits its events as the fixed-precision tracker it is built on.
    template<>
    struct EventEmitterOf<tracking::DoublePrecisionTracker>
    {
        using type = tracking::TrackerTraits<tracking::DoublePrecisionTracker>::EventEmitterType;  ///< The emitter type.
    };

    /// \brief A fixed multiple-precision tracker emits its events as the fixed-precision tracker it is built on.
    template<>
    struct EventEmitterOf<tracking::MultiplePrecisionTracker>
    {
        using type = tracking::TrackerTraits<tracking::MultiplePrecisionTracker>::EventEmitterType;  ///< The emitter type.
    };

} // re: namespace bertini


#endif
