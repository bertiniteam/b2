//This file is part of Bertini 2.
//
//base_endgame.hpp is free software: you can redistribute it and/or modify
//it under the terms of the GNU General Public License as published by
//the Free Software Foundation, either version 3 of the License, or
//(at your option) any later version.
//
//base_endgame.hpp is distributed in the hope that it will be useful,
//but WITHOUT ANY WARRANTY; without even the implied warranty of
//MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
//GNU General Public License for more details.
//
//You should have received a copy of the GNU General Public License
//along with base_endgame.hpp.  If not, see <http://www.gnu.org/licenses/>.
//
// Copyright(C) Bertini2 Development Team
//
// See <http://www.gnu.org/licenses/> for a copy of the license,
// as well as COPYING.  Bertini2 is provided with permitted
// additional terms in the b2/licenses/ directory.

#ifndef BERTINI_BASE_ENDGAME_HPP
#define BERTINI_BASE_ENDGAME_HPP

#pragma once
/**
\file base_endgame.hpp

\brief Contains base class, Endgame.

\defgroup endgame Endgames
*/

#include <iostream>
#include <limits>   // std::numeric_limits, for approximate_error_'s infinity sentinel
#include <typeinfo>


#include "bertini2/mpfr_complex.hpp"

#include "bertini2/system/system.hpp"

#include "bertini2/detail/enable_permuted_arguments.hpp"

#include "bertini2/trackers/config.hpp"
#include "bertini2/trackers/adaptive_precision_utilities.hpp"  // tracking::adaptive::EnsureAtUniformPrecision, for the shared container-migration helpers
#include "bertini2/endgames/config.hpp"
#include "bertini2/endgames/interpolation.hpp"
#include "bertini2/endgames/events.hpp"

#include "bertini2/logging.hpp"

#include "bertini2/detail/configured.hpp"


namespace bertini{ namespace endgame {


/**
\class EndgameBase

\brief Base endgame class for all endgames offered in Bertini2.

\ingroup endgame

\see PowerSeriesEndgame
\see CauchyEndgame

## Using an endgame

Endgames in Bertini2 are the engine for finishing homotopy continuation where we may encounter singular solutions.
The path is implicitly described by the system being tracked.

## Purpose

Since the Bertini Endgames have common functionality, and we want to be able to call arbitrary algorithms using and tracker type, we use inheritance. That is, there is common functionality in all endgames, such as

ComputeInitialSamples

Also, there are settings that will be kept at this level to not duplicate code.

## Creating a new endgame type

 To create a new endgame type, inherit from this class.
*/
template<class FlavorT, class PrecT>
class EndgameBase :
    public detail::Configured< typename AlgoTraits<FlavorT>::NeededConfigs >,
    public PrecT,
    public virtual Observable
{
public:
    using TrackerType = typename PrecT::TrackerType;  ///< The path-tracker type.

    using BaseComplexT = typename tracking::TrackerTraits<TrackerType>::BaseComplexT;  ///< The complex number type.
    using BaseRealT = typename tracking::TrackerTraits<TrackerType>::BaseRealT;  ///< The real number type.

    using EmitterType = FlavorT;  ///< The event-emitter type.

    /// The configuration bundle this endgame reads, public so that generic machinery which
    /// works in terms of an object's configs -- the Python bindings' ConfiguredVisitor, which
    /// needs `Config::UsedConfigs` -- can serve an endgame the same way it serves a tracker or
    /// a solver.  The same type as the protected `Configured` alias below.
    using Config = detail::Configured< typename AlgoTraits<FlavorT>::NeededConfigs >;

protected:

    using BCT = BaseComplexT;  ///< The complex number type.
    using BRT = BaseRealT;  ///< The real number type.


    using Configured = detail::Configured< typename AlgoTraits<FlavorT>::NeededConfigs >;  ///< The Configured base type.
    using Configs = typename AlgoTraits<FlavorT>::NeededConfigs;  ///< The configuration bundle (Configured base).
    using ConfigsAsTuple = typename Configs::ToTuple;  ///< The configuration structs as a tuple.

    // The list of arithmetic types this endgame may compute in.  Sourced from the tracker, so it
    // matches the tracker's own dual/single-slot tuple machinery exactly:
    //   AMP        -> TypeList<complex_dbl, complex_mp>  (hardware-double fast lane + mpfr authority)
    //   fixed dbl  -> TypeList<complex_dbl>
    //   fixed mp   -> TypeList<complex_mp>
    // For AMP this makes every container (TupOfVec/TupleOfTimes/TupleOfSamps) dual-slot; the existing
    // type-indexed std::get<...ComplexT...>(member) access then works for complex_dbl for free.
    using NeededTypes = typename tracking::TrackerTraits<TrackerType>::NeededTypes;  ///< Arithmetic types this endgame may compute in (sourced from the tracker).
    using TupOfVec = typename NeededTypes::ToTupleOfVec;  ///< A tuple of vector containers, one per numeric type.
    using TupOfReal = typename NeededTypes::ToTupleOfReal;  ///< A tuple of real values, one per numeric type.
    using TupleOfTimes = typename NeededTypes::template ToTupleOfCont<TimeCont>;  ///< A tuple of time containers, one per numeric type.
    using TupleOfSamps = typename NeededTypes::template ToTupleOfCont<SampCont>;  ///< A tuple of sample containers, one per numeric type.



    // universal endgame state variables
    mutable Vec<BCT> final_approximation_;       ///< The latest computed approximation of the endpoint.
    mutable Vec<BCT> previous_approximation_;     ///< The previous approximation of the endpoint.
    mutable unsigned int cycle_number_ = 0;       ///< The current estimate of the cycle number.
    /// The error estimate between successive approximations.  Initialized to infinity, not
    /// left indeterminate: ApproximateError() is a public accessor, so a caller may read it
    /// before any endgame has run.  In the internal coordinates; reported, not tested.
    mutable NumErrorT approximate_error_ = std::numeric_limits<NumErrorT>::infinity();
    /// What convergence is judged on: the same difference in the user's coordinates, relative to
    /// the size of the point (see MeasureConvergence, ADR-0084).  Infinity is the only safe
    /// sentinel: every convergence gate has the shape `convergence_error_ < FinalTolerance()`,
    /// and an indeterminate value that happened to be small would be a false convergence.
    mutable NumErrorT convergence_error_ = std::numeric_limits<NumErrorT>::infinity();

    // The adaptive-numeric-type state (current_endgame_precision_, adaptive_numeric_type_active_) lives in
    // the AMP precision policy, AMPEndgame -- the flavors reach it through this-> (it is a base via PrecT).

    BCT start_time_{};   ///< The endgame boundary time; set via SetBoundaryTime().
    BCT target_time_{};  ///< The final target time (default 0); set via SetTargetTime().

    /**
    The random direction the c/k estimate is projected along, as drawn: in double precision, so
    that it is exact in every lane and at every multiple precision.  Drawn at the start of every
    run (RefreshCOverKProbe) and fixed for the run, so consecutive estimates differ only because
    the samples differ.  A fresh random probe every call made the stabilization test noisy -- it
    could certify the operating zone spuriously -- and churned mpfr allocations.  See
    z_notes/20260629.
    */
    mutable Vec<complex_dbl> c_over_k_probe_as_drawn_;

    /// The c/k probe in each numeric type the endgame computes in: exact conversions of
    /// c_over_k_probe_as_drawn_, re-derived when their size or precision is wrong, never rounded.
    mutable TupOfVec c_over_k_probe_;


    /**
    \brief Draw the c/k probe direction for a run.

    Called at the start of every run, after whatever reseed the caller does for the path, so the
    direction is a function of the random-number stream at that point and nothing else.

    \param size The number of coordinates the probe must have.
    */
    // Drawn per run, never lazily on first use: a lazy draw lands in whichever path first needs
    // the probe, so the direction a path used, and the draws it consumed, would depend on the
    // paths the same endgame ran before it, and on which thread ran them (#378, ADR-0071).
    void RefreshCOverKProbe(unsigned size) const
    {
        c_over_k_probe_as_drawn_.resize(size);
        for (unsigned ii = 0; ii < size; ++ii)
            c_over_k_probe_as_drawn_(ii) = RandomUnit<complex_dbl>();
        std::apply([](auto&... working){ (working.resize(0), ...); }, c_over_k_probe_);
    }


    /**
    \brief The fixed random direction the c/k estimate is projected along.

    An exact conversion of the direction as drawn, at the requested precision.  Converted, not
    rounded in place: the drawn values are doubles, which every multiple precision holds exactly,
    so the direction is the same in both lanes and survives any change of precision.

    \tparam ComplexT The complex number type.
    \param size The number of coordinates the probe must have.
    \param prec The working precision to supply it at.
    \return The probe, by const reference.
    */
    template<typename ComplexT>
    Vec<ComplexT> const& GetCOverKProbe(unsigned size, unsigned prec) const
    {
        using bertini::Precision;
        if (static_cast<unsigned>(c_over_k_probe_as_drawn_.size()) != size)
            RefreshCOverKProbe(size);   // samples of another size than this run began with

        auto& probe = std::get<Vec<ComplexT> >(c_over_k_probe_);
        bool stale = static_cast<unsigned>(probe.size()) != size;
        if constexpr (!std::is_same<ComplexT, complex_dbl>::value)
            stale = stale || Precision(probe) != prec;
        if (stale)
        {
            probe.resize(size);
            for (unsigned ii = 0; ii < size; ++ii)
                probe(ii) = ComplexT(c_over_k_probe_as_drawn_(ii));
            if constexpr (!std::is_same<ComplexT, complex_dbl>::value)
                Precision(probe, prec);
        }
        return probe;
    }


public:

    /**
    \brief An estimate of c/k from the three most recent geometric samples.

    Assumes the path is in the endgame operating zone, where the Puiseux asymptotics dominate; as
    the cycle-number estimate settles, successive values of this estimate settle with it, which is
    what CheckForCOverKStabilization watches for.

    It reads only the geometrically-spaced approach samples and the fixed probe, which every
    endgame flavor maintains -- the power series endgame's `samples_` and the Cauchy endgame's
    `pseg_samples_` are the same window under two names -- so it belongs here rather than to
    either flavor (b2#402).  Consult page 53 of \cite bertinibook for the heuristic.

    \tparam ComplexT The complex number type.
    \param samples The geometric approach samples; the last three are used.
    \return The estimate, raised to 1 if it is between 0 and 1.  Negative if the samples are moving
    apart, which no path in the operating zone does.  Zero if they moved by no more than the tolerance
    they are refined to, so that nothing can be said.
    */
    // Never take the absolute value: steps that double would read as steps that halve, c/k = 1, and a
    // path that has yet to leave the neighborhood of its start point would read as settled (#578).
    template<typename ComplexT>
    auto ComputeCOverK(SampCont<ComplexT> const& samples) const -> typename Eigen::NumTraits<ComplexT>::Real
    {
        using RealT = typename Eigen::NumTraits<ComplexT>::Real;
        using std::abs;
        using std::log;

        assert(samples.size()>=3);
        const Vec<ComplexT> & sample0 = samples[samples.size()-3];
        const Vec<ComplexT> & sample1 = samples[samples.size()-2];
        const Vec<ComplexT> & sample2 = samples[samples.size()-1];

        auto const resolution = SampleRefinementTolerance(sample2);
        if (!(static_cast<NumErrorT>((sample1 - sample0).template lpNorm<Eigen::Infinity>()) > resolution)
         || !(static_cast<NumErrorT>((sample2 - sample1).template lpNorm<Eigen::Infinity>()) > resolution))
            return RealT(0);

        const Vec<ComplexT> & rand_vector =
            GetCOverKProbe<ComplexT>(static_cast<unsigned>(sample0.size()), Precision(sample0));

        // //DO NOT USE Eigen .dot() it will do conjugate transpose which is not what we want.
        // //Also, the .transpose*rand_vector returns an expression template that we do .norm of since abs is not available for that expression type.
        RealT const log_ratio = log(abs((((sample2 - sample1).transpose()*rand_vector).template lpNorm<Eigen::Infinity>())/(((sample1 - sample0).transpose()*rand_vector).template lpNorm<Eigen::Infinity>())));
        RealT const estimate = log(RealT(this->EndgameSettings().sample_factor))/log_ratio;
        if (estimate > 0 && estimate < 1)
            return RealT(1);
        return estimate;
    }


    /**
    \brief Have the last few c/k estimates settled to within the user's threshold?

    The operating-zone test: consecutive estimates agreeing to within
    `min_for_c_over_k_stabilization`, for `num_needed_for_stabilization` of them, is taken as
    the cycle-number estimate having settled.  An estimate that is not positive is no cycle number, so
    a window that holds one has not settled.  Both endgames use this and mean the same thing by
    it (b2#402).

    \tparam T The element type of the estimate window, a real type.
    \param c_over_k_array The estimates so far, oldest first.
    \return Whether they have settled.
    */
    template<typename T>
    bool CheckForCOverKStabilization(std::deque<T> const& c_over_k_array) const
    {
        using RealT = typename Eigen::NumTraits<T>::Real;

        assert(c_over_k_array.size()>=this->EndgameSettings().num_needed_for_stabilization);
        for(unsigned ii = 1; ii < this->EndgameSettings().num_needed_for_stabilization ; ++ii)
        {
            RealT a = c_over_k_array[ii-1];
            RealT b = c_over_k_array[ii];
            if (!(a > 0) || !(b > 0))
                return false;

            RealT divide = a;
            if(a < b)
                divide = a/b;
            else
                divide = b/a;

            if(divide < this->EndgameSettings().min_for_c_over_k_stabilization)
                return false;
        }
        return true;
    }

protected:

    /**
    \brief convert the base endgame into the derived type.

    This enables the CRPT as used by the endgames
    */
    const FlavorT& AsFlavor() const
    {
        return dynamic_cast<const FlavorT&>(*this);
    }

    /**
    \brief Non-const version of AsFlavor
    */
    FlavorT& AsFlavor()
    {
        return dynamic_cast<FlavorT&>(*this);
    }

public:

    /// \brief Set the endgame boundary (start) time.
    void SetBoundaryTime(BCT const& t) { start_time_ = t; }
    /// \brief Set the final target time.
    void SetTargetTime  (BCT const& t) { target_time_ = t; }
    /// \return The endgame boundary (start) time.
    BCT const& BoundaryTime() const { return start_time_; }
    /// \return The final target time.
    BCT const& TargetTime()   const { return target_time_; }

    /**
    \brief Run the endgame from the stored boundary time to the stored target time.

    Re-precisions the stored times to match start_point before dispatching to RunImpl,
    so the caller never needs to worry about precision alignment.

    Call SetBoundaryTime() before invoking Run().
    */
    SuccessCode Run(Vec<BCT> const& start_point)
    {
        using bertini::Precision;
        // The run changes this thread's precision as it goes; the caller gets it back as it was,
        // however the run ends (#119).
        const ScopedThreadPrecision restore_thread_precision;
        // EVERY path enters here, so this is the per-run boundary an observer needs to tell
        // one path's samples from the next -- without it, a collector attached to a solver's
        // endgame concatenates every path into one undifferentiated heap.  Initializing was
        // declared, and handled by GoryDetailLogger, but emitted by nothing.
        NotifyObservers(Initializing<EmitterType>(this->AsFlavor()));
        // A run that ends before its first approximation must not leave the previous path's behind:
        // read after a failure, that is another path's answer.
        final_approximation_.resize(0);
        previous_approximation_.resize(0);
        cycle_number_ = 0;
        approximate_error_ = convergence_error_ = std::numeric_limits<NumErrorT>::infinity();
        // a run's c/k direction is drawn here, at its start, never inherited from an earlier run
        RefreshCOverKProbe(static_cast<unsigned>(start_point.size()));
        auto prec = Precision(start_point);
        BCT t  = start_time_;   Precision(t,  prec);
        BCT t0 = target_time_;  Precision(t0, prec);
        // Fixed precision runs today's straight-line RunImpl<BCT> verbatim (untouched).  Adaptive
        // precision takes the separate double-first driver, RunImplAMP, which lives in the flavor.
        // RunImplAMP is a member template (template<typename=void>) so the explicit fixed-precision
        // class instantiations never force-compile it -- hence the .template disambiguator here.
        if constexpr (tracking::TrackerTraits<TrackerType>::IsAdaptivePrec)
            return this->AsFlavor().template RunImplAMP<>(t, start_point, t0);
        else
            return this->AsFlavor().RunImpl(t, start_point, t0);
    }


    /**
    \brief Announce a completed sample point on the path, as a ComputedSamplePoint.

    The payload rides at BaseComplexT, so the adaptive endgame's hardware-double fast
    lane must convert -- and only pays for that when something is actually observing.
    Shared by the initial window here and by each flavor's time advance, so the
    conversion rule lives in one place.

    \param sample The newly completed sample point on the path.
    \param time The time value at which it was computed.
    \tparam ComplexT The complex number type the endgame is currently working in.
    */
    template<typename ComplexT>
    void EmitComputedSample(Vec<ComplexT> const& sample, ComplexT const& time)
    {
        if constexpr (std::is_same<ComplexT, BCT>::value)
            NotifyObservers(ComputedSamplePoint<EmitterType>(AsFlavor(), sample, time));
        else if (this->HasObservers())
        {
            Vec<BCT> ev_pt(sample.size());
            for (Eigen::Index i = 0; i < sample.size(); ++i) ev_pt(i) = BCT(sample(i));
            BCT ev_t(time);
            NotifyObservers(ComputedSamplePoint<EmitterType>(AsFlavor(), ev_pt, ev_t));
        }
    }

    /**
    \brief Refine every sample point to the endgame's refinement tolerance.

    A refinement that falls short is handled as ADR-0108 has it.  In the adaptive-numeric-type
    endgame the code is returned at once, so that the driver raises the precision of every sample and
    tries again.  Otherwise (fixed precision) no more digits are to be had: the sample stays as Newton
    left it, the rest are still refined, and the first such code is returned for the caller to note.
    The callers go on with the samples either way; no path ends because a refinement fell short.

    \tparam ComplexT The complex number type.
    \param[in,out] samples The samples, refined in place.
    \param times Their times.
    \return Success, or the code of the first refinement that fell short.
    */
    template<typename ComplexT>
    SuccessCode RefineAllSamples(SampCont<ComplexT> & samples, TimeCont<ComplexT> & times)
    {
        SuccessCode first_shortfall = SuccessCode::Success;
        for (size_t ii=0; ii<samples.size(); ++ii)
        {
            auto refine_success = this->RefineSample(samples[ii], samples[ii],  times[ii],
                                        this->SampleRefinementTolerance(samples[ii]),
                                        this->EndgameSettings().max_num_refinements);
            if (refine_success != SuccessCode::Success)
            {
                if constexpr (tracking::TrackerTraits<TrackerType>::IsAdaptivePrec)
                    if (this->adaptive_numeric_type_active_)
                        return refine_success;
                if (first_shortfall == SuccessCode::Success)
                    first_shortfall = refine_success;
                continue;
            }
            NotifyObservers(SampleRefined<EmitterType>(AsFlavor()));
        }

        if constexpr (tracking::TrackerTraits<TrackerType>::IsAdaptivePrec) // known at compile time
        {
            auto max_precision = this->EnsureAtUniformPrecision(times, samples);
        }

        return first_shortfall;
    }


    /**
    A function passed off to the precision-specific endgame part.

    Templated on ComplexT so the adaptive-numeric-type endgame can refine in the hardware-complex_dbl
    fast lane as well as in complex_mp.  The precision policy (FixedPrecEndgame / AMPEndgame) provides
    the matching RefineSampleImpl overload(s).  Fixed precision only ever instantiates this at BCT.
    */
    template<typename ComplexT>
    SuccessCode RefineSample(Vec<ComplexT> & result, Vec<ComplexT> const& current_sample, ComplexT const& current_time, NumErrorT tol, unsigned max_iterations) const
    {
        return this->RefineSampleImpl(result, current_sample, current_time, tol, max_iterations);
    }


    /**
    \brief Track through the tracker, adapting at the numeric-type boundary.

    The tracker's TrackPath I/O is fixed to BaseComplexT (its TrackerLoopInitialization / CopySolution
    are non-templatable virtuals).  When the adaptive-numeric-type endgame is computing in the hardware
    complex_dbl fast lane (ComplexT != BCT, i.e. the AMP case), we convert at the boundary: hand the tracker
    mpfr points at DoublePrecision -- so the AMP tracker uses its hardware-double slot internally -- then
    downcast the result back to complex_dbl.  If the tracker escalated internally
    (Precision() > DoublePrecision()), the caller's escalation hook discards this result and
    migrates the endgame to mpfr, so the truncating downcast is harmless.

    When ComplexT == BCT (every fixed-precision tracker, and the AMP endgame's mpfr lane) this is a direct,
    zero-overhead call to the tracker -- byte-identical to calling TrackPath itself.

    MICRO-OPT (future): a native complex_dbl TrackPath overload on the AMP tracker would remove the boundary
    conversion churn (~1-2% of a track).  Deferred -- see the sprint notes.
    */
    template<typename ComplexT>
    SuccessCode EndgameTrackPath(Vec<ComplexT> & result, ComplexT const& start_time, ComplexT const& end_time, Vec<ComplexT> const& start_point) const
    {
        return EndgameTrackPathOn(this->GetTracker(), result, start_time, end_time, start_point);
    }

    /// \brief Track through a given tracker, adapting at the numeric-type boundary as EndgameTrackPath does.
    ///
    /// The Cauchy endgame goes around its circles on a tracker of its own, over the log-polar
    /// homotopy (ADR-0098); everything else tracks on the endgame's tracker.
    /// \param tracker The tracker to track with.
    /// \param[out] result The point at end_time.
    /// \param start_time The time to start from, in the tracker's path variable.
    /// \param end_time The time to track to, in the tracker's path variable.
    /// \param start_point The point at start_time.
    /// \return The tracker's success code.
    template<typename ComplexT>
    SuccessCode EndgameTrackPathOn(TrackerType const& tracker, Vec<ComplexT> & result, ComplexT const& start_time,
                                   ComplexT const& end_time, Vec<ComplexT> const& start_point) const
    {
        if constexpr (std::is_same<ComplexT, BCT>::value)
        {
            return tracker.TrackPath(result, start_time, end_time, start_point);
        }
        else
        {
            using bertini::Precision;
            Vec<BCT> mp_start(start_point.size());
            for (Eigen::Index i = 0; i < start_point.size(); ++i) mp_start(i) = BCT(start_point(i));
            Precision(mp_start, DoublePrecision());

            BCT mp_t0(start_time); Precision(mp_t0, DoublePrecision());
            BCT mp_t1(end_time);   Precision(mp_t1, DoublePrecision());

            Vec<BCT> mp_result(start_point.size());
            auto code = tracker.TrackPath(mp_result, mp_t0, mp_t1, mp_start);
            if (code != SuccessCode::Success)
                return code;

            result.resize(mp_result.size());
            for (Eigen::Index i = 0; i < mp_result.size(); ++i) result(i) = complex_dbl(mp_result(i));
            return code;
        }
    }


    // EscalateAndMigrate bridges the AMP precision policy (NextEscalatedPrecision and the Cross* helpers,
    // all in AMPEndgame) with the flavor's container list (its MigrateContainersToPrecision).  It lives
    // here, not in AMPEndgame, because it needs AsFlavor(), which the precision-policy base lacks.  Member
    // template so the explicit fixed-precision class instantiations never force-compile it.  Raises the
    // working precision and migrates every durable container up to it; bounded by a runaway guard.
    /// \brief Raise the endgame to the next precision and migrate the containers' complex_dbl slot up to complex_mp when the tracker's authority escalates.
    template<typename Dummy = void>
    SuccessCode EscalateAndMigrate(unsigned guard)
    {
        if (guard > 64)
            return SuccessCode::HigherPrecisionNecessary;
        unsigned newprec = this->NextEscalatedPrecision();
        this->AsFlavor().template MigrateContainersToPrecision<>(newprec);
        this->current_endgame_precision_ = newprec;
        ThreadPrecision(newprec);
        return SuccessCode::Success;
    }


    // note: a ChangePrecision(unsigned) lived here until 2026-06-12; it called
    // flavor-level ChangePrecision methods that have never existed, so it could
    // not compile -- it just was never instantiated until explicit template
    // instantiation (ADR-0014) forced every member.  zero callers; deleted.
    // precision changes go through the PrecT policy (see prec_base.hpp).


    /**
    \brief This function is inferior to the templated Get<ConfigT> function provided
    */
    inline
    const auto & EndgameSettings() const
    {
        return Configured::template Get<EndgameConfig>();
    }

    /// \return The security (divergence-bailout) settings.
    inline
    const auto & SecuritySettings() const
    {
        return this->template Get<SecurityConfig>();
    }

    /// \return True when a dehomogenized norm calls for security truncation: above max_norm, or
    /// NaN.  NaN must count as beyond -- every IEEE comparison against NaN is false, so a plain
    /// `norm > max_norm` valve is BLIND to exactly the paths most likely to be diverging (a NaN
    /// dehom norm means the homogenizing coordinate vanished: the path is at infinity).
    template<typename RealT>
    bool BeyondSecurityMaxNorm(RealT const& norm) const
    {
        using std::isnan;
        return isnan(norm) || norm > static_cast<RealT>(this->SecuritySettings().max_norm);
    }

    /**
    \brief Measure how far apart the last two approximations are, setting both error estimates.

    `final_tolerance` is a number of correct digits of the solution the user receives, so the
    difference is taken between the dehomogenized points, relative to max(1, size of the latest).
    The internal representative cannot stand in for it: dehomogenizing divides by the homogenizing
    coordinate, which magnifies the error by about the size of the point (#515).

    A point beyond the security max_norm counts as infinite.  Its user coordinates blow up, so it is
    judged in the internal ones, where a point at infinity is an ordinary point.
    */
    // One function for both flavors and both lanes: they must differ in how they estimate the root
    // and in nothing else (ADR-0067).
    template<typename ComplexT>
    void MeasureConvergence(Vec<ComplexT> const& latest, Vec<ComplexT> const& previous) const
    {
        using std::isnan; using std::max;
        approximate_error_ = static_cast<NumErrorT>((latest - previous).template lpNorm<Eigen::Infinity>());

        if (BeyondSecurityMaxNorm(this->GetSystem().InfinityNormOfDehomogenized(latest)))
        {
            convergence_error_ = approximate_error_;
            return;
        }

        Vec<ComplexT> const latest_user = this->GetSystem().DehomogenizePoint(latest);
        Vec<ComplexT> const previous_user = this->GetSystem().DehomogenizePoint(previous);
        auto const difference = static_cast<NumErrorT>((latest_user - previous_user).template lpNorm<Eigen::Infinity>());
        auto const size = static_cast<NumErrorT>(latest_user.template lpNorm<Eigen::Infinity>());
        convergence_error_ = difference / max(NumErrorT(1), size);

        // a previous approximation at infinity gives NaN, which compares false with everything,
        // and the loop condition `error > tolerance` would read it as converged
        if (isnan(convergence_error_))
            convergence_error_ = std::numeric_limits<NumErrorT>::infinity();
    }

    /**
    \brief The tolerance to refine one sample to, in the internal coordinates Newton works in.

    An extrapolation is no better than its samples, so they are refined past the final tolerance, by
    `sample_point_refinement_factor`, in the coordinates and relative measure convergence is judged
    in: the user's point to within `tol * max(1, its size)`.  Newton measures its steps in the
    internal coordinates, and an internal error grows or shrinks on its way to the user's by
    System::DehomogenizationErrorGrowth, so the tolerance is converted by it, in both directions.

    Do not convert in one direction only.  Where the internal coordinates are larger than the
    user's, as on a patch that is nearly degenerate at the root, an absolute internal tolerance asks
    for digits of the scaling along the projective ray, which the user never receives and double
    precision cannot always give: one path of x^2 + 1 in 300 failed so (b2#605).  And the growth is
    taken group by group, never as a ratio of whole-point sizes, which would let one group's large
    internal coordinates loosen the tolerance of another.

    A fixed-precision tracker cannot add digits to reach a tolerance.  There a tolerance tighter
    than `tol` is used only if the working precision resolves it with the same factor to spare that
    `sample_point_refinement_factor` keeps between the samples and the endpoint.  The convergence test
    does not relax with it.
    */
    template<typename ComplexT>
    NumErrorT SampleRefinementTolerance(Vec<ComplexT> const& sample) const
    {
        using std::max;
        NumErrorT const tol = this->FinalTolerance() * this->EndgameSettings().sample_point_refinement_factor;

        if (BeyondSecurityMaxNorm(this->GetSystem().InfinityNormOfDehomogenized(sample)))
            return tol;   // on its way to infinity; judged in the internal coordinates

        // the size MeasureConvergence divides by
        auto const user_size = static_cast<NumErrorT>(this->GetSystem().DehomogenizePoint(sample).template lpNorm<Eigen::Infinity>());
        auto const growth = static_cast<NumErrorT>(this->GetSystem().DehomogenizationErrorGrowth(sample));
        NumErrorT const converted = tol * max(NumErrorT(1), user_size) / growth;
        if (!(converted > 0) || !std::isfinite(static_cast<double>(converted)))
            return tol;
        if (!(converted < tol))
            return converted;

        if constexpr (tracking::TrackerTraits<TrackerType>::IsAdaptivePrec)
            return converted;   // asks for more precision when it needs it
        else
        {
            auto const epsilon = static_cast<NumErrorT>(Eigen::NumTraits<ComplexT>::epsilon());
            return converted * this->EndgameSettings().sample_point_refinement_factor > epsilon ? converted : tol;
        }
    }

    /// \brief Construct the endgame for a tracker, with its configuration as a tuple.
    explicit EndgameBase(TrackerType const& tr, const ConfigsAsTuple& settings ) :
        EndgamePrecPolicyBase<TrackerType>(tr), Configured( settings ), PrecT(tr)
    {}


    /// \brief Construct the endgame for a tracker, with configs given in any order.
    template< typename... Ts >
    explicit
    EndgameBase(TrackerType const& tr, const Ts&... ts ) : EndgameBase(tr, Configs::Unpermute( ts... ) )
    {}


    /// \return The current cycle number.
    inline unsigned CycleNumber() const { return cycle_number_;}
    /// \brief Set the cycle number.
    inline void CycleNumber(unsigned c) { cycle_number_ = c;}
    /// \brief Increase the cycle number by the given increment.
    inline void IncrementCycleNumber(unsigned inc) { cycle_number_ += inc;}


    /**
    \brief Get the final tolerance to which we are tracking the solution.
    */
    inline
    const auto& FinalTolerance() const
    {
        return this->template Get<EndgameConfig>().final_tolerance;
    }



    /**
    \brief Setter for the final tolerance.
    */
    inline
    void SetFinalTolerance(NumErrorT const& ft)
    {
        // pre-ETI this member was never instantiated, hiding two defects: Get<>
        // returns const& (assignment through it cannot compile), and the old
        // BRT parameter type didn't match final_tolerance's storage (NumErrorT)
        auto settings = this->template Get<EndgameConfig>();
        settings.final_tolerance = ft;
        this->Set(settings);
    }




    /**
    \brief Get the most-recent approximation
    */
    template<typename ComplexT>
    inline
    const Vec<ComplexT>& FinalApproximation() const
    {
        return final_approximation_;
    }

    /**
    \brief Get the second-most-recent approximation
    */
    template<typename ComplexT>
    inline
    const Vec<ComplexT>& PreviousApproximation() const
    {
        return previous_approximation_;
    }

    /**
    \brief Get the most recent accuracy estimate
    */
    inline
    NumErrorT ApproximateError() const
    {
        return approximate_error_;
    }

    /**
    \brief Get the number the last convergence test compared with the final tolerance: the
    difference of the last two approximations in the user's coordinates, relative to max(1, the
    size of the latest).  For a point beyond the security max_norm, whose user coordinates mean
    nothing, it is the difference in the internal coordinates.
    */
    inline
    NumErrorT ConvergenceError() const
    {
        return convergence_error_;
    }


    /**
    Get the latest time at which a point on the path was computed
    */
    inline
    const BCT& LatestTime() const
    {
        return AsFlavor().LatestTimeImpl();
    }

    // /**
    // \brief Get the system being tracked on, which is referred to by the tracker.
    // */
    // inline
    // const System& GetSystem() const
    // {
    //  return GetTracker().GetSystem();
    // }


    /**
    \brief Copy samples and their times into the base number type, keeping each one's precision.

    \param[out] samples The points.
    \param[out] times The times.
    \param from_samples The points as the endgame holds them.
    \param from_times The times as the endgame holds them, one for each point: an endgame adds a
           time and its point together, and only after the point has been computed.
    */
    template<typename ComplexT>
    static void CopySamplesAs(SampCont<BCT>& samples, TimeCont<BCT>& times,
                              SampCont<ComplexT> const& from_samples, TimeCont<ComplexT> const& from_times)
    {
        assert(from_samples.size() == from_times.size() && "an endgame holds one time for each sample");
        samples.clear();
        times.clear();
        for (std::size_t ii = 0; ii < std::min(from_samples.size(), from_times.size()); ++ii)
        {
            if constexpr (std::is_same<ComplexT, BCT>::value)
            {
                samples.push_back(from_samples[ii]);
                times.push_back(from_times[ii]);
            }
            else
            {
                Vec<BCT> point(from_samples[ii].size());
                for (Eigen::Index jj = 0; jj < point.size(); ++jj)
                    point(jj) = BCT(from_samples[ii](jj));
                BCT time(from_times[ii]);
                Precision(point, DoublePrecision());
                Precision(time, DoublePrecision());
                samples.push_back(std::move(point));
                times.push_back(std::move(time));
            }
        }
    }

    /**
    \brief Populates time and space samples so that we are ready to start the endgame.

    ## Input

            start_time: is the time when we start the endgame process usually this is .1
            x_endgame_start: is the space value at start_time
            times: a deque of time values. These values will be templated to be ComplexT
            samples: a deque of sample values that are in correspondence with the values in times. These values will be vectors with entries of ComplexT.

    ## Output

        SuccessCode indicating whether tracking to all samples was successful.


    ## Details

        The first sample will be (x_endgame_start) and the first time is start_time.
        From there we do a geometric progression using the sample factor (which by default is 1/2).
        Hence, next_time = start_time * sample_factor.
        We track then to the next_time and construct the next_sample.

    \param start_time The time value at which we start the endgame.
    \param target_time The time value that we are trying to find a solution to.
    \param x_endgame_start The current space point at start_time.
    \param times A deque that will hold all the time values of the samples we are going to use to start the endgame.
    \param samples a deque that will hold all the samples corresponding to the time values in times.

    \tparam ComplexT The complex number type.
    */
    template<typename ComplexT>
    SuccessCode ComputeInitialSamples(const ComplexT & start_time,const ComplexT & target_time, const Vec<ComplexT> & x_endgame_start, TimeCont<ComplexT> & times, SampCont<ComplexT> & samples) // passed by reference to allow times to be filled as well.
    {
        using RealT = typename Eigen::NumTraits<ComplexT>::Real;
        assert(this->template Get<EndgameConfig>().num_sample_points>0 && "number of sample points must be positive");

        if constexpr (tracking::TrackerTraits<TrackerType>::IsAdaptivePrec)
        {
            assert(Precision(start_time)==Precision(x_endgame_start) && "Computing initial samples requires input time and space with uniform precision");
        }

        samples.clear();
        times.clear();

        samples.push_back(x_endgame_start);
        times.push_back(start_time);
        // The endgame's own input point, AT the boundary time: the coarsest sample of
        // the approach, and the widest |t| any consumer will ever see.  Without these
        // the sequence starts at boundary * sample_factor^(num_sample_points-1) --
        // measured, 0.1 -> 1.25e-2, throwing away most of the span before anyone
        // looks at it.
        EmitComputedSample(samples[0], times[0]);

        //start at 1, because the input point is the 0th element.
        for(unsigned ii=1; ii < this->template Get<EndgameConfig>().num_sample_points; ++ii)
        {
            // The next time is between the previous time and the target time; sample_factor
            // chooses where, usually the midpoint.
            ComplexT next_time = (times.back() + target_time) * RealT(this->template Get<EndgameConfig>().sample_factor);

            // Track into a point of our own, and add the time and the sample to the lists only
            // once the track has succeeded.  A track that fails writes nothing into its result,
            // so a slot added before the track would stay in the lists unwritten, and would be
            // handed out as one of the path's samples: leftover memory in double precision, NaN
            // in multiprecision.  AdvanceTime does the same.
            Vec<ComplexT> next_sample;
            auto tracking_success = this->EndgameTrackPath(next_sample, times.back(), next_time, samples.back());
            if (tracking_success!=SuccessCode::Success)
                return tracking_success;

            this->EnsureAtPrecision(next_time, Precision(next_sample));
            times.push_back(next_time);
            samples.push_back(std::move(next_sample));

            EmitComputedSample(samples.back(), times.back());
        }

        return SuccessCode::Success;
    }

    virtual ~EndgameBase() = default;
};

} }// end namespaces bertini


#endif
