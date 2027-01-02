//This file is part of Bertini 2.
//
//no_endgame.hpp is free software: you can redistribute it and/or modify
//it under the terms of the GNU General Public License as published by
//the Free Software Foundation, either version 3 of the License, or
//(at your option) any later version.
//
//no_endgame.hpp is distributed in the hope that it will be useful,
//but WITHOUT ANY WARRANTY; without even the implied warranty of
//MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
//GNU General Public License for more details.
//
//You should have received a copy of the GNU General Public License
//along with no_endgame.hpp.  If not, see <http://www.gnu.org/licenses/>.
//
// Copyright(C) Bertini2 Development Team
//
// See <http://www.gnu.org/licenses/> for a copy of the license,
// as well as COPYING.  Bertini2 is provided with permitted
// additional terms in the b2/licenses/ directory.

/**
\file bertini2/endgames/no_endgame.hpp

\brief The endgame that is off: track to the target time, then sharpen there with Newton's method.
*/

#pragma once

#include <limits>

#include "bertini2/endgames/base_endgame.hpp"
#include "bertini2/common/error.hpp"


namespace bertini{ namespace endgame{


/**
\class NoEndgame

\brief Finishes a path without an endgame: tracks it from the endgame boundary to the target time,
and sharpens the point there with Newton's method.

\ingroup endgame

Selected with `ZeroDimConfig::endgame = Endgame::None` (Python `endgame='none'`, classic
`endgamenum: 0`).  **Use it only when you know that every endpoint is nonsingular.**  That
knowledge is the only thing that justifies it, and nothing here checks it: at a singular endpoint
the path ends as the tracker ends it, and nothing watches for that (ADR-0125).  When it is known,
as it may be in a sweep between generic members of a family, an endgame's samples and
extrapolations cost time and add nothing.

A run is:

1. Track from the boundary to the target time in one call to the tracker, at the tracking
   tolerance the tracker is given (a solver gives it `newton_during_endgame`).  A path the tracker
   truncates on its way to infinity ends with the tracker's code.
2. At security level 0, a point beyond the security `max_norm` ends the path as
   SecurityMaxNormReached, as the other endgames end such a path.
3. Take Newton steps at the target time one at a time, at most `max_num_refinements` of them,
   measuring each with MeasureConvergence, the test the other endgames pass: the change in the
   user's coordinates, relative to the size of the point.  The first step under `final_tolerance`
   ends the run successfully; otherwise the path ends as FailedToConverge.

Each step goes through the precision policy, so under adaptive precision a step whose linear solve
fails is taken again at a higher precision.  The final and previous approximations are the last
two Newton iterates, so ApproximateError() and ConvergenceError() describe the last step.  There is
no cycle number: CycleNumber() stays 0, and a solver leaves the path's cycle number empty.

The samples are the point at the boundary and the point the tracker reached at the target time.

\tparam PrecT The precision policy, FixedPrecEndgame or AMPEndgame.
*/
template<typename PrecT>
class NoEndgame :
    public virtual EndgameBase<NoEndgame<PrecT>, PrecT>
{
public:
    using BaseEGT = EndgameBase<NoEndgame<PrecT>, PrecT>;  ///< The base endgame type.
    using FinalEGT = NoEndgame<PrecT>;  ///< The final (derived) endgame type.
    using TrackerType = typename BaseEGT::TrackerType;  ///< The path-tracker type.

    using BaseComplexT = typename BaseEGT::BaseComplexT;  ///< The complex number type.
    using BaseRealT = typename BaseEGT::BaseRealT;  ///< The real number type.

    using EmitterType = NoEndgame<PrecT>;  ///< The event-emitter type.

protected:

    using EndgameBase<NoEndgame<PrecT>, PrecT>::NotifyObservers;

    using BCT = BaseComplexT;  ///< The complex number type.

    using Configs = typename AlgoTraits<FinalEGT>::NeededConfigs;  ///< The configuration bundle (Configured base).
    using ConfigsAsTuple = typename Configs::ToTuple;  ///< The configuration structs as a tuple.

    SampCont<BCT> samples_;  ///< The point at the boundary, and the point the tracker reached at the target time.
    TimeCont<BCT> times_;    ///< The time of each sample.

public:

    /// \return The time of the latest sample: the target time once the tracker has reached it, else the boundary time.
    const BCT& LatestTimeImpl() const
    {
        return times_.empty() ? this->start_time_ : times_.back();
    }

    /**
    \brief Copy out the samples of the run: the point at the boundary, and the point the tracker
    reached at the target time, if it got there.

    \param[out] samples The points, each at the precision it was computed in.
    \param[out] times The time of each point.
    */
    void CopyLatestSamples(SampCont<BCT>& samples, TimeCont<BCT>& times) const
    {
        this->CopySamplesAs(samples, times, samples_, times_);
    }

    /// \brief Construct the endgame for a tracker, with its configuration as a tuple.
    explicit NoEndgame(TrackerType const& tr, const ConfigsAsTuple& settings)
      : EndgamePrecPolicyBase<TrackerType>(tr), BaseEGT(tr, settings)
    {}

    /// \brief Construct the endgame for a tracker, with configs given in any order.
    template< typename... Ts >
    explicit
    NoEndgame(TrackerType const& tr, const Ts&... ts ) : NoEndgame(tr, Configs::Unpermute( ts... ) )
    {}

    /**
    \brief Track from \p start_time to \p target_time, then sharpen the point there.  Called by
    EndgameBase::Run, which resets the approximations and the errors first.

    \param start_time The boundary time.
    \param start_point The point on the path at the boundary time.
    \param target_time The time to finish at.
    \return Success, or the code the path ended with.
    */
    SuccessCode RunImpl(BCT const& start_time, Vec<BCT> const& start_point, BCT const& target_time)
    {
        if (start_point.size()!=static_cast<Eigen::Index>(this->GetSystem().NumVariables()))
        {
            std::stringstream err_msg;
            err_msg << "number of variables in start point for the endgame that is off, " << start_point.size()
                    << ", must match the number of variables in the system, " << this->GetSystem().NumVariables();
            throw InvalidArgument(err_msg.str());
        }

        // thread-local only: the endgame may run on a std::thread worker.  The run works at the
        // start point's precision, and its caller, Run or any other, gets its own back however the
        // run ends.
        const ScopedThreadPrecision restore_thread_precision;
        ThreadPrecision(Precision(start_point));

        samples_.clear();
        times_.clear();
        samples_.push_back(start_point);
        times_.push_back(start_time);
        this->EmitComputedSample(start_point, start_time);

        Vec<BCT> at_target(start_point.size());
        auto const tracking_success = this->EndgameTrackPath(at_target, start_time, target_time, start_point);
        if (tracking_success != SuccessCode::Success)
        {
            NotifyObservers(EndgameFailure<EmitterType>(*this));
            return tracking_success;
        }

        // the adaptive tracker may have finished at a higher precision than it started
        BCT time = target_time;
        this->EnsureAtPrecision(time, Precision(at_target));
        samples_.push_back(at_target);
        times_.push_back(time);
        this->EmitComputedSample(at_target, time);

        if (this->SecuritySettings().level <= 0
            && this->BeyondSecurityMaxNorm(this->GetSystem().InfinityNormOfDehomogenized(at_target)))
        {
            NotifyObservers(SecurityMaxNormReached<EmitterType>(*this));
            return SuccessCode::SecurityMaxNormReached;
        }

        return SharpenAtTarget(at_target, time);
    }

    /// \brief The adaptive-precision run: the same as RunImpl, whose tracking and refining adapt
    /// their own precision.  A member template, as the other endgames' is, so that the
    /// fixed-precision instantiations never compile it.
    template<typename Dummy = void>
    SuccessCode RunImplAMP(BCT const& start_time, Vec<BCT> const& start_point, BCT const& target_time)
    {
        return RunImpl(start_time, start_point, target_time);
    }

private:

    /**
    \brief Newton's method at the target time, one step at a time, each step measured as the
    endgames measure convergence.

    \param at_target The point the tracker reached at the target time.
    \param time The target time, at the precision of \p at_target.
    \return Success when a step is under the final tolerance; FailedToConverge when
    `max_num_refinements` steps were not enough; or the code of a step that could not be taken.
    */
    SuccessCode SharpenAtTarget(Vec<BCT> const& at_target, BCT time)
    {
        using bertini::Precision;
        // A tolerance no step can fail, so that each call takes exactly one step and only a failed
        // linear solve is a failure (on which the adaptive precision policy raises the precision).
        // Whether the step was small enough is measured below, in the user's coordinates.
        NumErrorT const any_step = std::numeric_limits<NumErrorT>::infinity();

        Vec<BCT>& latest = this->final_approximation_;
        Vec<BCT>& previous = this->previous_approximation_;
        latest = at_target;
        for (unsigned step = 0; step < this->EndgameSettings().max_num_refinements; ++step)
        {
            previous = latest;
            auto const step_success = this->RefineSample(latest, previous, time, any_step, 1);
            if (step_success != SuccessCode::Success)
            {
                NotifyObservers(RefiningFailed<EmitterType>(*this));
                return step_success;
            }
            // a step taken at a higher precision leaves the others behind it
            Precision(previous, Precision(latest));
            this->EnsureAtPrecision(time, Precision(latest));

            this->MeasureConvergence(latest, previous);
            NotifyObservers(ApproximatedRoot<EmitterType>(*this));
            if (this->convergence_error_ < this->FinalTolerance())
            {
                NotifyObservers(Converged<EmitterType>(*this));
                return SuccessCode::Success;
            }
        }
        NotifyObservers(RefiningFailed<EmitterType>(*this));
        return SuccessCode::FailedToConverge;
    }
};


}} // namespaces
