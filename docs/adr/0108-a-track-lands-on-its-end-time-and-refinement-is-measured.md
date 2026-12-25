# ADR-0108: A track lands on its end time, and refinement at a fixed time is measured, not predicted

**Status:** Accepted
**Date:** 2026-12-25

## Context

A tracker's job is to reach the end time it is given.  It did not quite: the time was the running
sum of the steps, and the loop stopped when that sum was within a relative epsilon of the end, so a
track could stop a unit of rounding short and return the point there.  When steps divided the
interval, rounding could also leave a remainder bigger than that epsilon and smaller than any step
the precision resolves; it was taken as a step of its own, a "sliver" (#617).  The power-series
endgame tracks t to t/2 with steps that are powers of two, so slivers were common: on Katsura-6, 63
of the 325 tracks run in double ended with a step under 1e-10 of the interval.  In log-polar time
(ADR-0098) the end of an arc is far from 0, and the time left to go, which AMP's rules use as the
scale of a step, is not the size of the time.

The endgames refine their samples to `final_tolerance * sample_point_refinement_factor`, divided by
the user-to-internal magnification (ADR-0084): about 7e-14 by default.  They refined through the
tracker's corrector with AMP criteria B and C switched on (\cite AMP1, \cite AMP2).  Logging every
Newton iteration of every sample refinement showed that in double a refinement never took a second
step: either the first correction was already within the tolerance, or criterion C, with its safety
digits, asked for 16.1 to 16.8 digits at condition numbers of 25 to 75, and the refinement answered
HigherPrecisionNecessary.  The endgame then moved to multiple precision for the rest of the path.
So whether a path stayed in double was decided by whether its samples happened to arrive within the
tolerance, and a sliver, being a tiny step, was in effect a free extra correction: 96% of the
refinements after a sliver passed, 90% after an ordinary last step.  On Katsura-8 with the
power-series endgame (b2's default) more than half the paths did their endgames in multiple
precision (#580).  Landing exactly on the end time removed the slivers and made this worse.

Bertini 1 refines its power-series samples without AMP criteria, to 10^-(P-4) for P digits of
working precision, and a refinement that falls short leaves the sample and raises no precision (its
caller ignores the result).  Measured on Katsura-6 and -8 against Newton at 60 digits, refining
without criteria keeps nearly every path in double with the same endpoint errors.  But its target
alone cannot be b2's: the AMP tracker's precision floor for the final tolerance, `digits_final_`, is
never set, so a refinement that fails to reach a tolerance tied to `final_tolerance` is the only
thing that raises an endgame's precision for a tight one.  With Bertini 1's target, a Cauchy solve of
Katsura-6 asked for 1e-20 stayed in double for all 82,581 refinements and lost every path.

## Decision

- **A track lands on its end time.**  The last step goes to `endtime_` itself: the corrector solves
  there, the time is set to it rather than summed, and the loop ends when the time is the end time
  (`Tracker::NextStepReachesEnd`, `TimeAfterStep`), as AMP2 section 2.3 has it.
- **A remainder of rounding is not a step.**  If a full step would leave less than
  10^(s-P) max(|t|, |t_end|), with s = `TimeSafetyDigits` (3, the same digits as AMP's minimum step,
  AMP1 section 4), the step lands now.  It is judged by the size of the times, not by the time left
  to go; the two agree for every track ending at 0.
- **Refinement at a fixed time consults no AMP criterion** (`Tracker::RefineAtTime`, which the
  endgames use; it was the tolerance overload of `NewtonCorrect`).  It takes Newton steps until one
  is within the tolerance (Success) or the iterations run out (FailedToConverge).  A converged step
  is the evidence that the precision sufficed.  Tracking keeps criteria B and C.
- **The refinement target stays tied to `final_tolerance`** (ADR-0084), and a measured failure to
  reach it raises precision, as before.  That is what still carries a tight final tolerance to the
  digits it needs.

Katsura-8 with the power-series endgame, five seeds: 246 to 256 of 256 paths in double instead of 38
to 205, and 2.1 to 2.5 s instead of 3.6 to 7.9 s; with the Cauchy endgame 255 to 256 in double.
Endpoint errors equal develop's to three digits on every run; at `final_tolerance` 1e-20 both
endgames reach 30 digits and develop's accuracy.

## Consequences

- **Do not put AMP criteria back into refinement at a fixed time**, and do not route endgame
  refinements through the tracking corrector: in double they refuse tolerances that double reaches,
  and the endgames leave double for nothing.
- **Do not make the refinement target depend on the precision alone** (Bertini 1's 10^-(P-4)) while
  nothing else raises precision for the final tolerance: tight tolerances would never get their
  digits.  If `digits_final_` or something like it ever sets the precision for the final tolerance
  up front, this can be revisited.
- **Do not sum steps to reach the end time, or end a track "close enough" to it.**  A caller gets the
  point at the end time it asked for.
- **Do not judge a remainder by the time left to go.**  That measure holds only for tracks ending at
  0, which log-polar arcs (ADR-0098) and the spiral endgame are not.
- Endpoint values change in their last bits, and which paths escalate changes: `BehaviorNumber` went
  up with this change.
- The fixed-precision trackers' `LatestNormOfStep` now reports the corrector's last step (it was
  always 0), so their paths' `newton_residual` is real.
