# ADR-0084: Convergence is judged in the user's coordinates, relative to the size of the point

**Status:** Accepted; amended 2026-12-25 (#605: the samples' tolerance is converted both ways, group by group)
**Date:** 2026-12-23

## Context

An endgame accepts a path when its last two approximations of the endpoint agree to
`final_tolerance`.  Both endgames measured that agreement on the solver's internal
coordinates: the homogenized point on its patch.  The user receives the dehomogenized
point.  Dehomogenizing divides by the homogenizing coordinate, which magnifies the error by
about the size of the point, so nothing bounded the error of what was returned (#515).

`final_tolerance` has always been thought of as a number of correct digits: a relative
tolerance.  It was not one, in the coordinates a user reads.

The same-point test compared dehomogenized endpoints with an absolute tolerance, so its
meaning changed with their size too.

## Decision

- **Convergence** is judged on the dehomogenized approximations: the infinity norm of their
  difference, divided by max(1, the infinity norm of the latest), is compared with
  `final_tolerance`.  The floor of 1 makes the test absolute for small points, where a
  relative test would ask for digits of a zero.
- **A point beyond the security `max_norm`** counts as infinite and is judged in the internal
  coordinates, as before.  Its user coordinates blow up, and with truncation turned off a point at
  infinity must still be able to converge.
- **Samples** are refined to `final_tolerance * sample_point_refinement_factor` in the same
  measure.  An extrapolation is no better than its samples, so a test in the user's coordinates on
  samples refined in the internal ones could ask for accuracy the samples do not have.  With a
  fixed-precision tracker the refinement stops at what the precision can resolve; without that, paths
  that converge well enough in double failed in the refinement.
- **The same-point test** uses the same relative measure, so
  `same_point_tolerance_multiplier` is a factor on the accuracy that was asked for, at any scale.
- One function, `EndgameBase::MeasureConvergence`, measures it for both endgames, in every
  precision.  They differ in how they estimate the root and in nothing else (ADR-0067).

This is the behaviour, not an option.  A setting would leave the default promising accuracy it
does not deliver.

## Consequences

- **Do not compare `ApproximateError()` with `final_tolerance`.**  It is the internal
  difference, kept for reporting (ADR-0069).  `ConvergenceError()` is what the test uses.
- `accuracy_estimate_user_coords` of a finite solution is at most
  `final_tolerance * max(1, size)`.  Both estimates keep their names and meanings.
- `accuracy_digits` counts digits of agreement in the user's coordinates.  ADR-0069 derived it
  from the internal estimate, on the ground that a count of digits has no coordinates; it does.
- Paths to large endpoints work harder: more rounds, and more often in multiple precision.
- The test compares successive approximations.  It bounds the true error only if the
  approximations are converging at the expected rate; an extrapolation with a wrong cycle number
  can pass it (#539).
- The ask that identifies a recorded solve does not name the algorithm (#420), so this change alone
  would have let solves recorded before it be recalled.  It ships with `b2cfgenc/5` (ADR-0085), which
  makes them new asks.

## Amendment (2026-12-25, #605): the samples' tolerance is converted both ways, group by group

- The samples' tolerance was converted from the user's coordinates to the internal ones only where
  that tightened it (the internal point smaller than the user's).  Where the internal point is the
  larger, it stayed `final_tolerance * sample_point_refinement_factor`, absolute, in the internal
  coordinates.  That happens when the random patch is nearly degenerate at the root: for x^2 + 1 in
  double, about 40 times on 0.3% of seeds.  Newton's noise there is about 1e-13 and lies along the
  projective ray, which the user's point does not see, and the refinement of a sample failed on it.
  The power-series endgame lost a root of x^2 + 1 on 30 of 10,000 seeds; it now loses none (0.002%
  of seeds remain, on patches more than 400 times degenerate, where the converted tolerance is below
  the noise too).
- The conversion is `System::DehomogenizationErrorGrowth`: how far the user's point moves when each
  internal coordinate moves by delta, taken group by group, `(1 + |y/h|) / |h|` for a dehomogenized
  group and 1 for any other.  A ratio of whole-point sizes would let one group's large internal
  coordinates loosen the tolerance of another group, whose errors they do not shrink.
- Do not return to a one-sided conversion, and do not convert by a ratio of whole-point sizes.
