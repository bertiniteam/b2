# ADR-0089: There is one Newton iteration, and refining a point is one operation

**Status:** Accepted
**Date:** 2026-12-23

## Context

The core had two Newton loops, the trackers' corrector and `NewtonRefine`, and Python had two
ways to refine a point that disagreed on arguments, defaults and what they returned.  One of them,
`tracker.refine`, could not be called at all (#511).  Neither kept more than its last step, so the
order of convergence, which is the evidence a deflation is finished, was lost (#503).
Gauss-Newton, for overdetermined systems, is wanted next (#544) and would have been a third loop.

## Decision

- **`IterateNewton` (`trackers/newton_iteration.hpp`) is the only loop.**  How a step is computed
  and when to stop are its arguments.  The corrector passes tracking's stopping rules, adaptive
  precision's criteria among them; `NewtonRefine` passes a tolerance and keeps every step's size.
  Gauss-Newton is another way to compute a step, not another loop.
- **Refining a point is `NewtonRefine`, whoever asks.**  In Python `newton_refine(system, start)`
  and `tracker.refine(point, time)` (renamed `tracker.newton_refine` with ADR-0102) run it and return a `NewtonRefineResult`; the tracker supplies
  its system and default settings.  The result says nothing that only holds for a square system.
- **A step's size is the relative difference in the user's coordinates**, as an accuracy is
  everywhere else in b2.  The corrector keeps its own absolute measure, because adaptive
  precision's criteria are stated in it.
- `achieved` is never below what the working precision can show: a last step of exactly zero means
  no further step can be seen, not that the point is exact.  `step_norms` keeps the raw zero.
- With recording on, a refinement is a run with one point, so provenance passes through it.

## Consequences

- **Do not write another Newton loop.**  Pass `IterateNewton` a different step or stopping rule.
- The corrector's results are unchanged bit for bit by sharing the loop, and must stay so.
- The C++ `Tracker::Refine` (renamed `Tracker::NewtonCorrect` with ADR-0102) stays: endgames use it, and need adaptive precision's verdict
  (`HigherPrecisionNecessary`), which a refinement at one precision does not give.
- `tracker.refine(result, point, time)`, which fills an argument, is gone from Python without a
  deprecation, since no call to it ever succeeded.
- A refinement runs at one precision, the point's.  Raising it as needed is a possible option.
