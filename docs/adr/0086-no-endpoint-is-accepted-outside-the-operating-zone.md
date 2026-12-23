# ADR-0086: No endpoint is accepted before the path is in the endgame operating zone

**Status:** Accepted
**Date:** 2026-12-23

## Context

An endgame accepts an endpoint when successive approximations agree.  A path that starts beside a
multiple root hardly moves until t is tiny, so its approximations agree at once, on a point near where
it started.  Both endgames accepted such paths at t = 1e-2 with cycle number 1 and an endpoint wrong
by as much as 0.08, and reported success (#578).

The samples say what is happening.  The estimate of c/k comes from the ratio of successive steps: steps
that shrink give a positive c/k.  On these paths the steps double, and c/k is -1, which is no cycle
number.  The sign was lost twice: `ComputeCOverK` took an absolute value, so doubling read as halving,
and the bound on the power series search mapped every estimate below 1 to 1.  The power series endgame
also computed whether the path had settled, and only announced it.

## Decision

- `ComputeCOverK` keeps the sign.  It returns zero, no estimate, when the samples moved by no more
  than the tolerance they are refined to.
- The stabilization test fails on any estimate that is not positive.
- The power series endgame accepts an endpoint only once its estimates have settled.  Once they have,
  steps too small to measure do not undo it: a path that converges goes quiet.
- `cycle_cutoff_time` is a field of `EndgameConfig` and applies to both endgames.  Closer to the target
  time than that, the test is no longer consulted.  It is the way out for a path that never moves.

## Consequences

- **Do not take the absolute value of the logarithm**, and do not clamp a negative estimate to 1.
- Do not remove the cutoff.  A path that never moves would then never be accepted.
- The cutoff is also the limit of the protection: a path that starts so close to a multiple root that
  it does not visibly move before t = 1e-8 can still be accepted early.  Starting 0.03 or more away, 0 of
  1920 paths were wrong; starting 0.01 to 0.0001 away, 20 of 480 were with the power series endgame and
  130 of 480 with Cauchy.  Lowering `cycle_cutoff_time` moves the limit.
- Simple paths take a few more rounds: cyclic-5 and cyclic-6 are 5% and 7% slower.
- A Newton step on the target at the endpoint was considered as a check and rejected.  Endpoints are
  often singular, where it says little, and in double roundoff hides exactly these errors.
