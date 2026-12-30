# ADR-0119: Points are compared relative to their size

**Status:** Accepted
**Date:** 2026-12-30

## Context

The library compared points in two ways.  The zero-dimensional solve groups endpoints into one
solution when they are within `SamePointTolerance()` relative to their size (`GroupSamePoints`:
`|a - b|_inf < tol * max(1, |a|_inf, |b|_inf)`), as accuracy is judged since ADR-0084.  But the
public comparison, `IsSamePoint` / `IsDistinct` (`bertini.is_distinct_up_to`, #304), was absolute,
`|a - b|_inf <= tol`, and the solver's point lookup, `metadata_for`, used it.

An absolute tolerance means a different number of correct digits at every size.  For points of
size 1e8, a tolerance of 1e-6 asks for 14 digits; for points of size 1e-3, it ignores the first
three.  So a caller using `is_distinct_up_to` to deduplicate points (a decomposition registering
vertices, b2-real comparing critical points) had to rescale the tolerance per point, and
`metadata_for` could fail to find a solution the solve had clustered, or find two.

Python callers also measured the distance themselves, in Python over multiprecision values: 36 µs
for three coordinates at 60 digits, tens of thousands of times in a surface decomposition (#670).

## Decision

- **One measure, the solve's:** `RelativeDistance(a, b) = |a - b|_inf / max(1, |a|_inf, |b|_inf)`,
  symmetric in the two points.  `IsSamePoint(a, b, tol)` is `RelativeDistance(a, b) <= tol`;
  `IsDistinct` is its negation; points of different lengths are distinct.  `metadata_for` matches
  through it, so a point is found at the scale the solve clustered it.
- The floor of 1 keeps the comparison absolute up to size 1, as ADR-0107 does for realness: a
  relative test there would ask for digits of a zero.
- The scale is the larger of the two points' sizes, not the second point's alone (#670 proposed
  `max(1, |q|_inf)`), so the distance does not depend on the order of the arguments, and is
  `GroupSamePoints`'s.
- **A multiprecision difference is taken at the higher of the two numbers' precisions**, never the
  default precision, into a per-thread scratch number; the moduli are then taken in double.  The
  result is a double: a distance compared with a tolerance needs no more.
- From Python, `bertini.norm_inf`, `bertini.relative_distance` and `bertini.is_distinct_up_to` are
  one core call each.  Lists, and two points of different number types, are converted at the seam
  to the wider type.

## Consequences

- **Do not make the point comparison absolute again**, in C++ or Python, and do not give
  `is_distinct_up_to`, `metadata_for` and the solve's clustering different measures.  A caller that
  wants an absolute comparison computes `norm_inf(p - q)` itself.
- Do not take the difference at the default precision: two points known to 60 digits, compared
  while the default is 20, would round their difference away.
- Do not compute the scale from one argument only; the distance must stay symmetric.
- Code that called `is_distinct_up_to` with an absolute tolerance on points larger than 1 now
  compares more loosely, by their size.  Up to size 1 nothing changes.  No computed result changes:
  the solve already clustered this way, and the comparison is used only to look points up.
- Finiteness stays absolute, as in ADR-0107.
