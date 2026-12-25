# ADR-0107: Realness is judged relative to the size of the point

**Status:** Accepted
**Date:** 2026-12-25

## Context

An endpoint was classified real when the largest imaginary part of its dehomogenized,
non-auxiliary coordinates was at most `PostProcessingConfig::real_threshold`, default 1e-8
(Bertini 1's `ImagThreshold`), an absolute number.  `bertini.is_real(point, tol=1e-10)` did the
same with its own tolerance.

Since ADR-0084 an endpoint's accuracy is judged relative to max(1, its size), and `newton_refine`
measures its steps the same way (ADR-0089).  A real root of size S therefore comes back with
imaginary parts of about its relative accuracy times S.  Past some size an absolute threshold
calls such a root complex however accurate it is: in #637 the real roots of
{x^2 - R^2, y - 2x}, with imaginary parts 6.6e-16 of their size, were complex to the metadata
from size 2e7 and to `bertini.is_real` from size 2e6.  A downstream real-geometry code dropped
real points this way and lost the cells they belonged to.

## Decision

- **A point is real** when the largest imaginary part of its coordinates is at most
  `threshold * max(1, size)`, the size being the infinity norm of the same coordinates: the
  dehomogenized ones that are not auxiliary.  `System::IsReal` measures it, so the metadata, the
  report's count and the real-solution filters all use it.
- An auxiliary coordinate counts toward neither the imaginary part nor the size.  Otherwise an
  ungoverned coordinate (b2#403) would excuse any imaginary part elsewhere.
- **`bertini.is_real`** uses the same measure over the coordinates it is given, and its default
  tolerance is `real_threshold`'s, 1e-8.  Both compare with `<=`.
- The floor of 1 keeps the test absolute up to size 1, where it was before: a relative test there
  would ask for digits of a zero.

This is the behaviour, not an option, as in ADR-0084.

## Consequences

- **Do not make the realness test absolute again**, in C++ or Python, and do not compare an
  imaginary part with `real_threshold` without the size.  The two must agree with each other and
  with how accuracy is judged.
- **Finiteness stays absolute.**  `endpoint_finite_threshold`, the security `max_norm` and path
  truncation are statements about size, so a relative measure would be meaningless for them.
- Some endpoints that were complex are now real: large ones, with imaginary parts below
  `real_threshold` times their size.  `BehaviorNumber` was raised to 6, so solves recorded before
  are new asks rather than recalls of a classification made under the old rule.
- Bertini 1's `ImagThreshold` is absolute.  A classic input file's value means the relative
  threshold here; the two agree for solutions of size up to 1.
