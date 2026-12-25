# ADR-0110: An endpoint's condition number is measured on the conjugate patch, in the user's coordinates its singular values are published raw, and each measure is named for its coordinates

**Status:** Accepted
**Date:** 2026-12-25

## Context

A zero-dimensional solve reports, for each endpoint, the spectral condition number of the target
system's Jacobian there, and classifies the endpoint singular when it exceeds
`condition_number_threshold` (Bertini 1's `CondNumThreshold`, ADR-0015).  It was measured on the
homogenized system with its random patch: the Jacobian `[DF; a]` at the endpoint's representative on
the patch `a . x = 1`.  That number depends on the patch (#645).  Where the patch's hyperplane passes
close to a root, the representative is large, and the condition number grows with it: for x^2 + 1 it
ranged from 1.02 to 8155 over seeds 0 to 1999, at the same two roots.  For (x - 10^6)(x + 1) it
reached 6.1e7, near the threshold of 1e8, at a simple root.  cyclic-5's 70 solutions, which fall in
two symmetry classes and so should have two condition numbers, had values from 8.28 to 1.42e5.

The endgame already tracks on the conjugate patch at each path's boundary point (ADR-0109).  Of all
patches it is the one fixed by the point alone: `conj(X / |X|) . x = 1`, on which the point has unit
length in each group.

A user also asked what the condition number is in their own coordinates (#653): the solver's number
is about the homogenized system, and the two differ, especially for solutions of large size.

## Decision

- **Internally, every patched endpoint is measured at its unit representative, as the conjugate
  patch would measure it** (`System::UnitRepresentative`).  There the patch's rows are orthonormal
  and orthogonal to the rows of the functions' Jacobian DF (Euler's relation, `DF x = 0` at a root,
  group by group), so the patched Jacobian's singular values are DF's and one 1 per group.
  `condition_number_internal_coords = max(s_1, 1) / min(s_n, 1)`, s = DF's singular values, and no
  patch enters it.
- **`singular_values_internal_coords` are DF's own**: one per function, without the patch's rows, at the unit
  representative.  They no longer include the patch's (it was n + 1 values for n functions in one
  group; it is n).
- **An unpatched system is measured as before**, `s_1 / s_n` of its whole Jacobian at the endpoint.
  Such systems are tracked in the user's own coordinates on purpose (a real numerical decomposition
  keeps real paths real that way), and there is no patch to choose.
- **In the user's coordinates, the singular values are published raw, beside their plain ratio**:
  `singular_values_user_coords` are those of `System::JacobianInUserCoordinates`, the user's
  functions differentiated with respect to the user's own variables at the user's point.  An affine
  group is evaluated with its homogenizing coordinate at 1, without that coordinate's column; a
  projective group is taken at unit length with its conjugate-patch row.
  `condition_number_user_coords = s_1 / s_n` of them.
  - The plain ratio says how distorted the Jacobian is, how many digits a linear solve with it loses.
    It does not say how small the Jacobian is, so it cannot see a root at which the Jacobian shrinks
    evenly: one equation in one variable always reads 1, the double root of (x - 1)^2 included.
  - Anchoring the user's values at 1, as the conjugate patch anchors the internal ones, would detect
    that, but in the user's coordinates the anchor is a unit convention: rescale the equations by
    10^6 and the number moves 10^6-fold.  The solver cannot know the right units.
  - So no single measure is chosen for the caller.  The values are published, and anyone can form
    the ratio, the anchored ratio, a numerical rank at a tolerance of their own, or the smallest
    value alone (which bounds the error per unit of residual, in the user's units).
- **At infinity the user's coordinates do not exist**: `condition_number_user_coords` is NaN and
  `singular_values_user_coords` empty for an endpoint classified infinite, and for a path whose
  endgame did not succeed.  NaN means "not computed": two NaNs in one field compare equal, in C++ and
  in Python, and a path result carries the field through an archive by its bit pattern (a Boost text
  archive cannot read NaN back).
- `is_singular` keeps using `condition_number_internal_coords`.
- **Every condition measure says in its name which coordinates it is in**, for ADR-0069's reason: a
  reader takes an unqualified name to be in their own coordinates, and beside the `_user_coords`
  pair the bare names would read that way.  `condition_number` and `singular_values` are retired,
  not aliased: reading them in Python raises a `RuntimeError` naming both successors (not an
  `AttributeError`, which `getattr(m, name, None)` would swallow).  The records and the metadata's
  JSON are written under the new keys, and read under either, so what was written before still
  loads (holding what was measured then, on the random patch).  The setting
  `condition_number_threshold` keeps its name, Bertini 1's `CondNumThreshold`; it is compared with
  the internal number.

## Consequences

- x^2 + 1's condition number is exactly 2 on every seed (DF = (2h, 2x) has norm 2 at the unit
  representative); (x - 10^6)(x + 1)'s is 1.000001e6 at both roots; cyclic-5's are 14.7 and 52.8,
  one per symmetry class; cyclic-6's range from 49 to 628 (11.2 to 3650 before).  The singular
  verdicts were unchanged on the systems measured (x^2 + 1, a double root, (x - 10^6)(x + 1),
  cyclic-4 to 6).
- `condition_number_internal_coords` is now at least 1 for a patched system.
- **Do not measure an endpoint on the system's own random patch again**, and do not compare a
  condition number with one taken on another patch.
- **Do not put the patch's rows back into `singular_values_internal_coords`**: they are 1s by construction and carry
  no information about the root.
- **Do not replace the user's singular values by one number of the library's choosing**, nor anchor
  `condition_number_user_coords` at 1: the choice of measure in the user's coordinates is the
  caller's.
- Equation scaling still enters both numbers (multiplying an equation by a constant scales its row of
  DF); that is a separate question.
- **Do not give a bare name back to either measure**, nor alias a retired name to a successor: the
  same name returning a different number is what a rename exists to prevent.
