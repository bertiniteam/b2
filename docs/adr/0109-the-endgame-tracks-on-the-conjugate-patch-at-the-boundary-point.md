# ADR-0109: The endgame tracks on the conjugate patch at each path's boundary point

**Status:** Accepted
**Date:** 2026-12-25

## Context

A homogenized system is solved on a random patch, one linear equation `a . x = 1` per variable
group, which fixes the scale along each projective ray.  The patch is drawn once and shared by every
path.  Where its hyperplane passes close to a root, the root's internal coordinates are many times
the user's, and the internal path has a pole close to t = 0: `x(t) = X(t) / (a . X(t))`, and
`a . X(t)` vanishes near the target.  For x^2 + 1 in double, the failing paths of #605 had internal
coordinates 40 times the user's and a pole at |t| = 0.02 to 0.09, inside the endgame (which starts at
0.1).  Inside the pole's radius the endgame cannot extrapolate, and Newton's noise in the internal
coordinates grows like the square of their size.

Converting the samples' tolerance from the user's coordinates (ADR-0084, amended for #605) and
letting the fixed-precision trackers grow their step brought the losses from 30 in 10,000 seeds to 5
in 200,000 (power series, double).  The 5 left were on patches more than 400 times degenerate, where
the noise exceeds even the converted tolerance.  The cause is the patch.

## Decision

- **At the start of each path's endgame, every patched variable group gets the conjugate patch at
  the boundary point**: for the group's coordinates X, `conj(X / |X|) . x = 1`
  (`Patch::ConjugateAt`, `System::ConjugatePatchAt`).  The boundary point rescaled to it has length
  1 in each group.  Its pole is where the projective point has turned a right angle from where it
  entered the endgame, and a path that does that in the endgame is not in its operating zone anyway.
- **On a copy of the homotopy of the endgame's own** (`DuringEGContext::endgame_homotopy`: a clone per
  thread, and one per solve for the serial and MPI-serial runs), never on the homotopy: the
  homotopy is held by const reference and may be the caller's.  The tracker is pointed at the copy
  for the endgame and back at the homotopy however the endgame ends.
- **The Cauchy endgame's log-polar homotopy takes the patch at the first circle of each run**: it is
  built once and kept across paths, and only the patch changes from path to path.
- **Every point a path hands back returns to the homotopy's own patch**: the endpoint, the samples
  kept in its metadata, and its latest point.  The solutions, the records, the mid-path check, and
  downstream code that shares one patch across solves (b2_experiments' slicing) all read points on
  the common patch.
- **A system without a patch, and an unpatched group, are tracked as they are.**  A real point has a
  real conjugate patch, so a real path stays real.
- Only at the boundary.  Continuous adaptive patching along the path is a different design.

## Consequences

- x^2 + 1 in double loses no path in 200,000 seeds with either endgame.  cyclic-5 and cyclic-6 find
  the same solutions in the same time (within 2%), and slightly fewer paths raise their precision
  inside the endgame (cyclic-6: 83 instead of 90).
- **Do not set the patch on the homotopy**, even temporarily: it is const, possibly the caller's, and
  shared by the tracking before the endgame.
- **Do not hand back points on the path's own patch.**  Two paths' internal points are comparable
  only on one patch.
- **The patch is set from the path's own boundary point at every run** (ADR-0071): the copy carries
  the previous path's patch between runs, and nothing may read it there.
- Internal quantities measured during the endgame are on the path's own patch:
  `accuracy_estimate_internal_coords` becomes relative by construction (the point has unit length),
  and events the endgame emits carry points on that patch, so an observer that plots internal
  coordinates sees a change of scale at the boundary.  Dehomogenized points are unaffected.
- The condition number reported for an endpoint still used the common patch when this was decided;
  #645 measures it under the conjugate patch too.
