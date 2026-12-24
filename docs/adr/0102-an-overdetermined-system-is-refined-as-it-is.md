# ADR-0102: An overdetermined system is refined as it is, by Gauss-Newton, and refinement judges no rank

**Status:** Accepted
**Date:** 2026-12-24

## Context

`NewtonRefine` refused any system with more functions than variables, and said to square it by
randomization first.  The systems it exists for are deflated systems at singular points, which are
overdetermined by construction, so every caller drew a random matrix `R` and refined on `R F`
(#544).  That has three costs.  `V(R F)` usually contains more than `V(F)`, so convergence says
nothing about `F` without a separate check.  The steps, the iteration count and any verdict read
from the rate of convergence depend on the draw.  And the rate is the quantity of interest: after
deflation one wants to know whether the deflated system's Jacobian has full column rank at the
point, which is what says the deflation is finished.

A least-squares step needs a decision that an LU step hides: what to do when the Jacobian's columns
are, or are nearly, dependent.  Eigen's `ColPivHouseholderQR::solve` decides it itself: it counts as
zero every pivot below the unit roundoff relative to the largest, and silently returns a truncated
("basic") step.  A cutoff on numerical rank is fraught.  The numerical cellular decomposition built
on b2 shows how hard rank is to decide near a singular point, which is exactly where this is used.

## Decision

- **One method.**  `NewtonRefine` (and `bertini.newton_refine`, and `tracker.newton_refine`) takes any
  system with at least as many functions as variables.  A square system takes Newton's steps by
  the LU, exactly as before (bit for bit, so `BehaviorNumber` does not move).  An overdetermined one
  takes Gauss-Newton's: the least-squares solution of `J s = F` by a column-pivoted Householder QR,
  never the normal equations.  Nothing is randomized.  The result says which (`least_squares`), and
  a recorded refinement's ask names it (`method`: `newton` or `gauss_newton`).
- **Patch equations are rows** of the least-squares problem like any other.  Rows are not rescaled;
  scaling rows that differ by orders of magnitude is the caller's job.
- **Refinement judges no rank.**  A step fails, with `MatrixSolveFailure`, only when the
  factorization cannot produce one at working precision: a pivot of R at or below 100 epsilon times
  the largest, the margin at which the LU fails (`linalg::PartialPivLU`, a pivot at or below
  100 epsilon).  It is the analogue of the LU's failure, with no rank tolerance and no setting.
  The margin is needed: two exactly equal columns leave a pivot of a few roundoffs, and Eigen's own
  cutoff (`nonzeroPivots()`, at one roundoff) caught it on one platform and missed it on another
  (fused multiply-adds), taking a step through a pivot near 1e-16.  Whether the point is singular is read from the decay of `step_norms`: quadratic where
  the Jacobian has full column rank at the limit, linear where it does not.  Either kind of trouble
  means the same thing to the caller: deflate.
- A system with no root makes Gauss-Newton stop at a least-squares point; `function_residual`
  reports it, and the code is still `Success`, because the steps did converge.
- **Names say which operation runs.**  `newton_refine` leads with Newton because the method is
  often what matters.  A tracker's Python method that runs it is `tracker.newton_refine`, the
  same name.  The C++ tracker method that runs the tracker's corrector at a fixed time, with
  tracking's step measure and adaptive precision's verdicts, was `Tracker::Refine`, a different
  operation under the same word; it is `Tracker::NewtonCorrect`.
- Eigen's QR is the first implementation.  A workspace class of b2's own, like
  `linalg/lu_solver.hpp`, is expected to replace it when its cost or its allocations in multiple
  precision matter.

## Consequences

- **Do not square a system by randomization before refining it**, in b2 or in a caller.  Refine the
  system as it is.
- **Do not add a rank tolerance, or a minimum-norm or truncated step, to refinement.**  A step that
  the factorization cannot give stops the refinement; the remedy is deflation (coming to b2 from a
  draft implementation), not a least-squares step through a singular Jacobian.  Do not let Eigen's
  `solve` return a truncated step, and do not lower the margin to Eigen's one-roundoff cutoff: check
  the pivots against 100 epsilon first.
- Do not name the tracker's corrector "refine" again, in C++ or Python, nor give the Python
  `newton_refine` of a tracker another name than the free function's.
- Do not equilibrate rows inside refinement without a decision of its own: it changes the steps.
- A record of a Gauss-Newton refinement names the system actually refined.  Naming a deflated
  system's order and the system it was deflated from (#503) waits for deflation in b2.
