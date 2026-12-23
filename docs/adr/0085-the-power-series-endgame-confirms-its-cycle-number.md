# ADR-0085: The power series endgame confirms its cycle number before accepting

**Status:** Accepted
**Date:** 2026-12-23

## Context

The power series endgame estimates the cycle number on the path: it asks which candidate makes the
earlier samples predict the newest one best.  It tried 1 to `max_cycle_number`, 6 by default as in
Bertini 1, took the best, and never asked whether the best was any good.

A path whose cycle number is 7 therefore ran with 6 (#539).  The extrapolation with the wrong
number still settled, so the path was accepted, ten times less accurate than asked, after climbing to
70 digits or more on the way.

Trying more candidates costs an interpolation each, every round, on every path, including the many
that go to infinity: a plain limit of 20 made cyclic-6 11% slower, and 50 made it 21% slower.

## Decision

- **Each round tries 1 to `routine_max_cycle_number`** (6), and the rest of the range only when that
  last one fits best, which suggests the answer lies beyond.
- **Before accepting**, the number in use is checked once against every candidate up to
  `max_cycle_number`, and one more.  Another number overrules it only by fitting
  `cycle_number_fit_factor` (100) times better.  On
  279 converged paths with cycle numbers 1 to 9 the right one fitted at least 800 times better than
  any other.
- **Overruled is not failed.**  The estimate can settle late, so the path goes on, with the whole
  range tried from then on.
- **`max_cycle_number` is a firm limit, 20 by default.**  If a number past it keeps fitting better
  through `max_rounds_past_max_cycle_number` (3) convergences, the path ends as `CycleNumTooHigh`.  There is no search without an
  end, and no success with a number known to be wrong.

## Consequences

- The three numbers are settings, fields of `PowerSeriesConfig` (ADR-0063), so they are part of what
  identifies a recorded solve.  The config encoding is `b2cfgenc/5`.
- Do not stop the search at the first candidate that fits worse than the last.  The fit is not
  monotonic: for a double root, 3 fits worse than 4.
- Do not drop the factor.  Close to convergence every candidate's misfit can approach roundoff, and
  a bare comparison would overrule good numbers.
- Do not turn the check into a failure on its first refusal.
- Some paths that ended in a poor success now end as `CycleNumTooHigh`.  Raise `max_cycle_number`,
  or use the Cauchy endgame, which finds the cycle number by walking the loop.
- The default differs from Bertini 1's 6.
- The remaining error of an extrapolation at a high cycle number can exceed the difference of the last
  two, so the true error may pass the tolerance by a small factor (see ADR-0084).
