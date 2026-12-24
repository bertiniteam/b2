# ADR-0098: The Cauchy endgame goes around its circles in log-polar time

**Status:** Accepted
**Date:** 2026-12-24

## Context

The Cauchy endgame samples a path at n points (`num_sample_points`) on a circle |t - c| = r
about the singular endpoint, and closes loops to read the cycle number and average the samples.
It asked the tracker for an ordinary `TrackPath` between consecutive sample points, and a tracker
steps along the straight line between its start and end times.  So each arc was tracked as its
chord (#542): points on it dip toward c, to r/2 at the middle of a 120 degree chord, and
measured on the (7,5) rhodonea |t| alternated between r and 0.835 r.  Every predictor stage and
Newton correction there runs closer to the singular point than the circle, where the Jacobian is
worse conditioned: 33 of that solve's 48 paths needed 30 digits.

## Decision

**The circles are tracked on the log-polar homotopy H(x, c + e^w), w = log(t - c).**  On it a
circle is the straight segment Re w = log r, so the ordinary tracker follows the circle exactly;
a radial move is a horizontal segment, and a logarithmic spiral a slanted one (#600).

- **The homotopy is a real `System`**, made by `System::SubstitutePathVariable(w, c + exp(w))`,
  which replaces the path variable in every block that holds it (the functions of a polynomial
  block, the coefficients of a blend) and differentiates in w.  Not an arc mode inside the
  tracker: a homotopy object can be printed, recorded and reused (spirals, parameter moves), and
  the trackers stay unchanged.  A randomization of a homotopy cannot be evaluated today, so
  substituting into one is refused (#603).
- **It is tracked by a copy of the endgame's tracker** (`CauchyEndgame::CircleTracker`), with the
  same settings, adaptive-precision bounds included: at a given time H(x, c + e^w) is the same
  polynomial in x as H(x, t), so the bounds on evaluating it are the same.
- **The homotopy is built at the endgame's first circle and kept until `SetTracker`.**  It is a
  function of the endgame's tracker's homotopy, and nothing changes that while the two are
  paired: a threaded solve pairs each thread's endgame with its tracker per solve, and
  `PreSolveSetup` pairs the solver's own endgame with its tracker at the start of every solve.
  No identity check: a generation counter on `System` and the content digest were both tried and
  rejected (one is not an invariant, the other cost a few percent of a path).  The circle tracker
  itself is copied afresh at each run's first circle: cheap, and it takes the tracker's current
  settings and the path's latest step.
- **Its steps come from what the endgame knows, with no setting of its own.**  A step of h in w
  moves t by about h|t - c| in any direction, so steps in w are relative:
  - the largest is min(|log sample_factor|, pi/n): no longer than the radial move between
    samples, and short enough that consecutive samples have a step between them.  One whole arc
    was tried: the adaptive-precision tracker cannot choose a step and precision when steps
    approach 1 (#607), and 57 of 64 Katsura-6 paths failed.  Equal division of the arc was tried:
    a track whose steps divide it exactly ends in a rounding-sized step that forces precision up
    (#617), so the rhodonea took 10.8 s instead of 2.5 s;
  - the first is the endgame tracker's latest step over r: the path is holomorphic in w, so a
    step the error control accepted going inward serves going around;
  - after that the circle tracker keeps its own step from arc to arc and ring to ring, since in w
    every ring looks like the last.
- **The path's observers hear the circles, in t.**  The circle tracker forwards its events to the
  endgame's tracker (ADR-0095) and carries its center (`SetLogPolarCenter`), so `TimeOnPath()`
  reports c + e^w where `CurrentTime()` is w; `PathDataCollector` and `EventLog` read the time on
  the path and record the step size in the tracker's own variable, with the center saying which.
  The endgame announces each arc (`CircleArcStarted`: ring, arc, radius, center), and a tracker
  gives its tangent when asked (`CurrentTangent`), so a drawing can join steps by the cubic
  through their points and tangents in the variable they were taken in (dense output), not by
  chords.  The circle tracker's step counts are moved into the path's tracker after each arc
  (`AbsorbCumulativeStepCounts`), since the solver reads a path's work there.

Measured, serial, Cauchy endgame, against the chords: the rhodonea 10.9 s -> 2.5 s (paths needing
30 digits 33 -> 1, failed steps 1327 -> 227), Katsura-6 0.47 s -> 0.34 s (none leaves double),
cyclic-5 4.84 s -> 3.75 s, with the same verdicts, cycle numbers and accuracy.  `BehaviorNumber`
is 3.

## Consequences

- **Do not track a circle with `TrackPath(start, end)` in t** again, or with any straight segment
  in t: that is the chord.  Anything that goes around c goes on the log-polar homotopy.
- **Do not give the circle tracker step settings of its own, or a `max_step_size` above about 1**
  until #607 is fixed; and do not divide an arc into exactly equal steps until #617 is.
- **Do not rebuild the log-polar homotopy per path or per circle, and do not key it on an
  identity check.**  Its lifetime is the endgame's pairing with its tracker; anything that pairs
  an endgame with a tracker calls `SetTracker`, which drops it.
- **An observer reads `TimeOnPath()`, not `CurrentTime()`,** to record a path's time; a step size
  or tangent is in the tracker's own variable, which `LogPolarCenter()` names.  A drawing joins
  steps by dense output in that variable, never by straight lines in t.
- **The circle tracker must keep forwarding its events and absorbing its step counts**; without
  either, an observer of the path hears nothing of the circles and `max_precision_used` and the
  step counts leave them out.
