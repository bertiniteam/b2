# ADR-0116: An adaptive-precision bound is chosen or auto; an auto bound is worked out when a solve starts, with the coefficient bound taken at five times along the path

**Status:** Accepted
**Date:** 2026-12-30

## Context

The adaptive-precision criteria of Bates, Hauenstein, Sommese and Wampler (`doc_resources/bertini2.bib`, keys `AMP1` and `AMP2`) read three bounds: the growth in error from a linear solve, and the errors of evaluating the Jacobian and the functions.  For a polynomial system the last two follow from a degree bound `D` and a coefficient bound `B`, as `D(D-1)B` and `DB`.  `AdaptiveMultiplePrecisionConfig` held all five as plain numbers.  An adaptive tracker computed them from its system when it was constructed.  It estimated `B` as the largest absolute value among the functions and the Jacobian at one random point with coordinates of modulus one, and, for a homotopy, at one random time of modulus one.

Three things went wrong with that once a family has a parameter homotopy (ADR-0114).

- **The numbers were computed at the wrong time.**  A parameter homotopy is built once and given its start and target values at each solve, and `B` depends on those values.  At construction the homotopy has no values and cannot be evaluated at all.
- **A random complex time could land on a pole.**  Under a gamma a parameter symbol is `tau*s0 + (1-tau)*s1` with `tau(t) = gamma*t / (gamma*t + (1-t))`.  The denominator vanishes at `t = 1/(1-gamma)`, which has modulus one when `|1-gamma| = 1`, that is for `gamma = exp(±i*pi/3)`.  For gammas near those, a random time of modulus one can come close to the pole and give a huge `B`.  Nothing that is tracked goes near that time, because a path runs along the real segment from 1 to 0.
- **The numbers were part of the config's identity.**  The config's canonical encoding wrote all five numbers.  So every member of a family, and every seed, had a config of its own in the records, though the person had chosen nothing different.

The ends of the path alone are not enough either.  Along the real segment, `tau(1/2) = gamma/(gamma + 1)`, of modulus `1/(2|cos(theta/2)|)` for `gamma = exp(i*theta)`.  That exceeds 1 when `|theta| > 2*pi/3`, so a symbol leaves the segment between its two values, and the coefficients in the middle of the path can be larger than at either end.

## Decision

**Each of the five bounds is a number the caller chose, or auto.**  The type is `tracking::AdaptivePrecisionBound`, built with `Auto()` or `Value(x)`; it is assigned like a number, and reading an auto one throws.  All five are auto by default.  In Python a bound reads as its number or the string `'auto'`, and takes either (`solver.set(coefficient_bound=1000)`, `config.coefficient_bound = 'auto'`).  The word follows `gamma='none'` and `endgame='none'`: a string for a choice that is not a number.

**An auto bound is worked out when each solve starts, from the homotopy as it is for that solve.**  `AdaptiveMultiplePrecisionConfig::WithAutoBoundsWorkedOutFrom(system)` gives the config a tracker tracks with.  A chosen bound is kept.  The linear-solve bound is the square of the number of variables.  `D` is the system's degree bound.  `B` is estimated by `System::CoefficientBound`.  The two evaluation bounds follow from `D` and `B`.  The solver calls `tracker.WorkOutAutoBounds()` in its setup of each solve, after the homotopy has its values and before any path or thread copy exists.

**A homotopy's coefficient bound is taken at five real times, 1, 3/4, 1/2, 1/4 and 0, and the largest is used.**  This holds for every homotopy, not only parameter homotopies.  The times lie on the path that is tracked, so none is near the pole, and the three inside the segment catch coefficients that grow in the middle, as above.  It is still an estimate at one random point, as before; it costs five evaluations of the functions and the Jacobian per solve.  A system with no path variable is evaluated once, as before.

**The random point comes from a stream of its own.**  The estimate draws from a stream keyed by the global seed and a key no path uses (`stream_key_of_the_bounds_estimate_`), and the thread's stream is put back afterwards.  So the bounds are the same serial, threaded and on every rank of a distributed solve; they do not depend on what was drawn before the solve; and working them out moves no later draw.  As with every other draw, the seed decides them: a seeded solve repeats them, and an unseeded one does not.

**The config's identity holds `auto`, and the numbers go with the result.**  The canonical encoding writes the word `auto` for an auto bound and the number for a chosen one.  The numbers a solve worked out follow from its homotopy and its seed, which the ask already holds.  They are reported by `result.AdaptivePrecisionBoundsUsed()` (Python `result.adaptive_precision_bounds`, a dict by the config's field names, `None` at fixed precision), and written in a recorded run's header under `adaptive_precision_bounds`, outside the ask.

**A system with no degree needs its two evaluation bounds chosen.**  There is no accepted way to bound them for an analytic system (#439), so none is invented.  Working the bounds out raises, and the message says to choose the two bounds or to track at fixed precision.  The degree bound may then stay auto, since nothing reads it.

**A tracker keeps the config as it was given, and tracks with the config in force.**  `Get<AdaptiveMultiplePrecisionConfig>()` is the config as given, which is what the identity is made from.  `AdaptivePrecisionInForce()` is the one with its auto bounds worked out, which the criteria read.  Storing the precision config (`PrecisionSetup`, or `Set`, which Python's `set_config` calls) works the bounds out when the system allows it: the system is polynomial, or a degree bound was chosen, and every parameter has a value.  A tracker constructed alone does the same, so a tracker used outside a solver still tracks.  `SetSystem` does not, because a solver gives each thread a copy of the tracker and of the homotopy, and the copies must track with the bounds the solve worked out.

`BehaviorNumber` goes to 15.  The reference solves did not move, but adaptive precision can now choose differently on a path whose coefficients are largest in the middle of the homotopy.

## Consequences

- Do not put a worked-out number into a config's canonical encoding.  The identity holds `auto`; the numbers depend on the values and the seed, which are in the ask beside it.
- Do not estimate a homotopy's coefficient bound at a random complex time again.  It can land near the pole of a gamma's curve, which no tracked path goes near.
- Do not reduce the five times to the two ends.  Under a gamma the coefficients can be largest in the middle.
- Do not work the bounds out in `SetSystem`, or anywhere a per-thread copy is made.  The bounds of a solve are worked out once, on the solver's tracker, before any copy exists (ADR-0071).
- Do not draw the estimate's point from the thread's stream without putting the stream back, or from a key a path uses.
- Do not invent evaluation bounds for a system that has no degree.
- A caller who wants the old behavior of fixed numbers chooses the numbers; `AMPConfigFrom(system)` still gives a config with numbers worked out from that system, which is how tests pin them.
