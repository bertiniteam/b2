# ADR-0128: A solve may give each path its own start and target

**Status:** Accepted; amended 2027-01-01 (the solve with a target for each path is recorded)
**Date:** 2026-12-31

## Context

A solve of a family's parameter homotopy had one start and one target (ADR-0123).  Every path went from the same member of the family to the same member.

Two uses do not fit.  A sampler has a list of parameter points and wants one path to each, from a start point that solves a member near it.  A tracker of faces moves each of many points along its own change of a slice.  Each could be written as one solve for every path.  That makes a result, a thread pool and a set of copies of the homotopy for every path, and it gives up running the paths side by side.

A parameter homotopy was built for this.  A copy shares the compiled program and has its own values (ADR-0114), and setting a start and a target compiles nothing.

Three parts of a solve assumed one homotopy for all of its paths.  The midpath check compares every pair of tracks at the endgame boundary.  The grouping of endpoints into solutions compares every pair of finite endpoints.  The adaptive-precision bounds left auto are worked out once from the homotopy (ADR-0116).

## Decision

**`Solve(start, start_values, target_values)` gives each path its own values.**  The second and third arguments are `ParameterValuesPerPath`, one `ParameterValues` for each start point.  Path `k` goes from `start.points[k]`, which solves the family at `start_values[k]`, to the family at `target_values[k]`.  Each entry is what a solve of one start and target is given: the start gives every parameter a value, and the target names what moves.  In Python, `start_parameters` or `target_parameters` is a list with one dict for each path, and a dict beside a list is the same for every path.  C++ has no such shorthand.

**The start values are given one way.**  A start set that has `parameters` is refused by this solve, and in Python so is a list of start values beside a result that knows its own.

**Every path's values are tried before any path is tracked.**  A path whose values are refused (nothing moves, a parameter has no value) refuses the whole solve, and the message names the path.

**Each path sets its values when it starts** (`GiveThePathItsValues`), after its settings (ADR-0127).  The values go onto the parameter homotopy the path's tracker tracks, onto the endgame's copy of it, and into the system the path ends on.  The endgame is given its tracker again, which drops what it kept from the path before: the Cauchy endgame keeps a system made from the homotopy.  A thread has its own copy of the parameter homotopy, and a serial solve uses the solver's.  So a path of such a solve is, to the last bit, the path with its index in a solve of its own start and target, on any number of threads (ADR-0071).

**Endpoints of one target are grouped together, and two targets are never mixed.**  Paths whose target values are the same end on one member of the family, and `PostProcessEndgame` groups their endpoints into that member's solutions.  Endpoints of paths with different targets are different solutions however close they are.  Two targets are the same when every parameter has the same value in both, compared as given and exactly (`HaveTheSameValues`).  What is compared is every parameter's value at the target, so a target that names a parameter and one that holds it at the same value are one target.  The result keeps each path's target (`target_of_path_`), so postprocessing it again keeps the targets apart.

**At adaptive precision the bounds left auto are worked out once for each homotopy**, when the solve begins, from the stream a solve works its bounds out from.  A path's homotopy is the family moving from its start member to its target member, so there is one for each pair of start values and target values that some path has, and the start point plays no part.  Each path's tracker is given its homotopy's bounds when the path starts (`SetAdaptivePrecisionInForce`).  Working them out for every path would cost an estimate for each path, which is wasted when many paths share a homotopy.

**The midpath check compares only paths with the same start and the same target.**  Two paths along different homotopies may pass through one point at the endgame boundary without either having left its path.

**One gamma is drawn for the solve**, as for any solve.

**A result says one thing for the whole solve only where its paths agree.**  A path says `Parameters()` and `StartParameters()`, and a solution says `Parameters()`: a solution is a solution of one member.  `HasOneTarget()` and `HasOneStart()` say whether the paths agree.  The result's `Parameters()` and `TargetSystem()` throw without one target.  `StartParameters()` and `StartSystemDigest()` throw without one start.  `MovedParameters()` and `AdaptivePrecisionBoundsUsed()` throw without both.  What the result keeps for its coordinates, when the targets differ, is the family with no values (`CorrespondingSystem()`).

**This solve runs on threads and is not recorded.**  It has no `RunParallel`.  Its ask has one more slot, `homotopy_of_each_path`, so its run id is its own, and the solver's records directory is set aside for the solve (`NotRecordedForOneSolve`).  The result's `WasRecorded()` is false.  Recording it needs each path's values in the records, and a solve on a group of processes needs them sent.  Both are later work.

## Consequences

- **A new thing a path's homotopy carries goes into `GiveThePathItsValues`.**  Anything derived from the homotopy and kept between paths (a system an endgame builds) is dropped there, and what was worked out for its homotopy (the bounds) is given to it there, or a path computes with the values of the path before it.
- **Do not compare targets with a tolerance, and do not decide them by evaluating.**  Whether two paths solve the same system is a fact about what was given.
- **Do not group endpoints across targets**, in `PostProcessEndgame` or anywhere that finds solutions among endpoints, and do not let the midpath check compare paths of different homotopies.
- **Do not let a result with more than one target answer for all of them**: no first path's values, and no empty value.  `CorrespondingSystem()` is for turning a point between coordinates and has no values to mislead with.
- **Do not record this solve, or recall for it, before each path's values are in its ask and its records.**  An ask without them would hand one solve another's endpoints.
- **Do not work the auto bounds out once for the whole solve, or once for each path.**  The first gives a path the bounds of a homotopy it is not on, and the second pays for an estimate that paths along one homotopy share.
- A path's random streams are keyed by its index.  A path of this solve equals the path of its own solve only at the same index.
- When this was decided the Cauchy endgame could not track a slice that moves (#694).  ADR-0129 fixed that, and a path of this solve that moves its own slice is finished by either endgame.
- No numerical result of an existing solve changed, and `BehaviorNumber` did not move.

## Amendment (2027-01-01): the solve with a target for each path is recorded

The solve with a target for each path is recorded and recalled like any other solve (ADR-0131).  `NotRecordedForOneSolve` and the ask's slot `homotopy_of_each_path` are gone.  What is asked holds `values_of_each_path`, the digests of each distinct start and target and each path's place among them, and the ask holds gamma's value (`gamma_value`).  The run's file says, before the first path runs, gamma, each distinct set of values once, each homotopy some path has (a pair of places among the sets, with the adaptive-precision bounds worked out for it) and the path table, which gives each path its homotopy.  So the ask covers each path's values, recall goes path by path, a killed solve of this kind resumes, and `retrack` gives each path its values, its key and its settings from the run's file and reproduces the run bit for bit.

What is still not done is the solve on a group of processes: it has no `RunParallel`, and Python refuses `communicator=` for it.

- The guardrail above against recording this solve before each path's values are in its ask and its records is met, not lifted: do not record a solve whose paths run with values its run's file does not say.
