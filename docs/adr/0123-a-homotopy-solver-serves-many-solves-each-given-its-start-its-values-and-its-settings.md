# ADR-0123: A homotopy solver serves many solves, each given its start, its values and its settings

**Status:** Accepted; amended 2027-01-01 by ADR-0130 (the seed is derived inside the solve, with no chain) and 2027-01-01 (a `ZeroDimSolver` draws when it solves)
**Date:** 2026-12-30

## Context

A family's parameter homotopy (ADR-0114) is built once and used for many members: a sweep, a monodromy loop, a path of slices.  The solver that tracked a homotopy could not serve that.

- `HomotopySolver(target, start, homotopy)` held references to three systems the caller kept alive, and the start system held the start points, so one solver was good for one set of start points.  Python's `HomotopySolver(homotopy, start_points, target)` made a solver per call, and `parameter_sweep` built a new homotopy and a new solver for every member, compiling each time.
- A solve took settings as bare keywords (`solve(final_tolerance=...)`) that stayed on the solver afterwards, so a tolerance tightened for one member applied to every later one without being said.
- The everyday form `bertini.solve(member, homotopy=, start=)` needed machines kept behind the caller's back to compile once, and inferred what moved where the machine form names it.
- A result could not say where its paths started, which values it was solved at, what moved, or which gamma its homotopy had, so a chain of solves could not be followed without the script that made it.

## Decision

**The solver is made from its homotopy, keeps it, and serves any number of solves; each solve is given where its paths start.**  C++: `HomotopySolver(homotopy, target)` for a homotopy built as a system, `HomotopySolver(homotopy, target, start, gamma)` for one `MakeStraightLineHomotopy` built, and `HomotopySolver(parameter_homotopy)` for a family's.  The solver keeps its own copies; a copy shares the expression graph and the compiled program, so the homotopy is compiled once.  `Solve(start)` and `RunParallel(group, start)` take the start points, as a start system, points, or a `StartSet` (the points, each one's index in the set it came from, that set's run id, and the values they solve).  The solver has them only while that solve runs.  `ZeroDimSolver`, which builds its own start system, keeps `Solve()`.  Python: `bertini.HomotopySolver(homotopy, *, target=None, ...)` and `solver.solve(start_points, *, start_parameters=None, target_parameters=None, settings=None, communicator=None, show_progress=True)`.

**A parameter homotopy's solve gives the values at its start and its target.**  The solve puts them on the solver's homotopy (`ParameterHomotopy::SetStartAndTarget`), and the family at the target values is the system the paths end on.  A start point in the family's own coordinates is brought onto the homotopy's patch.  `Solve(result, target)` starts from the distinct finite solutions of an earlier result at the values it was solved for.

**The patch is drawn once, with the homotopy; a solve draws at most its gamma.**  This reverses an earlier decision of the design, one patch per solve.  silviana: "i am questioning patch being part of the solve call..." and, of the reversal, "yes.  this is what i was getting at."  `ZeroDimSolver` and `straight_line_homotopy` draw theirs when they are built; a loop's legs share one patch, so internal coordinates pass from leg to leg; a sweep with `gamma='none'` draws nothing per solve; the patch is stored once with the homotopy.  A random gamma is drawn for each solve, from a stream keyed by the global seed and a key no path uses, with the thread's stream put back, so a seeded solve repeats it on any number of threads and processes.

**Each machine solve in Python takes the next seed of the session's chain** (replaced by the amendment of 2027-01-01), as `bertini.solve` does, so a random gamma is new for each solve and a script that set its seed repeats every one.  `retrack` solves under the seed it recorded.  The C++ `Solve` uses the global seed as it finds it; a C++ loop that wants a new gamma for each solve calls `SetGlobalSeed(AdvanceSolveSeed())` itself.  silviana: "your recommendations on gamma drawing are reasonable.  we might well find that the choices are poor in the future, particularly when i get to refactoring b2-real to use this code".

**Settings given to a solve are for that solve only.**  They are configs, in the form `get_settings` gives (`settings={'endgame': {'final_tolerance': '1e-13'}}`), and the solver's own are as they were afterwards; an unknown config name raises.  Bare keyword settings are removed from `solve`, on both solvers.  Settings meant to stay go to the solver's constructor or `set`.  silviana: "this solve only.  it's a per-solve override, and for perisstence you set_."

**A result of a member supplies the start values.**  A result with values for every parameter of the family supplies them, and `start_parameters=` given with it is refused whatever it says; a result with values for none (a solve of a system that is not a member) needs `start_parameters=`, as points given bare do; a result with values for only some is refused, naming the rest.  silviana, of refusing `start_parameters=` beside such a result: "A is correct, as it makes it harder to do the wrong thing."

**A result says where its paths started, the values, what moved and the gamma; what it cannot know, it refuses to say.**  Every result: `RunId()` (the digest of its ask, recorded or not) and `WasRecorded()`; `Parameters()`, read off the system the paths ended on.  `StartParameters()`, `MovedParameters()`, `StartSystemDigest()` and `GammaUsed()` throw for a homotopy the caller built as a system, the one case whose start and gamma are in its coefficients (`KnowsItsStart()`, `KnowsItsGamma()` ask first); in Python the attributes raise in the same case.  A result's gamma is `Gamma::None()` or a number, never an empty value beside `None()`: "oh no, gamma could be either 'none' or None?  this is serious design smell".  `Path(i).Start()` is a `StartReference` (index in its set, and the set's run id); Python `generic.solutions[path.start]` gives the solution and refuses a reference into another run.  A result stores the run id once and an index per path only when one was given.

**A recording solver files where its paths start.**  A solution of a recorded result is referred to by its run and path; points that are all given bare are filed by the solver as a given of its run, cited by the run's header.  The start's identity joins the ask.

**On a group of processes the manager's start and values are the solve's.**  The manager puts them in place, draws the gamma, and broadcasts the homotopy with its values, the system the paths end on and the points; a refusal on the manager ends every rank with its message.

**Removed, with no alias:** `bertini.solve(homotopy=, start=)`, `user_homotopy`, `parameter_sweep`, the old `HomotopySolver(homotopy, start_points, target)`, bare settings on `solve`, and the command-line program's user-homotopy code, which nothing reached.

## Consequences

- Do not give a solver start points at construction again, or keep them between solves.  A solver serves many solves; a result holds what one solve did.
- Do not draw a patch per solve.  The patch is the homotopy's, drawn once.
- Do not let settings given to a solve outlive it, and do not bring back bare keyword settings on `solve`.
- Do not accept `start_parameters=` beside a result of a member, even when the values agree.
- Do not return an empty value where a result cannot know its gamma or its start, beside a value that means "none".  Refuse, with a sentence.
- The seed is derived inside the C++ solve, from what is asked, and `retrack` goes around the derivation with `ScopedSolveSeed` of the recorded seed (amendment below; this replaced "do not advance the seed chain inside the C++ `Solve`").
- Do not compile a homotopy per member of a sweep.  One solver per family and gamma.
- Revisit how a solve's gamma is chosen when b2-real moves to this code.

## Amendment (2027-01-01)

**A solve's seed comes from what it is asked, and the seed chain is gone (ADR-0130).**  Python no longer takes the next seed of a session chain before a solve, and C++ does not solve under the global seed as it finds it.  Every solve, C++ or Python, derives its seed inside the solve from the master seed and what is asked (`SeedForASolve`), and draws its random gamma from that seed afterwards.  So each member of a sweep has its own gamma, the same whatever the order; the same solve asked twice under one master seed is the same run, with one gamma; a solve from some of another's start points has that solve's gamma; and a sweep that wants one gamma for all its members states it.  `retrack` runs inside `ScopedSolveSeed` of the recorded seed, in place of setting the seed and putting it back by hand.  `AdvanceSolveSeed` is removed.

**The start's identity is the same whether the solve is recorded or not.**  The ask's `start` slot names the start points by the run and the indices they were taken from, else by the digest of the points; Python no longer passes an identity of its own with the references the records cite.

## Amendment (2027-01-01): a `ZeroDimSolver` draws when it solves

"`ZeroDimSolver` and `straight_line_homotopy` draw theirs when they are built" no longer holds for `ZeroDimSolver`.  It draws nothing when it is constructed; when a solve runs under its seed it builds its patch, start system, gamma and homotopy from streams of that seed, and keeps them with the seed, building again only when a solve's seed differs (ADR-0130's amendment).  So the same ask under one master seed is one homotopy, compiled once by a solver that solves it twice, and two solves asked different things have two homotopies, each with its own patch.  `straight_line_homotopy` and a homotopy the caller builds still draw when they are built: that homotopy is the caller's, and a solver given it draws at most a random gamma per solve, as above.
