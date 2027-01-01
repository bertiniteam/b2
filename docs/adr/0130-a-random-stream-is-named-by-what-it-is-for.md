# ADR-0130: A random stream is named by what it is for

**Status:** Accepted
**Date:** 2027-01-01

## Context

Every random number a solve draws comes from a stream named by a seed and a key: a random gamma and the adaptive-precision bounds from the streams of two fixed keys, and each path's track and endgame from the streams of the path's key (ADR-0071).  Two things still named a stream by where it sat rather than by what it was for.

- **A solve's seed was its place in the session.**  `AdvanceSolveSeed()` gave the next seed of a chain, `splitmix64(master ^ solve ^ splitmix64(ordinal))`, and Python called `set_random_seed(advance_solve_seed())` before each solve.  So a member of a sweep got a seed that depended on how many solves came before it: a sweep run again in another order, or with a member inserted, asked different questions and recalled nothing.  The C++ `Solve` ran under the global seed as it found it, so a C++ sweep drew one gamma for all its members and a Python sweep one per member.
- **A path's key was its index.**  A path started again from its endpoint at another index, or in a solve of some of its start points, drew other numbers, so a subset of a solve did not give the paths the bits the whole solve gave (bertiniteam/b2#696).
- **Recording changed the ask.**  The ask's `start` slot held a digest of the start data only when Python told the solver where a recorded result's points came from, so turning recording on changed a solve's run id.

The design for step 10 of the parameter homotopy (her approval, 2027-01-01) states the rule, and its decision D40: a solve's seed comes from "(master seed, what is asked, how many times this session has asked it)".  The count was built, and the same day it was dropped: a solve that threw, asked again in the same session, was a new run and did not resume.  Her words: "if the ask is the same, teh run should resume, yes?  does it matter how it ended?  it's the seed..... this seeding is madness", and, of dropping the count, "prefer epxlicit to implicit.  implicit state bites.  explicit, though it carries a burden sometimes, is the way out of the madness."

## Decision

**A solve derives its seed from two things, the master seed and what is asked, and from nothing else.**  `SeedForASolve(digest_of_what_is_asked)` in `random.hpp` does the arithmetic: pure integer mixing of the master seed and the first eight bytes of the SHA-256 of the digest, the same on every platform, masked to 32 bits and never 0.  It keeps no state.  So the same ask under the same master seed is the same run, however it ended and however often it is asked: recalled when recorded, resumed when it did not finish, and computed again to the same bits when not recorded.  An independent run of the same ask is had by setting another master seed.  `RandomState` holds the global seed, whether one was chosen, and the draw stream; `solve_ordinal` is gone and nothing took its place.

**What is asked is the part of the ask that does not come from the seed: what the caller stated.**  `HomotopySolver::WhatIsAsked()` gives it.  It has the ask's slots with no `seed`, no `start` and no `random_stream_keys`.  For a solve of a family's parameter homotopy, `homotopy` is the homotopy's digest with no values (`ParameterizedHomotopyDigest()`), `gamma` is gamma as stated (`none`, `random`, or the stated number's canonical text), and the start and target values are the digests of their canonical texts; a solve that gives each path its own values has `values_of_each_path`, the digests of each distinct start and target and each path's place among them.  No slot holds the digest of a homotopy with its values, which holds a random gamma drawn from the seed.  For a `ZeroDimSolver` and a homotopy given as a system, whose homotopy and gamma were made with the solver, the slots are the ask's.  The ask keeps gamma's value where it had it.

**The start points and their keys are not part of what the seed is derived from.**  So a solve and a solve from some of its start points have the same seed, the same gamma, and path by path the same bits, and every path to a target is a path of one homotopy (her requirement: "for a solve to a target, i need all the paths in it to use the same gamma so they all are part of the same homotopy").  They stay in the ask, where they tell two runs apart.

**The derivation is inside the C++ solve.**  In the path that `HomotopySolver` and `ZeroDimSolver` share, once the values are in place and the checks have passed, the solve derives its seed and runs under it (`ScopedSolveSeed`); then it draws a random gamma, the auto adaptive-precision bounds of a solve with values for each path, and then the auto bounds, the ask and the run id.  A fixed multiple-precision solve settles its precision settings before it derives, since they are in what is asked.  On a group of processes the manager derives and broadcasts the seed, and every rank runs under it.

**`ScopedSolveSeed(seed)`: while one lives, solves run under exactly that seed and derive none.**  It sets the global seed, which the solver's worker threads read, so it holds for the process.  When it ends, the calling thread's random state (the master seed, whether one was chosen, the draw stream) is as it was.  An inner scope wins until it ends.  `retrack` runs a recorded solve inside the scope of its recorded seed.  Python has a private spelling, `bertini.random._ScopedSolveSeed`.

**`bertini.solve(system, seed=None)` derives before it builds its solver**, since a `ZeroDimSolver` draws its start system and gamma when it is made: with no seed, `SeedForASolve` of a digest of the system's content digest, the precision model, the digits and the endgame; with a seed, that seed.  It builds the solver and solves inside one `ScopedSolveSeed`, so the master seed is as it was afterwards.

**A path's random stream key is carried by its start point.**  `StartSet::random_stream_keys` holds one key for each point, or none, when each path's key is its index.  `PathRandomStreamKey` stays the one place that says what a path's key is: the assigned key, else the index.  `MakeStartSet(result)` and Python's solve from solutions give each point the key its representative path had in its result, and a result says each path's key (`PathView::RandomStreamKey()`, Python `path.random_stream_key`).  Two paths may have the same key.  A start set whose keys are not one for each point is refused when the solve starts, and so is a key among the two largest, whose streams a random gamma and the bounds draw from.  No `Solve` or `RunParallel` overload gained an argument.  The keys join the ask as the slot `random_stream_keys`, a digest, present only when keys were given; the run's header line in the records holds the keys themselves under that name.  On a group of processes the manager broadcasts the keys, as it sends the start points.

**The `start` slot is the same whether the solve is recorded or not.**  It names the start points by the run and the indices they were taken from when the start set has them, else by the digest of the points.  Python no longer passes a start identity; `SetRecordedStartProvenance` takes only the references the paths' records cite.

**Removed, with no alias:** `AdvanceSolveSeed`, its former name `DeriveSolveSeed`, their Python spellings `advance_solve_seed` and `derive_solve_seed`, and `RandomState::solve_ordinal`.  Python advances nothing before a solve.

**What a value computes depends on its value alone.**  `ExactNumber` gives the double nearest its exact value for every kind: a rational and an integer round to nearest, as a literal does, where GMP's `mpq_get_d` and `mpz_get_d` truncate.  The canonical text of parameter values writes a literal as its exact rational, and values read back from it give the same bits.

`RandomState`'s text keeps its version, `b2randstate/1`, edited in place: it first shipped in 5.0.0.dev33, a TestPyPI pre-release, and 5.0.0 is unreleased.  A text with a `solve_ordinal` line is refused with a sentence.  `BehaviorNumber` is 21.

## Consequences

- Do not name a random stream by where it sits: not a solve by its place in the session, and not a path by its index when its start point carries a key.
- Do not give a solve's seed an input that is not in its ask or the master seed: hidden state made the same ask two runs.
- Do not advance or set the master seed inside the library before a solve, in C++ or in Python.  A solve derives its seed; code that must run a solve under a known seed uses `ScopedSolveSeed`, and a caller who wants an independent run sets another master seed.
- Do not draw a random gamma, or work out auto bounds, before the solve's seed is derived, and do not derive it from anything drawn from a seed.  What is asked is what the caller stated.
- Do not put the start points or the keys into what is asked.  A solve from some of another's start points must run under the same seed, so its paths are paths of the same homotopy.
- Do not let recording change what is asked.  A slot of the ask that is present only when the solve is recorded breaks recall of an unrecorded script and the same bits on and off.
- Do not derive a seed on a rank that is not the manager of a group.
- Do not compute a stream key anywhere but `PathRandomStreamKey`, and do not let a result forget its keys: a later solve from its solutions needs them.
- A sweep that wants one gamma for every member states it (`Gamma::Value`, Python `gamma=`).  A sweep written as a loop with a random gamma draws one per member, the same for a member whatever the order.
- Retrack of a run whose start points carried keys needs the keys from the run's header; until the record format moves them (step 10, later commits), `retrack` tracks such a run with each path's index.
