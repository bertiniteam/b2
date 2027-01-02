# ADR-0088: A recorded run can be tracked again from its records alone

**Status:** Accepted; amended 2027-01-01 (what `retrack` rebuilds in `b2rec/2`; a zero-dimensional solve of a system is built again from its ask)
**Date:** 2026-12-23

## Context

The records held a run's homotopy, settings and seed, but not the points its paths started
from: a `HomotopySolver` run named its given points by a digest that led nowhere (#555), and a
`ZeroDimSolver` run named a start-system label without saying which start system.  The target was
stored as the user wrote it, not as the solver squared, homogenized and patched it.  So no
recorded path could be tracked again without the script that made it (#385), and a solve that
threw left nothing to reproduce it with.

## Decision

- **Every run files its start points, exactly, before its first path is tracked**, as one
  content-addressed `start_points/` definition named by the run header.  Not per path record,
  which would lose the points of every path a killed run never finished; and not only for given
  points, since rebuilding a start system from its kind and seed fails for one built mid-session.
- The run header names the **tracked target** as well as the user's.
- **`bertini.records.retrack(run)` rebuilds the solver from those files.**  It uses the engine
  (`HomotopySolver`) for every run, because the homotopy and start points are then given data.
  It compares the rebuilt solver's settings digest with the recorded one and refuses on a
  difference; the systems are checked by digest as they load.
- `SetPathsToTrack` tracks chosen paths of the *same* solve, keeping each path's index, because
  the index chooses its random streams (ADR-0071).  A new solver holding only those start points
  would number them differently, and would be a different computation.

## Consequences

- `test_a_run_tracks_again_from_its_records_alone` compares endpoints digit for digit, in a new
  process, for every precision model and endgame.  A new input to a path that is not recorded
  shows up there: record it, do not loosen the comparison.
- **A setting read by a solve must be set exactly from its record.**  Settings stored as
  rationals went through a rounded `real_mp` in Python, so `'0.1'` was not one tenth and a run's
  identity depended on the session's precision; their setters now take the rational.
- With only some paths tracked there is no crossing check, so a path the original solve
  re-tracked after a crossing is tracked as it was the first time.
- Runs recorded before this have no `start_points` and are refused with a message saying so.

## Amendment (2027-01-01): what `retrack` rebuilds in `b2rec/2`

Every run's file holds a path table, which says each path's start point, the homotopy it runs on and its random stream key, and names the `start_points/` definition; where the start points came from is there too.  `retrack` gives each path its start point and its key from the table (`algorithm::SolveAsRecorded`).

A solve of a family's parameter homotopy files no system and names no tracked target.  `retrack` makes the parameter homotopy again from its definition under `definitions/parameter_homotopies/` (`LoadParameterHomotopy`) with the gamma as stated, builds a `HomotopySolver` of it, and gives each path the start values and target values of its homotopy from the run's file: a solve of one start and one target is solved as one, and a solve with a target for each path as one.  A random gamma is drawn again from the recorded seed, under `ScopedSolveSeed`; a stated one is read from the run's file.  Its result knows its start values and its gamma, where a homotopy rebuilt as a system knew neither.  Any other run is tracked again, as before, from the homotopy and tracked target it filed.

- Do not rebuild a solve of a parameter homotopy as a homotopy given as a system: its result would not say its values or its gamma, and a solve with a target for each path has no one homotopy.

## Amendment (2027-01-01): a zero-dimensional solve of a system is built again from its ask

A `ZeroDimSolver` now draws its start system, gamma and patch when it solves, from streams of the solve's seed, and its record files the target alone, with no homotopy, no tracked target and no start points (ADR-0130's and ADR-0131's amendments).  The reason this ADR gave for filing every run's start points, that a start system built mid-session cannot be built again from its kind and seed, no longer holds for one: its start system is built from the target, its kind and the seed, and nothing drawn before.

`retrack` of such a run makes a `ZeroDimSolver` again from the filed target (checked by digest as it loads), the kind of start system and the settings the ask names, checks the settings digest as before, and under `ScopedSolveSeed` of the ask's seed checks that the homotopy it builds has the digest in the ask's `homotopy` slot, refusing with a sentence naming both digests when it does not.  It then solves, the chosen paths by `SetPathsToTrack`, so each path keeps its index and its streams, and gives the run's bits.  A run of a homotopy given as a system, or of a parameter homotopy, is tracked again as the amendment above says.

`retrack` also asks for an observer on each path it tracks (`observe_paths={name: what}`, the name and the maker as the solver's `observe_paths` takes them, or the name of one of the solver's `observer_types`), so a `SampleSequenceCollector` gives the endgame samples of chosen paths of a recorded run again, bit for bit.

- Do not file a `ZeroDimSolver`'s start points or homotopy so that `retrack` can read them: it builds them again, and checks the homotopy against the ask.
- Do not skip the check of the rebuilt homotopy's digest: a run retracked from a homotopy other than the one it ran on gives other bits with no word of why.
