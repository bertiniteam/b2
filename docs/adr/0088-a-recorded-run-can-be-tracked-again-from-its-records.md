# ADR-0088: A recorded run can be tracked again from its records alone

**Status:** Accepted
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
