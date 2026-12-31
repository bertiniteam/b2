# ADR-0127: Each path sets everything it runs with when it starts

**Status:** Accepted
**Date:** 2026-12-31

## Context

A solver had one set of settings, and every path of every solve ran with it.  Three needs did not fit.

A path that failed or is known to be hard should be tracked with a smaller step, a tighter tolerance or another endgame, and the easy paths should not.  The only means was a second solve of the same start points with `SetPathsToTrack`, whose paths then belong to another run.

The tracker's settings were the same before the endgame and during it.  The one exception is the tracking tolerance, which the solver has always changed at the endgame boundary (`newton_before_endgame`, `newton_during_endgame`).  Bertini 1 has the same shape, and a user who wanted smaller steps or another predictor inside the endgame could not say so.

The wall-clock budget of a path was a field of `ZeroDimConfig`.  It is the tracker that honours a deadline, the budget is one path's, and an action that runs the tracker alone on each point has no `ZeroDimConfig` to read it from.

Underneath all three was a habit of the code.  The solver put its settings on its tracker when a solve began, and whatever a path changed (the tolerance at the boundary, the predictor that a re-track of crossed paths raises) was left on the tracker for the next path or undone by hand.

## Decision

**Every path sets everything it runs with when it starts** (`SettingsThePathRunsWith`, `GiveThePathItsSettings`).  What a path runs with is worked out from three layers in this order:

1. the solver's configs;
2. what `settings_per_path` gives this path in their place;
3. what the re-tracks of this solve so far tighten: the tracking tolerance to the boundary multiplied by `midpath_decrease_tolerance_factor` once for each round, and a predictor of lower order than the default raised to the default.

The path's tracker is given its stepping, Newton and tracker configs.  Its endgame is made the one its settings select and is given its configs.  Nothing a path needs is read from what an earlier path left, so a path with settings of its own is the same path to the last bit on one thread, on many, and on a group of processes, and the paths beside it are as they would be without it.  A re-track's escalation is a count on the solver (`num_retrack_escalations_`) and never a change to a tracker.  A serial solve's paths run on the solver's own tracker and endgame, so the solver's settings are put back on them when a solve ends.

**`SettingsDuringEndgame` replaces the tracker's settings at the endgame boundary.**  It holds an optional `SteppingConfig`, an optional `NewtonConfig` and an optional `Predictor`.  The solver's configs are for the whole path; a member given replaces the same setting from the boundary on, and a member left empty means "as before the endgame".  Each is a whole config and inherits nothing.  There is no companion for "before the endgame": the solver's own configs are that.  It is a config of the solver and is in its identity.  The settings text gains the line `(cfg SettingsDuringEndgame stepping=... newton=... predictor=...)`.  A stepping or Newton config that is given follows on a line of its own (`SteppingDuringEndgame`, `NewtonDuringEndgame`), which keeps every line one config with plain fields.  A step size larger than the new `max_step_size` is cut to it when the endgame begins.

**`SettingsPerPath` is the last argument of every `Solve` and `RunParallel`.**  It is a list of `SettingsForSomePaths`, each holding path indices and optional whole configs (`stepping`, `newton`, `tracker`, `tolerances`, `during_endgame`, which `endgame`, `endgame_config`, `security`, `power_series`, `cauchy`).  A member given replaces the solver's config of that type for those paths.  Before any path starts, a solve refuses two entries that give one path the same member and an index no path has.  The step budget (ADR-0125) is checked for each path that has settings of its own with that path's stepping.  For the endgame that is off the check uses the path's during-endgame stepping.  The midpath check and the grouping of endpoints into solutions are what a solve does to its paths together, and they read the solver's settings.

They are part of what a solve is asked.  The ask carries the digest of their canonical text (`records::CanonicalSettingsPerPathText`) in the slot `settings_per_path`.  The slot is present only when some path is given settings, so a solve without them has the ask it had.  The text is recorded as a definition beside the solver's settings, and a recorded run is tracked again with them.  Entries are encoded in the order given.

**On a group of processes every rank is given the same `settings_per_path`.**  Every rank already has the same solver's settings, and none of either is sent.  The ranks compare their texts before the solve, and all throw if any differs.

**The wall-clock budget of a path is `TrackerConfig::max_path_wall_clock_duration`.**  A solver gives it to each path for the time from the path's start through its endgame.  A tracker made alone does not read it: one path is many calls of `TrackPath`, only the caller knows where a path begins and ends, and the caller arms the tracker with a deadline.  It stays out of every identity (ADR-0060) and out of the per-path text.  `max_solve_wall_clock_duration` stays in `ZeroDimConfig`, and its meaning is unchanged.

**In Python** the config's name is `during_endgame`, and a member may be given as a dict of fields, which change a copy of the solver's own config of that name.  Its members are set under its name only: `solver.set(predictor=...)` is the tracker's predictor.  `solver.solve(..., settings_per_path=[(settings, which)])` takes pairs.  The first of a pair is a settings dict of the form `settings=` takes.  The second says which paths it is for and is a list of indices or a function of the index.  A config given there as a dict of fields is the solver's own config for that solve with those fields changed.  Python so lets a caller name one field, and C++ takes whole configs.

## Consequences

- **A new thing a path runs with goes into `SettingsOfOnePath`, and is put on the tracker or the endgame in `GiveThePathItsSettings`.**  Do not set something on `tracker_` or `endgame_` once per solve and expect paths to have it: a path of a threaded solve runs on a copy, and a path with settings of its own replaces it.
- **Do not put a re-track's escalation back on a tracker** (`tracker_.SetPredictor`, `SetTrackingTolerance` between rounds).  The next path would overwrite it, and a path with a predictor of its own would lose its own.
- **Do not add a `SettingsBeforeEndgame`.**  The solver's configs are the settings before the endgame, and a second way to say them would be two answers to one question.
- **Do not let a flat `solver.set(predictor=...)` reach `during_endgame`**, and do not add a field to `SettingsDuringEndgame` that is not a whole config or a choice.
- **Do not send `settings_per_path` between ranks, and do not remove the comparison.**  A rank given others would track its paths with them, and the result would depend on which rank took which path.
- **Do not put a wall-clock budget into a canonical text.**  Two solves that differ in a budget are one ask; how a path cut by a budget is reused is `RecallPolicy`'s business, and recall compares the budget the path runs with now.
- **Do not make a bare tracker apply `max_path_wall_clock_duration` to each `TrackPath` call.**  An endgame makes hundreds of calls for one path, and the budget would start over with each.
- A member added to `SettingsForSomePaths` goes into `SettingsThePathRunsWith`, `MembersGiven`, `CanonicalSettingsPerPathText`, the bound `_SettingsForSomePaths`, Python's `_SETTINGS_A_PATH_MAY_HAVE` and the reader of recorded settings.
- Every run id changed once with this, as with any line added to the settings text.  No numerical result changed, and `BehaviorNumber` did not move.
