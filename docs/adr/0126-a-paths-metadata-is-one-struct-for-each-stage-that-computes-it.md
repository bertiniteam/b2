# ADR-0126: A path's metadata is one struct for each stage that computes it

**Status:** Accepted
**Date:** 2026-12-31

## Context

A zero-dimensional solve had one struct of facts for each path, `PathMetaData`, and a second, `EGBoundaryMetaData`, for the path's state at the endgame boundary.  The first held what the tracker did before the endgame, what the endgame computed, and what was found only by comparing the paths with each other afterwards: a multiplicity, whether the path stands for its solution, whether the solution is singular, whether a crossing with another path was left unresolved.  The second repeated the pre-endgame success code, and the two copies could disagree: a path that the whole-solve wall-clock budget cut during its track to the boundary read `ExternallyTerminated` in one and `WallClockLimitReached` in the other, and the record was written from the second.

The union had three costs.  A path is not a solution, and the struct said it was: `multiplicity` sat beside `cycle_number` with nothing to say that one is the path's own and the other is a count over other paths.  A field that a stage had not yet computed read as a default that looked like an answer (`multiplicity = 1`).  And an action that runs only some of the stages, such as tracking alone, had no struct that was all its own.

The work on tracking each point along its own segment (`Track`) made the last cost concrete, and the union was already being renamed in 5.0.0 (`solution_metadata` to `path_metadata`), so the split was made in the same release.

## Decision

**Each stage of a solve writes a struct of its own** (`nag_algorithms/zero_dim_metadata.hpp`):

| Stage | Struct | What it holds |
|---|---|---|
| the track from the start to the endgame boundary | `TrackMetaData` | how the tracker's run ended, its steps, its precision facts, the precision and step size it ended with, where it stopped if it did not succeed, its time and the budget it ran under |
| the comparison of the tracks at the boundary | `MidpathMetaData` | whether a check found the track at the same point as another, how often the path was tracked again, whether the crossing was left unresolved |
| the endgame | `EndgameMetaData` | how the endgame ended, the condition numbers, singular values, residuals and accuracy estimates at its endpoint, the cycle number, its samples, and its own steps, precision facts and time |
| finding the solutions among the endpoints | `SolutionMetaData` | finite, real, nonsolution, multiplicity, whether the path is its solution's representative, singular |

`ZeroDimMetaData` is those four for one path, with the path's index, the whole path's time and the message of a numerical error.  A plain track has a `TrackMetaData` alone.  `PathMetaData` and `EGBoundaryMetaData` are gone; the point at the boundary is held by the result (`EndgameBoundaryPoints()`), and its code, precision and step size are the pre-endgame track's.

**A stage's numbers are its own, and a total is a function.**  The step counts, the precision facts and the time were totals over the whole path; each stage now has its own, and `ZeroDimMetaData` gives the totals (`NumSuccessfulSteps()`, `NumFailedSteps()`, `PrecisionChanged()`, `TimeOfFirstPrecIncrease()`, `MaxPrecisionUsed()`, `LatestTimeUsed()`, `LatestPathPoint()`).  They equal what the single fields held: the tracker's step tally is read at the end of each stage and the endgame's is the difference; `PathPrecisionRecorder::BeginNextStage()` forgets what a stage saw but keeps the precision the path was last at, so the increases seen stage by stage are the increases of the whole path.

**The postprocessors are free functions that hold nothing between calls and set metadata.**  `PostProcessMidpath` performs one check of the tracks at the boundary and returns the crossed paths; the solve tracks those again and checks again, and gives each path its `MidpathMetaData` when the rounds are over, because tracking a path again starts its metadata afresh.  `PostProcessEndgame(result_zd, thresholds)` judges each endpoint finite and real, groups the finite ones into solutions, and decides multiplicity and singular, in place; a caller who wants to keep a result copies it and postprocesses the copy, which is how the solutions are found again under other thresholds without tracking again (Python `bertini.postprocess_endgame`, which returns a new result).  A result holds the thresholds its solutions were found with (`PostProcessingThresholds()`, Python `result.post_processing`), so that a dict of fields given to postprocess it again changes those and not the library's defaults, as a dict of fields does for every other config.  The stateful `MidpathChecker` is gone.  Whether an endpoint is a nonsolution stays `ZeroDimSolver`'s own check, after `PostProcessEndgame`, since only it has the system that was squared up.

**One field has one answer.**  With one pre-endgame success code, a path the whole-solve budget cut is `ExternallyTerminated` wherever it is read, the record included, as that setting's documentation says.

**Names.**  A time a run reached is its latest (`latest_time_used`, beside `latest_path_point`); for a run that succeeded it is also its final time.  The path that stands for a solution is `is_solution_representative`: `multiplicity_representative` left open what it represents.  No function's name ends in `Of`: the call's parentheses already say it.

**What did not change.**  Every numerical result, `BehaviorNumber`, the digests, the on-disk path record (its flat keys, `final_time_used` among them) and the classic output files.  The metadata's JSON form is nested by stage and is `b2meta/2`; `b2meta/1` is refused.

## Consequences

- Do not put a solution's fact (multiplicity, representative, singular, finite, real, nonsolution) into `TrackMetaData` or `EndgameMetaData`, and do not put a flat struct, or flat aliases in Python, back in front of the four.  A reader types the stage: `metadata.endgame.cycle_number`, `metadata.solution.multiplicity`.
- Do not store a total beside its parts.  A new number that both tracking stages have goes into both structs, with a function of `ZeroDimMetaData` for the path's.
- Do not `Reset` the precision recorder at the endgame boundary: `BeginNextStage` is what keeps the stages' facts adding up to the path's.
- A new stage of a solve, or a new postprocessor, writes a struct of its own and is a member of `ZeroDimMetaData`; a postprocessor is a free function with no state, named for the stage it follows, and it sets metadata.  Do not give one a copying twin whose name differs by a suffix.
- Give the paths their `MidpathMetaData` after the resolve rounds, never during them.
- A second copy of a success code is how two answers to one question came about; keep one.
- The path record on disk is still flat, derived from the structs.  Changing it is the records work's decision, not a rename to make in passing.
