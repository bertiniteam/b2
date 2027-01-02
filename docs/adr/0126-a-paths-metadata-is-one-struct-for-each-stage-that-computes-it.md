# ADR-0126: A path's metadata is one struct for each stage that computes it

**Status:** Accepted; amended 2026-12-31 (five structs, and two parts of the endgame's postprocessor) and 2027-01-01 (the endgame's struct holds what it concluded, not its samples)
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
| the endgame | `EndgameMetaData` | how the endgame ended, the condition numbers, singular values, residuals and accuracy estimates at its endpoint, the cycle number, and its own steps, precision facts and time |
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

## Amendment (2026-12-31): five structs, and two parts of the endgame's postprocessor

**What an endpoint says about itself is a struct of its own.**  `SolutionMetaData` held two kinds of fact.  Whether an endpoint is finite, whether it is real and whether it is a nonsolution are judged from that one endpoint against thresholds, and need no other path.  Its multiplicity, whether the path is its solution's representative and whether the solution is singular can be said only once every endpoint has been grouped.  The first three are now `EndpointMetaData`, the member `endpoint` of `ZeroDimMetaData`, between `endgame` and `solution`; `SolutionMetaData` keeps the other three.  Singular stays with the solution because it needs the multiplicity.  A path run alone, with no other path to group it with, can then carry the facts that are its own.

| Stage | Struct | What it holds | What sets it |
|---|---|---|---|
| the track from the start to the endgame boundary | `TrackMetaData` | as above | the solver |
| the comparison of the tracks at the boundary | `MidpathMetaData` | as above | the solver, after the rounds of `PostProcessMidpath` |
| the endgame | `EndgameMetaData` | as above | the solver |
| judging the endpoint against thresholds | `EndpointMetaData` | finite, real, nonsolution | `PostProcessEndpoint`; `ZeroDimSolver` sets nonsolution after it |
| grouping the endpoints into solutions | `SolutionMetaData` | multiplicity, whether the path is its solution's representative, singular | `PostProcessEndpointsIntoSolutions` |

**The endgame's postprocessor has two parts.**  `PostProcessEndpoint(path, endpoint, target, thresholds)` judges one path's endpoint and sets its `endpoint`, keeping `is_nonsolution` as it found it, and for an endpoint at infinity withdraws the endgame's measures in the user's coordinates.  `PostProcessEndpointsIntoSolutions(result_zd, thresholds)` groups the finite endpoints of each target into solutions and sets every path's `solution`; it reads `endpoint` and never writes it.  `PostProcessEndgame(result_zd, thresholds)` is still the one a solve runs and a person calls: it keeps the thresholds on the result, marks the kept endpoints in the user's coordinates for making again, runs the first part on every path and then the second.  What it computes did not change.

**A result says whether it is complete.**  `algorithm::IsComplete(metadata, midpath)` is the one definition: no path ended `Failed` (a path never started included), none `NotSelected`, and no crossing was left unresolved.  A path at infinity and a nonsolution do not count against it.  `ZeroDimResult::IsComplete()` (Python `result.is_complete`) and the report's `is_complete` both read it.  The report's field was `all_paths_resolved`, which did not count a path that was not selected; now it does.

**The metadata's JSON form** has an `endpoint` object, and the three facts are no longer in `solution`.  It is still `b2meta/2`, which no release has written.

Further consequences:

- Do not put a fact that needs another path into `EndpointMetaData`, and do not move the endpoint's facts back into `SolutionMetaData`.
- Do not give completeness a second definition; a new reader of it calls `IsComplete`.

## Amendment (2027-01-01): the endgame's struct holds what the endgame concluded, not what it passed through

`EndgameMetaData` held the endgame's last samples of the approach, `samples` and `sample_times`, and they went with every path into results, between threads and processes (`parallel::FullPathResult`), into the metadata's JSON text and into each path's row in the records.  They are what the endgame passed through, as the steps of a track are what the track passed through, and the steps were in no result or record: an observer hears them.  In a record they were most of a row.  So the two fields are gone from the struct, from `FullPathResult`, from `b2meta/2` (edited in place: no release has written it) and from the row, and Python's `path.metadata.endgame.samples`, `sample_times` and the data frame's `endgame_samples` and `endgame_sample_times` are gone with them, with no alias.  A caller who needs the samples observes the paths with `SampleSequenceCollector` (Python `solver.observe_paths(solver.observer_types.SampleSequenceCollector, name=...)`), which is unchanged.  Nothing a path computes changed.

- Do not put what a stage passed through (samples, steps, the points of a Cauchy circle) into a stage's struct.  A stage's struct holds what the stage concluded and the counts and facts of how it got there.
