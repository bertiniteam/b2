# ADR-0071: A path does not depend on the paths tracked before it

**Status:** Accepted; amended 2026-12-30 (a system does not depend on what it evaluated before, #673), 2026-12-31 (a path does not depend on the number of paths) and 2027-01-01 by ADR-0130 (a path's key is carried by its start point)
**Date:** 2026-10-05

## Context

A tracker and an endgame are reused path after path: by the zero-dim solver, on its own
objects in a serial solve and on one clone per thread in a threaded one, and by anyone driving
them by hand.  Each path's random draws were already deterministic, because the solver reseeds
the thread's generator from the global seed and the path index before each stage
(`ReseedThisThread`, ADR-0044).  Results were still irreproducible under threads (#378), because
state that is not random flowed from one path into the next:

- The adaptive tracker built a track's first step at `current_precision_`, which still held the
  precision the previous track ended in, and set the step's precision before the assignment
  that replaced it.
- The downward conversion to double re-precisioned only the end time.  The step size, the time
  and its increment kept the multiple precision the track came down from.
- The predictor and corrector rounded the condition-number probe in place at every change of
  precision, so a drop destroyed digits that a later rise could not restore.
- The endgame's c/k probe was drawn the first time an endgame needed it and kept for the
  object's life.  An escalation then moved it out of the double lane, so the next run in double
  drew a new one mid-path.
- An adaptive endgame cleared only the lane a run used, so a run in double left an earlier run's
  multiprecision times in place, and `LatestTime` read them.

With one thread, a path's predecessors are fixed by the path order, so a serial solve was
reproducible and still depended on that order.  With a pool, the scheduler picks each thread's
predecessors.

## Decision

A path's result is a function of the systems, the settings, the seed and the path's index, and
of nothing a previous path left behind.  The rule holds whatever runs the paths: one thread or
many, one process or MPI ranks.  It is also met by state hygiene in the tracker and endgame,
not by building fresh objects for each path.  A fresh object would hide the problem from the
solver and leave it in place for anyone reusing a tracker or an endgame by hand.

- Whatever a track or run sets up, it sets from its own inputs: the start precision, the start
  point, the stored configuration.  Never from the value a previous track left in a member.
- A random direction is stored as drawn.  Every working copy is derived from that copy at the
  precision it is needed in, never rounded in place.  The endgame's c/k probe is drawn in double,
  so its value is exact in every lane and at every precision.
- A random direction that should be fresh per path is drawn at the start of the run, after the
  per-path reseed, never lazily mid-path.
- Containers kept per lane are cleared in every lane when a run begins.
- **A record has a stated span, and it starts afresh exactly where that span starts.**  The
  tracker's precision recorders, `FirstPrecisionRecorder` and `MinMaxPrecisionRecorder`, record
  one track.  They start afresh at the track's `Initializing` event, before the start point is
  refined, and they never unsubscribe, so a recorder attached once reports every track, failed
  ones included.  Before, they started afresh at `TrackingStarted`, which a track that fails to
  initialize never sends and which comes after the refinement; and `FirstPrecisionRecorder`
  unsubscribed at its first increase.  The solver's per-path metadata (`precision_changed`,
  `time_of_first_prec_increase`, `max_precision_used`) comes from `PathPrecisionRecorder`, which
  spans every track of a path and starts afresh only when the solver resets it at the path's
  start.  Before, the solver read a per-track recorder, so a precision raised in an earlier
  endgame sub-track and lowered before the last went unreported.

## Consequences

- **Do not store a value that the next path will read without resetting it.**  When adding a
  member to a tracker or an endgame, decide where each track or run gives it its value.
- **Do not round a stored random direction in place.**  Derive the working copy from the stored
  copy.
- **Do not draw random numbers lazily on first use.**  The draw then lands in whichever path
  happens to be first.
- **Do not replace this with a fresh tracker per path.**  That would pass the solver's tests and
  leave the trap for hand users.
- **Do not let an observer unsubscribe to save work, or start afresh on `TrackingStarted`.**  The
  first leaves a recorder reporting one track forever after; the second misses the start-point
  refinement and leaves a failed track's record stale.
- **Do not read a per-track recorder for a per-path quantity.**  The endgame tracks a path in many
  calls.
- Pinned, for the recorders, by `a_precision_recorder_attached_once_reports_every_track` and
  `a_track_that_fails_to_initialize_is_recorded_as_itself` (`amp_tracker_test.cpp`), and by
  `max_precision_used_covers_every_track_of_a_path_*` (`threaded_solve.cpp`); each fails against
  the old behavior.
- Results changed from 4.0.0.dev1 in the last bits and, occasionally, in step counts.  The old
  results depended on path order, so no earlier result is the reference.
- Pinned by tests at every level, each of which fails against the code without its fix:
  - `a_track_does_not_depend_on_the_track_before_it` and
    `the_step_size_is_at_the_working_precision_after_a_track` (`amp_tracker_test.cpp`);
  - `the_probe_direction_survives_a_drop_in_precision` (`newton_correct_test.cpp`);
  - `cauchy_run_does_not_depend_on_the_run_before_it` and
    `power_series_run_does_not_depend_on_the_run_before_it`, which run for every tracker type;
  - `threaded_solve_is_bit_identical_to_serial_*` (`threaded_solve.cpp`), which compares
    endpoints and every metadata field across 1, 2, 3 and 8 threads.
  Python counterparts are in `python/test/zero_dim/reproducibility_test.py`, and the
  distributed-equals-serial test is in `python/test/parallel/test_mpi_zerodim.py`.
- The guarantee is bit-identity for one build on one machine.  Different compilers, libraries
  or instruction sets may round differently.

## Amendment (2026-12-30, #673): a system does not depend on what it evaluated before

The same holds one level down.  A patch and the linear-forms, products-of-linears and randomization
blocks keep their coefficients at full precision (the master; a patch's and a slice's are drawn at
`MaxPrecisionAllowed()`) and a working copy at the working precision.  The working copy depended on
the holder's history in three ways:

- A new holder (and a loaded one) copied the master without rounding it, while recording the default
  precision as its own, so until its first change of precision it computed with 1000-digit
  coefficients, and afterwards with rounded ones.
- A lower precision was reached by rounding the working copy again (and the blocks skipped the
  multiprecision copy altogether at 16 digits), so a holder that had been at a higher precision on the
  way held other digits than one that had not: rounding twice is not rounding once.
- The patch's copy constructor, which `System.clone()` uses, took the default precision as its own
  and copied the master's digits into the working copy, so a clone evaluated differently from its
  original and from a deep copy.

Refining several endpoints one after another against one system therefore gave other last digits
than refining each against a system of its own, deterministically, in a run of b2-real on Barth's
sextic (6,207 of 15,562 vertices, each by about the refinement's accuracy).

**The working copy is a function of the master and the working precision alone: the master rounded
once.**  Each holder makes it in one place (`Patch::RoundWorkingCoefficients`, the blocks'
`RoundWorking`), called when it is made, copied or loaded and at every change of precision, whichever
way the precision moves.  The patch's copy constructor is memberwise, since what it copies is now
always consistent.  The interval copies were already exact copies of the master (ADR-0082) and are
unchanged.

- **Do not lower a working copy's precision by rounding it in place,** to save the copy from the
  master: that is rounding twice.  Do not leave a holder's working copy at the master's digits
  until "the first real change of precision".
- **A new holder of coefficients makes its working copy the same way,** from its master, in one
  function every path through it calls.
- Pinned by `an_evaluation_does_not_depend_on_the_precisions_the_system_was_at_before`
  (`system_test.cpp`: each of the four holders, fresh against having been at a higher, a lower, 16 and
  50 digits, copied, cloned and loaded from an archive), `a_patch_evaluates_as_its_coefficients_and_the_point_say`
  (`patch_test.cpp`), and in Python `evaluation_history_test.py`, which refines a run of points at
  mixed precisions against one system, a deep copy and a clone.  Each fails against the old code.
- Results of patched and sliced systems, and of start systems built from products of linears, change
  in their last places: `BehaviorNumber` is 15.
- **Coefficients are drawn at the ceiling, `MaxPrecisionAllowed()`, never at the default precision
  in force.**  The patch, the slice, gamma and the start systems already were; `Randomize` drew its
  matrix at the default precision, so a randomized system depended on the precision it was built at.
  It now draws under `ScopedDefaultPrecision(MaxPrecisionAllowed())` like the others (pinned by
  `randomize_does_not_depend_on_the_precision_it_is_called_at`).  A new random master is drawn the
  same way.

## Amendment (2026-12-31): a path does not depend on the number of paths

A path's track and its endgame each draw from a stream of their own.  Both streams are keyed by
the path's stream key, and a tag tells them apart: `ReseedThisThread(key)` gives the track's and
`ReseedThisThreadForTheEndgame(key)` the endgame's.  The key is the path's index, and the solver
says so in one place, `PathRandomStreamKey`.

The endgame's key used to be the path's index plus the number of paths, which kept it apart from
the keys of the tracks.  So the same start point at the same index drew other numbers in its
endgame in a solve with more or fewer paths, and its endpoint could differ in the last bits.  The
tag keeps the two streams apart without the count.

The number of paths is in no key, because the same path in a solve of a different size must give
the same bits.  A caller who appends start points to a solve keeps the paths it had.

- **Do not put the number of paths, or anything else about the other paths, into a stream key.**
- **Do not compute a stream key from an index anywhere but `PathRandomStreamKey`.**
- Pinned by `a_path_does_not_depend_on_the_number_of_paths_at_adaptive_precision` and
  `..._in_double` (`values_per_path.cpp`): a solve from three start points and one from the same
  three and a fourth give the same three paths, to the last bit, for every endgame on 1 and on 4
  threads.  The Cauchy endgame's paths differ against the old key.
- Endpoints change in their last places: `BehaviorNumber` is 19.

## Amendment (2027-01-01)

**A path's key is carried by its start point (ADR-0130, bertiniteam/b2#696).**  A start set may give each point a key (`StartSet::random_stream_keys`), and `PathRandomStreamKey` gives the assigned key, else the index; it is no longer `static`.  A point taken from a result carries the key its path had there (`MakeStartSet`, and Python's solve from solutions), so a path started again at another index, or in a solve of some of its start points, draws what it drew before.  Two paths of one solve may have the same key.

A path's result depends on the systems, the settings, the solve's seed and its key, and never on its index when its point carries a key.  The solve's seed itself comes from what is asked (ADR-0130), so a solve from some of another's start points runs under the same seed.

- **Do not compute a key anywhere but `PathRandomStreamKey`, and do not drop a point's key when a start set is made from a result.**
- **Do not give a path a key among the two largest**, whose streams a random gamma and the adaptive-precision bounds draw from: a start set with one is refused.
- Pinned by the suite `random_stream_keys` (`random_streams.cpp`): two paths traded with their keys are the same two paths relabelled, for every endgame, in double and in adaptive precision, on 1 and on 4 threads; a range of a solve's paths run alone gives the same bits; a solve from some of a result's solutions gives those paths the bits the solve from all of them gave.
