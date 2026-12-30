# ADR-0095: An observer of a solve belongs to a path, and the solver makes it

**Status:** Accepted; its refusal of observers attached to the solver's own tracker or endgame is superseded by ADR-0120, under which a solver hands out neither
**Date:** 2026-12-23

## Context

A threaded solve runs each path on a thread's own copy of the tracker and the endgame, and a copy
of an `Observable` carries no observers (so that a copy is safe on another thread).  An observer
attached to `solver.GetTracker()` or `solver.GetEndgame()` therefore heard a serial solve and
nothing of a threaded one (#530, #507).  Measured on cyclic-4, 24 paths, one observer on each of
the solver's tracker and endgame:

| run | tracker observer | endgame observer |
|---|---|---|
| 1 thread | 13,669 events | 2,642 |
| 4 threads | 0 | 0 |
| MPI, 3 ranks of 1 thread | on the workers only | on the workers only |
| MPI, 3 ranks of 2 threads | 0 | 0 |

The caller could not tell an empty collector from a solve in which nothing happened, and the
number of threads is read when the solve starts (`BERTINI_NUM_THREADS`, then the machine), so one
script collected data on one machine and nothing on another.  Under MPI the manager rank heard no
event at all.

Endgame data also could not be tied to a path, even in a serial solve: a collector on the endgame
counts endgame runs, and 24 paths gave 23 runs, because a path that fails before the endgame
boundary runs no endgame.  Matching runs to paths by `(t, x)` gave 2 to 5 candidates for a run.

A prototype that attached a fresh tracker observer to the tracker of each `PathStarted` event and
kept it at `PathComplete` gave the same data, with the same digest, in all four runs above.  A path
depends on the systems, the settings, the seed and its index, never on what ran before it
(ADR-0071), so what watches one path can be the same however the solve is run.

## Decision

**The solver defines a path, and an observer of a solve belongs to a path.**  The solver is asked
for a kind of observer.  For each path it makes a fresh one, attaches it to whatever tracker and
endgame run that path, takes it off when the path ends, and stores it with the path.

```cpp
auto steps = solver.ObservePaths<StepCounter<TrackerType>>("steps");
solver.Solve();
auto const& counter = solver.Path(17).Get(steps);
```
```python
solver.observe_paths(solver.observer_types.PathDataCollector, name='steps')
solver.solve()
solver.paths[17].observers.steps
```

- **An observer knows nothing of the solve.**  `AnyObserver` is unchanged.  An observer is not told
  its path's index, its attempt or its name.  The solver dispatches, so the solver owns which paths
  get an observer, what the result is called, and where it is filed.  A path's index is this
  solver's way of naming its paths; a track made by hand has none, and nothing needs a default.
- **Where it attaches is the existing check.**  For each path the solver asks the path's tracker
  and its endgame `ObservableIsA(observer.ObservedKind())` and attaches where the answer is yes.
  An observer of anything goes on both, and hears the path's tracks and its endgame in their true
  order.  The endgame's `Initializing` marks the endgame boundary; there are no stages.
- **Who touches an observer.**  The thread that runs a path makes its observers and puts them
  beside the path's result.  The thread that runs `Solve()` stores them, as it installs results.
  No observer is touched by two threads, and there is no lock while a path runs.  They are held by
  `shared_ptr`; a new solve clears what the last one stored.
- **`store`** says whether the observer is filed with its path.  It is explicit and separate from
  the name.  Not stored, an observer hears its path and is let go.
- **`on_path_complete`** is called with each finished path, on the solving thread, one call at a
  time, and the observer is then released, so a big solve holds only the paths in progress.
- **A missing observer is never given as an empty one.**  `Path(i).Get(key)` throws
  `InvalidOperation` and says which it is: not selected, not stored, not tracked (recalled, never
  started), released, or asked for after the solve.
- **Every attempt is kept.**  A path tracked again after a crossing has one set of observers for
  each attempt; `Get` gives the last, `Attempt(k)` any.
- **`Path(i)` is a `PathView`**: a view onto the solver's own arrays, not a new owner of data.  The
  name `Path` is left for a formal path object.
- **MPI.**  A stored observer is written out on the worker with its `serialize(Archive&, unsigned)`
  member, the idiom everything else b2 sends uses (a Python observer: its pickled state), sent with
  the path's result, and read into a fresh one on rank 0.  Only an MPI solve asks for this, and only
  of observers it stores.  Before anything is sent, every rank checks, together, that it has the
  same requests and that each stored one can be sent, and all throw or none.  Rank 0's own
  observers hear `AlgorithmStarted`, `PathComplete` as each result arrives, and
  `AlgorithmComplete`.  No event crosses ranks while a path runs.
- **A solve refuses observers on its own tracker and endgame**, with `InvalidOperation`, in every
  run mode, serial included.  A tracker or endgame run by hand hears its observers as before.
- **Recall is not changed by asking for observers.**  A recalled path was not tracked and has no
  observers.  Observer data is not recorded.
- **Python:** `observer_types` and `event_types` on a solver, tracker or endgame give the classes
  that go with that object, observers and events apart.

## Consequences

- **Do not let a solve run with observers on its member tracker or endgame "in the serial case,
  where it works".**  That is the bug: whether it works then depends on a thread count nobody wrote
  down.  Do not turn the refusal into a warning; an empty collector looks like nothing happened.
- **Do not forward the copies' events to the member objects' observers.**  A single-path observer
  would record several paths interleaved without knowing, and every event would cross a lock and,
  for Python, the GIL.
- **Do not give `AnyObserver` a path index, a name or a "you are attached to path i" hook.**  What
  an observer may be asked for is set by who dispatches it.  Coordinates in the user's variables
  need no hook either: the observed tracker's own system converts exactly as the target system does.
- **Do not make being sendable part of `AnyObserver`.**  It is a `serialize` member that only an MPI
  solve looks for.
- **Whatever is put on a tracker or endgame for one path is taken off when the path ends, also
  after an error** (`DetachPathObservers`, beside `LeaveTrackerAsFound`; ADR-0071).
- **A request is checked when it is made**, by making one observer, so a wrong one fails on that
  line and not on the first path.  From Python that observer then watches the first path.
- A Python observer on each path is called with the GIL held for every event: about twice the solve
  time on 8 threads for an observer of every tracker step (cyclic-5: 0.71 s to 1.53 s), almost
  nothing on one.  Observers b2 ships for collecting are written in C++.
- `SolutionPathCollector`, which attaches to `event.tracker()` for the length of a path, is
  deprecated and removed in 6.0: it collects nothing on rank 0 of an MPI solve, and two ways that
  differ only there are the kind of difference this decision removes.  Until then it works as
  before, and takes its collectors off the solver's tracker when a solve ends with a path
  unfinished.  Attaching to `event.tracker()` from a solver observer stays legal.
- **Every event has a name in Python** (added 2026-12-24).  An event whose C++ type has no
  Python class reaches a Python observer as a bare `AnyEvent`; every endgame event did, and the
  tracker's `Initializing`, `NewStep`, `SuccessfulPredict` and `SuccessfulCorrect`.
  `python/test/tracking/event_audit_test.py` solves with all six kinds of solver and fails if any
  event arrives nameless.  **A new C++ event needs its `class_` in `tracker_observers.cpp` or
  `endgame_observers.cpp`.**  An event that is a C++ type for each number type derives from a base
  without the number type (`AnySuccessfulPredict`), and that base is what Python names.
- **`PathDataCollector` is a C++ observer** (added 2026-12-24), and the Python class of that name
  only adds what is about Python.  Cyclic-5 on 8 threads: 0.72 s with it on every path, the same
  as with no observer; the same collecting written in Python, 5.16 s.  Do not move the collecting
  back into Python.  It and `SampleSequenceCollector` have `serialize`, so an MPI solve can store
  them.
- **A copy that does the original's work forwards its events** (added 2026-12-24):
  `copy.ForwardEventsTo(original)`.  An endgame that copies its tracker to track a path's circles
  (#542) is still doing that path's tracking, and the path's observers should hear it.  Nothing is
  copied: each event goes to whatever observers the original has then, and forwarding ends if
  the original is destroyed.  An earlier form copied the list of observers once, which left two
  lists to keep in step; do not go back to it.  The event carries the copy as its emitter, so
  **an observer takes the emitter from the event and never assumes it is the object it was
  attached to.**
- **A typed observer for an event its observable never emits does not compile** (added
  2026-12-24).  A fixed-precision tracker emits as `FixedPrecisionTracker<TrackerT>`, so an
  observer for `SuccessfulStep<DoublePrecisionTracker>` attached and heard nothing.
  `EventEmitterOf<ObservedT>` says what a type emits as, and `TypedObserver` checks against it.  An
  observer with a hand-written `Observe` and `dynamic_cast` is not checked: write observers with
  `TypedObserver`.
- Left out on purpose:- Left out on purpose: observers that act on the tracker (a changed setting must not reach the next
  path, and a solve an observer changed must not be recalled as one it did not); an ambient request
  for solves the caller does not construct (an algorithm may use processes); recording observer
  data (Boost's binary archive is not a stable format, so it would need its own exact encoding);
  live events across ranks.
- CI runs the MPI tests on one rank only, where a communicator is a local solve.  The tests of
  observers crossing ranks (`python/test/parallel/test_mpi_path_observers.py`) are run by hand with
  `mpirun -n 2` and `-n 3`.
