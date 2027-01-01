👀 Watching paths: observers and path data
*************************************************

.. testsetup:: *

   import bertini

.. testcleanup:: *

   bertini.recording(True)   # this document runs bare (see the note); restore for the rest

Bertini 2 tracks solution paths, but by default you only see where they *end*.  An **observer**
lets you watch what happens *along* the way: it is a small object you can attach to a tracker (or to
any observable), whose ``Observe`` method is called with an **event** every time something
happens -- a step succeeds, the precision changes, a path starts or ends.  This tutorial builds
up from a one-line observer to a *meta-observer* that records every path of a whole solve into
numpy arrays, and plots them.


Writing an observer in Python
=============================

.. note::

    Using fully-written-in-Python observers can add significant time cost
    to path tracking.  There are some specific observers written in C++ -- ``PathDataCollector``
    and ``SampleSequenceCollector`` among them -- and their functionality
    is tied at C++ compile time to the events they watch for, so they're rather
    performance-neutral to path tracking.  In contrast, a Python-only observer
    triggers the event dispatch and filtration with every event emission, which is expensive.
    If this is a challenge for you, Silviana welcomes collaboration!!!  She thinks the
    observation system in Bertini 2 was one of the better design decisions she made,
    and it has paid off time and time again in debugging and plotting tools.

Observers observe specific observable types --so this can get into the nitty gritty
of Bertini 2 internals pretty quickly...

To make your own observer, subclass the precision-appropriate
``CustomObserver`` base (``amp`` for adaptive precision,
``double`` or ``multiple`` for fixed) and override ``Observe``.  Events arrive as objects you
discriminate with :func:`isinstance`; every tracking event can hand you the live tracker via
``event.tracker()``, from which you can read the current state of the path:

.. testcode::

    import bertini
    import bertini.tracking as tracking

    class StepPrinter(tracking.observers.amp.CustomObserver): # will observe an AMP tracker

        def Observe(self, event): # define the observve callback function
            if isinstance(event, tracking.observers.amp.SuccessfulStep):
                trk = event.tracker()
                print("t =", complex(trk.current_time()),
                      " |z| =", trk.current_point(),
                      " cond =", float(trk.latest_condition_number()))

The tracker exposes the whole per-step state: ``current_time()``, ``current_point()``, ``precision``,
``current_stepsize()``, ``delta_t()``, ``latest_condition_number()``,
``latest_norm_of_step()`` and ``latest_error_estimate()``.

While you are writing one, ``print`` is enough to see what arrived.  An event describes what
changed and where the path was when it did, and a tracker describes where the path is now, so
printing either one inside ``Observe`` reads as a running commentary rather than as a row of
memory addresses::

    <PrecisionIncreased: 30 -> 40 digits, at t=0.7>
    <SuccessfulStep: at t=0.65 in 40 digits>
    <AMPTracker: homotopy in 1 variable, RKF45, tolerance 1e-05, adaptive precision at 40 digits, at t=0.65 after 12 steps>

The same is true of the collectors below: a ``PathDataCollector`` prints how many steps it has
recorded, so you can tell at a glance whether it was attached in time.

Attach it to a tracker, run, and detach.  Here is a small adaptive-precision tracker on the
one-variable homotopy :math:`y - t` (whose single path runs from :math:`y=1` at :math:`t=1` to
:math:`y=0` at :math:`t=0`) to watch:

.. testcode::

    import numpy as np
    from bertini.multiprec import complex_mp

    y, t = bertini.Variable('y'), bertini.Variable('t')
    sys = bertini.System()
    sys.add_function(y - t)
    sys.add_path_variable(t)
    sys.add_variable_group(bertini.VariableGroup([y]))

    tracker = bertini.AMPTracker(sys)
    tracker.setup(bertini.Predictor.Euler, 1e-5, 1e5,
                  tracking.SteppingConfig(), tracking.NewtonConfig())
    tracker.precision_setup(tracking.amp_config_from(sys))

    printer = StepPrinter()
    tracker.add_observer(printer)
    end = np.zeros(sys.num_variables(), dtype=complex_mp)
    tracker.track_path(end, complex_mp(1), complex_mp(0), np.array([complex_mp(1)]))
    tracker.remove_observer(printer)

.. testoutput::
   :options: +ELLIPSIS

   t = ...
   ...

For the common "call this function when that event happens" case there is a ready-made
``CallbackObserver`` so you do not even write a class:

.. testcode::

    obs = tracking.observers.amp.CallbackObserver()
    obs.on(tracking.observers.amp.PrecisionChanged,
           lambda e: print(e.previous(), "->", e.next()))
           # Silviana thinks this is freaking amazing.  I hope you agree.

    tracker.add_observer(obs)

    # do stuff with the tracker

    # you can also detach or remove them
    tracker.remove_observer(obs)

.. note::

   The ``event`` object is only valid for the duration of the ``Observe`` call -- it is a
   short-lived temporary, and so is anything ``event.tracker()`` hands back.  **Read what you
   need and copy it out** (into a list, a numpy array, ...); never stash the event for later.
   An observer can also unsubscribe itself by ``return``-ing
   ``bertini.tracking.ObserveResult.Unsubscribe`` (returning nothing means "keep observing").

Collecting one path into numpy
==============================

To *plot* a path we need its data as arrays.  ``PathDataCollector`` is a
library-provided observer that, on every
successful step, records the time, the space point, and a few diagnostics.  Adaptive precision
hands back arbitrary-precision (mpfr) numbers, which do not all fit in one numpy array, so each
value is cast to a plain python ``complex``/``float`` as it is collected (double precision is
plenty for a picture).  The result is offered as several typed arrays:

.. testcode::

    b = tracking.observers.amp.PathDataCollector()
    tracker.add_observer(b)
    end = np.zeros(sys.num_variables(), dtype=complex_mp)
    tracker.track_path(end, complex_mp(1), complex_mp(0), np.array([complex_mp(1)]))
    tracker.remove_observer(b)

    ts  = b.times()          # complex,  shape (n_steps,)
    zs  = b.points()         # complex,  shape (n_steps, n_vars)
    dgn = b.diagnostics()    # float,    shape (n_steps, 4): |t|, condition number, precision, stepsize

    assert len(ts) > 0 and zs.shape[1] == sys.num_variables()

If you have pandas installed, ``b.as_dataframe()`` returns the whole path as a labelled
DataFrame (a ``t`` column, one ``z0``, ``z1``, ... per variable, then the diagnostic columns).

Every path of a whole solve
===========================

A zero-dimensional solve tracks *many* paths, and we want one ``PathDataCollector`` per path.  But
a collector watches a tracker, while "which path are we on" is known only to the *solver* -- and
in a threaded or MPI solve, each path runs on a tracker of its own thread or process.  So ask the
**solver** for one: it makes a fresh collector for every path, attaches it to whatever tracker
runs that path, takes it off when the path ends, and keeps it with the path.

The tracker that runs a path runs both its main homotopy track **and** its endgame sub-tracks, so
each collector captures the *entire* journey to :math:`t \to 0`, endgame included -- without any
filtering.  (The attach and detach happen *from inside* ``Observe``; the observable
defers those changes until the current notification finishes, which is what makes it safe.)

We will solve a degree-six univariate polynomial -- a total-degree homotopy with six paths:

.. testcode::

    import numpy as np
    import matplotlib.pyplot as plt
    import bertini
    from bertini import ZeroDimSolver

    bertini.random.set_random_seed(2)   # so you get exactly this picture
    bertini.recording(False)            # we are here to WATCH tracking -- see the note below

    z = bertini.Variable('z')
    sys = bertini.System()
    sys.add_variable_group(bertini.VariableGroup([z]))
    sys.add_function(z**6 - 2*z**2 + 2)

    solver = ZeroDimSolver(sys, mptype='adaptive')

    solver.observe_paths(solver.observer_types.PathDataCollector, name='steps')
    result = solver.solve()

    A = [path.observers.steps for path in result.paths]
    assert len(A) == 6                 # one PathDataCollector per solution path, in path order

.. note::

   Why turn recording off?  If ambient recording is on (see :doc:`../../record_keeping/automatic_record_keeping/index`),
   a solve whose exact ask was already answered **recalls** its results from the records
   instead of tracking -- that is the resuming feature doing its job.  But a recalled
   solve tracks no paths, so observers have nothing to observe.  This tutorial re-solves
   the same system with the same seed on purpose (to compare collectors on identical
   paths), so we run bare.  ``bertini.recording(True)`` puts things back.

Plotting the paths
==================

Each tracked point lives in the homogenized coordinates the start system works in (column 0 is
the homogenizing coordinate), so we divide it out to get the affine :math:`z`, then draw each
path in the complex plane.  (A collector records what the tracker has.  To have it record in your
coordinates instead, ask for it so:
``solver.observe_paths(lambda: solver.observer_types.PathDataCollector(coordinates='user'), name='steps')``.)

.. testcode::

    fig, ax = plt.subplots(figsize=(6, 6))
    cmap = plt.get_cmap('turbo')
    for i, path in enumerate(A):
        pts  = path.points()
        zaff = pts[:, 1] / pts[:, 0]                 # dehomogenize to affine z
        color = cmap(i / max(len(A) - 1, 1))
        ax.plot(zaff.real, zaff.imag, '-', color=color, lw=1.3)
        ax.plot(zaff.real[0], zaff.imag[0], 'o', color=color, ms=6, mfc='white')  # start, t near 1

    sols = [complex(s[0]) for s in result.solutions]
    ax.scatter([s.real for s in sols], [s.imag for s in sols],
               c='k', marker='*', s=140, zorder=5, label='solutions')
    ax.set_aspect(1.0); ax.set_box_aspect(1)     # 1:1 data scaling, square box
    ax.set_xlabel('Re(z)'); ax.set_ylabel('Im(z)')
    ax.legend(loc='upper right', fontsize=8)
    plt.show()

.. figure:: observers_and_path_data.svg
   :align: center
   :width: 70%

   The six homotopy paths of :math:`z^6 - 2z^2 + 2 = 0`.  Open circles are where each path is
   first sampled (near the start time :math:`t=1`); stars are the computed solutions
   (:math:`t \to 0`).  Each path runs all the way to its solution -- the endgame sub-tracks,
   captured alongside the main track, carry it the last of the way in.

If instead you want one series per *track*, with the endgame's sub-tracks kept apart from the
track to the endgame boundary, ask for a ``PathCollectionObserver`` on each path:
``solver.observe_paths(solver.observer_types.PathCollectionObserver, name='tracks')``.  After the
solve, ``result.paths[i].observers.tracks.series`` holds path ``i``'s tracks in order, each tagged
with its ``start_time``.  ``observe_paths`` is described below.

Build it yourself: one observer that attaches another
=====================================================

``observe_paths`` does this for you, but the pattern behind it -- a parent
observer **A** that, in response to events, attaches a worker observer **B** and has **B report
its findings back to A** -- is worth being able to build yourself.  It is one of
the main points of the dynamic observer system in Bertini 2:
observers composing observers at run time.  Let's reconstruct it from scratch.

The division of labour matches the two observables in play.  **B watches the tracker**: it knows
nothing about "paths", it just records every successful step.  **A watches the solver**: it knows
when a path starts and ends, but not the per-step detail.  So A spawns one B per path, and when
the path finishes, B hands its haul back to A.

**B** -- a tracker observer that records each step and, on request, reports back to its parent:

.. testcode::

    import numpy as np
    import bertini
    import bertini.tracking as tracking
    from bertini import ZeroDimSolver
    from bertini.nag_algorithm import observers as nag_observers

    class PathRecorder(tracking.observers.amp.CustomObserver):
        def __init__(self, parent, path_index):
            super().__init__()
            self.parent     = parent          # the observer we report back to
            self.path_index = path_index
            self._times     = []
            self._points    = []

        def Observe(self, event):
            if isinstance(event, tracking.observers.amp.SuccessfulStep):
                trk = event.tracker()
                # copy out *now* -- the event and tracker state are valid only during this call
                self._times.append(complex(trk.current_time()))
                self._points.append([complex(z) for z in trk.current_point()])

        def report(self):
            self.parent.receive(self.path_index,
                                np.array(self._times, dtype=complex),
                                np.array(self._points, dtype=complex))

**A** -- a solver observer that attaches a fresh ``PathRecorder`` per path and collects its report:

.. testcode::

    class MyPathCollector(nag_observers.CustomObserver):
        def __init__(self):
            super().__init__()
            self.paths   = {}     # path_index -> (times, points), filled in by B.report()
            self._active = {}     # path_index -> (tracker, live recorder)

        def Observe(self, event):
            if isinstance(event, nag_observers.PathStarted):
                tracker = event.tracker()      # the tracker that RUNS this path (a thread-local
                b = PathRecorder(self, event.path_index())   # clone when threaded -- not the member
                tracker.add_observer(b)                  # attach B ...   tracker)
                self._active[event.path_index()] = (tracker, b)
            elif isinstance(event, nag_observers.PathComplete):
                tracker, b = self._active.pop(event.path_index())
                tracker.remove_observer(b)               # ... and detach it when the path is done
                b.report()                               # B hands its data back to A

        def receive(self, path_index, times, points):    # B calls this
            self.paths[path_index] = (times, points)

Attach **A** to the solver and run -- one entry in ``A.paths`` per solution path:

.. testcode::

    bertini.random.set_random_seed(2)
    z = bertini.Variable('z')
    sys = bertini.System()
    sys.add_variable_group(bertini.VariableGroup([z]))
    sys.add_function(z**6 - 2*z**2 + 2)

    solver = ZeroDimSolver(sys, mptype='adaptive')
    A = MyPathCollector()
    solver.add_observer(A)
    solver.solve()

    assert len(A.paths) == 6                  # the same six paths observe_paths gives you
    assert all(len(times) > 0 for times, _ in A.paths.values())   # each path actually captured steps

The subtle part is that A's ``add_observer``/``remove_observer`` calls happen *from inside* B's
sibling notification -- A is mutating the tracker's observer list while the solver is mid-dispatch.
That is exactly the case the observer subsystem is built to handle: an observable defers any
attach/detach requested during a notification until the current one finishes, so neither call
disturbs the dispatch in flight.  Attach-and-forget, compose freely.

This hand-built ``MyPathCollector`` does by hand what ``observe_paths`` does for you, with one
difference to know about: it lives in your process, so in an MPI solve -- where paths run in other
processes -- it collects nothing on rank 0.  ``observe_paths`` sends each path's observer back.
(``bertini.SolutionPathCollector`` is a ready-made meta-observer of this kind; it is deprecated
for that reason, and removed in 6.0.)

An observer on each path: ``observe_paths``
===========================================

The meta-observers above are worth building once, to see how observers compose.  For everyday work
there is a shorter way, and it is the one to reach for: **ask the solver for an observer on each
path.**  The solver makes a fresh observer for every path, attaches it to whatever runs that path,
takes it off when the path ends, and stores it with the path.

.. testcode::

    import bertini
    from bertini import ZeroDimSolver

    bertini.random.set_random_seed(2)
    bertini.recording(False)

    z = bertini.Variable('z')
    sys = bertini.System()
    sys.add_variable_group(bertini.VariableGroup([z]))
    sys.add_function(z**6 - 2*z**2 + 2)

    solver = ZeroDimSolver(sys, mptype='adaptive')
    solver.observe_paths(solver.observer_types.PathDataCollector, name='steps')
    result = solver.solve()

    path = result.paths[4]
    print(path.index, len(path.solution), path.metadata.path_index)
    print(len(path.observers.steps.times()) > 0)

.. testoutput::

    4 1 4
    True

Three things happened there.

* ``solver.observer_types`` holds the observer classes that go with *this* solver's tracker and
  endgame, so you never pick ``observers.amp`` or ``observers.amp_cauchy`` by hand, and a misspelled
  name is an error on that line.  The events an observer hears are next door, in
  ``solver.event_types``.  A name that the tracker and the endgame both have, such as
  ``CustomObserver``, is reached through ``.tracker`` or ``.endgame``.
* ``observe_paths`` takes the **class**, not an observer you have made: it needs a fresh one for
  every path.  When your observer takes arguments, pass a function that makes one --
  ``lambda: MyObserver(every=10)``.  The ``name`` is yours to choose; it is where the result
  appears.
* ``result.paths[i]`` is one path: its ``.solution``, its ``.metadata``, and under ``.observers``
  whatever you asked for, by name.  One index, then names.

You do not have to know how the solve is run.  **A serial solve, a threaded one and an MPI solve
give the same observers holding the same data**, path by path.  A tracker observer goes on the
path's tracker, an endgame observer on its endgame, and an observer of anything on both -- by the
kind of thing the observer observes.

Your own observer works the same way:

.. testcode::

    events = solver.event_types

    class CountSteps(solver.observer_types.tracker.CustomObserver):
        def __init__(self):
            super().__init__()
            self.steps = 0

        def Observe(self, event):
            if isinstance(event, events.SuccessfulStep):
                self.steps += 1

    solver.observe_paths(CountSteps, name='count')
    result = solver.solve()
    print(all(path.observers.count.steps > 0 for path in result.paths))

.. testoutput::

    True

The endgame has events too
--------------------------

Everything so far watched the tracker.  An endgame emits events of its own -- it starts, computes
a sample point, goes around a circle, approximates the root, converges -- and an observer of the
endgame hears those.  Write it on ``solver.observer_types.endgame.CustomObserver``, tell the events
apart with ``solver.event_types.endgame``, and reach the endgame itself through
``event.endgame()``:

.. testcode::

    endgame_events = solver.event_types.endgame

    class Approach(solver.observer_types.endgame.CustomObserver):
        """The cycle number at each approximation of the root, and the times of the samples."""
        def __init__(self):
            super().__init__()
            self.sample_times, self.cycle_numbers, self.converged = [], [], False

        def Observe(self, event):
            if isinstance(event, endgame_events.ComputedSamplePoint):
                self.sample_times.append(abs(complex(event.new_time())))
            elif isinstance(event, endgame_events.SamplesRecomputedAtHigherPrecision):
                self.sample_times.clear()       # the endgame starts its samples again
            elif isinstance(event, endgame_events.ApproximatedRoot):
                self.cycle_numbers.append(event.endgame().cycle_number())
            elif isinstance(event, endgame_events.Converged):
                self.converged = True

    solver.observe_paths(Approach, name='approach')
    result = solver.solve()

    approach = result.paths[4].observers.approach
    print(approach.converged, approach.cycle_numbers[-1] == result.paths[4].metadata.endgame.cycle_number)
    print(approach.sample_times == sorted(approach.sample_times, reverse=True))   # toward t = 0

.. testoutput::

    True True
    True

Because the observer belongs to the path, there is nothing to match up afterwards: path 4's
endgame is what ``result.paths[4].observers.approach`` heard.  A path that fails before the endgame
boundary runs no endgame, and its observer is there and has heard nothing.

A name that both a tracker and an endgame have -- ``Initializing``, ``PrecisionChanged``,
``CustomObserver`` -- has to be reached through ``.tracker`` or ``.endgame``; the rest can be
reached directly, as ``solver.event_types.Converged``.  The ready-made
``solver.observer_types.SampleSequenceCollector`` gathers an endgame's samples, approximations and
cycle numbers for you, in C++.  It is the way to have the samples: a path's metadata says what its
endgame concluded, not what it passed through, as it says how many steps a track took and not the
steps, and no record keeps them.

A recorded run gives them again: :func:`bertini.records.retrack` tracks chosen paths of it once
more, from its records alone, with an observer on each, and they hear what they would have heard
in the first solve, bit for bit:

.. testcode::

    import tempfile
    where = tempfile.mkdtemp()
    bertini.recording(True)             # this one solve is recorded, to be tracked again
    recorded = bertini.solve(sys, seed=3, directory=where, show_progress=False)
    bertini.recording(False)

    again = bertini.records.retrack(recorded.run_id, directory=where, paths=[2],
                                    observe_paths={'samples': 'SampleSequenceCollector'})
    samples = again.paths[2].observers.samples
    print(samples.num_samples() > 0, len(samples.path_times()) == len(samples.path_samples()))

.. testoutput::

    True True

Some paths, and observers you do not keep
-----------------------------------------

``paths=`` chooses which paths get an observer: a list of indices, or a function of the index.
A step-by-step collector on two paths of a million costs almost nothing.

.. testcode::

    solver.observe_paths(solver.observer_types.PathDataCollector, name='two', paths=[1, 4])
    result = solver.solve()
    print(len(result.paths[4].observers.two.times()) > 0)
    try:
        result.paths[2].observers.two
    except bertini.InvalidOperation as error:
        print(error)

.. testoutput::

    True
    path 2 was not selected for observer 'two'

That error is the rule everywhere here: **an observer that is not there is never handed to you as
an empty one.**  You are told why -- the path was not selected, the observer was not stored, the
path was not tracked (it was recalled from records, or never started), or the observer was released.

``store=False`` is for an observer you want for what it *does* while the path runs -- writing a log
line, raising an alarm -- and never read afterwards.  It hears its path and is let go.

``on_path_complete=`` is for a big solve, where you do not want every path's data in memory until
the end.  Give it a function; it is called with each finished path, one call at a time, and the
observer is then released:

.. testcode::

    lengths = {}

    def note_the_length(path):
        lengths[path.index] = len(path.observers.streamed.times())

    solver.observe_paths(solver.observer_types.PathDataCollector, name='streamed',
                         on_path_complete=note_the_length)
    result = solver.solve()
    print(sorted(lengths) == [0, 1, 2, 3, 4, 5])

.. testoutput::

    True

Debugging one path
------------------

Two things combine into the tool you want when one path misbehaves.  ``set_paths_to_track`` makes
a solve run only the paths you name -- and a path tracked alone is the *same computation* as in
the full solve, because a path depends on the systems, the settings, the seed and its index, never
on the paths before it.  ``observe_paths`` then puts whatever you like on it.  So: run path 4
alone, and read everything it did.

What to put on it is ready-made: :class:`bertini.EventLog` records every event of a path, from its
tracker *and* from its endgame, in the order they happened.

.. testcode::

    solver.observe_paths(bertini.EventLog, name='log', paths=[4])
    solver.set_paths_to_track([4])
    result = solver.solve()

    log = result.paths[4].observers.log
    print(log.format(first=0, last=6))
    solver.set_paths_to_track([])       # back to every path

.. testoutput::
    :options: +NORMALIZE_WHITESPACE

         #  from    event                                        |t|   prec    stepsize
         0  tracker Initializing                          1.0000e+00                     from t = (1+0j) to t = (0.1+0j)
         1  tracker TrackingStarted                       1.0000e+00     16   1.000e-01
         2  tracker NewStep                               1.0000e+00     16   1.000e-01
         3  tracker SuccessfulPredict                     1.0000e+00     16   1.000e-01
         4  tracker SuccessfulCorrect                     1.0000e+00     16   1.000e-01
         5  tracker SuccessfulStep                        9.0000e-01     16   1.000e-01

``print(log)`` gives all of it.  Each line is an event: where it came from, the time, the tracker's
precision and step size, and a note -- a track's start and end time, a change of precision, the
cycle number when the endgame approximates the root.  So you can read the path's story off it: the
track to the endgame boundary, the endgame starting, each of its tracks, and how it ended.

.. testcode::

    print(log.count('SuccessfulStep') == result.paths[4].metadata.num_successful_steps)
    print(log.where('Converged')[0][1].note.startswith('cycle number'))
    print(dict(log.summary())['TrackingStarted'] == log.count('TrackingStarted'))

.. testoutput::

    True
    True
    True

``entries`` holds them as tuples, ``where(name, source)`` finds some, and ``summary()`` counts them.
An ``EventLog`` is written in Python and hears *every* event, so keep it to the paths you are
looking at.

Where observers go
------------------

.. note::

   A solver hands out neither its tracker nor its endgame, so there is nothing of the solver's to
   attach an observer to except through ``observe_paths``: observers go on each path, and that
   is the same in a serial, a threaded and an MPI solve.  The solver keeps every setting that its
   tracker and endgame run with (``solver.get_config('stepping')``, ``solver.update(...)``), so
   there is no reason to reach for them.

   A tracker or an endgame that you run *yourself* -- ``tracker.track_path(...)``,
   ``endgame.run(...)`` -- hears its observers as always.  That is what the first half of this
   tutorial does.

Threads
-------

A zero-dimensional solve is **multi-threaded by default**.  With ``observe_paths`` there is
nothing to do about it: each path's observer is made, used and put away by the one thread that
runs the path, and no two threads ever touch it.

There is a cost to know about.  An observer **written in Python** is called with the GIL held,
once for every event it hears, so the threads queue up behind it.  Measured on cyclic-5 (120
paths, adaptive precision): a solve that takes 0.72 s on eight threads takes 5.2 s when a Python
observer copies out the point at every step -- several times the solve -- and 7.8 s against 4.8 s
on one thread.

``PathDataCollector`` and ``SampleSequenceCollector`` do not pay it: they collect in C++, and the
same solve takes 0.72 s with a ``PathDataCollector`` on every path.  So reach for those first.
When only a Python observer will do, ``paths=`` keeps the cost to the paths you care about.

An observer of the solve *as a whole* -- attached with ``solver.add_observer``, like
the progress display -- hears ``PathStarted`` and ``PathComplete``
live, one call at a time.  Under threads the paths complete out of order, so key any bookkeeping
by ``event.path_index()``.

MPI
---

In an MPI solve the manager rank hands paths to worker ranks, and each path's observers are made
and used *in the worker's process*.  When the path ends, a stored observer travels back to the
manager with the path's result, so after ``result = solver.solve(communicator=comm)`` rank 0 has
``result.paths[i].observers`` exactly as a local solve would.

What that asks of an observer is that it can be sent.

* ``PathDataCollector`` and ``SampleSequenceCollector`` can be sent, and so can
  :class:`bertini.EventLog`.
* An observer written in Python is sent by pickling what it holds (its ``__dict__``, or what its
  ``__getstate__`` gives), and reading that into a fresh one on the manager.  Keep what it gathers
  in plain attributes.  A Python class derived from one of b2's collectors sends both what the
  collector holds and its own attributes.
* If a stored observer cannot be sent, ``solve`` says so at its start, on every rank, before any
  path runs.  ``store=False`` observers are never sent and have no such requirement.
* Every rank must ask for the same observers, in the same order -- which is what happens when
  every rank runs the same script.

No event crosses ranks *while* a path runs.  An observer that acts during a path -- logging,
say -- does so in the worker's process.  On the manager, an observer attached with
``solver.add_observer`` hears the solve begin and end, and ``PathComplete`` for each path as its
result arrives; ``PathStarted`` is heard where the path starts, on the worker.

A 3-D system, coloured by condition number
==========================================

Let's solve the **cyclic-3** system in three
variables and plot the paths in :math:`(\operatorname{Re} x, \operatorname{Re} y,
\operatorname{Re} z)` space -- and this time colour each path by its **condition number**, the
diagnostic ``PathDataCollector`` records at every step.  The condition number climbs as a path
approaches a solution (and especially in the endgame), so the colouring shows where the tracking
got hard:

.. testcode::

    import numpy as np
    import matplotlib.pyplot as plt
    import matplotlib.colors as mcolors
    from mpl_toolkits.mplot3d.art3d import Line3DCollection
    import bertini
    from bertini import ZeroDimSolver

    bertini.random.set_random_seed(3)

    x, y, z = bertini.Variable('x'), bertini.Variable('y'), bertini.Variable('z')
    sys = bertini.System()
    sys.add_variable_group(bertini.VariableGroup([x, y, z]))
    sys.add_function(x + y + z)
    sys.add_function(x*y + y*z + z*x)
    sys.add_function(x*y*z - 1)

    solver = ZeroDimSolver(sys, mptype='adaptive')
    solver.observe_paths(solver.observer_types.PathDataCollector, name='steps')
    result = solver.solve()

    A = [path.observers.steps for path in result.paths]
    COND = A[0].DIAGNOSTIC_COLUMNS.index("condition_number")

Each ``path.diagnostics()`` is a float array whose columns are named by
``PathDataCollector.DIAGNOSTIC_COLUMNS`` (``abs_t``, ``condition_number``, ``precision``,
``stepsize``) -- so the condition number is just one column.  We draw each path as a 3-D line
whose colour varies along it (a ``Line3DCollection`` with a shared log-scaled colour norm):

.. testcode::

    tracks, all_cond = [], []
    for path in A:
        aff  = path.points()[:, 1:] / path.points()[:, 0:1]   # dehomogenize -> 3 affine coords
        real = aff.real                                        # (n, 3): Re(x), Re(y), Re(z)
        cond = path.diagnostics()[:, COND]
        tracks.append((real, cond)); all_cond.append(cond)

    norm = mcolors.LogNorm(vmin=max(min(c.min() for c in all_cond), 1.0),
                           vmax=max(c.max() for c in all_cond))

    fig = plt.figure(figsize=(7, 6))
    ax = fig.add_subplot(111, projection='3d')
    for real, cond in tracks:
        segs = np.stack([real[:-1], real[1:]], axis=1)         # consecutive points -> segments
        lc = Line3DCollection(segs, cmap='viridis', norm=norm)
        lc.set_array(0.5 * (cond[:-1] + cond[1:]))             # colour each segment by condition number
        lc.set_linewidth(2)
        ax.add_collection3d(lc)
        last = lc

    sols = result.solutions
    ax.scatter([complex(s[0]).real for s in sols],
               [complex(s[1]).real for s in sols],
               [complex(s[2]).real for s in sols], c='k', marker='*', s=120, depthshade=False)
    ax.set_xlabel('Re(x)'); ax.set_ylabel('Re(y)'); ax.set_zlabel('Re(z)')
    ax.set_box_aspect((1, 1, 1))                               # 1:1:1 data aspect ratio
    fig.colorbar(last, ax=ax, shrink=0.6, pad=0.1, label='condition number (log)')
    plt.show()

.. figure:: cyclic3_paths.svg
   :align: center
   :width: 80%

   The six cyclic-3 homotopy paths in :math:`(\operatorname{Re} x, \operatorname{Re} y,
   \operatorname{Re} z)`, each coloured by its condition number on a log scale (stars: solutions).
   The warm end of the scale appears as the paths crowd in near the solutions, where the Jacobian
   is worst-conditioned.

Watching the Cauchy endgame at a singular solution
==================================================

When a path ends at a **singular** solution, ordinary tracking stalls and the **Cauchy endgame**
takes over: it tracks the path around circles in :math:`t` near :math:`t=0` and averages, which is
how it pins down a multiple root.  Because our per-path collector keeps recording through the
endgame, we can *watch* those loops.  The classic stress test is the **Griewank-Osborn** system,
whose only solution is a triple point at the origin:

.. testcode::

    from fractions import Fraction
    import numpy as np
    import matplotlib.pyplot as plt
    import matplotlib.colors as mcolors
    from matplotlib.collections import LineCollection
    import bertini
    from bertini import ZeroDimSolver

    bertini.random.set_random_seed(1)

    x, y = bertini.Variable('x'), bertini.Variable('y')
    sys = bertini.System()
    sys.add_variable_group(bertini.VariableGroup([x, y]))
    sys.add_function(bertini.to_symbolic(Fraction(29, 16)) * x**3 - 2*x*y)  # exact rational coeff
    sys.add_function(y - x**2)

    solver = ZeroDimSolver(sys, mptype='adaptive', endgame='cauchy')
    solver.observe_paths(solver.observer_types.PathDataCollector, name='steps')
    result = solver.solve()

    # let the solver classify which paths ended at the finite singular solution; paths that
    # diverge to infinity are singular too, and would draw no loop around the origin
    singular = [path.observers.steps for path in result.paths
                if path.metadata.solution.is_singular and path.metadata.endpoint.is_finite]

The catch the plot has to deal with: each Cauchy loop is **geometrically smaller** than the last
(its radius :math:`\sim |t|^{1/c}`), so on a linear zoom they collapse onto the solution and you
see nothing.  Plot the :math:`x`-coordinate on a **log-radial** scale instead -- map
:math:`x \mapsto (\log_{10}|x| - \log_{10}|x|_{\min})\, e^{i\arg x}` -- and the shrinking loops
open out into an even spiral winding into the centre:

.. testcode::

    path = max(singular, key=len)                 # one representative singular path
    aff  = path.points()[:, 1:] / path.points()[:, 0:1]
    xv   = aff[:, 0]
    t    = np.abs(path.times())
    eg   = t < 0.1                                 # the endgame portion (small |t|)
    xv, t = xv[eg], t[eg]

    r    = np.log10(np.abs(xv)) - np.log10(np.abs(xv).min()) + 0.1   # log-radial coordinate
    disp = r * np.exp(1j * np.angle(xv))

    fig, ax = plt.subplots(figsize=(6, 6))
    pts  = np.column_stack([disp.real, disp.imag])
    segs = np.stack([pts[:-1], pts[1:]], axis=1)
    lc = LineCollection(segs, cmap='plasma', norm=mcolors.LogNorm(t.min(), t.max()))
    lc.set_array(0.5 * (t[:-1] + t[1:]))
    ax.add_collection(lc)
    ax.scatter([0], [0], c='k', marker='*', s=160, zorder=5)  # the singular solution, at the centre
    R = -(np.log10(np.abs(xv).min())) + 0.3
    ax.set_xlim(-R, R); ax.set_ylim(-R, R); ax.set_aspect(1.0)
    fig.colorbar(lc, ax=ax, label='|t|  (log)')
    plt.show()

.. figure:: griewank_osborn_endgame.svg
   :align: center
   :width: 70%

   The Cauchy endgame at the singular solution of Griewank-Osborn, on a log-radial scale (so the
   geometrically-shrinking loops stay visible).  As :math:`|t|\to 0` (dark) the path winds inward
   toward the triple root at the centre -- the loops the endgame integrates around to resolve the
   singular endpoint.

From here you can collect anything the tracker exposes: plot the condition number along each path
to see where tracking got hard, colour by precision to watch adaptive precision kick in, or feed
``as_dataframe()`` straight into your favourite analysis tools.

Complete example
================

.. literalinclude:: observers_and_path_data.py
   :language: python
   :caption: observers_and_path_data.py
