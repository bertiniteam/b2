🎚️ Settings for the endgame and for some paths
***********************************************

.. testsetup:: *

   import bertini
   bertini.random.set_random_seed(20261231)
   # every solve of this page runs under one seed, as the text says
   one_seed = bertini.random._ScopedSolveSeed(20261231)
   one_seed.__enter__()

.. testcleanup:: *

   one_seed.__exit__(None, None, None)

A solver's settings are for every path of every solve, from the start time to the target time.
Two things can be said more finely.  The tracker can be given other settings from the endgame
boundary on, and some paths of one solve can be given settings of their own.

A solve derives its seed from the master seed and what it is asked, its settings included, and
draws its start system, gamma and patch from that seed; so two solves with different settings
track along different homotopies.  To compare a path between solves with different settings, the
examples on this page run every solve under one seed, as ``bertini.solve(system, seed=...)`` does
for one solve.

The examples use two conics, which meet in four points.

.. testcode::

   x, y = bertini.variables(['x', 'y'])
   system = (bertini.System().add_variable_group([x, y])
             .add_function(x**2 + 3*x*y - 2*y - 7)
             .add_function(y**2 + x*y - 4*x - 11))
   solver = bertini.ZeroDimSolver(system)
   as_before = solver.solve()
   print(len(as_before.solutions))

.. testoutput::

   4

Other settings from the endgame boundary on
===========================================

A path is tracked from the start time to the endgame boundary, and the endgame takes it from
there.  The solver's ``stepping``, ``newton`` and ``tracker`` settings are for the whole path.
The config ``during_endgame`` replaces three of them when a path reaches the boundary: the
stepping settings, the Newton corrector's settings and the predictor.  A member left ``None``
means "as before the endgame", and at first all three are.

.. testcode::

   print(solver.get_config('during_endgame'))

.. testoutput::

   SettingsDuringEndgame(stepping=None, newton=None, predictor=None)

A member is a whole config.  Given as a dict of fields, it is a copy of the solver's own config
of that name with those fields changed, so one field can be named and the rest stay as they are.

.. testcode::

   solver.set_settings({'during_endgame': {'stepping': {'initial_step_size': '1/200',
                                                        'max_step_size': '1/200'}}})
   with_small_steps = solver.solve()

   for before, after in zip(as_before.paths, with_small_steps.paths):
       same_to_the_boundary = after.metadata.pre_endgame == before.metadata.pre_endgame
       more_steps_in_the_endgame = (after.metadata.endgame.num_successful_steps
                                    > before.metadata.endgame.num_successful_steps)
       print(same_to_the_boundary, more_steps_in_the_endgame)

.. testoutput::

   True True
   True True
   True True
   True True

The track to the boundary is the same track: its metadata is equal, and ``==`` on metadata
compares every fact about what was computed and leaves out the wall-clock times.  The endgame took
the smaller steps.  These settings decide what is computed, so they are part of the solver's
identity, and the two solves are two runs.

.. testcode::

   print(with_small_steps.run_id != as_before.run_id)

.. testoutput::

   True

``None`` takes a member back.  The members are set under the config's name only: a predictor set
by its name alone is the tracker's, for the whole path.

.. testcode::

   from bertini.tracking import Predictor

   solver.set_settings({'during_endgame': {'stepping': None}})
   solver.set(predictor=Predictor.RKCashKarp45)
   print(solver.get_config('tracker').predictor, solver.get_config('during_endgame').predictor)
   solver.set(predictor=Predictor.RKF45)

.. testoutput::

   RKCashKarp45 None

Like any config, ``during_endgame`` can be given for one solve with ``settings=``.

Settings for some paths of one solve
====================================

``settings_per_path`` is an argument of a solve: a list of pairs.  Each pair gives settings, in
the form ``settings=`` takes, and the paths they are for.

.. testcode::

   result = solver.solve(settings_per_path=[
       ({'stepping': {'initial_step_size': '1/200', 'max_step_size': '1/200'}}, [0, 3])])

   for path, before in zip(result.paths, as_before.paths):
       print(path.index, path.metadata == before.metadata,
             path.metadata.pre_endgame.num_successful_steps >= 180)

.. testoutput::

   0 False True
   1 True False
   2 True False
   3 False True

Paths 0 and 3 took steps of at most a two-hundredth, at least 180 of them to cross the nine
tenths to the endgame boundary.  Paths 1 and 2 are the paths of the solve without the settings:
a path does not depend on the other paths of its solve or on what they run with.

A config given as a dict of fields is the solver's own, as it is for that solve, with those
fields changed.  The paths can also be chosen by a function of the index, and a path can be
finished by another endgame than the solver's.  That choice is spelled as it is for a solve.

.. testcode::

   mixed = solver.solve(settings_per_path=[
       ({'zero_dim': {'endgame': 'cauchy'}}, lambda index: index % 2 == 1),
       ({'tolerances': {'newton_before_endgame': '1e-7'}}, [0])])
   print(len(mixed.solutions))

.. testoutput::

   4

What a path can be given:

* ``stepping``, ``newton``, ``tracker`` and ``tolerances``;
* ``during_endgame``;
* the endgames' settings ``endgame``, ``security``, ``power_series`` and ``cauchy``;
* which endgame finishes it, ``{'zero_dim': {'endgame': ...}}``.

The tracker's config holds the wall-clock budget of a path, so one path can be given more
patience than the others, or less: ``({'tracker': {'max_path_wall_clock_duration': 600}}, [2])``.

What a solve does to its paths together reads the solver's settings: the check for crossed
paths at the endgame boundary, and the grouping of endpoints into solutions.

Settings that cannot be meant are refused before any path starts: an index that no path has, two
pairs that give one path the same config, and a step budget that cannot reach.

.. testcode::

   try:
       solver.solve(settings_per_path=[({'newton': {'max_num_newton_iterations': 3}}, [1, 4])])
   except IndexError as refusal:
       print(refusal)

.. testoutput::

   settings_per_path: there is no path 4; this solve has 4

The settings are part of what the solve is asked.  Its run id is not that of the solve without
them, they are recorded with the run, and :func:`bertini.records.retrack` tracks the run again
with them.  They are that solve's only, and the solver is as it was afterwards: the solve without
them, asked again, is the first run again.

.. testcode::

   print(result.run_id != as_before.run_id)
   print(solver.solve().run_id == as_before.run_id)

.. testoutput::

   True
   True

On several processes (``communicator=``), every process gives the same ``settings_per_path``, as
every process has the same solver's settings.  The solve is refused on all of them if one
differs.
