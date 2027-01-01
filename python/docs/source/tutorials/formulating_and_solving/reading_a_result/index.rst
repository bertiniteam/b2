🔎 Reading the result of a solve
*********************************************

.. testsetup:: *

   import bertini

A solve returns a result, and everything the solve found is read from it.  A result holds two collections:

* ``result.solutions``, the distinct finite solutions of the system;
* ``result.paths``, every path the solve tracked, one from each start point.

Both are indexed with square brackets, iterated, and have a length.  This page reads one result from end to end.

A system with something in every part
=====================================

The system :math:`(x-1)^2 (x+2) = 0`, :math:`xy = 1` has two solutions: :math:`(-2, -\tfrac12)`, and :math:`(1, 1)`, which is a double root.  Its total degree is :math:`3 \times 2 = 6`, so the solve tracks six paths, and the ones that do not end at a solution end at infinity.

.. testcode::

    import numpy as np
    import bertini

    bertini.random.set_random_seed(30)
    x, y = bertini.variables(['x', 'y'])
    system = bertini.System()
    system.add_variable_group([x, y])
    system.add_functions([(x - 1)**2 * (x + 2), x*y - 1])

    solver = bertini.ZeroDimSolver(system, mptype='double')
    result = solver.solve(show_progress=False)
    print(result)

.. testoutput::

    ZeroDimResult(2 solutions)

The result belongs to this solve alone.  The solver can be dropped or used again, and the result stays as it is.

The solutions
=============

``result.solutions`` is the distinct finite solutions.  Each is a point, with some facts about it:

.. testcode::

    print(result.solutions)
    for solution in result.solutions:
        print(solution.index, np.round(np.asarray(solution).real, 6),
              'multiplicity', solution.multiplicity,
              'real' if solution.is_real else 'not real')

.. testoutput::

    <2 solutions>
    0 [-2.  -0.5] multiplicity 1 real
    1 [1. 1.] multiplicity 2 real

A solution's ``index`` is its place in ``result.solutions``.  The result itself has no length, no entries and no iteration, so what is counted or walked is always said: ``len(result.solutions)`` is 2, and ``len(result.paths)`` is 6.

.. testcode::

    assert len(result.solutions) == 2
    assert len(result.paths) == 6
    try:
        len(result)
    except TypeError as refusal:
        print(refusal)

.. testoutput::

    object of type 'ZeroDimResult' has no len()

The paths
=========

``result.paths`` is every path, and a path says how it ended:

.. testcode::

    print(result.paths)
    for path in result.paths:
        print(path)

.. testoutput::

    <6 paths>
    <path 0: ended at infinity>
    <path 1: ended at infinity>
    <path 2: ended at solution 0>
    <path 3: ended at solution 1>
    <path 4: ended at solution 1>
    <path 5: ended at infinity>

A path's ``index`` is the index of the start point it began at.  What is known about how the path went, such as its condition number and the precision it needed, is its ``metadata``.  Metadata belongs to a path, not to a solution, because it describes one track; it is grouped by the stage that computed it (``pre_endgame``, ``midpath``, ``endgame``, ``endpoint``, ``solution``).

.. testcode::

    path = result.paths[3]
    assert path.index == 3
    assert path.solution.multiplicity == 2
    assert path.solution.index == 1

The stages of a path
====================

A solve does five things to a path.  It tracks the path to the endgame boundary.  It compares the tracks there.  It runs the endgame.  It judges the endpoint finite or not, and real or not.  It finds the solutions among the endpoints of all the paths.  ``path.metadata`` holds what each stage found under ``pre_endgame``, ``midpath``, ``endgame``, ``endpoint`` and ``solution``.  The path's totals are beside them.

The two tracking stages are also ``path.tracks.pre_endgame`` and ``path.tracks.endgame``.  Each has an ``endpoint`` in your coordinates, an ``endpoint_internal_coordinates`` and its ``metadata``.  The endgame track's endpoint is the path's.

.. testcode::

    pre, endgame = path.tracks.pre_endgame, path.tracks.endgame
    print(pre.metadata.success_code.name, endgame.metadata.success_code.name)
    print('cycle number', endgame.metadata.cycle_number)

    steps = pre.metadata.num_successful_steps + endgame.metadata.num_successful_steps
    assert path.metadata.num_successful_steps == steps
    assert np.array_equal(endgame.endpoint, path.endpoint)

.. testoutput::

    Success Success
    cycle number 2

A path is not a solution.  Read a solution's facts from the solution: ``solution.multiplicity``, ``solution.is_real`` and ``solution.is_singular``.

Finding the solutions under other thresholds
============================================

A solve compares the endpoints against the thresholds in its ``post_processing`` settings.  That comparison decides which endpoints are the same solution and which are finite, real or singular.  ``result.post_processing`` gives the thresholds a result's solutions were found with.  ``bertini.postprocess_endgame`` finds the solutions again under other thresholds.  It tracks nothing again and it returns a new result.  The result you gave it is unchanged.  A dict of fields changes those thresholds and keeps the others.

.. testcode::

    print(len(result.solutions), len(result.solutions.singular))
    print('multiplicity of the double root', result.solutions[1].multiplicity)

    stricter = bertini.postprocess_endgame(
        result, settings={'post_processing': {'condition_number_threshold': 3}})
    print(len(stricter.solutions), len(stricter.solutions.singular))
    print(len(result.solutions.singular), result.post_processing.condition_number_threshold)

.. testoutput::

    2 1
    multiplicity of the double root 2
    2 2
    1 100000000.0

Under the threshold of 3, the solution at :math:`(-2, -\tfrac12)` is also called singular, because its condition number is above 3, and ``result`` still says what it said.

An endpoint is not a solution
=============================

A path's ``endpoint`` is the point that path computed.  A solution is a distinct point that one or more paths ended at.  Paths 3 and 4 both ended at the double root, so there are two endpoints and one solution:

.. testcode::

    double_root = result.solutions[1]
    print(double_root.paths)

    first, second = double_root.paths.endpoints
    assert not np.array_equal(first, second)          # two computations of one point
    assert np.abs(first - second).max() < 1e-8        # which agree to the accuracy they were computed to

.. testoutput::

    <2 paths ending at solution 1: indices 3, 4>

The solution's coordinates are the endpoint of the first of its paths.  ``solution.paths`` is how to look at everything that was counted as one solution, and ``path.solution`` goes the other way.  A path that ended at infinity has no solution:

.. testcode::

    assert result.paths[0].solution is None

Finding the solution a point is
===============================

``result.solution_at_point(point)`` is the entry of ``result.solutions`` that a point is.  Reach for it when you have a point from elsewhere, such as a root you know or a point another computation gave you, and want what the solve says about it: its ``multiplicity``, its ``paths``, and each path's ``metadata``.  The point is given in your coordinates, as a list, a tuple or an array of any kind of number.

.. testcode::

    known_root = [1, 1]
    solution = result.solution_at_point(known_root, tolerance=1e-6)
    print(solution.index, solution.multiplicity, solution.paths)
    print([path.metadata.endgame.cycle_number for path in solution.paths])

.. testoutput::

    1 2 <2 paths ending at solution 1: indices 3, 4>
    [2, 2]

The tolerance is a distance relative to the size of the points.  Left out, it is the solve's final tolerance, ``result.default_point_match_tolerance``, which a point taken from the result's own solutions always meets.  A point known from elsewhere, or computed to another accuracy, is given a tolerance of its own.

A point that is no solution raises ``bertini.InvalidArgument``, and so does a point that matches two solutions, which a tolerance too coarse to tell them apart causes.  A tolerance that is not positive raises ``ValueError``.

.. testcode::

    try:
        result.solution_at_point([3, 3])
    except bertini.InvalidArgument:
        print('no solution is at (3, 3)')
    try:
        result.solution_at_point(known_root, tolerance=0)
    except ValueError:
        print('a tolerance is positive')

.. testoutput::

    no solution is at (3, 3)
    a tolerance is positive

A view never renumbers
======================

A view is some of a collection.  The views of the solutions are ``real``, ``nonreal``, ``singular`` and ``nonsingular``.  The views of the paths are ``infinite``, ``failed``, ``nonsolutions`` and ``not_selected``.

.. testcode::

    print(result.solutions.singular)
    print(result.paths.infinite)

.. testoutput::

    <1 singular solution: index 1>
    <3 infinite paths: indices 0, 1, 5>

A view holds the same objects as the whole collection, and each keeps its own ``index``.  The first singular solution is solution 1, and it says so:

.. testcode::

    assert result.solutions.singular[0].index == 1
    assert [path.index for path in result.paths.infinite] == [0, 1, 5]

So an index always means one thing: a solution's index is its place among all the solutions, and a path's index is its place among all the paths, whichever view it was reached through.  Views combine, as in ``result.solutions.real.nonsingular``.

Counts
======

``result.report`` counts what the collections hold, and the two agree:

.. testcode::

    report = result.report
    assert report.num_finite_solutions == len(result.solutions) == 2
    assert report.num_singular == len(result.solutions.singular) == 1
    assert report.num_infinite == len(result.paths.infinite) == 3
    assert report.num_failed == len(result.paths.failed) == 0
    assert result.num_paths == len(result.paths) == 6
    assert result.is_complete and report.is_complete

``print(result.report)`` writes the same counts as a table.  Other facts about the solve are attributes of the result too: ``result.is_complete``, ``result.was_stopped_early``, ``result.num_paths_recalled``, and ``result.run_id`` when the solve was recorded.  A solve is complete when every path was tracked, none failed and no crossing of two paths was left unresolved; the three paths at infinity do not count against it.

Arrays
======

``numpy.array(result.solutions)`` is the solutions as one array, a row for each.  ``result.paths.endpoints`` and ``result.paths.metadata`` are whole columns of the paths, in path order.  A path that reached no endpoint has ``None`` in its place, so the column lines up with the paths:

.. testcode::

    assert np.array(result.solutions).shape == (2, 2)

    endpoints = result.paths.endpoints
    assert len(endpoints) == 6
    assert [endpoint is None for endpoint in endpoints] == [True, True, False, False, False, True]

A view has the same columns, restricted to the view, so ``double_root.paths.endpoints`` above was the two endpoints at the double root.

Where to go next
================

* :doc:`/tutorials/formulating_and_solving/solution_dataframe/index` puts a result into a pandas DataFrame with ``result.to_dataframe()``.
* :doc:`/tutorials/observing_metadata_more/observers_and_path_data/index` attaches observers to paths; they are read from ``result.paths[i].observers``.
* :doc:`/tutorials/settings_and_precision/stopping_and_budgets/index` covers a solve that is stopped.  One that is interrupted leaves what it had computed in ``solver.partial_result``.

Complete example
================

.. literalinclude:: reading_a_result.py
   :language: python
   :caption: reading_a_result.py
