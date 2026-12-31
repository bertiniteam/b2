🎯 Solving a system with ZeroDimSolver
***************************************************

``ZeroDimSolver`` is the algorithm wrapper for the most common task: given a polynomial system, find all of
its **isolated complex solutions**.  You hand it a system; it forms a start system and a homotopy,
tracks the paths, and classifies the endpoints.  (If you instead already have a homotopy and a list
of start points, reach for :func:`~bertini.HomotopySolver`.)

This tutorial shows ``ZeroDimSolver`` on three shapes of input: a well-posed
**square** system, an **over-determined** system (more equations than unknowns), and an
**under-determined** one (fewer).  The point is that ``ZeroDimSolver`` does the right thing -- and
tells you clearly -- in each case.

.. testsetup:: *

   import bertini

A square system
========================

A *square* system has equal numbers of variables and equations, and generically finitely many isolated
solutions.  Take the unit circle meeting the line :math:`x = y`:

.. testcode::

    import bertini
    from bertini import ZeroDimSolver

    x, y = bertini.Variable('x'), bertini.Variable('y')

    sys = bertini.System()
    sys.add_variable_group(bertini.VariableGroup([x, y]))
    sys.add_function(x**2 + y**2 - 1)     # the unit circle
    sys.add_function(x - y)               # the line x = y

    solver = ZeroDimSolver(sys, mptype='adaptive')
    result = solver.solve()

There are two intersection points, :math:`\pm(1/\sqrt2,\, 1/\sqrt2)`:

.. testcode::

    assert solver.was_randomized() is False    # already square -- nothing to do
    assert len(result.solutions) == 2

An over-determined system: extra equations, extraneous solutions filtered out
=============================================================================

An *over-determined* system has more equations than variables.  It can still have isolated
solutions, but a start system needs a
square target to track.  ``ZeroDimSolver`` handles this for you: it **randomizes** the system down
to square (replacing the :math:`N` equations by :math:`n` generic combinations of them), solves the
square system, and then **filters out the extraneous solutions** that the squaring introduces by
re-checking each one against your original equations.

Three equations in two variables, whose only common solutions are :math:`(1, 1)` and
:math:`(-1, -1)`:

.. testcode::

    x, y = bertini.Variable('x'), bertini.Variable('y')
    sys = bertini.System()
    sys.add_variable_group(bertini.VariableGroup([x, y]))
    sys.add_function(x**2 + y**2 - 2)
    sys.add_function(x - y)
    sys.add_function(x*y - 1)

    solver = ZeroDimSolver(sys, mptype='adaptive')
    assert solver.was_randomized() is True     # ZeroDimSolver squared it up for you
    result = solver.solve()

The squared system has more paths than there are genuine solutions (the extras end at points that
satisfy the random combinations but not the original equations).  ``result.paths`` holds them all;
``result.solutions`` holds only the genuine roots, and the paths that ended at extraneous points --
flagged ``is_nonsolution`` in the metadata's ``solution`` stage -- are surfaced separately by ``result.paths.nonsolutions``:

.. note::

    Beware ``result.paths.endpoints``.  It may contain things you don't want!!!

.. testcode::

    n_all = len(result.paths)                  # the squared system's full path count
    assert n_all > 2
    assert len(result.solutions) == 2          # only the two true common solutions
    # the remaining paths end at nonsolutions (finite, not solutions) or at infinity; every path
    # is exactly one of genuine solution / nonsolution / at-infinity:
    n_at_solutions = sum(len(s.paths) for s in result.solutions)
    assert n_at_solutions + len(result.paths.nonsolutions) + len(result.paths.infinite) == n_all

``result.solutions`` is the finite genuine solutions, and its views narrow it by category --
``result.solutions.real``, ``result.solutions.singular`` and ``result.solutions.nonsingular``, which
combine, as in ``result.solutions.real.singular``.  The paths that did not end at a solution are in the
views of ``result.paths``: ``.infinite`` for the paths that went to infinity, ``.failed`` for the ones
that could not be tracked, and ``.nonsolutions``.  You can inspect the exact combinations the
squaring used with ``solver.randomization_matrix()``.

An under-determined system: refusal
=============================================

An *under-determined* system has fewer equations than variables, so its solution set is
probably  positive-dimensional -- a curve, a surface, ...  ``ZeroDimSolver``
computes isolated solutions only, so it declines, with an error that says why rather than quietly
returning garbage:

.. testcode::

    x, y = bertini.Variable('x'), bertini.Variable('y')
    sys = bertini.System()
    sys.add_variable_group(bertini.VariableGroup([x, y]))
    sys.add_function(x**2 + y**2 - 1)          # one equation, two variables: a whole curve

    try:
        ZeroDimSolver(sys, mptype='adaptive')
        raise AssertionError("expected ZeroDimSolver to refuse an under-determined system")
    except bertini.UnsuitableSystem as e:
        assert 'under-determined' in str(e)

The same refusal protects you from a subtler case: a system that is square *by equation count* but
whose solution set is still positive-dimensional (for instance a repeated equation).  ``ZeroDimSolver``
checks the Jacobian rank at a generic point and raises if the solution set cannot be
zero-dimensional.

Complete example
================

.. literalinclude:: zerodim_solver.py
   :language: python
   :caption: zerodim_solver.py
