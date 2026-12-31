🌐 Finding *all* the solutions
*********************************************

.. testsetup:: *

   import bertini

Many numerical solvers find *a* solution near where you start them.  Numerical algebraic geometry can compute **all
isolated complex solutions** of a polynomial system -- including the complex ones a
real-valued solver can never see.

A system with no real solutions
===============================

Take the unit circle and the hyperbola :math:`xy = 1`

.. testcode::

    import numpy as np
    import bertini as bertini
    from bertini import ZeroDimSolver

    x, y = bertini.Variable('x'), bertini.Variable('y')

    sys = bertini.System()
    sys.add_function(x**2 + y**2 - 1)     # the unit circle
    sys.add_function(x*y - 1)             # the hyperbola xy = 1
    sys.add_variable_group(bertini.VariableGroup([x, y]))

The circle and that hyperbola do **not** meet anywhere in the real plane, so a real
Newton solver returns nothing useful.  But over the complex numbers they meet in exactly
:math:`2 \times 2 = 4` points (the product of the degrees -- the total-degree Bézout
number).

Solve, and collect the finite solutions.  ``ZeroDimSolver`` is a small factory over the bound
solver classes: ``ZeroDimSolver(sys)`` is the Cauchy endgame in adaptive precision with a total-degree
start system, and you pick the rest with strings -- ``endgame=`` (``'cauchy'`` / ``'powerseries'``),
``mptype=`` (``'double'`` / ``'multiple'`` / ``'adaptive'``), and ``startsystem=`` (``'binomial'``
/ ``'linearproduct'`` / ``'mhom'``).  Here we ask for adaptive precision explicitly so ill-conditioned paths still succeed:

.. testcode::

    solver = ZeroDimSolver(sys, mptype='adaptive')
    result = solver.solve()

    solns = result.solutions               # the distinct finite solutions -- the actual points

    assert len(solns) == 4                 # all four complex solutions

Every one of them is genuinely complex:

.. testcode::

    for s in solns:
        xv, yv = complex(s[0]), complex(s[1])
        assert abs(xv.imag) > 1e-6 or abs(yv.imag) > 1e-6   # none are real
        # and each really is a solution
        assert abs(xv*xv + yv*yv - 1) < 1e-8
        assert abs(xv*yv - 1) < 1e-8

There are no real solutions to filter out here -- the whole solution set lives off the
real plane, which is exactly the point: homotopy continuation found a structure that real
methods cannot.

Why the count is guaranteed
===========================

Bertini did not stumble onto four solutions by luck.  It built a *start system* with
exactly the total-degree Bézout number of start points (four), and tracked one homotopy
path from each.  Paths that diverge to infinity are reported as failures rather than
silently dropped, so the successful endpoints are the complete set of finite isolated
solutions.

Every path, and the ones at infinity
=====================================

``result.solutions`` above is the distinct finite solutions.  ``result.paths`` is every path --
**one entry per tracked path**, finite and at-infinity alike -- and the categories are views of it.
A path's ``endpoint`` is what that path computed.  A solution is a distinct point that one or more
paths ended at, so a double root is one solution and the endpoints of two paths.
``result.paths.endpoints`` lists the endpoint of every path, with ``None`` for a path that reached
none.  Because this system has four finite solutions and the total-degree start
tracked exactly four paths, none diverged, so the finite set *is* the whole set here:

.. testcode::

    assert len(result.paths) == 4                    # one per tracked path
    assert len(result.solutions) == 4                # the distinct finite solutions
    assert len(result.paths.infinite) == 0           # the paths that ended at infinity

``result.paths.infinite`` holds the paths the endgame resolved as diverging to infinity.  The other
views of ``result.paths`` are ``.failed`` and ``.nonsolutions``.  The views of ``result.solutions``
are ``.real``, ``.nonsingular``, and ``.singular``.  A view holds the same objects as the whole,
fewer of them, and each keeps its own ``.index``.  If you're curious about some behind the scenes
stuff, each path's ``endpoint_internal_coordinates`` is the point in the solver's internal
homogenized coordinates instead of your variables.

Pandas dataframes
=========================

For bookkeeping across a whole solve -- or many solves -- ``result.to_dataframe()`` returns the solve as a
:mod:`pandas` DataFrame: **one row per solution**, with a column per coordinate (``x0``, ``x1``,
...) followed by every field of the per-path metadata (``is_finite``, ``is_real``,
``is_singular``, ``multiplicity``, ``condition_number_internal_coords``, ``endgame_success_code``, ...).  Each category
is then a one-line filter on the frame, and you have the metadata right alongside the points::

    df = result.to_dataframe()                  # finite solutions only, by default
    df[df.is_real & ~df.is_singular]            # the nonsingular real ones, with their metadata

    everything = result.to_dataframe(omit_infinite=False)   # every tracked path
    everything[~everything.is_finite]                       # the endpoints at infinity

``omit_infinite`` is ``True`` by default, so the frame holds just the genuine finite solutions.
:mod:`pandas` is an optional dependency: ``to_dataframe()`` raises a helpful :class:`ImportError`
if it is not installed, and ``result.solutions`` and ``result.paths`` are the no-pandas path.

Keeping what the solver knew about a solution
=============================================

Each solution comes with its metadata -- its accuracy, condition number, cycle number, multiplicity, whether it is real, finite or singular. A path's metadata is grouped by the stage that computed it: ``pre_endgame``, ``midpath``, ``endgame``, ``endpoint`` and ``solution``. A program that keeps solutions between runs can keep their metadata too: ``to_json()`` writes it as exact JSON, every field, and ``from_json`` reads it back equal.

.. testcode::

    import pickle

    metadata = result.paths[0].metadata
    text = metadata.to_json()
    metadata_loaded = type(metadata).from_json(text)
    assert metadata_loaded.to_json() == text
    assert pickle.loads(pickle.dumps(metadata)).to_json() == text

Doubles are written as their exact decimals and multiprecision values at their own precision, so nothing is rounded on the way out. A pickle of the metadata goes through the same text.

A note on precision
===================

We used the **adaptive-precision** tracker.  On a well-conditioned path it works in fast
double precision; when a path approaches a singularity and double precision would lose
the solution, it transparently raises the working precision (and lowers it again
afterwards).  That is what lets the same call reliably solve both gentle and nasty
systems.  You can inspect or set the baseline precision with
:func:`bertini.default_precision`; solutions can be read back at that precision through the
multiprecision interface rather than rounded to ``float``.

When a system has structure -- several groups of variables that each appear with low
degree -- the total-degree count above is wasteful.  The
:doc:`/tutorials/formulating_and_solving/eigenvalues_by_homotopy/index` tutorial shows the multihomogeneous start system, which for an eigenvalue computation tracks one path per solution, so the path count is sharp.

Complete example
================


.. literalinclude:: all_solutions.py
   :language: python
   :caption: all_solutions.py
