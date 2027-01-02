🌟 Everyday API
****************

The handful of names you reach for constantly, grouped by what you are doing.  Everything here lives
at the **top level** of the package -- ``import bertini`` and tab-complete ``bertini.`` -- unless a
submodule is named.  For the exhaustive, auto-generated reference (every class, every method, every
submodule), see :doc:`the full API index <api>`.

.. note::

   Casing is a signal.  A **lowercase** ``_mp`` name is a concrete arbitrary-precision *number*
   (like a numpy dtype); a **CapWords** name in ``bertini.symbolics`` is a *symbol* you build
   expressions from.  So ``bertini.complex_mp('0.1')`` is a value, while ``bertini.symbolics.Complex``
   is a coefficient node.


Building a system
=================

Start from variables, combine them with arithmetic and the operators below, and collect functions
into a :class:`System`.

``Variable('x')``
    A single symbolic variable.
``variables('x', 5)``
    A list of indexed variables ``x0..x4`` (pass a range for other index sets).
``VariableGroup([x, y])`` / ``VariableGroup('x', 5)``
    An (affine) group of variables -- pass a list, or a name and a count.
``System()``
    The polynomial system.  Add to it with ``sys.add_function(f)``, ``sys.add(grp, f, g)``, and the
    block builders ``sys.add_functions(...)``, ``sys.add_linear(...)``,
    ``sys.add_products_of_linears(...)``, ``sys.randomize(...)``.
``to_symbolic(v)``
    The exact node for a number (an int, a ``fractions.Fraction``, an exact string such as
    ``'0.1'`` or ``'1/3'``, a multiprecision number), or an object array of nodes for a matrix of
    them.  Every float is refused, with a message that names an exact spelling.
``jacobian([f, g], [x, y])``
    The symbolic Jacobian, as a numpy object array of expressions.

See the tutorials :doc:`/tutorials/formulating_and_solving/zerodim_solver/index` and
:doc:`/tutorials/formulating_and_solving/user_product_of_linears/index`.


Symbols, constants, and operators
==================================

The math vocabulary for *building* expressions on variables.  These are at the top level; the
:mod:`bertini.operators` module re-exports just this vocabulary so you can
``from bertini.operators import *`` without pulling in the rest of the package.

``E``, ``Pi``, ``I``
    The symbolic constants (``I`` is the imaginary unit).
``sin cos tan asin acos atan exp log sqrt``
    Elementary functions that always build expression nodes, e.g. ``sin(x) + Pi*y``.  An exact
    number becomes its node first, so ``sqrt(2)/2`` is exact; a float is refused.  To evaluate one
    at a number, use numpy, which keeps every digit of a multiprecision number:
    ``np.sin(real_mp('0.5'))``.
``bertini.symbolics``
    The full, flat symbolic namespace -- ``symbolics.Variable``, ``symbolics.Complex``,
    ``symbolics.NamedExpression``, the operator node types (``symbolics.Sum``, ``symbolics.Power``,
    ...), and ``symbolics.AbstractNode`` for isinstance-based tree walking.  You rarely construct
    these by hand -- literals auto-convert -- but reach here when you want to *know* you are holding
    a symbol.
``Named(expr, 'a')``
    Give a subexpression a name (a ``NamedExpression``).


Numbers and precision
=====================

Arbitrary-precision numbers, usable directly and as numpy dtypes, so numpy's own functions
compute with them (``np.sin``, ``np.exp``, ...).  Also in :mod:`bertini.multiprec`.

``complex_mp`` / ``real_mp`` / ``int_mp`` / ``rational_mp``
    Arbitrary-precision complex / real / integer / rational number types.
``default_precision(n)``
    Get or set the global working precision (decimal digits).  **Global mutable state** -- set it
    before building the values whose precision you care about.
``DOUBLE_PRECISION_DIGITS``
    The precision of a double, 16 digits: what a result reached in double precision reports, such
    as a certificate's ``precision``.  A constant; nothing switches to double precision by reading it.

See :doc:`/tutorials/settings_and_precision/precision_matters/index` and :doc:`/tutorials/settings_and_precision/precision_models/index`.


Solving
=======

The zero-dimensional solve and the homotopy building blocks.

``ZeroDimSolver(sys, ...)``
    Solve a square system for its isolated solutions; ``.solve()`` returns a ``ZeroDimResult``, whose
    ``.solutions`` are the distinct finite solutions and whose ``.paths`` are every path.  The big
    everyday entry point.
``HomotopySolver(homotopy, target=...)``
    A solver for one homotopy, made once; each ``solver.solve(start_points)`` tracks a path from every
    start point.  A family's ``parameter_homotopy`` takes the values at each solve's target.
``solver.observe_paths(ObserverType, name='steps')`` / ``result.paths[i]``
    Ask for an observer on each path, and read it afterwards at ``result.paths[i].observers.steps``,
    beside the path's ``.solution`` and ``.metadata``.  The same in a serial, a threaded and an MPI
    solve.  ``solver.observer_types`` and ``solver.event_types`` hold the observer and event classes
    that go with the solver.  See :doc:`/tutorials/observing_metadata_more/observers_and_path_data/index`.
``Slice`` / ``Slice.from_coefficients(coeffs, vars)``
    A linear slice (the linear part of a witness set); build one from an exact coefficient matrix.
``StartSystemType``
    Which start system to use (e.g. total degree).  The homotopy helper
    ``straight_line_homotopy`` is in :mod:`bertini.nag_algorithm`.

See :doc:`/tutorials/formulating_and_solving/zerodim_solver/index`, :doc:`/tutorials/formulating_and_solving/all_solutions/index`, and
:doc:`/tutorials/formulating_and_solving/parameter_homotopy/index`.


Certifying solutions
====================

Turning a numerical solution into a proof.

``certify(sys, point)`` / ``sys.certify(point)``
    Prove that there is exactly one root of ``sys`` next to ``point``.  Returns a certificate:
    ``.is_certified``, ``.is_certified_real``, ``.is_certified_not_real``, the ``.box`` the proof is about and the
    much smaller ``.enclosure`` of the root.  Give it a result's ``solutions`` to get one
    certificate per solution.
``certify_same_root(sys, a, b)``
    Prove that two points lead to the same root, or to two different roots: ``.is_certified_same``,
    ``.is_certified_distinct``, ``.is_undecided``.
``distinct_certified_roots(certificates)``
    One certificate per root proved different from the others: a proved lower bound on the number
    of roots.
``interval.krawczyk(sys, box)``
    The test underneath, for a box of your own choosing.

See :doc:`/tutorials/doing_things_manually/certifying_a_root/index`.


Tracking and endgames
======================

Lower-level path tracking, when you want to drive it yourself.

``AMPTracker`` / ``DoublePrecisionTracker`` / ``MultiplePrecisionTracker``
    The path trackers.  ``AMPTracker`` (adaptive multiple precision) is the usual choice.
``Predictor``
    Predictor method enum (``Euler``, ``HeunEuler``, ``RK4``, ...).
``SuccessCode``
    The result enum every track / solve step returns (``Success``, ...).
``bertini.endgame``
    The endgames for singular endpoints: ``AMPCauchyEndgame``, ``AMPPowerSeriesEndgame``, and the
    fixed-precision variants (``FixedDouble...``, ``FixedMultiple...``).

See :doc:`/tutorials/doing_things_manually/tracking_nonsingular/index` and :doc:`/tutorials/doing_things_manually/manual_endgame_usage/index`.


Settings
========

Every tracker/solver owns its configuration structs (in :mod:`bertini.tracking`,
:mod:`bertini.endgame`, :mod:`bertini.nag_algorithm`).  Set individual fields by name in one call:

``owner.set(**fields)`` / ``owner.update(**fields)``
    Route each named setting to whichever config owns it, e.g.
    ``solver.set(final_tolerance='1e-11')`` or
    ``tracker.get_stepping().set(max_step_size='0.05')``.  ``set`` and ``update`` are the same.

For **every setting there is, with its default**, see :doc:`/detailed/configuration` -- the tables
there are read out of the library at build time.  For carrying a tuned set of settings from one
solve to the next, see :doc:`/tutorials/settings_and_precision/carrying_settings/index`.


Other namespaces
================

``bertini.parse``
    Read classic Bertini-1 input files / strings into a :class:`System`.
``bertini.parallel``
    MPI helpers for distributed solves.
``bertini.random``
    Everything that draws at random: seeds and state (``seed``, ``get_state``), real and complex
    numbers, vectors and arrays (``real_bounded_modulus``, ``complex_unit``, ...), exact rationals,
    and orthonormal matrices (``real_orthonormal``, ``complex_orthonormal``).
``bertini.logging``
    Logging configuration.

Enums live at the root for convenience: ``SuccessCode``, ``Predictor``, ``MonomialOrder``,
``StartSystemType`` (they also remain in their submodules).
