🔁 Parameter homotopy
**********************************************************


.. testsetup:: *

   import bertini
   _docs_ambient = bertini.records_dir()   # restored in testcleanup

.. testcleanup:: *

   import shutil
   shutil.rmtree("circle_sweep_records", ignore_errors=True)
   bertini.records_dir(_docs_ambient)

Many problems are a **family** of systems: the same equations, with coefficients that depend on
parameters.  The intersections of a fixed curve with a moving one, the eigenvalues of
:math:`A(s)` as :math:`s` varies, a design swept across a range of settings.

The first solve of a family is the expensive one, because it has to find every solution from
scratch.  Solve one member once, at generic complex values of the parameters.  Every other member
is then reached by a *parameter homotopy*, which moves the parameters from the generic values to
the ones you want and tracks only the solutions the generic member has.

The tools are a system with parameters, :func:`bertini.parameter_homotopy`, which builds the
homotopy of a family once, and :class:`bertini.HomotopySolver`, which compiles it once and then
solves as many members as you give it.


A family of systems
===================

Two unit circles, one fixed at the origin and one centred at :math:`(a, 0)`.  The centre
:math:`a` is a parameter: a variable with the role of a parameter in the system, which takes a
value and is not solved for.

.. testcode::

    from fractions import Fraction
    import bertini

    bertini.records_dir("circle_sweep_records")   # record everything below
    bertini.random.seed(42)            # the same seed repeats every solve below

    x, y, a = bertini.variables(['x', 'y', 'a'])
    family = (bertini.System().add_variable_group([x, y]).add_parameter(a)
              .add_function(x**2 + y**2 - 1)
              .add_function((x - a)**2 + y**2 - 1))

A member of the family is the system with a value for :math:`a`:
``family.specialize({a: 1})`` is the circle centred at :math:`(1, 0)` with the fixed one.


The generic member
==================

Solve one member, at a generic complex centre, from scratch:

.. testcode::

    generic = bertini.solve(family.specialize({a: bertini.random.complex_bounded_modulus()}))
    print(generic.num_paths, len(generic.solutions))

.. testoutput::

    4 2

The total-degree start system has four paths, and two of them end at solutions: two circles meet
in two points, and the other two paths go to infinity.  Every other member starts from these two
solutions, so each tracks two paths, not four.


One solver for the family
=========================

.. testcode::

    solver = bertini.HomotopySolver(bertini.parameter_homotopy(family, gamma='none'))

The homotopy moves :math:`a` from the generic centre to the one asked for.  ``gamma='none'`` is
the straight segment between them, which is the usual choice from a generic complex member: the
segment meets the members where two solutions coincide with probability zero.  The solver compiles
the homotopy here, once.

A solve gives the values at the target.  The start values are the generic member's, which its
result knows:

.. testcode::

    here = solver.solve(generic, target_parameters={a: 1})
    print(here.num_paths, here.parameters[a], here.moved_parameters, here.gamma)
    print(sorted((round(complex(p[0]).real, 6), round(complex(p[1]).real, 6)) for p in here.solutions))

.. testoutput::

    2 1 moving: a none
    [(0.5, -0.866025), (0.5, 0.866025)]

The circles centred at :math:`0` and :math:`1` meet at :math:`(1/2, \pm\sqrt{3}/2)`.

Each path of the result knows where it started: ``here.paths[k].start`` names a solution of
``generic``, and ``generic.solutions[here.paths[k].start]`` is that solution.

.. testcode::

    start = here.paths[0].start
    print(start.index, generic.solutions[start].index)

.. testoutput::

    0 0


A sweep
=======

One solver serves every member.  Move the centre from :math:`-9/5` to :math:`9/5`, each member
from the generic solutions:

.. testcode::

    points = []
    for centre in [Fraction(k, 5) for k in range(-9, 10)]:
        here = solver.solve(generic, target_parameters={a: centre})
        for solution in here.solutions.real:
            px, py = complex(solution[0]).real, complex(solution[1]).real
            assert abs(px**2 + py**2 - 1) < 1e-8                      # on the fixed circle
            assert abs((px - float(centre))**2 + py**2 - 1) < 1e-8    # on the moved one
            points.append((px, py))
    print(len(points))

.. testoutput::

    38

Each of the 19 members tracks two paths, and both of its solutions are real, since the circles
meet in real points whenever the centres are less than 2 apart.

A parameter's value is an exact number: an integer, a ``Fraction``, a decimal written as a string
(``'0.37'``), or a multiprecision number.  A Python float is refused, because the value defines
the system that is solved.


A target for each path
======================

The sweep above is 19 solves, and each tracks both solutions.  To follow one solution across the
sweep, give each path its own target: a list of targets has one entry for each start point.

.. testcode::

    centres = [Fraction(k, 5) for k in range(-9, 10)]
    along = solver.solve([generic.solutions[0]] * len(centres),
                         target_parameters=[{a: centre} for centre in centres])
    for path, centre in zip(along.paths, centres):
        px, py = complex(path.endpoint[0]).real, complex(path.endpoint[1]).real
        assert abs((px - float(centre))**2 + py**2 - 1) < 1e-8    # on its own moved circle
    print(along.num_paths, len(along.solutions), along.has_one_target)
    print(along.paths[14].parameters[a], along.solutions[14].parameters[a])

.. testoutput::

    19 19 False
    1 1

This is one solve of 19 paths, each from the same solution of ``generic`` to its own member.  A
path says the values it ended at, ``path.parameters``, and the values it started from,
``path.start_parameters``.  A solution is a solution of one member, which ``solution.parameters``
gives.  The result has no one set of values here, so ``along.parameters`` raises and says to ask a
path or a solution.

Paths with the same target end on the same member, and their endpoints are grouped into that
member's solutions as in any solve.  Two targets are never mixed: endpoints of paths with different
targets are different solutions, however close the points are.  Two targets are the same when their
values are equal as given, exactly.

The start values may be a list as well, ``start_parameters=[...]``, when each start point solves
its own member.  A dict, or a result that knows its values, is the same for every path.

Such a solve runs on threads, and not on a group of processes.  It is recorded and recalled as any
solve is: its record says each distinct set of values once, and which start and target each path
has, so asked again it recalls every path and ``bertini.records.retrack`` tracks any of them again.


Without an endgame
==================

An endgame is for paths that end at singular solutions.  ``endgame='none'`` turns it off: each
path is tracked to :math:`t = 0`, and its point there is sharpened with Newton's method until a
step is smaller than the final tolerance.

**Turn the endgame off only when you know that every endpoint is nonsingular.**  That knowledge
is the only thing that justifies it, and it has to be yours: the solver does not check.  Here we
know it.  Every member of this sweep has two distinct solutions, because circles whose centres are
less than 2 apart cross in two points and never touch.

.. testcode::

    quick = bertini.HomotopySolver(bertini.parameter_homotopy(family, gamma='none'), endgame='none')
    here = quick.solve(generic, target_parameters={a: 1})
    print(sorted((round(complex(p[0]).real, 6), round(complex(p[1]).real, 6)) for p in here.solutions))
    print([path.metadata.endgame.cycle_number for path in here.paths])

.. testoutput::

    [(0.5, -0.866025), (0.5, 0.866025)]
    [None, None]

Without an endgame there is no cycle number.  At a singular endpoint, such as the one two circles
share when their centres are 2 apart, nothing watches for it, and the path ends however the
tracker ends it; if you do not know that the endpoints are nonsingular, keep the endgame.  The
string is ``'none'``; Python's ``None`` raises a ``TypeError``, so that leaving a value out never
turns the endgame off.  The endgame can be turned off for one solve as well, with
``settings={'zero_dim': {'endgame': 'none'}}``.


A plot
======

The fixed circle in blue, each moved circle in pale blue, and the points where they meet.

.. figure:: parameter_homotopy_circle.svg
   :align: center
   :width: 80%


Records
=======

``bertini.records_dir("circle_sweep_records")`` at the top turns recording on for every solve in
the process, the solver's included.  Each solve writes what it computed, and consults the records
before computing.  Each solve of a :class:`~bertini.HomotopySolver` derives its seed from the
seed set at the top and from what it is asked (the homotopy, the values, the settings), and not
from its place in the sweep.  So a rerun of the script asks every solve again exactly, in any
order, and every solve already answered is recalled instead of tracked.  A sweep killed at its
seven hundredth member, and run again, recalls the first seven hundred and continues.


A family in Bertini 1's classic format
======================================

``family.to_classic_input()`` writes the family in Bertini 1's classic syntax.  Each parameter is
declared on a ``parameter`` line and has no defining line, which is how Bertini 1 writes the
parameters of a parameter homotopy.

.. testcode::

    print(family.to_classic_input(), end='')

.. testoutput::

    variable_group x, y;
    parameter a;
    function f0, f1;
    f0 = x^2+y^2-1;
    f1 = (x-a)^2+y^2-1;

Classic text with such a ``parameter`` line reads back as a family, whose parameters have no
values.  A member is refused, because classic text has no place for a parameter's value: write the
family, and give the values where the family is solved.

.. testcode::

    again = bertini.parse.system(family.to_classic_input())
    print([parameter.name for parameter in again.parameters], again.is_same_family(family))
    try:
        family.specialize({a: 1}).to_classic_input()
    except bertini.InvalidOperation:
        print('a member is refused')

.. testoutput::

    ['a'] True
    a member is refused


Complete example
================

.. literalinclude:: parameter_homotopy.py
   :language: python
   :caption: parameter_homotopy.py
