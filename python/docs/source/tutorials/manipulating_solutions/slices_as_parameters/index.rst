🧭 A slice is a parameter of its system
****************************************

.. testsetup:: *

   import bertini

Many computations of numerical algebraic geometry move a witness set from one slice to another:
sampling a component, a monodromy loop, the trace test, each level of a regeneration.  Each time
the equations stay as they are and only the slice changes.  In Bertini 2 a slice added to a system
is a parameter of it.  So a system with a slice is a family, and the family's parameter homotopy
moves the slice to any other slice you give it.

This page uses the slices of :doc:`../intro_to_slices/index` and the families of
:doc:`../../formulating_and_solving/parameter_homotopy/index`.


A slice added to a system
=========================

The unit sphere in :math:`x, y, z` is a surface, and a slice of two linear forms cuts it to two
points.

.. testcode::

    from fractions import Fraction
    import numpy as np
    import bertini
    from bertini import Slice

    bertini.random.set_random_seed(11)      # the same seed repeats every solve below

    x, y, z = bertini.variables(['x', 'y', 'z'])
    sphere = bertini.System().add_variable_group([x, y, z]).add_function(x**2 + y**2 + z**2 - 1)

    witness_slice = Slice.random_complex(bertini.VariableGroup([x, y, z]), 2)
    sliced = sphere.clone().add(witness_slice, name='L')
    L = sliced.slices.L
    print(L)
    print(L.value.dimension())

.. testoutput::

    <slice-valued parameter L: 2 linear forms in x, y, z>
    2

``sliced.slices`` holds the system's slices.  ``L`` is a :class:`~bertini.SliceValuedParameter`:
it stands for the place in the system where a slice goes, and has no coefficients in it.
``L.value`` is the :class:`~bertini.Slice` the system holds there now, here ``witness_slice``.

A name is optional.  A slice with a name is that name in every system made from the family.  A
slice added without one is reached by its place among the system's slices:

.. testcode::

    print(sphere.clone().add(witness_slice).slices[0])

.. testoutput::

    <slice-valued parameter: 2 linear forms in x, y, z>

Linear rows added with ``add_linear`` are equations of the problem, with coefficients that stay,
and are not slices.


The members of a sliced family
==============================

A system with a slice is a family whose parameter is the slice, and the family at one slice is a
member.  ``specialize`` gives the member with another slice.  Here it is the slice
:math:`z = 0,\; y = x`, put together from two slices of one form with ``&``:

.. testcode::

    z_is_zero = Slice.from_coefficients([[0, 0, 1, 0]], [x, y, z])
    y_is_x = Slice.from_coefficients([[-1, 1, 0, 0]], [x, y, z])
    diagonal = z_is_zero & y_is_x

    member = sliced.specialize({L: diagonal})
    for row in member.slices.L.value.coefficients():
        print([int(complex(c).real) for c in row])

.. testoutput::

    [0, 0, 1, 0]
    [-1, 1, 0, 0]

The member shares the family's compiled program and has its own slice, and ``sliced`` still holds
``witness_slice``.  A value of ``L`` is a ``Slice`` of the same variables with the same number of
linear forms.  A matrix of coefficients, or a slice of another shape, is refused.
``sliced.specialize(L=diagonal)`` is the same member, with the slice given by its name.


A slice with no value yet
=========================

When the slices are computed later, as in a regeneration, the system can be made first, with a
place for a slice and no value in it:

.. testcode::

    unset = sphere.clone().add_slice(dimension=2, name='L')
    print(unset.has_every_parameter_value())
    try:
        unset.eval(np.array([0.5 + 0.1j, 0.3 - 0.2j, 0.7 + 0.4j]))
    except bertini.InvalidOperation:
        print('refused: the slice L has no value')

    given = unset.specialize({unset.slices.L: witness_slice})
    print(given.has_every_parameter_value(), unset.is_same_family(sliced))

.. testoutput::

    False
    refused: the slice L has no value
    True True

Until the slice is given a value the system refuses to be evaluated, as a system does with a
parameter symbol that has no value.  ``unset`` is the same family as ``sliced``: the two differ
only in the value of the slice.


The family's parameter homotopy moves the slice
===============================================

Solve the member at ``witness_slice`` from scratch.  Its two solutions are the start points from
which every other member is reached.

.. testcode::

    result_first = bertini.solve(sliced)
    print(result_first.num_paths, len(result_first.solutions))

.. testoutput::

    2 2

The family's parameter homotopy is built once, and the solver compiles it once.  Each solve gives
the target values; the start values are the first member's, which ``result_first`` knows.

.. testcode::

    def rounded(points):
        """The points' real parts, rounded to six places, in order; + 0.0 writes -0.0 as 0.0."""
        return sorted(tuple(round(complex(c).real, 6) + 0.0 for c in point) for point in points)

    solver = bertini.HomotopySolver(bertini.parameter_homotopy(sliced, gamma='none'))
    result_moved = solver.solve(result_first, target_parameters={L: diagonal})
    print(result_moved.moved_parameters)
    print(rounded(result_moved.solutions))

.. testoutput::

    moving: rows 0, 1 of the slice 'L'
    [(-0.707107, -0.707107, 0.0), (0.707107, 0.707107, 0.0)]

The plane :math:`z = 0` meets the sphere in the unit circle, and the line :math:`y = x` crosses it
at :math:`\pm(1/\sqrt{2}, 1/\sqrt{2}, 0)`.

``gamma='none'`` moves each linear form of the slice along the straight segment from its start
value to its target value.  That is right when the start values are generic, as a random complex
slice is: the segment then meets a member where two solutions come together with probability
zero.  Between two special members, such as two real slices, ask for ``gamma='random'``.


Moving some of a slice's linear forms
=====================================

A target may name some of the slice's linear forms and leave the others.  Indexing ``L`` gives a
handle to some of its forms: ``L[-1]`` is the last, ``L[1:]`` the forms from the second on, and
``L[[0, 2]]`` the first and third of a slice of three.  A form the target does not name is held at
its start value, and is the same at every point of the path.

.. testcode::

    result_moved = solver.solve(result_first, target_parameters={L[-1]: y_is_x})
    print(result_moved.moved_parameters)

    held = witness_slice[0]
    for solution in result_moved.solutions:
        point = np.array([complex(c) for c in solution])
        print(abs(point[1] - point[0]) < 1e-10, abs(complex(held.eval(point)[0])) < 1e-10)

.. testoutput::

    moving: row 1 of the slice 'L'
    True True
    True True

The first form of ``witness_slice`` is held and the second moves to :math:`y = x`, and both
solutions of the target lie on the two.


Parallel slices
===============

``Slice.translated(v)`` is the slice with the same directions, moved by the vector ``v``.  Slices
moved by multiples of one vector are parallel, as the trace test uses.  One solver serves them
all:

.. testcode::

    for height in (Fraction(0), Fraction(1, 2), Fraction(3, 5)):
        result = solver.solve(result_first, target_parameters={L: diagonal.translated([0, 0, height])})
        print(height, rounded(result.solutions))

.. testoutput::

    0 [(-0.707107, -0.707107, 0.0), (0.707107, 0.707107, 0.0)]
    1/2 [(-0.612372, -0.612372, 0.5), (0.612372, 0.612372, 0.5)]
    3/5 [(-0.565685, -0.565685, 0.6), (0.565685, 0.565685, 0.6)]

The slice moved up by :math:`h` is :math:`z = h,\; y = x`, which crosses the sphere where
:math:`2x^2 = 1 - h^2`.  A list of target values, one for each start point, gives each path its
own slice in one solve, as :doc:`../../formulating_and_solving/sweeping_a_family/index` does for
parameter symbols.


Beside moving a slice with a straight-line homotopy
===================================================

:doc:`../moving_slice/index` builds one homotopy between two given slices with
``straight_line_homotopy(fixed=...)``, and a new homotopy, compiled again, for each other pair.
The family's parameter homotopy is built and compiled once, and each solve gives it its target
values, so one solver serves as many slices as you have.


Complete example
================

.. literalinclude:: slices_as_parameters.py
   :language: python
   :caption: slices_as_parameters.py
