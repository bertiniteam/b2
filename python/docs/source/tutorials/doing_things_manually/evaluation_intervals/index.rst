📦 Evaluating a system over a box
*******************************************************

Evaluating a system at a point tells you about that point.  Evaluating it over a *box* tells you about every point of the box at once: the result is a set that is guaranteed to contain the system's value at each of them.  One evaluation, a statement about infinitely many points.

That is what interval arithmetic is for, and it is the ingredient of proving things about solutions: that a region holds no solution, or that it holds exactly one.  The second is :doc:`the next page <../certifying_a_root/index>`.

Intervals
==================

An interval stands for a number by being a set that contains it.  Bertini has two interval types: :class:`~bertini.interval.real_iv_mp`, a real interval, and :class:`~bertini.interval.complex_iv_mp`, a box in the complex plane.  Both work at any precision.

.. testcode::

    import numpy as np
    import bertini
    from bertini import interval
    from bertini.interval import real_iv_mp, complex_iv_mp

    tenth = real_iv_mp("0.1")
    print(tenth)

.. testoutput::
   :options: +ELLIPSIS

   [0.10000000000000000000 +/- ...]

No binary floating-point number is one tenth, so this cannot be a single point.  It is a midpoint and a radius, and one tenth is inside.

.. testcode::

    print(tenth.contains(bertini.rational_mp(1, 10)))
    print(tenth.is_exact())

.. testoutput::

    True
    False

Make an interval from a decimal string, as here, when you mean the decimal.  A Python ``float`` is held as the binary number it is, which is a different thing:

.. testcode::

    from_float = real_iv_mp(0.1)
    print(from_float.is_exact())
    print(from_float.contains(bertini.rational_mp(1, 10)))

.. testoutput::

    True
    False

Integers and multiprecision numbers are points, held exactly.  Rationals and decimal strings are enclosed.

Arithmetic encloses
---------------------

Every operation on intervals returns an interval that contains the exact result for every choice of points from its operands.  Rounding is always outward.

.. testcode::

    third = real_iv_mp(1) / real_iv_mp(3)
    print(third.contains(bertini.rational_mp(1, 3)))
    print((third * 3).contains(bertini.rational_mp(1)))

.. testoutput::

    True
    True

The price of the guarantee is width.  An interval does not know that two of its uses are the same number, so ``x - x`` is not zero:

.. testcode::

    x = real_iv_mp(bertini.real_mp("1"), bertini.real_mp("2"))     # the interval from 1 to 2
    difference = x - x
    print(difference.contains(bertini.rational_mp(0)))
    print(difference.rad)

.. testoutput::

    True
    1

The result contains every ``a - b`` with ``a`` and ``b`` between 1 and 2, which is the interval from -1 to 1.  True, and wider than you might have wished.  Enclosures of long computations over wide boxes grow for the same reason, so in practice boxes are small.

What an interval is not
-------------------------

An interval is a set, not a number.  It has no ordering, and it does not turn into a float:

.. testcode::

    for attempt in (lambda: tenth < third, lambda: float(tenth)):
        try:
            attempt()
        except TypeError:
            print("refused")

.. testoutput::

    refused
    refused

To get a number out, take the midpoint with ``mid``, knowing it is one point among many.  ``==`` asks whether two intervals are *certainly* equal, which is only so when both are the same single point; to ask whether they *could* be the same number, use ``overlaps``.  For the same reason an interval has no truth value (``if x:`` raises) and cannot be a dictionary key.

.. testcode::

    print(type(tenth.mid).__name__)
    print(x == x, x.overlaps(x))

.. testoutput::

    real_mp
    False True

A system, and a box around a solution
=======================================

Take a circle and a hyperbola.  They meet at :math:`(1, 2)`, among other places.

.. testcode::

    xv, yv = bertini.Variable("x"), bertini.Variable("y")
    sys = bertini.System()
    sys.add_variable_group(bertini.VariableGroup([xv, yv]))
    sys.add_functions([xv**2 + yv**2 - 5, xv*yv - 2])

Suppose a solver handed back this approximation of that solution.  :func:`~bertini.interval.box` puts a box of a chosen radius around each coordinate; the result is a numpy array of ``complex_iv_mp``.

.. testcode::

    approximation = np.array([1.0000003 + 2e-7j, 1.9999998 - 1e-7j])
    around = interval.box(approximation, "1e-6")
    print(around.dtype, around.shape)

.. testoutput::

    complex_iv_mp (2,)

Each entry is a square in the complex plane, :math:`2 \times 10^{-6}` across, and the true solution is inside:

.. testcode::

    solution = np.array([bertini.complex_mp(1), bertini.complex_mp(2)])
    print(interval.contains(around, solution))

.. testoutput::

    [ True  True]

Evaluate the system over the box.  ``eval`` takes an array of intervals exactly as it takes an array of numbers.

.. testcode::

    F = sys.eval(around)
    print(F.dtype, F.shape)
    print(interval.is_finite(F))

.. testoutput::

    complex_iv_mp (2,)
    [ True  True]

``F[0]`` contains :math:`x^2 + y^2 - 5` for every :math:`(x, y)` in the box, and ``F[1]`` contains :math:`xy - 2`.  The box holds a solution, where both functions vanish, so both enclosures must contain zero.

.. testcode::

    zero = bertini.complex_mp(0)
    print(interval.contains(F, zero))

.. testoutput::

    [ True  True]

Proving there is no solution
------------------------------

The useful direction is the other one.  If the enclosure of some function over a box does *not* contain zero, that function vanishes nowhere in the box, so the box holds no solution.  That is a proof, not a numerical observation.

.. testcode::

    elsewhere = interval.box(np.array([1.5 + 0j, 1.5 + 0j]), "1e-2")
    print(interval.contains(sys.eval(elsewhere), zero))

.. testoutput::

    [False False]

No solution of the system has both coordinates within :math:`10^{-2}` of :math:`1.5`.

An enclosure that contains zero proves nothing by itself: it says a solution is not ruled out.  Showing that a box holds a solution, and only one, takes the Jacobian as well.

The Jacobian over a box
==========================

``eval_jacobian`` over a box returns a matrix of intervals, each containing that partial derivative at every point of the box.

.. testcode::

    J = sys.eval_jacobian(around)
    print(J.dtype, J.shape)

.. testoutput::

    complex_iv_mp (2, 2)

At the solution :math:`(1, 2)` the Jacobian is :math:`\begin{pmatrix} 2x & 2y \\ y & x \end{pmatrix} = \begin{pmatrix} 2 & 4 \\ 2 & 1 \end{pmatrix}`, so those values are inside:

.. testcode::

    at_solution = np.array([[bertini.complex_mp(2), bertini.complex_mp(4)],
                            [bertini.complex_mp(2), bertini.complex_mp(1)]])
    print(interval.contains(J, at_solution))

.. testoutput::

    [[ True  True]
     [ True  True]]

How wide is the answer
========================

:func:`~bertini.interval.rad` gives the radius of each enclosure.  It shrinks with the box:

.. testcode::

    for radius in ("1e-2", "1e-4", "1e-6"):
        widths = interval.rad(sys.eval(interval.box(approximation, radius)))
        print(radius, all(w < 10 * bertini.real_mp(radius) for w in widths))

.. testoutput::

    1e-2 True
    1e-4 True
    1e-6 True

A box that is a single point gives an enclosure whose only width is rounding.  At :math:`(1, 2)`, where the arithmetic happens to be exact, there is none at all:

.. testcode::

    point_box = solution.astype(complex_iv_mp)
    print([value.is_exact() for value in sys.eval(point_box)])
    print(interval.contains(sys.eval(point_box), zero))

.. testoutput::

    [True, True]
    [ True  True]

Evaluation happens at the precision of the box, as it does for multiprecision points.  Raise the precision and the rounding shrinks with it:

.. testcode::

    bertini.default_precision(60)
    sharp = np.array([bertini.complex_mp("1.0000003", "0"), bertini.complex_mp("1.9999998", "0")])
    result = sys.eval(sharp.astype(complex_iv_mp))
    print(result[0].precision)
    print(all(w < bertini.real_mp("1e-55") for w in interval.rad(result)))
    bertini.default_precision(20)

.. testoutput::

    60
    True

When the answer is "I cannot say"
==================================

Some operations cannot be bounded: a quotient by an interval that contains zero, a logarithm across its branch cut.  The result is an interval that is not finite.  It contains everything, so it is not wrong, and it says nothing.  Check :func:`~bertini.interval.is_finite` before reading a result.

.. testcode::

    reciprocal = bertini.System()
    reciprocal.add_variable_group(bertini.VariableGroup([xv]))
    reciprocal.add_functions([1 / xv])
    print(interval.is_finite(reciprocal.eval(interval.box([0.25 + 0j], "0.5"))))

.. testoutput::

    [False]

Arrays of intervals
=====================

Both interval types are numpy dtypes, so a box is an ordinary array and the arithmetic you would write for numbers encloses too.

.. testcode::

    step = J @ F                 # a matrix of intervals times a vector of intervals
    print(step.dtype, step.shape)

    points = np.array([bertini.complex_mp("0.3", "0.4"), bertini.complex_mp("1.5", "-0.25")])
    as_boxes = points.astype(complex_iv_mp)      # points become boxes exactly
    print([b.is_exact() for b in as_boxes])

.. testoutput::

    complex_iv_mp (2,)
    [True, True]

Integers and multiprecision numbers convert to intervals without asking, because the conversion is exact.  A float never converts on its own, for the reason given at the top: ``0.1`` is not one tenth.  Pass it to the constructor, or to :func:`~bertini.interval.box`, where it is taken as the binary number it is.  Nothing converts an interval back to a number.

What evaluates over intervals
===============================

Every system evaluates over intervals: systems of functions you wrote, polynomial or not, homogenized or not; systems squared up by :func:`bertini.randomize`; systems with a patch; and the structured start systems and homotopies a solver builds.  Coefficients a system stores at high precision (a randomization matrix, a patch, the linear factors of a start system) are used exactly as stored, never rounded to the precision of the box.

.. testcode::

    patched = bertini.System()
    patched.add_variable_group(bertini.VariableGroup([xv, yv]))
    patched.add_functions([xv**2 + yv**2 - 5, xv*yv - 2])
    patched.homogenize()
    patched.auto_patch()

    values = patched.eval(interval.box(np.array([1 + 0j, 1 + 0j, 2 + 0j]), "1e-6"))
    print(len(values), bool(interval.is_finite(values).all()))

.. testoutput::

    3 True

The last of the three values is the patch equation.

The arithmetic underneath is `FLINT <https://flintlib.org>`_'s Arb.
