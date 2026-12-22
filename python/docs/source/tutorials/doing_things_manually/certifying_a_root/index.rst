🔏 Certifying a root: the Krawczyk test
*******************************************************

A numerical solution is a point where the system is nearly zero.  That is evidence of a root nearby, and it is not a proof: it does not say how near, or whether there is one root there or two.

The Krawczyk test turns a box around the point into a proof.  It evaluates the system once at a point and its Jacobian once over the whole box, in interval arithmetic (:doc:`the previous page <../evaluation_intervals/index>`), and answers with one of three verdicts:

* **unique root**: the box holds exactly one root of the system, and that root is a regular one;
* **no root**: the box holds no root;
* **undecided**: nothing is proved.

The first two are theorems about the box, with every rounding error accounted for.  The reference for this page is P. Breiding, K. Rose and S. Timme, *Certifying zeros of polynomial systems using interval arithmetic*, `arXiv:2011.05000 <https://arxiv.org/abs/2011.05000>`_.

A first certificate
=====================

The system :math:`x^2 - 3` has the roots :math:`\pm\sqrt3`.  Put a box of radius one hundredth around 1.732 and test it.

.. testcode::

    import numpy as np
    import bertini
    from bertini import interval
    from bertini.interval import box, krawczyk

    x = bertini.Variable('x')
    system = bertini.System()
    system.add_variable_group(bertini.VariableGroup([x]))
    system.add_function(x**2 - 3)

    around_plus = box([bertini.complex_mp("1.732", "0")], "1e-2")
    result = krawczyk(system, around_plus)
    print(result.verdict)
    print(result.unique_root)

.. testoutput::

    UniqueRoot
    True

The box is an array with one interval per variable, which is why the point went to :func:`~bertini.interval.box` inside a list.

That is now a proven statement: the square of side 0.02 centered at 1.732 in the complex plane contains exactly one root of :math:`x^2 - 3`.

The same test of a box around :math:`-1.732` certifies the other root.  The two boxes share no point, so the two roots are different:

.. testcode::

    around_minus = box([bertini.complex_mp("-1.732", "0")], "1e-2")
    print(krawczyk(system, around_minus).unique_root)
    print(interval.overlaps(around_plus, around_minus).all())

.. testoutput::

    True
    False

Two certified boxes that share no point prove there are at least two roots.  A count of certified, pairwise disjoint boxes is a rigorous lower bound on the number of roots; with an upper bound from theory (here, a polynomial of degree two has at most two) it is a proof of the exact number.

The other two verdicts
========================

A box far from every root:

.. testcode::

    print(krawczyk(system, box([bertini.complex_mp("10", "0")], "0.5")).verdict)

.. testoutput::

    NoRoot

That too is a proof: no complex number within 0.5 of 10, in each of its real and imaginary parts, is a root.

A box holding both roots cannot be certified to hold one, and it is not empty.  The test proves nothing and says so:

.. testcode::

    both = [interval.complex_iv_mp(interval.real_iv_mp(bertini.real_mp("-2"), bertini.real_mp("2.5")),
                                   interval.real_iv_mp(bertini.real_mp("-0.5"), bertini.real_mp("0.75")))]
    print(krawczyk(system, both).verdict)

.. testoutput::

    Undecided

``Undecided`` is never a statement about the roots.  It is also what a box around a single regular root gets when the box is too large for the test, as below.

What the test computes
========================

For a box :math:`X`, a point :math:`c` in it and a matrix :math:`Y`, the Krawczyk operator returns another box, the *image*

.. math::

    K = c - Y\,F(c) + \bigl(1 - Y\,JF(X)\bigr)(X - c),

where :math:`F(c)` is evaluated over the box that is the single point :math:`c`, :math:`JF(X)` is the Jacobian over all of :math:`X`, and every operation is an interval operation.  It is one step of Newton's method, :math:`x \mapsto x - Y F(x)`, carried out for the whole box at once.

* Every root of the system in :math:`X` is in :math:`K`.  So if :math:`K` and :math:`X` share no point, :math:`X` has no root.
* If :math:`K` lies in :math:`X` and :math:`\sqrt2\,\lVert 1 - Y\,JF(X)\rVert_\infty < 1`, then :math:`X` has exactly one root (Theorem 3.6 of the reference).

The result carries both ingredients:

.. testcode::

    print(interval.contains(around_plus, result.image).all())
    print(result.contraction_bound < 1)
    print(result.image[0].real.rad < bertini.real_mp("1e-3"))

.. testoutput::

    True
    True
    True

The image is much smaller than the box it came from, and the root is in it.  ``contraction_bound`` is an upper bound for :math:`\sqrt2\,\lVert 1 - Y\,JF(X)\rVert_\infty`.

By default :math:`c` is the midpoint of the box and :math:`Y` is the inverse of the Jacobian there, computed in ordinary arithmetic.  They steer the test and do not have to be exact.  Any point of the box and any matrix give a rigorous verdict; poor ones give ``Undecided``.  You can supply your own:

.. testcode::

    mine = krawczyk(system, around_plus, center=[1.73], Y=[[0.29]])
    print(mine.unique_root)
    useless = krawczyk(system, around_plus, center=[1.73], Y=[[0]])
    print(useless.verdict)

.. testoutput::

    True
    Undecided

Choosing the box
==================

The test does not look for a box.  You choose one, and its size matters in both directions.

.. testcode::

    center = [bertini.complex_mp("1.732", "0")]      # off the root by about 5e-5
    for radius in ["1", "1e-1", "1e-2", "1e-3", "1e-4", "1e-5", "1e-6"]:
        print(radius, krawczyk(system, box(center, radius)).verdict)

.. testoutput::

    1 Undecided
    1e-1 UniqueRoot
    1e-2 UniqueRoot
    1e-3 UniqueRoot
    1e-4 UniqueRoot
    1e-5 NoRoot
    1e-6 NoRoot

Too large, and the Jacobian varies too much across the box for the test to succeed.  Too small, and the box does not reach the root: 1.732 is about :math:`5\times10^{-5}` away from :math:`\sqrt3`, and the test proves that the smallest boxes are empty.

So refine the point first, then choose a radius comfortably larger than the accuracy of the point.  :func:`bertini.newton_refine` does the refining.

The test runs at the precision of the box (or of the center you supply, if that is higher), and a box cannot usefully be tighter than its precision resolves.  These pages run at 20 digits.  For a box of radius :math:`10^{-30}`, work at 50:

.. testcode::

    bertini.default_precision(50)
    start = [bertini.complex_mp("1.732", "0")]
    refined, code, achieved, iterations = bertini.newton_refine(system, start, tolerance=1e-40)
    tight = krawczyk(system, box(refined, "1e-30"))
    print(tight.unique_root)
    print(tight.image[0].real.rad < bertini.real_mp("1e-40"))
    bertini.default_precision(20)

.. testoutput::

    True
    True

The root is now known to forty digits, with proof.

Same root, or different roots?
================================

Because every root of a box is in its image, two certified boxes :math:`A` and :math:`B` can be compared:

* if they share no point, their roots are different;
* if the image of :math:`A` lies in :math:`B`, they hold the same root: the root of :math:`A` is in :math:`B`, and :math:`B` has only one;
* if the image of :math:`A` and :math:`B` share no point, their roots are different, even if :math:`A` and :math:`B` overlap.

That two boxes overlap is not enough to conclude either way.

.. testcode::

    A = box([bertini.complex_mp("1.7325", "0.0005")], "2e-3")
    B = box([bertini.complex_mp("1.7310", "-0.0010")], "3e-3")
    at_A, at_B = krawczyk(system, A), krawczyk(system, B)
    print(at_A.unique_root, at_B.unique_root)
    print(interval.contains(B, at_A.image).all())

.. testoutput::

    True True
    True

A real root
=============

A box of real intervals is a segment of the real line.  The system here has real coefficients, so the image of a real box is real, and a certificate for it certifies a root on the real line:

.. testcode::

    segment = [interval.real_iv_mp(bertini.real_mp("1.7"), bertini.real_mp("1.8"))]
    on_the_line = krawczyk(system, segment)
    print(on_the_line.unique_root)
    print(on_the_line.image[0].imag == 0)

.. testoutput::

    True
    True

Certifying every solution of a system
=======================================

Solve, refine each solution, and test a small box around each.  The circle :math:`x^2 + y^2 = 5` and the hyperbola :math:`xy = 2` meet in four points.

.. testcode::

    xv, yv = bertini.Variable('x'), bertini.Variable('y')
    curves = bertini.System()
    curves.add_variable_group(bertini.VariableGroup([xv, yv]))
    curves.add_functions([xv**2 + yv**2 - 5, xv*yv - 2])

    bertini.random.set_random_seed(1)
    solver = bertini.ZeroDimSolver(curves)
    solver.solve()

    boxes = []
    for solution in solver.all_solutions():
        refined, code, achieved, iterations = bertini.newton_refine(curves, solution, tolerance=1e-18)
        candidate = box(refined, "1e-15")
        if krawczyk(curves, candidate).unique_root:
            boxes.append(candidate)

    distinct = all(not interval.overlaps(boxes[a], boxes[b]).all()
                   for a in range(len(boxes)) for b in range(a + 1, len(boxes)))
    print(len(boxes), distinct)

.. testoutput::

    4 True

Four certified boxes, no two sharing a point: the system has at least four roots.  Bézout's theorem says at most four.  It has exactly four, and each is known to within :math:`10^{-15}`, with proof.

Singular roots
================

A root where the Jacobian is singular can never be certified: the theorem's conclusion includes that the root is regular.  The test of a box around a double root is always undecided.

.. testcode::

    double_root = bertini.System()
    double_root.add_variable_group(bertini.VariableGroup([x]))
    double_root.add_function(x**2)
    print(krawczyk(double_root, box([bertini.complex_mp("1e-3", "1e-3")], "1e-2")).verdict)

.. testoutput::

    Undecided

The way to certify a singular root is to certify it as a regular root of a *deflated* system, one with equations added that the singular root also satisfies.  A deflated system has more equations than unknowns, and the test needs a square one, so it is squared up with :func:`bertini.randomize` first.  Be clear about what is then proved: the certificate is about the randomized system, and a root of the randomized system is not necessarily a root of the original.

What the test refuses
=======================

The test is for a square system in its variables alone.  A system with more or fewer functions than variables, one with a path variable, and one that does not evaluate over intervals (a patched system, for now) are refused with an error that says which:

.. testcode::

    tall = bertini.System()
    tall.add_variable_group(bertini.VariableGroup([x]))
    tall.add_functions([x**2 - 3, x**3 - 3*x])
    try:
        krawczyk(tall, around_plus)
    except RuntimeError as error:
        print(str(error).split(".")[0])

.. testoutput::

    Krawczyk requires a SQUARE system, but this one has 2 total functions (user functions plus patches) over 1 variables

A center outside the box is refused too, because the statements above hold only for a center in the box.

Functions with branch cuts
----------------------------

The theorem needs a system that is analytic on the whole box.  A polynomial is, everywhere.  A quotient, ``exp``, ``sin``, ``cos`` and ``tan`` are wherever they are finite, and over a box that holds a pole the test answers ``Undecided``.

``log``, ``sqrt``, the inverse trigonometric functions, and a power whose exponent is not written as an integer (``x**Rational('1/2')``, ``x**y``, ``2**x``) are different.  Each has a branch cut, a curve it jumps across, and nothing in the enclosures reports the jump.  Over a box that crosses the cut, the enclosure of the function is a finite box holding both sides, and the enclosure of its derivative is that of the function continued smoothly across (for ``log`` the derivative is ``1/x``, which has no cut at all).  The test would then reason about the continued function, and could certify a root that the function as defined does not have: :math:`\log x = i(\pi + 0.001)` has no solution, and a box around :math:`-1` would be certified.  So a system that applies one of these to its variables is refused:

.. testcode::

    with_log = bertini.System()
    with_log.add_variable_group(bertini.VariableGroup([x]))
    with_log.add_function(bertini.symbolics.log(x) - 1)
    try:
        krawczyk(with_log, box([bertini.complex_mp("2.718", "0")], "1e-2"))
    except RuntimeError as error:
        print("refused" if "branch cut" in str(error) else error)

.. testoutput::

    refused

Applied to a constant they are fine: ``sqrt(2) * x**2 - 3`` is a polynomial in ``x``.
