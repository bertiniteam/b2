🔏 Certifying a solution
*******************************************************

A numerical solution is a point where the system is nearly zero.  That is evidence of a root nearby, and it is not a proof: it does not say how near, or whether there is one root there or two.

A *certificate* is a proof.  It is a small box around the point together with a theorem: the box contains exactly one root of the system.  Every rounding error on the way to it is accounted for.

.. testcode::

    import numpy as np
    import bertini

    x = bertini.Variable('x')
    system = bertini.System()
    system.add_variable_group(bertini.VariableGroup([x]))
    system.add_function(x**2 - 3)

    certificate = bertini.certify(system, [1.7])
    print(certificate.is_certified)

.. testoutput::

    True

``1.7`` is a poor approximation of :math:`\sqrt3`, and that is all right.  :func:`bertini.certify` refines the point with Newton's method, puts a box around the refined point, and proves that the box holds exactly one root.  ``system.certify([1.7])`` is the same call.

The method is the Krawczyk test, in the form given by Breiding, Rose and Timme :cite:`breiding2020certifying`; the operator is Krawczyk's :cite:`krawczyk1969newton` and its use as a test for existence and uniqueness is Moore's :cite:`moore1977test`.  The second half of this page is about the test itself.

Reading a certificate
=======================

.. testcode::

    print(certificate)
    print(certificate.box[0].real.rad < bertini.real_mp("1e-10"))
    print(certificate.enclosure[0].real.rad < bertini.real_mp("1e-14"))

.. testoutput::

    Certificate(is_certified=True, is_certified_real=True, is_certified_not_real=False, precision=16)
    True
    True

* ``is_certified`` is the theorem: ``True`` means ``box`` contains exactly one root, and the root is a regular one.
* ``point`` is the refined point, the center of the box.
* ``box`` is the box the theorem is about: an array with one complex interval per variable.
* ``enclosure`` is a much smaller box that the test returns along the way.  The root is in it too, so it is the root to a proved accuracy: here, to better than fourteen digits.
* ``precision`` is the number of digits the proof was carried out at.  Here it is 16: the proof was carried out in double precision arithmetic, as it is for most roots of polynomial and rational systems (see `Precision takes care of itself`_).

Every yes-or-no answer starts with ``is_``.  An answer named ``is_certified_...`` means exactly that: ``True`` is a proof, and ``False`` is "not certified", never "certified false".

In the same way, ``is_certified == False`` means the proof did not succeed.  It is never a statement that there is no root.

Real, or not real
===================

Solvers work over the complex numbers, and whether a computed solution is real is usually decided by looking at how small its imaginary part is.  A certificate decides it by proof.

.. testcode::

    print(certificate.is_certified_real)

    circle = bertini.System()
    circle.add_variable_group(bertini.VariableGroup([x]))
    circle.add_function(x**2 + 1)
    print(bertini.certify(circle, [0.1 + 0.9j]).is_certified_not_real)

.. testoutput::

    True
    True

``is_certified_real`` is ``True`` when it is proved that every coordinate of the root has zero imaginary part.  ``is_certified_not_real`` is ``True`` when it is proved that some coordinate does not.  They are never both ``True``.  Both can be ``False``: that means neither was proved.

The ``is_real`` flag in a solve's metadata (:doc:`/tutorials/formulating_and_solving/real_points/index`) is the other kind of answer: a judgment that the imaginary parts fall under a tolerance.

The same point, or two different ones?
========================================

Two numerical solutions that agree to eight digits may be one root computed twice, or two roots that are close.  A tolerance cannot tell which.  Two certificates can.

.. testcode::

    print(bertini.certify_same_root(system, [1.7320508], [1.73205081]))
    print(bertini.certify_same_root(system, [1.7320508], [-1.7320508]))

.. testoutput::

    SameRootCertificate(is_certified_same=True, is_certified_distinct=False, is_undecided=False)
    SameRootCertificate(is_certified_same=False, is_certified_distinct=True, is_undecided=False)

Here is a system whose two roots are :math:`2\times10^{-15}` apart, closer than any tolerance one would dare use.  They are proved to be two roots, and two approximations of one of them are proved to be one:

.. testcode::

    close = bertini.System()
    close.add_variable_group(bertini.VariableGroup([x]))
    close.add_function(x**2 - 2*x + 1 - bertini.symbolics.Rational('1/1000000000000000000000000000000'))

    print(bertini.certify_same_root(close, [1 + 1.1e-15], [1 - 0.9e-15]).is_certified_distinct)
    print(bertini.certify_same_root(close, [1 + 1.1e-15], [1 + 0.9e-15]).is_certified_same)

.. testoutput::

    True
    True

If you already hold two certificates, ask them directly, and nothing is certified twice:

.. testcode::

    certificate_a = bertini.certify(system, [1.7320508])
    certificate_b = bertini.certify(system, [1.73205081])
    print(certificate_a.is_certified_same_root_as(certificate_b))
    print(certificate_a.is_certified_distinct_from(certificate_b))

.. testoutput::

    True
    False

Both are ``False`` when the question was not settled.  ``certify_same_root`` hands back the two certificates it made, as ``certificate_a`` and ``certificate_b``.

How it is decided: each certified box holds one root, and that root lies in the box's ``enclosure``.  If the enclosure of one certificate lies inside the box of the other, the two roots are the same root.  If the two share no point, they are different.  That two boxes merely overlap proves neither.

Both points must be approximate solutions of *one* system.

Certifying every solution of a system
=======================================

Hand :func:`bertini.certify` the solutions of a solve and it returns one certificate for each.  The circle :math:`x^2 + y^2 = 5` and the hyperbola :math:`xy = 2` meet in four points.

.. testcode::

    xv, yv = bertini.Variable('x'), bertini.Variable('y')
    curves = bertini.System()
    curves.add_variable_group(bertini.VariableGroup([xv, yv]))
    curves.add_functions([xv**2 + yv**2 - 5, xv*yv - 2])

    bertini.random.set_random_seed(1)
    solver = bertini.ZeroDimSolver(curves)
    solver.solve()

    certificates = bertini.certify(curves, solver.all_solutions())
    print([c.is_certified for c in certificates])
    print([c.is_certified_real for c in certificates])
    print(len(bertini.distinct_certified_roots(certificates)))

.. testoutput::

    [True, True, True, True]
    [True, True, True, True]
    4

:func:`bertini.distinct_certified_roots` keeps one certificate for each root that is proved different from the others.  Their number is a proved lower bound on the number of roots: this system has at least four.  Bézout's theorem says at most four.  So it has exactly four, all real, and that is now a theorem and not an observation.

When it does not certify
==========================

.. testcode::

    double_root = bertini.System()
    double_root.add_variable_group(bertini.VariableGroup([x]))
    double_root.add_function(x**2)

    not_certified = bertini.certify(double_root, [1e-3])
    print(not_certified.is_certified, not_certified.verdict, not_certified.precision)

.. testoutput::

    False Undecided 80

A root where the Jacobian is singular can never be certified, because part of what a certificate proves is that the root is regular.  ``certify`` tried in double precision, then at 20, 40 and 80 digits, and stopped; ``max_precision`` sets how far it goes.

The way to certify a singular root is as a regular root of a *deflated* system, one with equations added that the singular root also satisfies.  A deflated system has more equations than unknowns, and a certificate needs as many as unknowns, so it is squared up with :func:`bertini.randomize` first.  Be clear about what is then proved: the certificate is about the randomized system, and a root of the randomized system is not necessarily a root of the original.

Precision takes care of itself
================================

``certify`` tries double precision first.  Newton's method, the box and the Krawczyk test are all carried out in double precision arithmetic, with the rounding of every interval operation accounted for, and that is enough for most roots of polynomial and rational systems.  When it is not, ``certify`` goes on in multiple precision, starting from your default precision and doubling it.  Double precision is not enough for roots close together or nearly singular, for points with coordinates too large or too small for a double, and for systems with ``exp``, ``log``, ``sqrt``, a trigonometric function or a power whose exponent is not an integer, which double precision interval arithmetic does not have.

The certificate is the same object whichever arithmetic decided: its ``box`` and ``enclosure`` are arrays of ``complex_iv_mp``, and a certificate from double precision compares with one from multiple precision.  The difference is in ``precision``, and in the size of ``enclosure``, which is about as small as the precision allows.  A certificate from double precision has the precision of a double, which is the constant ``bertini.DOUBLE_PRECISION_DIGITS``:

.. testcode::

    print(certificate.precision == bertini.DOUBLE_PRECISION_DIGITS)

.. testoutput::

    True

To start higher, say where, as a solve's ``initial_ambient_precision`` does.  This skips double precision, and gives an enclosure tight to as many digits:

.. testcode::

    tight = bertini.certify(system, [1.7], initial_precision=60)
    print(tight.precision, tight.enclosure[0].real.rad < bertini.real_mp("1e-50"))

.. testoutput::

    60 True

Starting higher is slower, and it is never needed for the proof itself: ``certify`` raises the precision on its own when a proof needs it.

The system with the two close roots above needs more than double precision, and more than the 20 digits these pages run at, and ``certify`` raised the precision until the proof went through:

.. testcode::

    print(bertini.certify(close, [1 + 1.1e-15]).precision > 20)
    print(bertini.default_precision())

.. testoutput::

    True
    20

Your default precision is left as it was.

Under the hood: the Krawczyk test
===================================

:func:`bertini.certify` chooses a box for you.  The test it applies to that box is :func:`bertini.interval.krawczyk`, and you can apply it to a box of your own choosing.  It evaluates the system once at a point and its Jacobian once over the whole box, in interval arithmetic (:doc:`the previous page <../evaluation_intervals/index>`), and answers with one of three verdicts:

* **unique root**: the box holds exactly one root of the system, and that root is regular;
* **no root**: the box holds no root;
* **undecided**: nothing is proved.

.. testcode::

    from bertini import interval
    from bertini.interval import box, krawczyk

    around_plus = box([bertini.complex_mp("1.732", "0")], "1e-2")
    result = krawczyk(system, around_plus)
    print(result.verdict, result.is_certified_unique_root)

    print(krawczyk(system, box([bertini.complex_mp("10", "0")], "0.5")).verdict)

    both = [interval.complex_iv_mp(interval.real_iv_mp(bertini.real_mp("-2"), bertini.real_mp("2.5")),
                                   interval.real_iv_mp(bertini.real_mp("-0.5"), bertini.real_mp("0.75")))]
    print(krawczyk(system, both).verdict)

.. testoutput::

    UniqueRoot True
    NoRoot
    Undecided

The box is an array with one interval per variable, which is why the point went to :func:`~bertini.interval.box` inside a list.  The second box is far from every root, and it is *proved* empty.  The third holds both roots: it cannot be certified to hold one, and it is not empty, so the test says nothing.

What the test computes
------------------------

For a box :math:`X`, a point :math:`c` in it and a matrix :math:`Y`, the Krawczyk operator returns another box, the *image*

.. math::

    K = c - Y\,F(c) + \bigl(1 - Y\,JF(X)\bigr)(X - c),

where :math:`F(c)` is evaluated over the box that is the single point :math:`c`, :math:`JF(X)` is the Jacobian over all of :math:`X`, and every operation is an interval operation.  It is one step of Newton's method, :math:`x \mapsto x - Y F(x)`, carried out for the whole box at once.

* Every root of the system in :math:`X` is in :math:`K`.  So if :math:`K` and :math:`X` share no point, :math:`X` has no root.
* If :math:`K` lies in :math:`X` and :math:`\sqrt2\,\lVert 1 - Y\,JF(X)\rVert_\infty < 1`, then :math:`X` has exactly one root (Theorem 3.6 of :cite:`breiding2020certifying`).

The result carries both ingredients.  ``image`` is what a certificate calls its ``enclosure``.

.. testcode::

    print(interval.contains(around_plus, result.image).all())
    print(result.contraction_bound < 1)

.. testoutput::

    True
    True

By default :math:`c` is the midpoint of the box and :math:`Y` is the inverse of the Jacobian there, computed in ordinary arithmetic.  They steer the test and do not have to be exact.  Any point of the box and any matrix give a rigorous verdict; poor ones give ``Undecided``.  You can supply your own:

.. testcode::

    print(krawczyk(system, around_plus, center=[1.73], Y=[[0.29]]).is_certified_unique_root)
    print(krawczyk(system, around_plus, center=[1.73], Y=[[0]]).verdict)

.. testoutput::

    True
    Undecided

Why the box has to be chosen with care
----------------------------------------

The test does not look for a box, and the size of the box matters in both directions.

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

This is what :func:`bertini.certify` does for you: it refines the point first, sizes the box from how far the last Newton step moved, and raises the precision when the box cannot be resolved.

A box of real intervals
-------------------------

A box of real intervals is a segment of the real line.  A certificate for it certifies a root on the real line, and this is how ``is_certified_real`` is proved:

.. testcode::

    segment = [interval.real_iv_mp(bertini.real_mp("1.7"), bertini.real_mp("1.8"))]
    on_the_line = krawczyk(system, segment)
    print(on_the_line.is_certified_unique_root, on_the_line.image[0].imag == 0)

.. testoutput::

    True True

What is refused
=================

A certificate is for a square system in its variables alone.  A system with more or fewer functions than variables, and one with a path variable, are refused with an error that says which:

.. testcode::

    tall = bertini.System()
    tall.add_variable_group(bertini.VariableGroup([x]))
    tall.add_functions([x**2 - 3, x**3 - 3*x])
    try:
        bertini.certify(tall, [1.7])
    except RuntimeError as error:
        print(str(error).split(".")[0])

.. testoutput::

    Krawczyk requires a SQUARE system, but this one has 2 total functions (user functions plus patches) over 1 variables

Functions with branch cuts
----------------------------

The theorem needs a system that is analytic on the whole box.  A polynomial is, everywhere.  A quotient, ``exp``, ``sin``, ``cos`` and ``tan`` are wherever they are finite, and over a box that holds a pole the test answers ``Undecided``.

``log``, ``sqrt``, the inverse trigonometric functions, and a power whose exponent is not written as an integer (``x**Rational('1/2')``, ``x**y``) are different.  Each has a branch cut, a curve it jumps across, and nothing in the enclosures reports the jump.  Over a box that crosses the cut, the enclosure of the function is a finite box holding both sides, and the enclosure of its derivative is that of the function continued smoothly across (for ``log`` the derivative is ``1/x``, which has no cut at all).  A test that used those enclosures would reason about the continued function, and could certify a root that the function as defined does not have: :math:`\log x = i(\pi + 0.001)` has no solution, and a box around :math:`-1` would be certified.

So the test watches for it.  While it evaluates the system over the box, each of these functions looks at what it is being applied to, and if that reaches the function's cut the test stops without deciding.  Away from the cuts such a system is certified like any other:

.. testcode::

    with_log = bertini.System()
    with_log.add_variable_group(bertini.VariableGroup([x]))
    with_log.add_function(bertini.symbolics.log(x) - 1)

    certificate = bertini.certify(with_log, [2.7])
    print(certificate.is_certified, certificate.is_undecided_due_to_branch_cut)

.. testoutput::

    True False

A root that lies on a cut cannot be certified, because every box around it meets the cut, and the certificate says that this is why.  The square root of :math:`-1` is :math:`i`, so :math:`(x+1)\sqrt{x}` has a root at :math:`-1`, on the cut of the square root:

.. testcode::

    on_the_cut = bertini.System()
    on_the_cut.add_variable_group(bertini.VariableGroup([x]))
    on_the_cut.add_function((x + 1) * bertini.symbolics.sqrt(x))

    certificate = bertini.certify(on_the_cut, [-1.0001 + 0.0001j])
    print(certificate.is_certified, certificate.is_undecided_due_to_branch_cut)

.. testoutput::

    False True

Applied to a constant these functions are numbers and are never watched: ``sqrt(2) * x**2 - 3`` is a polynomial in ``x``.  A power with a positive constant base, like ``2**x``, has no cut either.
