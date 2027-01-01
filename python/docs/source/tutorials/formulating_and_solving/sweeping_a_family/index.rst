🗺️ Sweeping a family in one solve
**********************************************************

.. testsetup:: *

   import bertini

.. testcleanup:: *

   import os
   if os.path.exists("kuramoto_sweep.json"):
       os.remove("kuramoto_sweep.json")

A sweep solves many members of one family of systems: the same equations at many values of their parameters.  The values are often a grid.  This page computes a sweep as one solve, reads its answers member by member, writes them to a file, and draws how the number of real solutions changes over a plane of parameter values.  A sweep is the computation the program Paramotopy was written for.

The page builds on :doc:`../parameter_homotopy/index`, which introduces a family's parameter homotopy, the solver that serves it, and a solve that gives each path its own target.  Here that solve is used for a whole sweep.


A family and its members
========================

A system with parameters is a **family**.  A parameter is a variable with the role of a parameter in the system: it takes a value and is not solved for.  The family at one set of parameter values is a **member**.

The family here is the equilibria of three Kuramoto oscillators.  Oscillator :math:`i` has a phase :math:`\theta_i` and a natural frequency :math:`\omega_i`, the oscillators are coupled with strength :math:`K`, and the phases are at an equilibrium when

.. math::

   \omega_i = \frac{K}{3} \sum_{j=1}^{3} \sin(\theta_i - \theta_j), \qquad i = 1, 2, 3.

Turning every phase by the same angle maps an equilibrium to an equilibrium, so the third phase is fixed at :math:`\theta_3 = 0`.  The three equations sum to :math:`\omega_1 + \omega_2 + \omega_3 = 0`, so the third frequency is :math:`-\omega_1 - \omega_2` and the third equation follows from the first two.  With :math:`s_i = \sin\theta_i` and :math:`c_i = \cos\theta_i`, :math:`\sin(\theta_i - \theta_j) = s_i c_j - c_i s_j`, and with :math:`K = 1` the equilibria are the solutions of the polynomial system

.. math::

   \omega_1 - \tfrac{1}{3}\left((s_1 c_2 - c_1 s_2) + s_1\right) &= 0, \\
   \omega_2 - \tfrac{1}{3}\left((s_2 c_1 - c_2 s_1) + s_2\right) &= 0, \\
   s_1^2 + c_1^2 - 1 &= 0, \\
   s_2^2 + c_2^2 - 1 &= 0,

in the variables :math:`s_1, c_1, s_2, c_2`.  The frequencies :math:`\omega_1` and :math:`\omega_2` are the parameters, ``w1`` and ``w2`` in the code.

.. testcode::

    from fractions import Fraction
    import bertini

    bertini.random.seed(3)      # the same seed repeats every solve below

    s1, c1, s2, c2, w1, w2 = bertini.variables(['s1', 'c1', 's2', 'c2', 'w1', 'w2'])
    third = Fraction(1, 3)
    family = (bertini.System().add_variable_group([s1, c1, s2, c2])
              .add_parameter(w1).add_parameter(w2)
              .add_function(w1 - third * ((s1*c2 - c1*s2) + s1))
              .add_function(w2 - third * ((s2*c1 - c2*s1) + s2))
              .add_function(s1**2 + c1**2 - 1)
              .add_function(s2**2 + c2**2 - 1))

``family.specialize({w1: Fraction(1, 10), w2: Fraction(-1, 5)})`` is the member at :math:`\omega_1 = 1/10` and :math:`\omega_2 = -1/5`.


The generic member
==================

Solve one member from scratch, at random complex values of the parameters.  Its solutions are the **start points** of the sweep: every path of the sweep begins at one of them.

.. testcode::

    generic = bertini.solve(family.specialize({w1: bertini.random.complex_bounded_modulus(), w2: bertini.random.complex_bounded_modulus()}))
    print(generic.num_paths, len(generic.solutions))

.. testoutput::

    16 6

The total-degree start system has :math:`2^4 = 16` paths, and six of them end at solutions.  Every member except those on a set of measure zero has six solutions, so each member of the sweep takes six paths and not sixteen.


The sweep as one solve
======================

The sweep here is a grid of 49 targets, :math:`\omega_1` and :math:`\omega_2` each from :math:`-3/5` to :math:`3/5` in steps of :math:`1/5`.  A **target** is the values at the end of a path.  The solve is given the six start points once for each target, and a list of target values with one entry for each start point:

.. testcode::

    values = [Fraction(k, 10) for k in range(-6, 7, 2)]
    targets = [{w1: a, w2: b} for b in values for a in values]

    solver = bertini.HomotopySolver(bertini.parameter_homotopy(family, gamma='random'))
    sweep = solver.solve(list(generic.solutions) * len(targets),
                         target_parameters=[target for target in targets for _ in generic.solutions])
    print(len(targets), sweep.num_paths, sweep.is_complete)

.. testoutput::

    49 294 True

The start values are the generic member's, which its result knows, so the solve is not told them.  Path :math:`k` begins at start point :math:`k \bmod 6` and ends at target :math:`\lfloor k/6 \rfloor`: path 9 begins at start point 3 and ends at the second target, :math:`\omega_1 = -2/5` and :math:`\omega_2 = -3/5`.

.. testcode::

    path = sweep.paths[9]
    print(path.start.index, path.parameters[w1], path.parameters[w2])

.. testoutput::

    3 -2/5 -3/5


One gamma for the whole sweep
=============================

``gamma='random'`` asks for a random complex number :math:`\gamma`, which bends the path the parameters take from the start values to the target values: with probability one, the path to a target then passes through no member where two solutions meet.  A solve draws one gamma for all its paths, and ``sweep.gamma`` is the number it drew.  So every start point is followed to every target along homotopies that differ only in their target values, and the paths from one start point to two nearby targets are nearby.  Its endpoints at nearby members are then nearby too, and say which solution of one member continues which solution of the next, except across the curves of targets whose path from that start point passes through a member where two solutions meet.

A sweep written as a loop of solves, one for each member, draws a gamma for each solve, so each member is reached along a differently bent path, and the endpoint of one start point can move to another solution between neighbouring members.  To share one gamma across a loop of solves, draw a number yourself and state it when the parameter homotopy is built: ``bertini.parameter_homotopy(family, gamma=g)`` with ``g = bertini.random.complex_bounded_modulus()``.  With ``gamma='none'`` there is no gamma at all, and every member is reached along the straight segment of values.


Reading the answers by target
=============================

An **endpoint** is what one path computed, and a **solution** is a distinct point one or more paths ended at.  Endpoints of paths with the same target are grouped into that member's solutions, and endpoints of paths with different targets are never grouped together.  The result has no one set of parameter values for its solutions, since they belong to 49 members:

.. testcode::

    print(sweep.has_one_target, len(sweep.solutions), len(sweep.solutions.real))

.. testoutput::

    False 294 78

A solution says the values of the member it solves, ``solution.parameters``.  Each value is b2's exact number, whose ``str`` is its exact text, so ``Fraction(str(value))`` is the same value as a Python ``Fraction``.  Counting the real solutions of each member is a count over ``sweep.solutions.real`` by their values:

.. testcode::

    from collections import Counter

    real_count = Counter((Fraction(str(solution.parameters[w1])), Fraction(str(solution.parameters[w2])))
                         for solution in sweep.solutions.real)
    for b in reversed(values):
        print(' '.join(str(real_count[(a, b)]) for a in values), '   w2 =', b)

.. testoutput::

    0 2 2 0 0 0 0    w2 = 3/5
    2 2 2 2 2 0 0    w2 = 2/5
    2 2 4 4 2 2 0    w2 = 1/5
    0 2 4 6 4 2 0    w2 = 0
    0 2 2 4 4 2 2    w2 = -1/5
    0 0 2 2 2 2 2    w2 = -2/5
    0 0 0 0 2 2 0    w2 = -3/5

Each row is one value of :math:`\omega_2`, and each column one value of :math:`\omega_1`, from :math:`-3/5` on the left to :math:`3/5` on the right.  The picture at the end of the page is the same count on a finer grid.  The real equilibria are the states in which the three oscillators turn together at a common frequency, and there are some only when the frequencies are small against the coupling.


Writing the answers to a file
=============================

A few lines of Python's ``json`` write each member with its solutions.  A multiprecision number's ``repr`` has enough digits to give the number back exactly when it is read at the number's precision, so each coordinate is written as the ``repr`` of its real and imaginary parts, and each solution with its precision in digits, ``bertini.precision(solution)``, at which the text is read back.  A parameter's value is written as its exact text.

.. testcode::

    import json

    solutions_of_each_member = {}
    for solution in sweep.solutions:
        values_of_the_member = (str(solution.parameters[w1]), str(solution.parameters[w2]))
        solutions_of_each_member.setdefault(values_of_the_member, []).append(solution)

    members = [{'w1': a, 'w2': b,
                'solutions': [{'precision': bertini.precision(solution),
                               'is_real': solution.is_real,
                               'coordinates': [[repr(z.real), repr(z.imag)] for z in solution]}
                              for solution in solutions]}
               for (a, b), solutions in solutions_of_each_member.items()]

    with open('kuramoto_sweep.json', 'w') as file:
        json.dump(members, file)

The file is read with ``json`` alone, and each member stands with its values and its solutions:

.. testcode::

    with open('kuramoto_sweep.json') as file:
        members = json.load(file)

    member = next(m for m in members if m['w1'] == '0' and m['w2'] == '0')
    print(len(members), len(member['solutions']), sum(s['is_real'] for s in member['solutions']))

.. testoutput::

    49 6 6

The member at :math:`\omega_1 = \omega_2 = 0`, where the three frequencies are equal, has six solutions, all real.  To make numbers of the text again, read each part at the solution's precision: ``bertini.multiprec.real_mp(text, precision)`` is the number that was written, to the last bit.

.. testcode::

    from bertini.multiprec import real_mp

    written = member['solutions'][0]
    s1_real, s1_imag = written['coordinates'][0]
    print(real_mp(s1_real, written['precision']) == solutions_of_each_member[('0', '0')][0][0].real)

.. testoutput::

    True

b2 has no writer of its own for a sweep's answers: a file in the layout your next program reads is a few lines of Python.  A solve that is recorded (:doc:`../../record_keeping/automatic_record_keeping/index`) keeps everything it computed in its records as well.


A picture of the sweep
======================

The same computation on a grid of :math:`140 \times 140` members, with :math:`\omega_1` and :math:`\omega_2` each between :math:`-3/4` and :math:`3/4`, is one solve of 117,600 paths.  The picture colours each member's square by the number of its real solutions.

.. figure:: sweeping_a_family_kuramoto.svg
   :align: center
   :width: 80%

   The number of real equilibria of three Kuramoto oscillators with coupling :math:`K = 1`, over the natural frequencies :math:`\omega_1` (across) and :math:`\omega_2` (up), with :math:`\omega_3 = -\omega_1 - \omega_2`.  Each small square is centred at the values of one member, coloured by its count from the scale on the right: 0, 2, 4 or 6.

The count is constant inside each region and changes by two across a boundary, where two real solutions meet and leave as a pair of complex conjugate solutions.  Outside the oval there are none.  Inside it there are two, except in a six-pointed star around the middle, where there are four, and in the star's centre, near equal frequencies, where there are six.  Two of the star's points are narrower than a square near their tips, so a coarser grid loses them.


Complete example
================

.. literalinclude:: sweeping_a_family.py
   :language: python
   :caption: sweeping_a_family.py
