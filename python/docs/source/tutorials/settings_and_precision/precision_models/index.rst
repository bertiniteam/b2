🔬 Precision models: double, multiple, adaptive
*************************************************

.. testsetup:: *

   import numpy as np
   import bertini

Bertini 2 can track in three precision models, and ``ZeroDimSolver`` selects between them with ``mptype``:

* ``'double'`` -- hardware double precision (≈16 digits). Fastest; fine when the paths are
  well-conditioned.
* ``'multiple'`` -- a fixed multiprecision, the same number of digits throughout.
* ``'adaptive'`` -- adaptive multiprecision (AMP, the default): the precision rises and falls along
  each path as the conditioning demands. The most robust, and what makes a near-singular path solvable.

This tutorial is about how the three models differ *in the interface* -- the types you get back and
how you set the precision. For *why and when* you reach for adaptive precision (the conditioning
story), see :doc:`/tutorials/settings_and_precision/precision_matters/index`.

.. testcode::

   x, y = bertini.Variable('x'), bertini.Variable('y')
   system = bertini.System()
   system.add_function(x*x + y*y - 1)
   system.add_function(x + y)
   system.add_variable_group(bertini.VariableGroup([x, y]))

   names = {mptype: type(bertini.ZeroDimSolver(system, mptype=mptype)).__name__
            for mptype in ('double', 'multiple', 'adaptive')}
   assert names['double']   == 'ZeroDimSolverDoublePrecision'
   assert names['multiple'] == 'ZeroDimSolverFixedMultiplePrecision'
   assert names['adaptive'] == 'ZeroDimSolverAdaptivePrecision'

Reading solutions: convert with ``complex()``
=============================================

The model changes the **type** of the numbers you get back. A double solve returns NumPy
``complex128``; a multiprecision solve returns arrays of :class:`bertini.complex_mp` (NumPy
arrays with ``dtype`` ``complex_mp``). A very portable habit is to convert
each coordinate with :func:`complex`:

.. testcode::

   bertini.random.set_random_seed(2)

   result_double = bertini.ZeroDimSolver(system, mptype='double').solve()
   assert result_double.solutions[0].dtype == np.complex128

   result_adaptive = bertini.ZeroDimSolver(system, mptype='adaptive').solve()
   assert str(result_adaptive.solutions[0].dtype) == 'complex_mp'     # bertini.complex_mp

   # the same code reads either one:
   def to_python(solution):
       return np.array([complex(c) for c in solution])

   for result in (result_double, result_adaptive):
       pts = sorted(tuple(np.round(to_python(s).real, 4)) for s in result.solutions)
       assert pts == [(-0.7071, 0.7071), (0.7071, -0.7071)]

But it potentially loses precision.  You choose.  I don't know what the right thing to do is.

Setting the precision
=====================

A **fixed multiple** solve works at one precision everywhere: the tracker and every point it
produces carry the same number of digits, taken from the default precision when the solver is
constructed. There is nothing to set on the system. A ``System`` carries no precision of its own --
it evaluates at the precision of whatever point it is handed -- so the same ``system`` object serves
a 16-digit solve, a 40-digit solve and an adaptive solve unchanged:

.. testcode::

   bertini.default_precision(40)                  # 40 digits for this solve
   m = bertini.ZeroDimSolver(system, mptype='multiple')
   result = m.solve()
   assert len(result.solutions) == 2
   assert result.solutions[0][0].precision == 40 # the points carry the digits

   bertini.default_precision(30)                  # restore a modest default

An **adaptive** solve manages precision itself; its knobs live in the AMP config -- most usefully
``maximum_precision``, the ceiling above which a path is declared to have failed:

.. testcode::

   from bertini.tracking import AMPConfig
   amp = bertini.ZeroDimSolver(system, mptype='adaptive')
   assert amp.get_config(AMPConfig).maximum_precision == 300
   amp.update(maximum_precision=200)                   # tighten the ceiling
   assert amp.get_config(AMPConfig).maximum_precision == 200

The config surface is the same shape across models
==================================================

Apart from the precision-specific tracker knobs (the ``amp`` config exists only for an adaptive
tracker), the configs are the same across precision models -- ``tolerances``, ``zero_dim``, stepping,
and so on are not precision-stamped. That is exactly why a settings bundle carries between models (see
:doc:`/tutorials/settings_and_precision/carrying_settings/index`):

.. testcode::

   shared = {'tolerances', 'zero_dim', 'post_processing', 'auto_retrack'}
   for mptype in ('double', 'multiple', 'adaptive'):
       names = set(bertini.ZeroDimSolver(system, mptype=mptype).config_names())
       assert shared <= names

A rule of thumb: reach for ``'adaptive'`` by default; drop to ``'double'`` for speed when the
problem is well-conditioned; use ``'multiple'`` when you want a fixed, known precision throughout.

The adaptive-precision bounds
=============================

Adaptive precision decides when to raise the precision by criteria :cite:`AMP1,AMP2` that read
five bounds, the fields of :class:`~bertini.tracking.AMPConfig` of the same names:

* ``coefficient_bound``, a bound :math:`B` on the size of the system's coefficients;
* ``degree_bound``, a bound :math:`D` on the degrees of its polynomials;
* ``linear_solve_error_bound``, the growth in error from a linear solve;
* ``jacobian_eval_error_bound`` and ``function_eval_error_bound``, the errors of evaluating the
  Jacobian and the functions, which for a polynomial system are :math:`D(D-1)B` and :math:`DB`.

Each is ``'auto'`` by default, and an auto bound is worked out from the homotopy when each solve
starts, with the values that solve gives it.  ``result.adaptive_precision_bounds`` gives the five
numbers a solve used:

.. testcode::

   solver = bertini.ZeroDimSolver(system)
   print(solver.get_config(AMPConfig).coefficient_bound)

   bounds = solver.solve().adaptive_precision_bounds
   print(sorted(bounds))
   print(bounds['degree_bound'], bounds['linear_solve_error_bound'])

.. testoutput::

   auto
   ['coefficient_bound', 'degree_bound', 'function_eval_error_bound', 'jacobian_eval_error_bound', 'linear_solve_error_bound']
   2.0 9.0

The degree bound is 2, and the linear-solve bound is the square of the number of variables of the
homotopy, which has a homogenizing coordinate beside :math:`x` and :math:`y`.  The coefficient
bound is an estimate: the largest size of the functions and the Jacobian at a random point, at five
times along the path.

Choose a bound yourself when you know a better value than the estimate, for instance for a system
whose coefficients are much larger in some places than at a random point.  A chosen bound is kept
as it is, and the auto bounds that depend on it are worked out from it:

.. testcode::

   solver.set(coefficient_bound=1000)
   bounds = solver.solve().adaptive_precision_bounds
   print(bounds['coefficient_bound'], bounds['jacobian_eval_error_bound'], bounds['function_eval_error_bound'])

.. testoutput::

   1000.0 2000.0 2000.0

A solve at fixed precision has no such bounds, and its ``adaptive_precision_bounds`` is ``None``.

A homotopy that is not polynomial has no degree, so its two evaluation bounds cannot be worked out,
and Bertini 2 does not invent them.  Choose both, in an ``AMPConfig`` given to the solver as
``amp_config=``, or track at fixed precision with ``mptype='double'`` or ``mptype='multiple'``.
Without either, :class:`~bertini.HomotopySolver` refuses the homotopy.  Here :math:`e^u = a` moves
from :math:`a = 1`, where :math:`u = 0`, to :math:`a = 2`; on that path :math:`e^u` stays between 1
and 2, and 10 is taken as a generous bound for both errors:

.. testcode::

   u, v, a = bertini.variables(['u', 'v', 'a'])
   exponential = (bertini.System().add_variable_group([u, v]).add_parameter(a)
                  .add_function(bertini.exp(u) - a).add_function(v - u))

   evaluation_bounds = AMPConfig()
   evaluation_bounds.jacobian_eval_error_bound = 10
   evaluation_bounds.function_eval_error_bound = 10
   homotopy = bertini.parameter_homotopy(exponential, gamma='none', projectivize=False)
   solver = bertini.HomotopySolver(homotopy, amp_config=evaluation_bounds)

   start_point = np.array([bertini.multiprec.complex_mp('0'), bertini.multiprec.complex_mp('0')])
   result = solver.solve([start_point], start_parameters={a: 1}, target_parameters={a: 2})
   print(round(complex(result.solutions[0][0]).real, 6))

.. testoutput::

   0.693147

The homotopy is built with ``projectivize=False``, because a system that is not polynomial cannot
be homogenized.

Complete example
================

.. literalinclude:: precision_models.py
   :language: python
   :caption: precision_models.py
