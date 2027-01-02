⚗️ Parameter homotopy in parallel
***************************************************

.. testsetup:: *

   import bertini

A **parameter homotopy** is the right tool whenever you must solve the *same* polynomial system
over and over at *different* coefficient values -- a parameter sweep.  You pay for one hard solve
at a generic parameter, then reach every value you care about by cheap tracking that reuses those
start solutions (the :doc:`/tutorials/formulating_and_solving/parameter_homotopy/index` tutorial introduces the idea).  This tutorial puts
that to work on a real problem and then makes it *parallel on two levels at once*:

* **MPI across the parameter points** -- the points are independent, so hand each compute node a
  slice of them;
* **threads across the paths** -- inside each point's solve, track the paths on all of that node's
  cores (this is automatic -- a solve is multi-threaded by default).

The driving problem is a **chemical reaction network** and the question is *multistationarity*:
for which rate constants does the network have more than one steady state?

The Schlögl model
=================

The Schlögl network is a textbook example of a bistable reaction network :cite:`vellela2008stochastic`.
A single species
:math:`X` has a steady state wherever production balances degradation, which works out to a cubic:

.. math::

   k_2\,X^3 \;-\; k_1\,X^2 \;+\; k_4\,X \;-\; k_3 \;=\; 0 .

The rate constants :math:`k_1,\dots,k_4` are the parameters, and they live in the **positive
orthant** (rates are positive).  We've set the parameters :math:`a = b = 1` for simplicity.
A *steady state* is a **positive real** root.  By Descartes' rule
of signs this cubic has either **one** or **three** positive real roots -- monostable or bistable
-- and which one depends on where you are in parameter space.  Mapping that boundary is the goal.


.. testcode::

   import bertini

   X, k1, k2, k3, k4 = bertini.variables(['X', 'k1', 'k2', 'k3', 'k4'])
   family = (bertini.System()
             .add_variable_group([X])
             .add_parameters([k1, k2, k3, k4])
             .add_function(k2*X**3 - k1*X**2 + k4*X - k3))

The system is a family: ``X`` is solved for, and the four rate constants are its parameters.

Let the solver do the classification
====================================

"How many positive real steady states?" is a question about the solutions' *classification* --
which are real, which are finite -- and the result already answers it.  ``result.to_dataframe()``
hands back a pandas DataFrame with an ``is_real`` and ``is_finite`` column per solution (plus
multiplicity and more), so we never re-derive real-ness with a hand-rolled tolerance; we just read
the flags and keep the positive ones:

.. testcode::

   def positive_real_count(result):
       df = result.to_dataframe()
       n = 0
       for _, row in df.iterrows():
           if row['is_real'] and row['is_finite']:
               sol = row['solution']
               x = complex(sol[0] if hasattr(sol, '__len__') else sol)
               if x.real > 1e-9:
                   n += 1
       return n

The sweep
=========

A sweep is one parameter homotopy of the family and one solver.  We solve one *generic* member, at
random complex values of the parameters, once.  The solver is made from the family's parameter
homotopy, and each ``solve`` tracks the generic member's solutions to the values it is given.  Here we
sweep a grid of :math:`(k_1, k_3)` with :math:`k_2 = 1, k_4 = 11` fixed, and reduce each solve
straight to its positive-real count:

.. testcode::

   import numpy as np
   from fractions import Fraction
   def exact(v):  return Fraction(repr(float(v)))      # an exact real value

   bertini.random.seed(42)
   generic = bertini.solve(family.specialize({p: bertini.random.complex_bounded_modulus() for p in (k1, k2, k3, k4)}),
                           show_progress=False)
   solver = bertini.HomotopySolver(bertini.parameter_homotopy(family, gamma='none'))

   k1s = np.linspace(4.0, 8.0, 5)
   k3s = np.linspace(2.0, 10.0, 5)
   values = [{k1: exact(a), k2: 1, k3: exact(c), k4: 11}
             for c in k3s for a in k1s]

   counts = [positive_real_count(solver.solve(generic, target_parameters=v, show_progress=False))
             for v in values]

   counts = np.array(counts).reshape(len(k3s), len(k1s))
   assert set(counts.ravel()) <= {1, 3}      # Descartes: only 1 or 3 positive real roots
   assert (counts == 3).any()                # ... and the bistable region is in this window

Those solves were already **threaded** -- a solve uses every core by default, so
the path tracking inside each grid point ran in parallel with no extra code.  For most users, on
one machine, that is the whole story: parallelism for free through the ordinary interface.

Going wide: MPI across the grid
===============================

The grid points are independent, so to use *many machines* you hand each MPI rank a slice of the
grid.  Every rank takes its share of the values, solves them with its own solver, and the manager
gathers the counts (only the reduced value crosses ranks, since solver objects cannot).  Every rank
sets the same seed, so every rank draws the same generic member and solves it the same way:

.. code-block:: python

   from mpi4py import MPI
   comm = MPI.COMM_WORLD

   bertini.random.seed(42)
   generic = bertini.solve(family.specialize({p: bertini.random.complex_bounded_modulus() for p in (k1, k2, k3, k4)}))
   solver = bertini.HomotopySolver(bertini.parameter_homotopy(family, gamma='none'))

   mine = range(comm.rank, len(values), comm.size)
   counts_here = [(i, positive_real_count(solver.solve(generic, target_parameters=values[i])))
                  for i in mine]
   gathered = comm.gather(counts_here, root=0)      # the manager, rank 0, has every rank's counts

That is the two-level model: MPI spreads the *points* across ranks, and each rank's
solves thread the *paths* across its cores.  The complete, runnable script -- which builds the
grid, runs the sweep, and draws the map -- is
:download:`parallel_parameter_homotopy.py </../../examples/parallel_parameter_homotopy.py>`:

.. literalinclude:: /../../examples/parallel_parameter_homotopy.py
   :language: python
   :caption: examples/parallel_parameter_homotopy.py
   :start-after: import bertini as pb
   :end-before: def main()

Run it serially, or across ranks with threads inside each (the ``--bind-to none`` and
``--map-by`` notes from :doc:`/tutorials/parallelism/solving_at_scale/index` apply -- and always run a *file*, never a heredoc)::

   python parallel_parameter_homotopy.py --grid 28 --save schlogl.svg     # serial + threads
   BERTINI_NUM_THREADS=3 mpirun -n 4 --bind-to none \
       python parallel_parameter_homotopy.py --grid 28 --save schlogl.svg # 4 ranks x 3 threads

Both produce the **identical** map -- parallelism changes the wall-clock, never the answer:

.. figure:: parallel_parameter_homotopy.svg
   :align: center
   :width: 75%

   The Schlögl network's steady states over a slice of its positive-orthant parameter space.  The
   red is the **bistable** region: three positive real steady states. In the blue region, there is
   one posreal solution.

Where to go from here
=====================

* Swap in your own network: any steady-state system that is *one shape with varying coefficients*
  drops straight into ``family`` + ``parameter_homotopy``.  Richer networks have more paths per
  point, so the per-point threading earns more.
* Push ``--grid`` up and spread the ranks across a cluster with a hostfile
  (``mpirun --hostfile hosts ...``); the sweep code does not change.
* See :doc:`/tutorials/parallelism/solving_at_scale/index` for the other axis -- distributing the paths of a single solve across ranks -- and :doc:`/tutorials/observing_metadata_more/observers_and_path_data/index` to watch the tracking itself.
