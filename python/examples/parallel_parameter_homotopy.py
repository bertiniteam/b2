#!/usr/bin/env python3
"""Parallel parameter homotopy: a chemical reaction network's bistability map.

Two-level parallelism for a parameter sweep:

* **MPI across parameter points** -- each rank owns a slice of the parameter grid (this is the
  *outer* loop; the points are independent, so no manager-worker dispatch is needed -- just split
  the grid and gather the answers).
* **threads across paths** -- inside each point's solve, the path tracking runs on all the cores
  the rank may run on, or on ``BERTINI_NUM_THREADS`` of them.

The model is the **Schlogl** reaction network, whose steady state is a cubic in the species
concentration ``X``::

    k2 * X^3  -  k1 * X^2  +  k4 * X  -  k3  =  0

Over the positive-orthant parameter space it is **bistable**: depending on the rate constants it
has either **one** or **three** positive real steady states.  We map that region by counting the
positive real solutions at each grid point -- letting the solver do the real/finite classification,
never a hand-rolled cutoff.

Run it (per the MPI notes in the "Solving at scale" tutorial -- always run a *file*, never a
heredoc; ``--bind-to none`` lets each rank's threads spread across cores)::

    BERTINI_NUM_THREADS=1 python parallel_parameter_homotopy.py # serial baseline
    BERTINI_NUM_THREADS=1 mpirun -n 4 \
        python parallel_parameter_homotopy.py                   # 4 ranks, 1 thread each
    BERTINI_NUM_THREADS=3 mpirun -n 4 --bind-to none \
        python parallel_parameter_homotopy.py                   # 4 ranks x 3 threads

The result (a counts grid, and optionally a heatmap PNG) is assembled on rank 0.
"""

import argparse
from fractions import Fraction

import numpy as np

import bertini as pb

# The family: one variable X and four parameters, the rate constants.  Every member has the same
# equation with other values for the rate constants.
X, k1, k2, k3, k4 = pb.variables(['X', 'k1', 'k2', 'k3', 'k4'])
family = (pb.System()
          .add_variable_group([X])
          .add_parameters([k1, k2, k3, k4])
          .add_function(k2 * X**3 - k1 * X**2 + k4 * X - k3))


def exact(value):
    """An exact value for a rate constant: the decimal the float prints as."""
    return Fraction(repr(float(value)))


def positive_real_count(result):
    """Number of positive real steady states, from the solve's OWN classification.

    ``to_dataframe`` tags each endpoint is_real / is_finite (and multiplicity, etc.); we keep the
    real, finite ones and require the concentration to be positive -- a CRN steady state is a
    positive real point.  We do not re-derive real-ness ourselves.
    """
    df = result.to_dataframe()
    n = 0
    for _, row in df.iterrows():
        if not (row['is_real'] and row['is_finite']):
            continue
        sol = row['solution']
        x = complex(sol[0] if hasattr(sol, '__len__') else sol)
        if x.real > 1e-9:
            n += 1
    return n


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--grid', type=int, default=24, help='grid resolution per axis (default 24)')
    ap.add_argument('--save', default=None, help='save the heatmap to this PNG/SVG path (rank 0)')
    args = ap.parse_args()

    # MPI is optional: with mpi4py absent (or one process) this is a plain serial/threaded sweep.
    try:
        from mpi4py import MPI
        comm = MPI.COMM_WORLD
        rank, size = comm.Get_rank(), comm.Get_size()
    except ImportError:
        comm, rank, size = None, 0, 1

    N = args.grid
    k1s = np.linspace(3.5, 8.5, N)        # the X^2 rate
    k3s = np.linspace(1.0, 13.0, N)       # the influx term
    # the parameter grid, flattened row-major into one list of values
    values = [{k1: exact(a), k2: 1, k3: exact(c), k4: 11} for c in k3s for a in k1s]

    # One generic (complex) member, solved once on every rank.  The seed is the same on every
    # rank, so every rank draws the same generic member and solves it the same way.
    pb.random.seed(42)
    generic = pb.solve(family.specialize({p: pb.random.complex_bounded_modulus() for p in (k1, k2, k3, k4)}),
                       show_progress=False)

    # Each rank takes every size-th point from its own place, and tracks the generic member's
    # solutions to each: MPI across the grid points, threads across the paths inside each point.
    solver = pb.HomotopySolver(pb.parameter_homotopy(family, gamma='none'))
    mine = list(range(rank, len(values), size))
    counts_here = [(i, positive_real_count(solver.solve(generic, target_parameters=values[i],
                                                        show_progress=False)))
                   for i in mine]

    # The manager gathers the counts; only the reduced numbers cross ranks.
    gathered = comm.gather(counts_here, root=0) if comm is not None else [counts_here]

    if rank == 0:
        counts_flat = np.zeros(len(values), dtype=int)
        for from_one_rank in gathered:
            for i, count in from_one_rank:
                counts_flat[i] = count
        counts = counts_flat.reshape(N, N)
        seen = sorted(set(counts.ravel().tolist()))
        print("swept %d points over %d rank(s); positive-real counts seen: %s"
              % (N * N, size, seen))
        print("bistable (3 positive real) at %d of %d grid points"
              % (int((counts == 3).sum()), N * N))

        if args.save:
            import matplotlib
            matplotlib.use("Agg")
            import matplotlib.pyplot as plt
            fig, ax = plt.subplots(figsize=(6, 5))
            im = ax.imshow(counts, origin='lower', aspect='auto', cmap='RdYlBu_r',
                           extent=[k1s[0], k1s[-1], k3s[0], k3s[-1]], vmin=1, vmax=3)
            cb = fig.colorbar(im, ax=ax, ticks=[1, 2, 3])
            cb.set_label('positive real steady states')
            ax.set_xlabel(r'$k_1$ (X$^2$ rate)'); ax.set_ylabel(r'$k_3$ (influx)')
            ax.set_title('Schlögl model: bistability region')
            fig.tight_layout(); fig.savefig(args.save)
            print("saved", args.save)


if __name__ == '__main__':
    main()
