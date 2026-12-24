"""MPI parallelism support for Bertini2.

A solve runs on the processes of an mpi4py communicator when you pass it:
``solver.solve(communicator=comm)``.  Any communicator works, the world or a part of a split one,
and the solve asks only that communicator's processes who is in charge (its rank 0).

That needs a bertini2 built from source against the same MPI that mpi4py uses: ``have_mpi()``
says whether this one was.  The wheels on PyPI carry no MPI, because a private copy bundled into
a wheel is not the MPI that mpi4py starts under ``mpirun``.

Without MPI, the functions here return serial defaults (rank=0, size=1, is_manager=True).
"""

from bertini._pybertini import parallel as _p

rank = _p.rank
size = _p.size
is_manager = _p.is_manager
is_worker = _p.is_worker
initialize = _p.initialize
finalize = _p.finalize
have_mpi = _p.have_mpi

__all__ = ['rank', 'size', 'is_manager', 'is_worker', 'initialize', 'finalize', 'have_mpi']
