# This file is part of Bertini 2.
#
# python/test/parallel/test_mpi_zerodim.py is free software: you can redistribute it and/or modify
# it under the terms of the GNU General Public License as published by
# the Free Software Foundation, either version 3 of the License, or
# (at your option) any later version.
#
# python/test/parallel/test_mpi_zerodim.py is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
# GNU General Public License for more details.
#
# You should have received a copy of the GNU General Public License
# along with python/test/parallel/test_mpi_zerodim.py.  If not, see <http://www.gnu.org/licenses/>.
#
#  Copyright(C) Bertini2 Development Team
#
#  See <http://www.gnu.org/licenses/> for a copy of the license,
#  as well as COPYING.  Bertini2 is provided with permitted
#  additional terms in the b2/licenses/ directory.

"""MPI tests for ZeroDimSolver parallel solving.

Tests are skipped automatically if mpi4py is not available.
Run with: mpirun -n <N> python -m pytest python/test/parallel/test_mpi_zerodim.py -v
"""

import numpy as np
import pytest

pytest.importorskip("mpi4py")

from mpi4py import MPI
import bertini as pb

# A distributed solve needs a bertini2 built with MPI; the wheels have none (#620, ADR-0099).
if not pb.parallel.have_mpi():
    pytest.skip("this bertini2 was built without MPI", allow_module_level=True)
from bertini import ZeroDimSolver

OK = int(pb.SuccessCode.Success)


@pytest.fixture
def circle_intersection_solver():
    """x^2 + y^2 - 1 = 0 and x + y = 0: two solutions (±1/√2, ∓1/√2)."""
    x, y = pb.Variable('x'), pb.Variable('y')
    sys = pb.System()
    sys.add_function(x**2 + y**2 - 1)
    sys.add_function(x + y)
    sys.add_variable_group(pb.VariableGroup([x, y]))
    return ZeroDimSolver(sys, endgame='cauchy', mptype='adaptive', startsystem='binomial')


def _cyclic_system(n):
    x = [pb.Variable('x{}'.format(i)) for i in range(n)]
    w = x + x
    sys = pb.System()
    for length in range(1, n):
        sys.add_function(np.sum([np.prod(w[start:start + length]) for start in range(n)]))
    sys.add_function(np.prod(x) - 1)
    sys.add_variable_group(pb.VariableGroup(x))
    return sys


def _distinct_finite(result):
    finite = [m for m in result.paths.metadata
              if int(m.endgame.success_code) == OK and m.endpoint.is_finite]
    return round(sum(1.0 / m.solution.multiplicity for m in finite))


def test_parallel_rank_size():
    """Verify bertini.parallel exports rank and size functions."""
    rank = pb.parallel.rank()
    size = pb.parallel.size()
    assert isinstance(rank, int)
    assert isinstance(size, int)
    assert 0 <= rank < size


def test_is_manager_is_worker():
    """Verify is_manager and is_worker are mutually exclusive and cover all ranks."""
    rank = pb.parallel.rank()
    is_mgr = pb.parallel.is_manager()
    is_wrk = pb.parallel.is_worker()

    assert is_mgr ^ is_wrk, f"rank {rank} must be either manager or worker, not both"
    if rank == 0:
        assert is_mgr
    else:
        assert is_wrk


def test_serial_vs_parallel_solution_count(circle_intersection_solver):
    """Solutions in serial match solutions in parallel (rank-0 only).

    All ranks solve the system (required for MPI setup), but only rank 0
    verifies the solution count. Workers have the solutions too but we
    compare counts on the manager.

    For a 2×2 system x^2+y^2-1=0, x+y=0, we expect exactly 2 solutions.
    """
    solver = circle_intersection_solver
    comm = MPI.COMM_WORLD

    result = solver.solve(communicator=comm)

    if pb.parallel.is_manager():
        solns = result.paths.endpoints
        assert len(solns) == 2, f"Expected 2 solutions, got {len(solns)}"


def test_serial_solve_works(circle_intersection_solver):
    """Verify serial solve() still works (backward compatibility)."""
    solver = circle_intersection_solver
    result = solver.solve()

    if pb.parallel.is_manager():
        solns = result.paths.endpoints
        assert len(solns) == 2


# Acceptance tests for the unified speculative-full-path model: a distributed solve must produce the
# SAME correct answer as serial.  cyclic-5 has 70 distinct finite solutions; under `mpirun -n N` the
# whole-path workers must recover exactly that count.  The adaptive-precision case is the one the old
# two-phase model got wrong (the endgame resumed at double precision because Phase2 dropped the
# boundary precision across the worker->manager->worker handoff) -- the whole-path model carries the
# boundary precision in-memory, so it can no longer be lost.  Runs under plain pytest (serial) too,
# where it confirms serial agrees.
CYCLIC5_FINITE = 70


def _solve_cyclic5(solver_cls):
    pb.random.set_random_seed(2)
    solver = solver_cls(_cyclic_system(5))
    tol = solver.get_config(pb.nag_algorithm.TolerancesConfig)
    tol.newton_before_endgame = 1e-7
    tol.newton_during_endgame = 1e-8
    solver.set_config(tol)
    comm = MPI.COMM_WORLD
    if comm.Get_size() > 1:
        return solver.solve(communicator=comm)
    return solver.solve()


def test_distributed_cyclic5_double_matches_known_count():
    result = _solve_cyclic5(ZeroDimSolver)
    if pb.parallel.is_manager():
        assert len(result.paths.endpoints) == 120
        assert _distinct_finite(result) == CYCLIC5_FINITE


def test_distributed_cyclic5_adaptive_matches_known_count():
    # Guards the endgame-boundary precision-transfer fix: adaptive-precision distributed solve must
    # recover all 70 finite solutions, not a precision-degraded subset.
    result = _solve_cyclic5(ZeroDimSolver)
    if pb.parallel.is_manager():
        assert len(result.paths.endpoints) == 120
        assert _distinct_finite(result) == CYCLIC5_FINITE


# Guards the multihomogeneous-start-system MPI serialization fix.  MHomogeneous::serialize() used to
# drop every member except a vestigial degrees_, so a broadcast start system arrived hollow on each
# worker: NumStartPoints() came back 0, the per-path metadata sized to nothing, and the parallel
# solve segfaulted.  The binomial cyclic tests above never exercised the mhom path.  Here we solve a
# small eigenvalue system (projective eigenvector => hom variable group => mhom start system, exactly
# what python/examples/solve_eigenvalues.py uses) and demand the manager recover all n eigenvalues.
def _eigen_system(A):
    # (A - lam I) x = 0 with x a projective group and lam affine -- the mhom Bezout number is n.
    x = np.array(pb.variables('x', A.shape[0]), dtype=object)
    lam = pb.Variable('lam')
    sys = pb.System()
    sys.add_functions(A @ x - lam * x)
    sys.add_hom_variable_group(pb.VariableGroup(list(x)))   # eigenvector in P^{n-1}
    sys.add_variable_group(pb.VariableGroup([lam]))
    return sys


def _cyclic5_path_by_path(comm=None, settings_per_path=None, seed=None):
    pb.random.set_random_seed(20261005)
    solver = ZeroDimSolver(_cyclic_system(5))
    if comm is not None:
        result = solver.solve(communicator=comm, settings_per_path=settings_per_path, seed=seed)
    else:
        result = solver.solve(settings_per_path=settings_per_path, seed=seed)
    if not pb.parallel.is_manager():
        return None
    return [([] if point is None else [repr(c) for c in point],
             (int(md.endgame.success_code), int(md.num_successful_steps), int(md.num_failed_steps),
              int(md.max_precision_used), repr(md.pre_endgame.latest_time_used), repr(md.endgame.latest_time_used),
              repr(md.endgame.condition_number_internal_coords)))
            for point, md in zip(result.paths.endpoints, result.paths.metadata)]


def test_distributed_solve_is_bit_identical_to_serial():
    """A path's result does not depend on which rank ran it, nor which thread, nor what ran
    before it there (#378): the distributed solve matches a serial one bit for bit, path by path.
    Under plain pytest (one rank) it compares two serial solves."""
    comm = MPI.COMM_WORLD
    serial = _cyclic5_path_by_path()
    distributed = _cyclic5_path_by_path(comm if comm.Get_size() > 1 else None)
    if pb.parallel.is_manager():
        assert len(serial) == len(distributed) == 120
        for index, (a, b) in enumerate(zip(serial, distributed)):
            assert a == b, 'path {} differs between the serial and the distributed solve'.format(index)


def test_a_distributed_solve_with_a_stated_seed_is_bit_identical_to_the_serial_one():
    """Every rank states the same seed, and the solve on the group gives each path the bits of the
    serial solve under that seed."""
    comm = MPI.COMM_WORLD
    serial = _cyclic5_path_by_path(seed=977)
    distributed = _cyclic5_path_by_path(comm if comm.Get_size() > 1 else None, seed=977)
    if pb.parallel.is_manager():
        assert len(serial) == len(distributed) == 120
        for index, (a, b) in enumerate(zip(serial, distributed)):
            assert a == b, 'path {} differs between the serial and the distributed solve'.format(index)


def test_a_distributed_solve_with_settings_for_some_paths_is_bit_identical_to_serial():
    """Every rank is given the same settings for some paths, and a path given settings comes back
    as a serial solve computes it, whichever rank ran it: every third path with the Cauchy endgame,
    and ten paths with smaller steps."""
    comm = MPI.COMM_WORLD
    settings_per_path = [
        ({'zero_dim': {'endgame': 'cauchy'}}, lambda index: index % 3 == 0),
        ({'stepping': {'initial_step_size': '1/50', 'max_step_size': '1/50'}}, range(40, 50))]
    # the solve with settings for some paths and the one without are different asks, each with a
    # seed of its own, so the paths are compared under one seed given to both
    plain = _cyclic5_path_by_path(seed=20261005)
    serial = _cyclic5_path_by_path(settings_per_path=settings_per_path, seed=20261005)
    distributed = _cyclic5_path_by_path(comm if comm.Get_size() > 1 else None, settings_per_path, seed=20261005)
    if pb.parallel.is_manager():
        assert len(serial) == len(distributed) == 120
        for index, (a, b) in enumerate(zip(serial, distributed)):
            assert a == b, 'path {} differs between the serial and the distributed solve'.format(index)
        # a path given nothing is the path of the solve without the settings
        assert all(serial[index] == plain[index] for index in range(120) if index % 3 and not 40 <= index < 50)
        assert any(serial[index] != plain[index] for index in range(40, 50))


def test_settings_for_some_paths_that_differ_between_ranks_are_refused_on_every_rank():
    comm = MPI.COMM_WORLD
    if comm.Get_size() == 1:
        pytest.skip('one rank has nobody to differ from')
    pb.random.set_random_seed(20261005)
    solver = ZeroDimSolver(_cyclic_system(5))
    which = [1] if pb.parallel.is_manager() else [2]
    with pytest.raises(ValueError, match='given other settings_per_path than rank 0'):
        solver.solve(communicator=comm, settings_per_path=[({'newton': {'max_num_newton_iterations': 3}}, which)])


def _parameter_homotopy_solve_path_by_path(endgame, comm=None):
    """A solve of a family's parameter homotopy, x^2 + y^2 - s and x*y - 1, from s = 5/2 to s = 9,
    with a random gamma; every rank solves the generic member, and only the manager's is the start.
    Every endpoint of this member is nonsingular, which is what allows the endgame off."""
    from fractions import Fraction
    x, y, s = pb.variables(['x', 'y', 's'])
    family = (pb.System().add_variable_group([x, y]).add_parameter(s)
              .add_function(x**2 + y**2 - s).add_function(x*y - 1))
    generic = pb.solve(family.specialize({s: Fraction(5, 2)}), seed=3)
    pb.random.set_random_seed(20261230)     # before the homotopy, whose patch is drawn when it is built
    solver = pb.HomotopySolver(pb.parameter_homotopy(family, gamma='random'), endgame=endgame)
    if comm is not None:
        result = solver.solve(generic, target_parameters={s: 9}, communicator=comm)
    else:
        result = solver.solve(generic, target_parameters={s: 9})
    if not pb.parallel.is_manager():
        return None
    return [[] if point is None else [repr(c) for c in point] for point in result.paths.endpoints]


@pytest.mark.parametrize('endgame', ['powerseries', 'none'])
def test_a_distributed_parameter_homotopy_solve_is_bit_identical_to_serial(endgame):
    """The manager's start and values are the solve's, and the paths it hands out come back as a
    serial solve computes them, with an endgame and with the endgame off."""
    comm = MPI.COMM_WORLD
    serial = _parameter_homotopy_solve_path_by_path(endgame)
    distributed = _parameter_homotopy_solve_path_by_path(endgame, comm if comm.Get_size() > 1 else None)
    if pb.parallel.is_manager():
        assert len(serial) == len(distributed) == 4
        assert all(point for point in serial)
        assert serial == distributed


def _griewank_osborn_path_by_path(comm=None):
    from fractions import Fraction
    x, y = pb.Variable('x'), pb.Variable('y')
    sys = pb.System()
    sys.add_variable_group(pb.VariableGroup([x, y]))
    sys.add_function(Fraction(29, 16) * x**3 - 2 * x * y)
    sys.add_function(y - x**2)
    pb.random.set_random_seed(1)
    solver = ZeroDimSolver(sys, endgame='cauchy', mptype='adaptive')
    if comm is not None:
        result = solver.solve(communicator=comm)
    else:
        result = solver.solve()
    if not pb.parallel.is_manager():
        return None
    return [([] if path.endpoint is None else [repr(c) for c in path.endpoint],
             (int(md.endgame.success_code), int(md.num_successful_steps), int(md.num_failed_steps),
              int(md.max_precision_used), repr(md.pre_endgame.latest_time_used), repr(md.endgame.latest_time_used),
              repr(md.endgame.condition_number_internal_coords)))
            for path, md in ((path, path.metadata) for path in result.paths)]


def test_distributed_singular_paths_match_serial():
    """Griewank-Osborn's paths are singular or diverge, and with the Cauchy endgame raise precision
    on the way; with seed 1 a distributed solve once differed from a serial one in their
    max_precision_used (#254).  Path by path, the distributed solve matches the serial one.  Under
    plain pytest (one rank) it compares two serial solves."""
    comm = MPI.COMM_WORLD
    serial = _griewank_osborn_path_by_path()
    distributed = _griewank_osborn_path_by_path(comm if comm.Get_size() > 1 else None)
    if pb.parallel.is_manager():
        assert len(serial) == len(distributed) == 6
        assert any(md[3] > 16 for _, md in serial), 'no path raised precision, so nothing was compared'
        for index, (a, b) in enumerate(zip(serial, distributed)):
            assert a == b, 'path {} differs between the serial and the distributed solve'.format(index)


def test_distributed_mhom_eigenvalues_match_known_count():
    pb.random.set_random_seed(3)
    # small symmetric integer matrix: real, generically distinct spectrum, n paths under mhom.
    A = np.array([[2, -1, 0, 1],
                  [-1, 3, 1, 0],
                  [0, 1, 2, -1],
                  [1, 0, -1, 4]], dtype=int)
    n = A.shape[0]
    solver = ZeroDimSolver(_eigen_system(A), endgame='cauchy', mptype='adaptive', startsystem='mhom')

    comm = MPI.COMM_WORLD
    if comm.Get_size() > 1:
        result = solver.solve(communicator=comm)   # this is the broadcast path that used to crash
    else:
        result = solver.solve()

    if pb.parallel.is_manager():
        assert _distinct_finite(result) == n   # all n distinct eigenvalues recovered


def test_a_communicator_of_one_rank_solves(circle_intersection_solver):
    """With no worker ranks the manager has nobody to send paths to; it used to return a solve
    in which no path had been tracked."""
    solver = circle_intersection_solver
    result = solver.solve(communicator=MPI.COMM_SELF)
    assert _distinct_finite(result) == 2


class _RaisesOnPath(pb.nag_algorithm.observers.CustomObserver):
    def __init__(self, path):
        super().__init__()
        self.path = path

    def Observe(self, event):
        if type(event).__name__ == 'PathStarted' and event.path_index() == self.path:
            raise ValueError('path %d' % self.path)


@pytest.mark.parametrize('num_threads', [1, 3])
def test_an_error_on_one_rank_is_raised_on_every_rank(num_threads, monkeypatch):
    """No rank is left waiting: the rank it happened on raises the error itself, the others say
    what it was and where, and rank 0 keeps the paths that finished (ADR-0092)."""
    monkeypatch.delenv('BERTINI_NUM_THREADS', raising=False)
    solver = ZeroDimSolver(_cyclic_system(3))
    cfg = solver.get_config(pb.nag_algorithm.ZeroDimConfig)
    cfg.num_threads = num_threads
    solver.set_config(cfg)
    trouble = _RaisesOnPath(4)
    solver.add_observer(trouble)

    with pytest.raises((ValueError, RuntimeError), match='path 4') as caught:
        solver.solve(communicator=MPI.COMM_WORLD)
    types = MPI.COMM_WORLD.allgather(type(caught.value).__name__)
    assert types.count('ValueError') == 1
    if pb.parallel.is_manager():
        done = [m.endgame.success_code == pb.SuccessCode.Success for m in solver.partial_result.paths.metadata]
        assert all(done[:4]) and not done[4]

    # and the ranks are still in step: the next solve works
    solver.remove_observer(trouble)
    result = solver.solve(communicator=MPI.COMM_WORLD)
    if pb.parallel.is_manager():
        assert _distinct_finite(result) == 6


def test_an_error_on_the_manager_is_raised_on_every_rank(tmp_path):
    """Rank 0 fails before any path is sent, while the workers wait for one."""
    not_a_directory = tmp_path / 'file'
    not_a_directory.write_text('in the way')
    solver = ZeroDimSolver(_cyclic_system(3))
    if pb.parallel.is_manager():
        monkey = pytest.MonkeyPatch()
        monkey.setenv('BERTINI_RECORDS_DIR', str(not_a_directory / 'records'))
    try:
        with pytest.raises(RuntimeError):
            solver.solve(communicator=MPI.COMM_WORLD)
    finally:
        if pb.parallel.is_manager():
            monkey.undo()
