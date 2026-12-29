# This file is part of Bertini 2.
#
# python/test/parallel/test_mpi_path_observers.py is free software: you can redistribute it and/or modify
# it under the terms of the GNU General Public License as published by
# the Free Software Foundation, either version 3 of the License, or
# (at your option) any later version.
#
# python/test/parallel/test_mpi_path_observers.py is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
# GNU General Public License for more details.
#
# You should have received a copy of the GNU General Public License
# along with python/test/parallel/test_mpi_path_observers.py.  If not, see <http://www.gnu.org/licenses/>.
#
#  Copyright(C) Bertini2 Development Team
#
#  See <http://www.gnu.org/licenses/> for a copy of the license,
#  as well as COPYING.  Bertini2 is provided with permitted
#  additional terms in the b2/licenses/ directory.

"""Observers on each path, in an MPI solve (ADR-0095).

A stored observer comes back to rank 0 with its path's result, holding what a local solve gives it.
One that cannot be sent is refused before any path runs, on every rank.

Run with: mpirun -n <N> python -m pytest python/test/parallel/test_mpi_path_observers.py
With one rank these still run: a communicator of one rank is a local solve.
"""

import collections

import numpy as np
import pytest

pytest.importorskip("mpi4py")

from mpi4py import MPI
import bertini as pb

# A distributed solve needs a bertini2 built with MPI; the wheels have none (#620, ADR-0099).
if not pb.parallel.have_mpi():
    pytest.skip("this bertini2 was built without MPI", allow_module_level=True)
from bertini import ZeroDimSolver

WORLD = MPI.COMM_WORLD
SEVERAL_RANKS = WORLD.Get_size() > 1


def _cyclic(n):
    x = [pb.Variable('x{}'.format(i)) for i in range(n)]
    w = x + x
    system = pb.System()
    for length in range(1, n):
        system.add_function(np.sum([np.prod(w[start:start + length]) for start in range(n)]))
    system.add_function(np.prod(x) - 1)
    system.add_variable_group(pb.VariableGroup(x))
    return system


def _solver(num_threads):
    pb.random.set_random_seed(7)
    solver = ZeroDimSolver(_cyclic(4), mptype='adaptive', endgame='cauchy', startsystem='binomial')
    cfg = solver.get_config(pb.nag_algorithm.ZeroDimConfig)
    cfg.num_threads = num_threads
    solver.set_config(cfg)
    return solver


def _watch(solver):
    """Ask for a tracker observer and an endgame observer on each path, both written in Python."""
    events = solver.event_types

    class Steps(solver.observer_types.tracker.CustomObserver):
        def __init__(self):
            super().__init__()
            self.times = []

        def Observe(self, event):
            if isinstance(event, events.SuccessfulStep):
                self.times.append(repr(event.tracker().current_time()))

    class Count(solver.observer_types.endgame.CustomObserver):
        def __init__(self):
            super().__init__()
            self.heard = 0

        def Observe(self, event):
            self.heard += 1

    solver.observe_paths(Steps, name='steps')
    solver.observe_paths(Count, name='endgame_events')
    return Steps


def _seen(result):
    return [(path.index, path.observers.steps.times, path.observers.endgame_events.heard)
            for path in result.paths]


@pytest.fixture(autouse=True)
def _threads_come_from_the_solver(monkeypatch):
    monkeypatch.delenv('BERTINI_NUM_THREADS', raising=False)


@pytest.mark.parametrize('num_threads', [1, 2])
def test_stored_observers_come_back_to_rank_0_as_a_local_solve_leaves_them(num_threads):
    solver = _solver(num_threads)
    Steps = _watch(solver)

    heard = collections.Counter()
    class Whole(pb.nag_algorithm.observers.CustomObserver):
        def Observe(self, event):
            heard[type(event).__name__] += 1
    solver.add_observer(Whole())

    completed = {}
    solver.observe_paths(Steps, name='streamed',
                         on_path_complete=lambda path: completed.update({path.index: len(path.observers.streamed.times)}))

    result = solver.solve(communicator=WORLD)

    if not pb.parallel.is_manager():
        return

    local = _solver(1)
    _watch(local)
    local_result = local.solve(show_progress=False)
    over_mpi = _seen(result)
    assert len(over_mpi) == 24 and all(times for _, times, _ in over_mpi)
    assert over_mpi == _seen(local_result)

    # on_path_complete runs on this rank, once for each path, with the observer the worker sent
    assert completed == {index: len(times) for index, times, _ in over_mpi}
    with pytest.raises(pb.InvalidOperation, match='released'):
        result.paths[3].observers.streamed

    # this rank's own observers hear the solve, and each path as its result arrives; the paths
    # begin on other ranks
    assert heard['AlgorithmStarted'] == 1 and heard['AlgorithmComplete'] == 1
    assert heard['PathComplete'] == 24
    assert heard['PathStarted'] == (0 if SEVERAL_RANKS else 24)


@pytest.mark.parametrize('num_threads', [1, 2])
def test_b2s_own_collectors_come_back_to_rank_0_holding_what_a_local_solve_gives(num_threads):
    """PathDataCollector and SampleSequenceCollector keep what they gather in C++, and say how
    to send it; a Python class derived from one sends its own attributes too."""
    def watch(solver):
        Collector = solver.observer_types.PathDataCollector

        class Tagged(Collector):
            def __init__(self):
                super().__init__(coordinates='user')
                self.tag = 'made on a rank'

        solver.observe_paths(Collector, name='steps')
        solver.observe_paths(Tagged, name='tagged')
        solver.observe_paths(solver.observer_types.SampleSequenceCollector, name='samples')

    def seen(result):
        return [(path.index, path.observers.steps.times().tolist(), path.observers.steps.points().tolist(),
                 path.observers.steps.diagnostics().tolist(),
                 path.observers.tagged.points().tolist(), path.observers.tagged.coordinates, path.observers.tagged.tag,
                 path.observers.samples.num_runs(), [repr(t) for t in path.observers.samples.path_times()],
                 [[repr(v) for v in sample] for sample in path.observers.samples.path_samples()],
                 list(path.observers.samples.cycle_numbers()))
                for path in result.paths]

    solver = _solver(num_threads)
    watch(solver)
    result = solver.solve(communicator=WORLD)
    if not pb.parallel.is_manager():
        return

    local = _solver(1)
    watch(local)
    local_result = local.solve(show_progress=False)
    over_mpi = seen(result)
    assert len(over_mpi) == 24
    assert all(times for _, times, *_ in over_mpi)
    assert any(runs == 1 for *_, runs, _, _, _ in over_mpi)
    assert over_mpi == seen(local_result)
    assert type(result.paths[3].observers.tagged).__name__ == 'Tagged'


def test_a_stored_observer_that_cannot_be_sent_is_refused_before_any_path_runs():
    solver = _solver(1)
    # a C++ observer that does not say how to send it.  Not the GoryDetailLogger: it writes every
    # step to the console, and when this test failed pytest printed all of it, 67 MB that GitHub
    # truncated along with the failure it was reporting (#635)
    Logger = solver.observer_types.tracker.FirstPrecisionRecorder
    solver.observe_paths(Logger, name='log')

    if SEVERAL_RANKS:
        with pytest.raises(pb.InvalidOperation, match="observer 'log' is stored with its path.*cannot be sent.*store = false"):
            solver.solve(communicator=WORLD)
        if pb.parallel.is_manager():
            partial = solver.partial_result
            assert partial is None or not any(path.was_tracked for path in partial.paths)
    else:
        result = solver.solve(communicator=WORLD)
        assert result.paths[3].observers.log is not None

    # not stored, it has nowhere to travel, and every rank is still in step for the solve
    solver.stop_observing_paths('log')
    solver.observe_paths(Logger, name='log', store=False)
    _watch(solver)
    result = solver.solve(communicator=WORLD)
    if pb.parallel.is_manager():
        assert all(times for _, times, _ in _seen(result))


def test_ranks_that_ask_for_different_observers_are_all_refused():
    solver = _solver(1)
    Steps = _watch(solver)
    if pb.parallel.is_manager():
        solver.observe_paths(Steps, name='only on rank 0')

    if not SEVERAL_RANKS:
        solver.solve(communicator=WORLD)
        return

    with pytest.raises(pb.InvalidOperation) as refused:
        solver.solve(communicator=WORLD)
    messages = WORLD.allgather(str(refused.value))
    assert 'another rank cannot run this MPI solve' in messages[0]
    assert all('asked for different observers on each path than rank 0' in m for m in messages[1:])

    if pb.parallel.is_manager():
        solver.stop_observing_paths('only on rank 0')
    result = solver.solve(communicator=WORLD)
    if pb.parallel.is_manager():
        assert all(times for _, times, _ in _seen(result))


def test_an_observer_whose_state_does_not_pickle_stops_the_solve_on_every_rank():
    solver = _solver(1)

    class HoldsWhatCannotTravel(solver.observer_types.tracker.CustomObserver):
        def __init__(self):
            super().__init__()
            self.function = lambda: None        # pickle refuses a lambda

        def Observe(self, event):
            pass

    solver.observe_paths(HoldsWhatCannotTravel, name='stuck')
    if SEVERAL_RANKS:
        with pytest.raises(Exception, match='(?i)pickle'):
            solver.solve(communicator=WORLD)
    else:
        solver.solve(communicator=WORLD)        # nothing travels in a local solve

    solver.stop_observing_paths('stuck')
    _watch(solver)
    result = solver.solve(communicator=WORLD)
    if pb.parallel.is_manager():
        assert all(times for _, times, _ in _seen(result))


def test_observers_on_the_solvers_own_tracker_are_refused_on_every_rank():
    solver = _solver(1)
    tracker = solver.get_tracker()
    observer = tracker.observer_types.CustomObserver()
    tracker.add_observer(observer)
    with pytest.raises(pb.InvalidOperation, match="this solver's tracker has observers attached"):
        solver.solve(communicator=WORLD)

    tracker.remove_observer(observer)
    _watch(solver)
    result = solver.solve(communicator=WORLD)
    if pb.parallel.is_manager():
        assert all(times for _, times, _ in _seen(result))


def test_an_event_log_comes_back_from_the_rank_that_ran_its_path():
    def logged(solver):
        solver.observe_paths(pb.EventLog, name='log', paths=[3, 17])
        return solver

    solver = logged(_solver(1))
    result = solver.solve(communicator=WORLD)
    if not pb.parallel.is_manager():
        return
    local = logged(_solver(1))
    local_result = local.solve(show_progress=False)
    for index in (3, 17):
        log = result.paths[index].observers.log
        assert len(log) > 10 and log.entries == local_result.paths[index].observers.log.entries
        assert isinstance(log, pb.EventLog) and 'TrackingStarted' in str(log)
