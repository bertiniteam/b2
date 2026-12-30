"""MPI-less shared-memory threading for the ZeroDimSolver solve, exercised from Python.

The contract: a threaded solve returns the SAME solutions as a serial one, Python observers
fire safely from worker threads (the GIL is released for the C++ solve and re-acquired in the
observer trampoline), and the meta-observer per-path collection keeps working because it attaches
to event.tracker() -- the thread-local clone -- not the member tracker.

These need no MPI and no free-threaded Python, so they run on every platform's wheel.
"""

import pytest

import bertini as pb
import bertini.tracking as tk
from bertini import ZeroDimSolver, SolutionPathCollector
import pytest


def _two_cubics():
    """{x^3 - x, y^3 - y}: 9 total-degree paths, 9 finite real solutions, well separated."""
    x, y = pb.Variable('x'), pb.Variable('y')
    sys = pb.System()
    sys.add_variable_group(pb.VariableGroup([x, y]))
    sys.add_function(x**3 - x)
    sys.add_function(y**3 - y)
    return sys


def _solve_with(num_threads):
    solver = ZeroDimSolver(_two_cubics(), mptype='amp')
    cfg = solver.get_config(pb.nag_algorithm.ZeroDimConfig)
    cfg.num_threads = num_threads
    solver.set_config(cfg)
    return solver.solve()


def _solution_key_set(result, tol=6):
    """A hashable, order-independent representation of the solution set."""
    keys = set()
    for v in result.paths.endpoints:
        if v is None:
            continue
        keys.add(tuple(sorted((round(complex(c).real, tol), round(complex(c).imag, tol))
                              for c in v)))
    return keys


def test_num_threads_config_roundtrips():
    solver = ZeroDimSolver(_two_cubics(), mptype='amp')
    cfg = solver.get_config(pb.nag_algorithm.ZeroDimConfig)
    assert cfg.num_threads == 0          # default: auto
    cfg.num_threads = 3
    solver.set_config(cfg)
    assert solver.get_config(pb.nag_algorithm.ZeroDimConfig).num_threads == 3


@pytest.mark.parametrize("num_threads", [2, 4, 8])
def test_threaded_matches_serial(num_threads):
    """The whole point: more threads, identical answers."""
    serial_result = _solve_with(1)
    threaded_result = _solve_with(num_threads)

    assert len(serial_result.paths.endpoints) == 9
    assert _solution_key_set(threaded_result) == _solution_key_set(serial_result)


def test_lifecycle_observer_fires_under_threads():
    """A Python observer attached to the solver sees the right event counts even though the
    per-path events fire from C++ worker threads -- proves the GIL is re-acquired (no crash) and
    notifications are serialized (no lost/garbled counts)."""
    from bertini._pybertini import nag_algorithms as nag

    solver = ZeroDimSolver(_two_cubics(), mptype='amp')
    cfg = solver.get_config(pb.nag_algorithm.ZeroDimConfig)
    cfg.num_threads = 4
    solver.set_config(cfg)

    starts, completes, begins = [], [], []

    class Lifecycle(nag.observers.CustomObserver):
        def Observe(self, e):
            if isinstance(e, nag.observers.AlgorithmStarted):
                starts.append(1)
            elif isinstance(e, nag.observers.AlgorithmComplete):
                completes.append(1)
            elif isinstance(e, nag.observers.PathStarted):
                begins.append(e.path_index())

    solver.add_observer(Lifecycle())
    solver.solve()

    assert len(starts) == 1
    assert len(completes) == 1
    assert len(begins) == 9                     # one per path, none lost to a race
    assert sorted(begins) == list(range(9))     # every index exactly once


def test_event_tracker_is_attachable_and_distinct_under_threads():
    """event.tracker() returns a concrete, attachable tracker; under threads it is NOT the
    solver's member tracker (it's the thread-local clone)."""
    from bertini._pybertini import nag_algorithms as nag

    solver = ZeroDimSolver(_two_cubics(), mptype='amp')
    cfg = solver.get_config(pb.nag_algorithm.ZeroDimConfig)
    cfg.num_threads = 4
    solver.set_config(cfg)

    member = solver.get_tracker()
    saw_member = []
    have_observers_attr = []

    class Probe(nag.observers.CustomObserver):
        def Observe(self, e):
            if isinstance(e, nag.observers.PathStarted):
                t = e.tracker()
                have_observers_attr.append(hasattr(t, "add_observer") and hasattr(t, "observers"))
                # identity by the underlying C++ object: boost.python compares by pointer
                saw_member.append(t == member)

    solver.add_observer(Probe())
    solver.solve()

    assert all(have_observers_attr)        # the concrete tracker API is present
    assert not any(saw_member)             # never the member tracker -> a clone


def _threads_that_ran_paths(num_threads):
    """Solve with `num_threads` configured; return the set of OS threads that started a path.

    A path's PathStarted event is delivered on the thread that runs the path: the calling thread in
    a serial solve, a pool worker in a threaded one."""
    import threading
    from bertini._pybertini import nag_algorithms as nag

    solver = ZeroDimSolver(_two_cubics(), mptype='amp')
    cfg = solver.get_config(pb.nag_algorithm.ZeroDimConfig)
    cfg.num_threads = num_threads
    solver.set_config(cfg)
    threads = set()

    class Probe(nag.observers.CustomObserver):
        def Observe(self, e):
            if isinstance(e, nag.observers.PathStarted):
                threads.add(threading.get_ident())

    solver.add_observer(Probe())
    solver.solve()
    return threads


def test_a_serial_config_wins_over_bertini_num_threads(monkeypatch):
    """num_threads=1 wins over BERTINI_NUM_THREADS=3 (#532, ADR-0100): every path runs on the
    calling thread."""
    import threading
    monkeypatch.setenv('BERTINI_NUM_THREADS', '3')
    assert _threads_that_ran_paths(1) == {threading.get_ident()}


def test_a_threaded_config_wins_over_bertini_num_threads_one(monkeypatch):
    """num_threads=3 wins over BERTINI_NUM_THREADS=1: the paths run on at most three pool threads,
    none of them the calling thread."""
    import threading
    monkeypatch.setenv('BERTINI_NUM_THREADS', '1')
    threads = _threads_that_ran_paths(3)
    assert threading.get_ident() not in threads
    assert 1 <= len(threads) <= 3


def test_bertini_num_threads_sets_a_solve_that_sets_nothing(monkeypatch):
    """num_threads=0, the default, follows BERTINI_NUM_THREADS: with it at 1, every path runs on
    the calling thread."""
    import threading
    monkeypatch.setenv('BERTINI_NUM_THREADS', '1')
    assert _threads_that_ran_paths(0) == {threading.get_ident()}


def test_omp_num_threads_does_not_reach_bertini(monkeypatch):
    """OMP_NUM_THREADS is numpy's (OpenBLAS's) setting, not b2's (ADR-0070): with it at 1 and
    BERTINI_NUM_THREADS unset, a solve configured for 4 threads still runs on pool threads."""
    import threading
    monkeypatch.delenv('BERTINI_NUM_THREADS', raising=False)
    monkeypatch.setenv('OMP_NUM_THREADS', '1')
    threads = _threads_that_ran_paths(4)
    assert threading.get_ident() not in threads
    assert 1 <= len(threads) <= 4


def test_solution_path_collector_under_threads():
    """The two-level meta-observer collects exactly one series per path under threading, because
    it now attaches to event.tracker() (the clone that actually runs the path).  It is deprecated
    (observe_paths replaces it), and still works until it is removed."""
    solver = ZeroDimSolver(_two_cubics(), mptype='amp')
    cfg = solver.get_config(pb.nag_algorithm.ZeroDimConfig)
    cfg.num_threads = 4
    solver.set_config(cfg)

    with pytest.warns(DeprecationWarning, match='observe_paths'):
        collector = SolutionPathCollector()
    solver.add_observer(collector)
    result = solver.solve()

    assert len(result.paths.endpoints) == 9
    assert len(collector.series) == 9                          # one per solution path
    assert sorted(p.path_index for p in collector.series) == list(range(9))
    for path in collector.series:
        assert len(path) > 0                                   # actually captured steps
