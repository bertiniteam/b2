"""An error during a solve (bertiniteam/b2#552, #553; ADR-0092).

A numerical error on one path ends that path.  Any other error, such as an observer's exception,
stops the solve and is raised by solve() with its own type and message, and the paths that finished
are kept in the solver's partial_result.  Both hold on any number of threads: an exception on a worker thread used to end the
process.
"""
import traceback

import numpy as np
import pytest

import bertini as pb
from bertini import ZeroDimSolver
from bertini.nag_algorithm import HomotopySolver, ZeroDimConfig

THREADS = [1, 4]
Code = pb.SuccessCode


@pytest.fixture(autouse=True)
def _threads_come_from_the_solver(monkeypatch):
    monkeypatch.delenv('BERTINI_NUM_THREADS', raising=False)


def _with_threads(solver, num_threads):
    cfg = solver.get_config(ZeroDimConfig)
    cfg.num_threads = num_threads
    solver.set_config(cfg)
    return solver


def _nine_paths(num_threads):
    x, y = pb.variables(['x', 'y'])
    system = pb.System()
    system.add_variable_group([x, y])
    system.add_functions([x**3 - x, y**3 - y])
    return _with_threads(ZeroDimSolver(system), num_threads)


def _one_target_value_overflows(num_threads):
    """Three paths, to -5, 5 and -6.  The target also holds exp(exp(exp(exp(x)))), which is moderate
    at -5 and -6 and past the largest multiprecision number at 5, where its size cannot be taken."""
    x, t = pb.Variable('x'), pb.Variable('t')
    roots = (x + 5) * (x - 5)
    homotopy = pb.System()
    homotopy.add_path_variable(t)
    homotopy.add_variable_group(pb.VariableGroup([x]))
    homotopy.add_function(roots * (x + 6 + t))
    target = pb.System()
    target.add_variable_group(pb.VariableGroup([x]))
    target.add_function(roots * (x + 6) + pb.exp(pb.exp(pb.exp(pb.exp(x)))))
    starts = [np.array([pb.complex_mp(v)]) for v in ('-5', '5', '-7')]
    return _with_threads(HomotopySolver(homotopy, target=target, mptype='multiple'), num_threads), starts


class _Raises(pb.nag_algorithm.observers.CustomObserver):
    """Raises `error` when an event of the kind named arrives, for path `path` if that is given."""

    def __init__(self, error, kind='PathStarted', path=None):
        super().__init__()
        self.error, self.kind, self.path = error, kind, path

    def Observe(self, event):
        if type(event).__name__ == self.kind and self.path in (None, getattr(event, 'path_index', int)()):
            raise self.error


@pytest.mark.parametrize('num_threads', THREADS)
def test_a_numerical_error_fails_its_path_and_the_solve_goes_on(num_threads):
    solver, starts = _one_target_value_overflows(num_threads)
    result = solver.solve(starts, show_progress=False)

    assert [m.endgame_success_code for m in result.paths.metadata] \
        == [Code.Success, Code.NumericalError, Code.Success]
    messages = [m.error_message for m in result.paths.metadata]
    assert messages[0] == messages[2] == ''
    assert 'verflow' in messages[1]
    assert [None if p is None else len(p) for p in result.paths.endpoints] == [1, None, 1]
    assert [p.index for p in result.paths.failed] == [1]
    assert not result.was_stopped_early
    assert solver.partial_result is None

    report = result.report
    assert report.num_failed == 1
    assert report.failures_by_reason == {Code.NumericalError: 1}
    assert report.numerical_errors == {messages[1]: 1}
    assert messages[1] in str(report)


def test_a_numerical_error_is_recorded_and_recalled(tmp_path):
    first, starts = _one_target_value_overflows(1)
    first.record_to(str(tmp_path / 'records'))
    pb.random.set_random_seed(1)
    first_result = first.solve(starts, show_progress=False)
    again, starts = _one_target_value_overflows(1)
    again.record_to(str(tmp_path / 'records'))
    pb.random.set_random_seed(1)
    again_result = again.solve(starts, show_progress=False)

    assert again_result.num_paths_recalled == 3
    message = list(again_result.paths.metadata)[1].error_message
    assert message and message == list(first_result.paths.metadata)[1].error_message


@pytest.mark.parametrize('num_threads', THREADS)
@pytest.mark.parametrize('error', [ValueError('from the observer'), KeyError('k'), KeyboardInterrupt(),
                                   OverflowError('a Python one')], ids=lambda e: type(e).__name__)
def test_an_observers_exception_is_raised_by_solve(num_threads, error):
    """The very object, so its type, message and traceback; whatever its type, it is not the path's."""
    solver = _nine_paths(num_threads)
    solver.add_observer(_Raises(error))
    with pytest.raises(type(error)) as caught:
        solver.solve(show_progress=False)
    assert caught.value is error
    assert 'Observe' in [frame.name for frame in traceback.extract_tb(caught.value.__traceback__)]


@pytest.mark.parametrize('num_threads', THREADS)
def test_finished_paths_are_kept_when_an_observer_raises(num_threads):
    solver = _nine_paths(num_threads)
    trouble = _Raises(ValueError('stop here'), path=4)
    solver.add_observer(trouble)
    with pytest.raises(ValueError, match='stop here'):
        solver.solve(show_progress=False)

    partial = solver.partial_result
    metadata = list(partial.paths.metadata)
    assert all(m.endgame_success_code == Code.Success for m in metadata[:4])
    assert metadata[4].pre_endgame_success_code == Code.ExternallyTerminated
    assert len(partial.solutions) >= 4
    assert partial.was_stopped_early

    solver.remove_observer(trouble)
    result = solver.solve(show_progress=False)
    assert len(result.solutions) == 9
    assert not result.was_stopped_early
    assert solver.partial_result is None            # the next solve began by dropping it
    assert partial.was_stopped_early              # and the partial result is its own


@pytest.mark.parametrize('num_threads', THREADS)
def test_the_error_raised_is_the_one_on_the_earliest_path(num_threads):
    class RaisesFromPathThree(pb.nag_algorithm.observers.CustomObserver):
        def Observe(self, event):
            if type(event).__name__ == 'PathStarted' and event.path_index() >= 3:
                raise ValueError(event.path_index())

    for _ in range(5):
        solver = _nine_paths(num_threads)
        solver.add_observer(RaisesFromPathThree())
        with pytest.raises(ValueError) as caught:
            solver.solve(show_progress=False)
        assert caught.value.args == (3,)


@pytest.mark.parametrize('num_threads', THREADS)
@pytest.mark.parametrize('kind', ['AlgorithmStarted', 'PathComplete', 'AlgorithmComplete'])
def test_an_exception_at_any_solver_event_is_raised(num_threads, kind):
    solver = _nine_paths(num_threads)
    solver.add_observer(_Raises(ValueError(kind), kind=kind))
    with pytest.raises(ValueError, match=kind):
        solver.solve(show_progress=False)


@pytest.mark.parametrize('num_threads', THREADS)
def test_an_exception_in_an_observer_of_each_paths_tracker_is_raised(num_threads):
    solver = _nine_paths(num_threads)
    solver.observe_paths(_TrackerRaises, name='raises')
    with pytest.raises(ValueError, match='tracking'):
        solver.solve(show_progress=False)


@pytest.mark.parametrize('num_threads', THREADS)
@pytest.mark.parametrize('which', ['get_tracker', 'get_endgame'])
def test_a_solve_refuses_observers_on_its_own_tracker_and_endgame(num_threads, which):
    """Only a serial solve runs its paths on the solver's own tracker and endgame, so it refuses
    on any number of threads: a script is then right everywhere or wrong everywhere (ADR-0095)."""
    solver = _nine_paths(num_threads)
    member = getattr(solver, which)()
    observer = member.observer_types.CustomObserver()
    member.add_observer(observer)
    with pytest.raises(pb.InvalidOperation, match="this solver's {} has observers attached.*observe_paths".format(which[4:])):
        solver.solve(show_progress=False)
    assert solver.partial_result is None or all(
        m.pre_endgame_success_code == Code.NeverStarted
        for m in solver.partial_result.paths.metadata)     # no path ran

    member.remove_observer(observer)
    result = solver.solve(show_progress=False)
    assert all(m.endgame_success_code == Code.Success for m in result.paths.metadata)


class _TrackerRaises(pb.tracking.observers.amp.CustomObserver):
    def Observe(self, event):
        raise ValueError('tracking')


def test_a_solve_forgets_what_the_last_one_found(monkeypatch):
    """A path the second solve does not reach used to show the first one's result."""
    monkeypatch.setenv('BERTINI_RECORDS_DIR', 'none')    # or the finished paths would be recalled
    solver = _nine_paths(1)
    solver.solve(show_progress=False)
    solver.add_observer(_Raises(ValueError('at once'), path=0))
    with pytest.raises(ValueError):
        solver.solve(show_progress=False)
    partial = solver.partial_result
    assert len(partial.solutions) == 0
    assert partial.num_paths_never_started == 8
