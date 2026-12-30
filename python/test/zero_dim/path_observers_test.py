# This file is part of Bertini 2.
#
# python/test/zero_dim/path_observers_test.py is free software: you can redistribute it and/or modify
# it under the terms of the GNU General Public License as published by
# the Free Software Foundation, either version 3 of the License, or
# (at your option) any later version.
#
# python/test/zero_dim/path_observers_test.py is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
# GNU General Public License for more details.
#
# You should have received a copy of the GNU General Public License
# along with python/test/zero_dim/path_observers_test.py.  If not, see <http://www.gnu.org/licenses/>.
#
#  Copyright(C) Bertini2 Development Team
#
#  See <http://www.gnu.org/licenses/> for a copy of the license,
#  as well as COPYING.  Bertini2 is provided with permitted
#  additional terms in the b2/licenses/ directory.

"""Observers on each path: observe_paths, observer_types, event_types and result.paths (ADR-0095).

An observer asked for on each path hears its path, and only its path, and is stored with it,
whatever number of threads the solve uses.  One that is not there is never given as an empty one.
"""

import numpy as np
import pytest

import bertini as pb
from bertini import ZeroDimSolver
from bertini.nag_algorithm import RecordsConfig

THREADS = [1, 4]


def _cyclic(n):
    x = [pb.Variable('x{}'.format(i)) for i in range(n)]
    w = x + x
    system = pb.System()
    for length in range(1, n):
        system.add_function(np.sum([np.prod(w[start:start + length]) for start in range(n)]))
    system.add_function(np.prod(x) - 1)
    system.add_variable_group(pb.VariableGroup(x))
    return system


def _solver(num_threads, monkeypatch, endgame='cauchy', seed=7):
    """cyclic-4: 24 paths, singular endpoints, precision that moves."""
    pb.random.set_random_seed(seed)
    solver = ZeroDimSolver(_cyclic(4), mptype='adaptive', endgame=endgame, startsystem='binomial')
    cfg = solver.get_config(pb.nag_algorithm.ZeroDimConfig)
    cfg.num_threads = num_threads
    solver.set_config(cfg)
    return solver


def _step_recorder(solver):
    events = solver.event_types

    class Steps(solver.observer_types.tracker.CustomObserver):
        def __init__(self):
            super().__init__()
            self.times = []

        def Observe(self, event):
            if isinstance(event, events.SuccessfulStep):
                self.times.append(repr(event.tracker().current_time()))

    return Steps


def _event_counter(solver):
    class Count(solver.observer_types.endgame.CustomObserver):
        def __init__(self):
            super().__init__()
            self.heard = 0

        def Observe(self, event):
            self.heard += 1

    return Count


def _seen(num_threads, monkeypatch, endgame):
    solver = _solver(num_threads, monkeypatch, endgame)
    solver.observe_paths(_step_recorder(solver), name='steps')
    solver.observe_paths(_event_counter(solver), name='endgame_events')
    solver.observe_paths(solver.observer_types.SampleSequenceCollector, name='samples')
    result = solver.solve(show_progress=False)
    return [(path.index, path.observers.steps.times, path.observers.endgame_events.heard,
             path.observers.samples.num_runs(), [repr(t) for t in path.observers.samples.path_times()],
             path.metadata.pre_endgame_success_code == pb.SuccessCode.Success)
            for path in result.paths]


@pytest.mark.parametrize('endgame', ['cauchy', 'powerseries'])
def test_each_path_is_heard_the_same_on_any_number_of_threads(endgame, monkeypatch):
    serial = _seen(1, monkeypatch, endgame)
    assert len(serial) == 24
    for index, times, endgame_events, runs, sample_times, reached_the_endgame in serial:
        assert times                                        # every path took steps
        assert runs == (1 if reached_the_endgame else 0)    # one endgame run for one path, keyed by the path
        assert bool(endgame_events) == reached_the_endgame
        assert bool(sample_times) == reached_the_endgame
    assert any(reached for *_, reached in serial)

    assert _seen(4, monkeypatch, endgame) == serial


@pytest.mark.parametrize('num_threads', THREADS)
def test_a_path_has_its_path_metadata_and_observers(num_threads, monkeypatch):
    solver = _solver(num_threads, monkeypatch)
    solver.observe_paths(_step_recorder(solver), name='steps')
    assert not hasattr(solver, 'paths')     # a solver has no paths: its results do
    result = solver.solve(show_progress=False)

    paths = result.paths
    assert len(paths) == 24
    endpoints, metadata = result.paths.endpoints, result.paths.metadata
    for path in paths:
        if path.endpoint is None:
            assert endpoints[path.index] is None
        else:
            assert np.array_equal(path.endpoint, endpoints[path.index])
        assert path.metadata.path_index == path.index
        assert path.metadata.num_successful_steps == metadata[path.index].num_successful_steps
        assert path.was_tracked
        assert len(path.attempts) >= 1
        assert path.attempts[-1].observers.steps is path.observers.steps

    assert [p.index for p in paths] == list(range(24))
    assert paths[-1].index == 23
    assert [p.index for p in paths[2:5]] == [2, 3, 4]
    with pytest.raises(IndexError, match='there is no path 24'):
        paths[24]

    # the observer is the very object that watched: the same each time it is asked for, of the
    # class it was made as, and it outlives the solver and the result
    one = paths[3].observers.steps
    assert one is paths[3].observers.steps is paths[3].observers['steps']
    assert type(one).__name__ == 'Steps'
    assert 'steps' in dir(paths[3].observers)
    times = list(one.times)
    del solver, result, paths
    assert one.times == times


@pytest.mark.parametrize('num_threads', THREADS)
def test_which_paths_and_whether_to_store_are_the_solvers(num_threads, monkeypatch):
    solver = _solver(num_threads, monkeypatch)
    Steps = _step_recorder(solver)
    solver.observe_paths(Steps, name='two', paths=[3, 17])
    solver.observe_paths(Steps, name='even', paths=lambda index: index % 2 == 0)

    made = []
    def make_and_note():
        made.append(Steps())
        return made[-1]
    solver.observe_paths(make_and_note, name='unstored', store=False)
    assert len(made) == 1       # made once when asked for, to check the request; that one watches the first path

    result = solver.solve(show_progress=False)

    assert result.paths[3].observers.two.times and result.paths[17].observers.two.times
    with pytest.raises(pb.InvalidOperation, match="path 5 was not selected for observer 'two'"):
        result.paths[5].observers.two
    assert result.paths[4].observers.even.times
    with pytest.raises(pb.InvalidOperation, match="path 5 was not selected for observer 'even'"):
        result.paths[5].observers.even

    assert len(made) == 24 and all(observer.times for observer in made)     # each heard a path
    with pytest.raises(pb.InvalidOperation, match="observer 'unstored' is not stored"):
        result.paths[3].observers.unstored

    with pytest.raises(AttributeError, match="no observer named 'nobody'.*there are: two, even, unstored"):
        result.paths[3].observers.nobody

    # a result keeps what its solve was asked to observe; the next solve is asked for less
    solver.stop_observing_paths('two')
    assert result.paths[3].observers.two.times
    with pytest.raises(AttributeError, match="no observer named 'two'"):
        solver.solve(show_progress=False).paths[3].observers.two
    with pytest.raises(pb.InvalidArgument):
        solver.stop_observing_paths('two')


@pytest.mark.parametrize('num_threads', THREADS)
def test_on_path_complete_gets_each_finished_path_and_the_observer_is_then_released(num_threads, monkeypatch):
    solver = _solver(num_threads, monkeypatch)
    Steps = _step_recorder(solver)
    seen = {}

    def keep_the_count(path):
        assert path.metadata.path_index == path.index
        seen[path.index] = len(path.observers.streamed.times)

    solver.observe_paths(Steps, name='streamed', on_path_complete=keep_the_count)
    solver.observe_paths(Steps, name='stored')
    result = solver.solve(show_progress=False)

    assert seen == {path.index: len(path.observers.stored.times) for path in result.paths}
    with pytest.raises(pb.InvalidOperation, match="'streamed' for path 3 was given to its on_path_complete function and released"):
        result.paths[3].observers.streamed


@pytest.mark.parametrize('num_threads', THREADS)
def test_a_path_given_to_on_path_complete_is_good_only_during_the_call(num_threads, monkeypatch):
    solver = _solver(num_threads, monkeypatch)
    kept = []
    solver.observe_paths(_step_recorder(solver), name='streamed', on_path_complete=kept.append)
    result = solver.solve(show_progress=False)

    assert sorted(path.index for path in kept) == list(range(24))
    with pytest.raises(RuntimeError, match='on_path_complete function, which has returned'):
        kept[0].metadata
    assert result.paths[kept[0].index].metadata.path_index == kept[0].index


@pytest.mark.parametrize('num_threads', THREADS)
def test_an_error_in_on_path_complete_or_in_a_paths_observer_is_raised_by_solve(num_threads, monkeypatch):
    solver = _solver(num_threads, monkeypatch)
    Steps = _step_recorder(solver)

    calls = []
    def fails_on_the_fifth(path):
        calls.append(path.index)
        if len(calls) == 5:
            raise KeyError('from on_path_complete')

    solver.observe_paths(Steps, name='streamed', on_path_complete=fails_on_the_fifth)
    with pytest.raises(KeyError, match='from on_path_complete'):
        solver.solve(show_progress=False)
    solver.stop_observing_paths('streamed')

    class Raises(solver.observer_types.tracker.CustomObserver):
        def Observe(self, event):
            raise ValueError('from the observer of a path')

    solver.observe_paths(Raises, name='trouble', paths=[6])
    with pytest.raises(ValueError, match='from the observer of a path'):
        solver.solve(show_progress=False)
    solver.stop_observing_paths('trouble')

    # the trackers were left as found, and the solver solves again
    solver.observe_paths(Steps, name='steps')
    result = solver.solve(show_progress=False)
    assert all(path.observers.steps.times for path in result.paths)


def test_a_request_that_cannot_work_is_refused_when_made(monkeypatch):
    solver = _solver(1, monkeypatch)
    Steps = _step_recorder(solver)

    with pytest.raises(TypeError, match=r"give it the class.*observe_paths\(Steps, name='made'\)"):
        solver.observe_paths(Steps(), name='made')
    with pytest.raises(TypeError, match='needs an observer class'):
        solver.observe_paths(17, name='number')
    with pytest.raises(TypeError, match='what it makes is not an observer'):
        solver.observe_paths(lambda: 'a string', name='string')
    with pytest.raises(TypeError):
        solver.observe_paths(Steps)                     # the name is required
    with pytest.raises(TypeError):
        solver.observe_paths(Steps, 'positional')       # and said by name

    solver.observe_paths(Steps, name='steps')
    with pytest.raises(pb.InvalidArgument, match="already an observer named 'steps'"):
        solver.observe_paths(Steps, name='steps')
    with pytest.raises(pb.InvalidArgument, match='cannot be combined with store = false'):
        solver.observe_paths(Steps, name='both', store=False, on_path_complete=lambda path: None)

    # an observer of another kind of tracker or endgame observes nothing in this solver
    with pytest.raises(TypeError, match="observer 'other' observes"):
        solver.observe_paths(pb.endgame.observers.double_pseg.SampleSequenceCollector, name='other')
    with pytest.raises(TypeError, match="observer 'other' observes"):
        solver.observe_paths(pb.tracking.observers.double.CustomObserver, name='other')

    assert dir(solver.solve(show_progress=False).paths[0].observers) == ['steps']


def test_observer_types_and_event_types_are_those_of_the_object_and_apart(monkeypatch):
    solver = _solver(1, monkeypatch)
    observers, events = solver.observer_types, solver.event_types

    assert observers.SampleSequenceCollector is pb.endgame.observers.amp_cauchy.SampleSequenceCollector
    assert observers.PathDataCollector is pb.tracking.observers.amp.PathDataCollector
    assert observers.tracker.CustomObserver is pb.tracking.observers.amp.CustomObserver
    assert observers.endgame.CustomObserver is pb.endgame.observers.amp_cauchy.CustomObserver
    with pytest.raises(AttributeError, match='both the tracker and the endgame.*observer_types.tracker.CustomObserver'):
        observers.CustomObserver
    with pytest.raises(AttributeError, match="no observer type 'Misspelled'"):
        observers.Misspelled

    assert events.SuccessfulStep is pb.tracking.observers.amp.SuccessfulStep
    # an event is not an observer type, and an observer is not an event type
    with pytest.raises(AttributeError, match="no observer type 'SuccessfulStep'"):
        observers.SuccessfulStep
    with pytest.raises(AttributeError, match="no event type 'PathDataCollector'"):
        events.PathDataCollector
    assert 'SuccessfulStep' in dir(events) and 'SuccessfulStep' not in dir(observers)

    # a tracker and an endgame have their own
    tracker, endgame = solver.get_tracker(), solver.get_endgame()
    assert tracker.observer_types.CustomObserver is observers.tracker.CustomObserver
    assert endgame.observer_types.CustomObserver is observers.endgame.CustomObserver
    assert tracker.event_types.SuccessfulStep is events.SuccessfulStep
    assert 'SampleSequenceCollector' not in dir(tracker.observer_types)

    # and they follow the solver's kind
    pb.random.set_random_seed(7)
    double = ZeroDimSolver(_cyclic(3), mptype='double', endgame='powerseries')
    assert double.observer_types.SampleSequenceCollector is pb.endgame.observers.double_pseg.SampleSequenceCollector
    assert double.event_types.SuccessfulStep is pb.tracking.observers.double.SuccessfulStep


def test_a_recalled_path_was_not_watched_and_says_so(tmp_path, monkeypatch):
    """Asking for observers does not change what is recalled; the recall policy decides."""
    def solve(recall):
        solver = _solver(1, monkeypatch)
        solver.record_to(str(tmp_path / 'records'))
        cfg = solver.get_config(RecordsConfig)
        cfg.recall = recall
        solver.set_config(cfg)
        solver.observe_paths(_step_recorder(solver), name='steps')
        return solver.solve(show_progress=False)

    first = solve(recall=True)
    assert all(path.was_tracked and path.observers.steps.times for path in first.paths)

    recalled = solve(recall=True)
    recalled_paths = [path for path in recalled.paths if not path.was_tracked]
    assert recalled_paths                       # most paths are recalled (a failed one is tracked again)
    with pytest.raises(pb.InvalidOperation, match='was not tracked in this solve.*recalled from records'):
        recalled_paths[0].observers.steps

    tracked_again = solve(recall=False)
    assert all(path.was_tracked and path.observers.steps.times for path in tracked_again.paths)


def test_a_path_the_solve_was_not_asked_for_was_not_watched(monkeypatch):
    solver = _solver(1, monkeypatch)
    solver.observe_paths(_step_recorder(solver), name='steps')
    solver.set_paths_to_track([17])
    result = solver.solve(show_progress=False)
    assert result.paths[17].observers.steps.times
    assert not result.paths[3].was_tracked
    with pytest.raises(pb.InvalidOperation, match='path 3 was not tracked'):
        result.paths[3].observers.steps


@pytest.mark.parametrize('num_threads', THREADS)
def test_the_path_data_collector_records_what_the_tracker_reports(num_threads, monkeypatch):
    """PathDataCollector records in C++.  It holds, in double precision, what a Python observer
    reads from the tracker at the same events."""
    solver = _solver(num_threads, monkeypatch)
    events = solver.event_types

    class InPython(solver.observer_types.tracker.CustomObserver):
        def __init__(self):
            super().__init__()
            self.times, self.points, self.diagnostics = [], [], []

        def Observe(self, event):
            first_start = isinstance(event, events.TrackingStarted) and not self.times
            if not (first_start or isinstance(event, events.SuccessfulStep)):
                return
            tracker = event.tracker()
            self.times.append(complex(tracker.time_on_path()))   # t, also on the Cauchy endgame's circles (ADR-0098)
            self.points.append([complex(z) for z in tracker.current_point()])
            self.diagnostics.append([abs(self.times[-1]), float(tracker.latest_condition_number()),
                                     float(tracker.precision), float(tracker.current_stepsize())])

    Collector = solver.observer_types.PathDataCollector
    solver.observe_paths(InPython, name='python')
    solver.observe_paths(Collector, name='internal')
    solver.observe_paths(lambda: Collector(coordinates='user'), name='user')
    result = solver.solve(show_progress=False)

    target = result.target_system
    for path in result.paths:
        python, internal, user = path.observers.python, path.observers.internal, path.observers.user
        assert len(internal) == len(python.times) > 0
        assert internal.coordinates == 'internal' and user.coordinates == 'user'
        assert internal.times().shape == (len(internal),) and internal.times().dtype == np.complex128
        assert internal.points().shape == (len(internal), 5)       # four variables and the homogenizing coordinate
        assert internal.diagnostics().shape == (len(internal), 4)
        assert np.array_equal(internal.times(), np.array(python.times))
        assert np.array_equal(internal.points(), np.array(python.points))
        assert np.array_equal(internal.diagnostics(), np.array(python.diagnostics))

        # in your coordinates: the same steps, each point dehomogenized
        assert user.points().shape == (len(internal), 4)
        assert np.array_equal(user.times(), internal.times())
        by_hand = internal.points()[:, 1:] / internal.points()[:, 0:1]
        assert np.allclose(user.points(), by_hand, rtol=1e-12, atol=0)
        some = len(internal) // 2
        assert np.allclose(user.points()[some],
                           [complex(v) for v in target.dehomogenize_point(internal.points()[some])], rtol=1e-12, atol=0)

    with pytest.raises(ValueError, match="'internal' or 'user'"):
        Collector(coordinates='affine')


def _log_of_path_17(num_threads, monkeypatch, endgame):
    solver = _solver(num_threads, monkeypatch, endgame)
    assert solver.observer_types.EventLog is pb.EventLog
    solver.observe_paths(pb.EventLog, name='log', paths=[17])
    solver.set_paths_to_track([17])
    return solver.solve(show_progress=False)


@pytest.mark.parametrize('endgame', ['cauchy', 'powerseries'])
def test_the_event_log_of_one_path_run_alone(endgame, monkeypatch):
    """The tool for a path that misbehaves: run it alone, and read everything it did."""
    result = _log_of_path_17(1, monkeypatch, endgame)
    path = result.paths[17]
    log = path.observers.log
    assert path.metadata.endgame_success_code == pb.SuccessCode.Success

    # it heard the tracker and the endgame, in the order things happened, and every event by name
    assert {entry.source for entry in log.entries} == {'tracker', 'endgame'}
    assert 'AnyEvent' not in log.names()
    assert log.names()[0] == 'Initializing' and log.entries[0].source == 'tracker'
    assert log.entries[0].note == 'from t = (1+0j) to t = (0.1+0j)'       # the track to the endgame boundary
    assert log.names()[-1] == 'TrackingEnded' or 'Converged' in log.names()[-3:]

    (endgame_begins, _), = log.where('Initializing', source='endgame')      # one endgame run, after the first track
    first_track_ends = log.where('TrackingEnded')[0][0]
    assert first_track_ends < endgame_begins
    assert all(entry.source == 'tracker' for entry in log.entries[:endgame_begins])
    assert abs(log.entries[first_track_ends].time - 0.1) < 1e-12            # the boundary

    assert log.count('Converged') == 1
    converged = log.where('Converged')[0][1]
    assert converged.note.startswith('cycle number {}, approximate error'.format(path.metadata.cycle_number))
    assert log.count('SuccessfulStep') == path.metadata.num_successful_steps
    assert log.count('FailedStep') == path.metadata.num_failed_steps
    if endgame == 'cauchy':
        assert log.count('ClosedLoop') >= 1 and log.count('CircleAdvanced') >= 3

    # a tracker's entry has the tracker's time, precision and step size; an endgame's has its time
    step = log.where('SuccessfulStep')[0][1]
    assert step.precision >= 16 and step.stepsize > 0 and 0 < abs(step.time) < 1
    assert log.where('ComputedSamplePoint')[0][1].precision is None

    assert dict(log.summary())['SuccessfulStep'] == log.count('SuccessfulStep')
    text = str(log)
    assert len(text.splitlines()) == len(log) + 1
    assert 'tracker' in text and 'endgame' in text and 'Converged' in text
    assert len(log.format(first=0, last=5).splitlines()) == 6
    assert repr(log) == '<EventLog: {} events>'.format(len(log))

    # only the path asked for has one
    with pytest.raises(pb.InvalidOperation, match='path 3 was not selected'):
        result.paths[3].observers.log

    # run alone on four threads, the path did the same
    again = _log_of_path_17(4, monkeypatch, endgame).paths[17].observers.log
    assert again.entries == log.entries


def test_an_event_log_on_a_tracker_run_by_hand():
    from bertini.multiprec import complex_mp
    from bertini.tracking import amp_config_from
    y, t = pb.Variable('y'), pb.Variable('t')
    homotopy = pb.System()
    group = pb.VariableGroup()
    group.append(y)
    homotopy.add_function(y - t)
    homotopy.add_path_variable(t)
    homotopy.add_variable_group(group)
    tracker = pb.AMPTracker(homotopy)
    tracker.setup(pb.Predictor.Euler, 1e-5, 1e5, pb.tracking.SteppingConfig(), pb.tracking.NewtonConfig())
    tracker.precision_setup(amp_config_from(homotopy))

    log = pb.EventLog()
    tracker.add_observer(log)
    end = np.zeros(1, dtype=complex_mp)
    tracker.track_path(end, complex_mp(1), complex_mp(0), np.array([complex_mp(1)]))
    tracker.remove_observer(log)

    assert abs(complex(end[0])) < 1e-4
    assert log.names()[0] == 'Initializing' and log.names()[-1] == 'TrackingEnded'
    assert log.entries[0].note == 'from t = (1+0j) to t = 0j'
    assert {entry.source for entry in log.entries} == {'tracker'}
    assert log.count('SuccessfulStep') >= 1
    assert log.entries[-1].time == 0
