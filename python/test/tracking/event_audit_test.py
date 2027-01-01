# This file is part of Bertini 2.
#
# python/test/tracking/event_audit_test.py is free software: you can redistribute it and/or modify
# it under the terms of the GNU General Public License as published by
# the Free Software Foundation, either version 3 of the License, or
# (at your option) any later version.
#
# python/test/tracking/event_audit_test.py is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
# GNU General Public License for more details.
#
# You should have received a copy of the GNU General Public License
# along with python/test/tracking/event_audit_test.py.  If not, see <http://www.gnu.org/licenses/>.
#
#  Copyright(C) Bertini2 Development Team
#
#  See <http://www.gnu.org/licenses/> for a copy of the license,
#  as well as COPYING.  Bertini2 is provided with permitted
#  additional terms in the b2/licenses/ directory.

"""Every event a solve emits has a name in Python, and its data can be read (#361, #530).

An event whose C++ type has no Python class reaches a Python observer as a bare ``AnyEvent``, which
it cannot tell from any other event.  Every endgame event used to arrive that way, and so did the
tracker's Initializing, NewStep, SuccessfulPredict and SuccessfulCorrect.
"""

import collections

import numpy as np
import pytest

import bertini as pb
from bertini import ZeroDimSolver
from bertini._pybertini.detail import AnyEvent

FLAVORS = [(mptype, endgame) for mptype in ('adaptive', 'double', 'multiple')
           for endgame in ('cauchy', 'powerseries')]


def _cyclic(n):
    x = [pb.Variable('x{}'.format(i)) for i in range(n)]
    w = x + x
    system = pb.System()
    for length in range(1, n):
        system.add_function(np.sum([np.prod(w[start:start + length]) for start in range(n)]))
    system.add_function(np.prod(x) - 1)
    system.add_variable_group(pb.VariableGroup(x))
    return system


def _hear(mptype, endgame, system=None):
    """Solve with a Python observer on each path's tracker and endgame; the names of what they
    heard, the solver, and the result of the solve."""
    pb.random.set_random_seed(7)
    solver = ZeroDimSolver(system or _cyclic(4), mptype=mptype, endgame=endgame, startsystem='binomial')
    cfg = solver.get_config(pb.nag_algorithm.ZeroDimConfig)
    cfg.num_threads = 1
    solver.set_config(cfg)

    heard = {'tracker': collections.Counter(), 'endgame': collections.Counter()}

    def counter(kind):
        class Count(getattr(solver.observer_types, kind).CustomObserver):
            def Observe(self, event):
                heard[kind][type(event)] += 1
        return Count

    solver.observe_paths(counter('tracker'), name='tracker events', store=False)
    solver.observe_paths(counter('endgame'), name='endgame events', store=False)
    result = solver.solve(show_progress=False)
    return heard, solver, result


@pytest.mark.parametrize('mptype,endgame', FLAVORS)
def test_no_event_of_a_solve_is_nameless(mptype, endgame):
    heard, solver, _ = _hear(mptype, endgame)
    for kind in ('tracker', 'endgame'):
        assert heard[kind], 'the {} observers heard nothing'.format(kind)
        nameless = {cls.__name__: count for cls, count in heard[kind].items() if cls is AnyEvent}
        assert not nameless, '{} events reached Python as a bare AnyEvent: {}'.format(kind, nameless)

        # and each can be told by the name event_types gives for this solver's kind
        event_types = getattr(solver.event_types, kind)
        named = {getattr(event_types, name) for name in dir(event_types) if not name.startswith('_')}
        for cls in heard[kind]:
            assert any(issubclass(cls, known) for known in named if isinstance(known, type) and known is not AnyEvent), cls


@pytest.mark.parametrize('mptype,endgame', FLAVORS)
def test_the_events_every_solve_emits_are_heard_by_name(mptype, endgame):
    heard, solver, result = _hear(mptype, endgame)
    tracker_events, endgame_events = solver.event_types.tracker, solver.event_types.endgame

    def count(kind, event_type):
        return sum(n for cls, n in heard[kind].items() if issubclass(cls, event_type))

    for name in ('Initializing', 'TrackingStarted', 'NewStep', 'SuccessfulPredict', 'SuccessfulCorrect',
                 'SuccessfulStep', 'TrackingEnded'):
        assert count('tracker', getattr(tracker_events, name)) > 0, name
    # a step that succeeded was predicted and corrected first
    assert count('tracker', tracker_events.SuccessfulStep) <= count('tracker', tracker_events.SuccessfulCorrect) \
        <= count('tracker', tracker_events.SuccessfulPredict) <= count('tracker', tracker_events.NewStep)

    for name in ('Initializing', 'ComputedSamplePoint', 'ApproximatedRoot', 'Converged'):
        assert count('endgame', getattr(endgame_events, name)) > 0, name
    # one run of the endgame for each path that reached it, and no more than one ending each
    runs = count('endgame', endgame_events.Initializing)
    reached = sum(m.pre_endgame.success_code == pb.SuccessCode.Success for m in result.paths.metadata)
    assert runs == reached
    assert count('endgame', endgame_events.Converged) <= runs
    if endgame == 'cauchy':
        assert count('endgame', endgame_events.CircleAdvanced) > 0
        # an arc is announced before it is tracked, and advanced only if tracking it succeeded
        assert count('endgame', endgame_events.CircleArcStarted) >= count('endgame', endgame_events.CircleAdvanced)
        assert count('endgame', endgame_events.ClosedLoop) > 0


@pytest.mark.parametrize('mptype,endgame', FLAVORS)
def test_an_events_data_can_be_read(mptype, endgame):
    pb.random.set_random_seed(7)
    solver = ZeroDimSolver(_cyclic(3), mptype=mptype, endgame=endgame, startsystem='binomial')
    tracker_events, endgame_events = solver.event_types.tracker, solver.event_types.endgame
    num_internal = 4        # three variables and the homogenizing coordinate

    class ReadsTracker(solver.observer_types.tracker.CustomObserver):
        def __init__(self):
            super().__init__()
            self.starts, self.predicted, self.corrected = [], 0, 0

        def Observe(self, event):
            if isinstance(event, tracker_events.Initializing):
                assert len(event.start_point()) == num_internal
                self.starts.append((complex(event.start_time()), complex(event.end_time())))
            elif isinstance(event, tracker_events.SuccessfulPredict):
                assert len(event.resulting_point()) == num_internal
                self.predicted += 1
            elif isinstance(event, tracker_events.SuccessfulCorrect):
                assert len(event.resulting_point()) == num_internal
                assert event.tracker().current_time() is not None
                self.corrected += 1

    class ReadsEndgame(solver.observer_types.endgame.CustomObserver):
        def __init__(self):
            super().__init__()
            self.sample_times, self.cycle_numbers, self.converged_to = [], [], None
            self.recomputed = False

        def Observe(self, event):
            if isinstance(event, endgame_events.ComputedSamplePoint):
                assert len(event.new_sample()) == num_internal
                self.sample_times.append(abs(complex(event.new_time())))
            elif isinstance(event, endgame_events.SamplesRecomputedAtHigherPrecision):
                # an adaptive endgame found it needed more precision before its first approximation,
                # and tracks its samples again from the boundary: the ones it announced are superseded
                self.sample_times.clear()
                self.recomputed = True
            elif isinstance(event, endgame_events.ApproximatedRoot):
                self.cycle_numbers.append(event.endgame().cycle_number())
            elif isinstance(event, endgame_events.Converged):
                self.converged_to = np.array([complex(v) for v in event.endgame().final_approximation()])

    solver.observe_paths(ReadsTracker, name='tracker')
    solver.observe_paths(ReadsEndgame, name='endgame')
    result = solver.solve(show_progress=False)

    for path in result.paths:
        tracker, eg = path.observers.tracker, path.observers.endgame
        assert tracker.starts and tracker.starts[0][0] == 1        # the first track starts at t = 1
        assert tracker.predicted >= tracker.corrected > 0
        if path.metadata.endgame.success_code != pb.SuccessCode.Success:
            continue
        assert eg.sample_times == sorted(eg.sample_times, reverse=True)     # toward the target time
        assert eg.cycle_numbers and all(c >= 1 for c in eg.cycle_numbers)
        assert eg.cycle_numbers[-1] == path.metadata.endgame.cycle_number
        # what the endgame converged to is the path's endpoint, before it is put in your coordinates:
        # the same point of projective space.  The endgame works on the conjugate patch at the path's
        # boundary point, and the endpoint is handed back on the system's own patch (ADR-0109), so the
        # two are multiples of each other.
        internal = np.array([complex(v) for v in path.endpoint_internal_coordinates])
        scale = np.vdot(eg.converged_to, internal) / np.vdot(eg.converged_to, eg.converged_to)
        assert np.allclose(scale * eg.converged_to, internal)
    if mptype != 'adaptive':
        assert not any(path.observers.endgame.recomputed for path in result.paths)   # only an adaptive endgame does


@pytest.mark.parametrize('mptype', ['double', 'adaptive'])
def test_a_corrector_that_does_not_converge_says_so(mptype):
    """Newton's running out of iterations in the corrector is CorrectorFailedToConverge, and a
    matrix-solve failure only a Jacobian that could not be factored (#647).  On this path of
    x^2 + 1 the Jacobian is fine, and the corrector's failures were all announced as
    CorrectorMatrixSolveFailure."""
    x = pb.Variable('x')
    system = pb.System()
    system.add_variable_group(pb.VariableGroup([x]))
    system.add_function(x * x + 1)

    pb.random.set_random_seed(14)      # a seed whose paths have a step whose corrector runs out of iterations
    solver = ZeroDimSolver(system, mptype=mptype, num_threads=1)
    solver.observe_paths(pb.EventLog, name='log')
    result = solver.solve(show_progress=False)

    logs = [path.observers.log for path in result.paths]
    assert sum(log.count('CorrectorFailedToConverge') for log in logs) > 0
    assert sum(log.count('CorrectorMatrixSolveFailure') for log in logs) == 0
    assert issubclass(solver.event_types.tracker.CorrectorFailedToConverge, solver.event_types.tracker.TrackingEvent)
    assert not issubclass(solver.event_types.tracker.CorrectorFailedToConverge,
                          solver.event_types.tracker.MatrixSolveFailure)


def test_event_types_of_the_tracker_and_the_endgame_are_apart():
    pb.random.set_random_seed(7)
    solver = ZeroDimSolver(_cyclic(3), mptype='adaptive', endgame='cauchy')
    events = solver.event_types

    assert 'Converged' in dir(events.endgame) and 'Converged' not in dir(events.tracker)
    assert events.Converged is events.endgame.Converged              # only the endgame has one
    assert events.SuccessfulStep is events.tracker.SuccessfulStep    # only the tracker has one
    for shared in ('Initializing', 'PrecisionChanged'):
        assert getattr(events.tracker, shared) is not getattr(events.endgame, shared)
        with pytest.raises(AttributeError, match='both the tracker and the endgame'):
            getattr(events, shared)
    # the classes behind one name for two number types are not offered as names of their own
    assert not [name for name in dir(events) if name.startswith('_')]
