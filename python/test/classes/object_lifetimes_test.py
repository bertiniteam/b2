"""Python objects and the C++ core agree on how long an object lives (ADR-0087).

Two rules.  An object that C++ refers to is kept alive by whatever refers to it (#510).  And C++
owns an expression node itself, never the Python object around it, because it lets go of nodes during a
solve, when Python's lock is not held (#584).

Weak references show who keeps what alive, so most of these fail cleanly.  What can only crash
runs in a process of its own.
"""

import gc
import inspect
import os
import subprocess
import sys
import textwrap
import weakref

import numpy as np
import pytest

import bertini as pb


def _dies(ref):
    gc.collect()
    return ref() is None


def _run(code, threads):
    """Run a script in its own process, so that a crash is a failure and not the end of the tests."""
    env = dict(os.environ, BERTINI_NUM_THREADS=str(threads))
    done = subprocess.run([sys.executable, '-c', textwrap.dedent(code)],
                          capture_output=True, text=True, timeout=300, env=env)
    assert done.returncode == 0, f'exit status {done.returncode}\n{done.stdout}\n{done.stderr[-2000:]}'
    return done.stdout


# ---- C++ owns nodes, not the Python objects around them ----

def _one_of_each_node():
    x = pb.Variable('lifetime_x')
    s = pb.symbolics
    return [x, x + 1, x * 2, -x, x**2, x**x, s.sqrt(x), s.exp(x), s.log(x), s.sin(x), s.cos(x), s.tan(x),
            s.asin(x), s.acos(x), s.atan(x), s.Integer(3), s.Rational(1, 2, 0, 1), s.Complex('1.5', '2'),
            s.Pi(), s.E(), pb._pybertini.function_tree.symbol.Differential(x, 'dx'), s.NamedExpression(x + 1, 'f')]


def _concrete_node_types():
    """Every node class Python knows that is not an abstract base."""
    def below(cls):
        for sub in cls.__subclasses__():
            yield sub
            yield from below(sub)
    base = next(c for c in inspect.getmro(pb.Variable) if c.__name__ == 'AbstractNode')
    abstract = {'AbstractSymbol', 'AbstractNamedSymbol', 'AbstractNumber', 'AbstractOp', 'Unary', 'Nary', 'Trig'}
    return {c.__name__ for c in below(base) if c.__module__.startswith('bertini')} - abstract


def test_the_sample_has_every_node_type():
    # a new node class has to be added to the sample, and so is held to the rule below
    assert {type(n).__name__ for n in _one_of_each_node()} == _concrete_node_types()


@pytest.mark.parametrize('which', range(len(_one_of_each_node())))
def test_cpp_holds_the_node_and_not_its_python_object(which):
    node = _one_of_each_node()[which]
    text = str(node)
    held = pb._pybertini.container.ListOfNode()
    held.append(node)

    python_object = weakref.ref(node)
    del node
    assert _dies(python_object)
    assert str(held[0]) == text


def test_solving_systems_in_a_loop_that_reuses_its_names():
    out = _run('''
        import bertini as pb, bertini.tracking
        pb.recording(False)
        for c in (2, 3, 4, 5):
            x = pb.Variable('x')
            system = pb.System()
            system.add_variable_group(pb.VariableGroup([x]))
            system.add_function((x - 1)**c)
            for seed in (1, 2):
                pb.random.set_random_seed(seed)
                solver = pb.ZeroDimSolver(system)
                result = solver.solve()
                print(len(result.paths.endpoints))
        ''', threads=1)
    assert out.split() == ['2', '2', '3', '3', '4', '4', '5', '5']


# ---- an observer that lets go of itself during a solve ----

@pytest.mark.parametrize('threads', [1, 4])
def test_an_observer_nobody_else_holds_may_unsubscribe_during_a_solve(threads):
    out = _run('''
        import bertini as pb, bertini.tracking
        pb.recording(False)
        gone = []

        class Once(pb._pybertini.nag_algorithms.observers.CustomObserver):
            def Observe(self, event):
                return pb.tracking.ObserveResult.Unsubscribe
            def __del__(self):
                gone.append(1)

        x, y = pb.Variable('x'), pb.Variable('y')
        system = pb.System()
        system.add_variable_group(pb.VariableGroup([x, y]))
        system.add_function(x**3 - 1)
        system.add_function(y**3 - 1)
        for _ in range(20):
            solver = pb.ZeroDimSolver(system)
            solver.add_observer(Once())
            solver.solve()
        print(len(gone))
        ''', threads=threads)
    assert out.split() == ['20']


# ---- what C++ refers to is kept alive by what refers to it ----

TRACKERS = [pb.AMPTracker, pb.DoublePrecisionTracker, pb.MultiplePrecisionTracker]


def _homotopy():
    x, t = pb.Variable('x'), pb.Variable('t')
    homotopy = pb.System()
    homotopy.add_function(t * (x**2 - 1) + (1 - t) * (x**2 - 2))
    homotopy.add_path_variable(t)
    homotopy.add_variable_group(pb.VariableGroup([x]))
    return homotopy


@pytest.mark.parametrize('tracker_type', TRACKERS)
def test_a_tracker_keeps_its_system_alive(tracker_type):
    system = _homotopy()
    ref = weakref.ref(system)
    tracker = tracker_type(system)
    del system
    assert not _dies(ref)
    assert tracker.get_system().num_variables() == 1

    del tracker
    assert _dies(ref)     # and no longer than that


def test_a_tracker_built_in_a_function_tracks():
    tracker = (lambda: pb.DoublePrecisionTracker(_homotopy()))()
    gc.collect()
    end = np.zeros(1, dtype=complex)
    code = tracker.track_path(end, complex(1, 0), complex(0, 0), np.array([1.0 + 0j]))
    assert code == pb.SuccessCode.Success
    assert abs(end[0] - 2**0.5) < 1e-4


ENDGAMES = [(tracker, getattr(pb._pybertini.endgame, prefix + flavor), settings)
            for tracker, prefix in zip(TRACKERS, ('AMP', 'FixedDouble', 'FixedMultiple'))
            for flavor, settings in (('PowerSeriesEndgame', pb.endgame.PowerSeriesConfig),
                                     ('CauchyEndgame', pb.endgame.CauchyConfig))]


@pytest.mark.parametrize('tracker_type, endgame_type, own_settings', ENDGAMES)
def test_an_endgame_keeps_its_tracker_and_system_alive(tracker_type, endgame_type, own_settings):
    # every constructor, since each one states for itself what it keeps
    for extra in ([], [own_settings()], [pb.endgame.EndgameConfig()], [pb.endgame.SecurityConfig()]):
        system = _homotopy()
        tracker = tracker_type(system)
        refs = [weakref.ref(system), weakref.ref(tracker)]
        endgame = endgame_type(tracker, *extra)
        del system, tracker
        assert not any(_dies(r) for r in refs), extra
        assert endgame.get_system().num_variables() == 1

        del endgame
        assert all(_dies(r) for r in refs), extra


def test_a_user_start_system_keeps_its_target_alive():
    target = _homotopy()
    ref = weakref.ref(target)
    start = pb._pybertini.nag_algorithms.UserStartSystem(target, [np.array([pb.complex_mp(1)])])
    del target
    assert not _dies(ref)
    assert start.num_start_points() == 1

    del start
    assert _dies(ref)
